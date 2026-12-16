"""Streaming MDTraj analysis for MD trajectories selected in Molecular Design Studio.

This file is copied into the CPU MD container by the workflow wrapper.  Keep it
self-contained apart from the dependencies already bundled in ``mn-md``.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import struct
import traceback
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing
from functools import partial
from itertools import chain
from multiprocessing import get_context
from pathlib import Path
from typing import Any, Iterable

import numpy as np

if __package__:
    from .ligand_interactions import KINDS, PAIR_COLUMNS, trajectory_classifier
    from .md_contact_frames import ContactFrameArchive
else:  # The scheduler stages the scripts together in the MD image.
    from ligand_interactions import KINDS, PAIR_COLUMNS, trajectory_classifier
    from md_contact_frames import ContactFrameArchive


_AKMA_PS = 0.04888821
SITE_DISPLACEMENT_CUTOFF_ANGSTROM = 5.0


def _dcd_timing(path: Path, *, frame_interval_ps: object = None, first_time_ps: object = None) -> dict[str, Any]:
    """Read CHARMM CORD timing written by OpenMM, or validate an explicit override.

    MDTraj exposes frame-number-like times for some DCDs, so those values are
    never used for DCD analysis. The DCD DELTA field is in AKMA time units.
    """
    if frame_interval_ps is not None or first_time_ps is not None:
        if frame_interval_ps is None or first_time_ps is None:
            raise ValueError("DCD timing override requires both frame_interval_ps and first_time_ps.")
        interval = _finite_positive(frame_interval_ps, "DCD frame interval")
        first = _finite_positive(first_time_ps, "DCD first frame time", allow_zero=True)
        return {"source": "explicit_override", "frame_interval_ps": interval, "first_time_ps": first}

    with path.open("rb") as handle:
        header = handle.read(92)
    if len(header) < 92:
        raise ValueError("DCD header is truncated; provide an explicit validated timing override.")
    endian = "<" if struct.unpack("<i", header[:4])[0] == 84 else ">" if struct.unpack(">i", header[:4])[0] == 84 else None
    if endian is None or header[4:8] != b"CORD":
        raise ValueError("Unsupported DCD header; expected CHARMM CORD. Provide explicit validated timing overrides.")
    nset, first_step, interval, _last_step = struct.unpack(endian + "4i", header[8:24])
    delta_akma = struct.unpack(endian + "f", header[44:48])[0]
    charmm_version = struct.unpack(endian + "i", header[84:88])[0]
    if charmm_version <= 0:
        raise ValueError("Unsupported XPLOR-style DCD timing; provide explicit validated timing overrides.")
    if struct.unpack(endian + "i", header[88:92])[0] != 84:
        raise ValueError("DCD CHARMM timing record marker is invalid; timing is ambiguous.")
    if nset <= 0 or interval <= 0 or first_step < 0 or not math.isfinite(delta_akma) or delta_akma <= 0:
        raise ValueError("DCD header contains invalid frame count or timing; timing is ambiguous.")
    return {
        "source": "charmm_cord_header",
        "nset": nset,
        "first_step": first_step,
        "step_interval": interval,
        "delta_akma": float(delta_akma),
        "frame_interval_ps": float(delta_akma * _AKMA_PS * interval),
        "first_time_ps": float(first_step * delta_akma * _AKMA_PS),
        "charmm_version": charmm_version,
        "byte_order": "little" if endian == "<" else "big",
    }


def _finite_positive(value: object, label: str, *, allow_zero: bool = False) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be a finite number.") from exc
    if not math.isfinite(result) or (result < 0 if allow_zero else result <= 0):
        qualifier = "non-negative" if allow_zero else "greater than zero"
        raise ValueError(f"{label} must be finite and {qualifier}.")
    return result


def kabsch_align(
    coordinates_angstrom: np.ndarray,
    reference_angstrom: np.ndarray,
    align_indices: np.ndarray,
) -> tuple[np.ndarray, float]:
    """Fit ``coordinates`` onto ``reference`` using a least-squares rigid fit.

    Coordinates are row vectors.  The returned RMSD is measured over the
    alignment selection, in Angstroms, after fitting.
    """
    xyz = np.asarray(coordinates_angstrom, dtype=np.float64)
    reference = np.asarray(reference_angstrom, dtype=np.float64)
    indices = np.asarray(align_indices, dtype=np.int64)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or reference.shape != xyz.shape:
        raise ValueError("Frame coordinates and reference must have matching (atoms, 3) shapes.")
    if indices.ndim != 1 or len(indices) < 3 or np.any(indices < 0) or np.any(indices >= len(xyz)):
        raise ValueError("Protein alignment selection must contain at least three valid atoms.")
    if not np.isfinite(xyz).all() or not np.isfinite(reference).all():
        raise ValueError("Trajectory contains non-finite coordinates.")
    mobile = xyz[indices]
    target = reference[indices]
    mobile_center = mobile.mean(axis=0)
    target_center = target.mean(axis=0)
    covariance = (mobile - mobile_center).T @ (target - target_center)
    left, _singular, right_t = np.linalg.svd(covariance)
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(left @ right_t)
    rotation = left @ correction @ right_t
    aligned = (xyz - mobile_center) @ rotation + target_center
    residual = aligned[indices] - target
    rmsd = float(np.sqrt(np.mean(np.sum(residual * residual, axis=1))))
    return aligned, rmsd


def residue_contact_metrics(
    protein_coordinates_angstrom: np.ndarray,
    ligand_coordinates_angstrom: np.ndarray,
    atom_residue_indices: np.ndarray,
    cutoff_angstrom: float,
) -> dict[int, float]:
    """Return minimum heavy-atom distance per protein residue for one frame."""
    protein = np.asarray(protein_coordinates_angstrom, dtype=np.float64)
    ligand = np.asarray(ligand_coordinates_angstrom, dtype=np.float64)
    residue_ids = np.asarray(atom_residue_indices, dtype=np.int64)
    _finite_positive(cutoff_angstrom, "Contact cutoff")
    if protein.ndim != 2 or protein.shape[1] != 3 or not len(protein):
        raise ValueError("Protein contact selection contains no atoms.")
    if ligand.ndim != 2 or ligand.shape[1] != 3 or not len(ligand):
        raise ValueError("Ligand contact selection contains no atoms.")
    if len(residue_ids) != len(protein):
        raise ValueError("Protein residue mapping does not match selected protein atoms.")
    if not np.isfinite(protein).all() or not np.isfinite(ligand).all():
        raise ValueError("Trajectory contains non-finite coordinates.")
    try:
        from scipy.spatial import cKDTree
        distances, _indices = cKDTree(ligand).query(protein, k=1)
    except ImportError:
        # Simple fallback for minimal test/runtime environments; the bundled MD
        # image includes SciPy, so this is not used on production trajectories.
        distances = np.sqrt(((protein[:, None, :] - ligand[None, :, :]) ** 2).sum(axis=2)).min(axis=1)
    per_residue = {
        int(residue): float(distances[residue_ids == residue].min())
        for residue in np.unique(residue_ids)
    }
    return per_residue


def _sha256(path: Path) -> tuple[str, int]:
    digest = hashlib.sha256()
    size = 0
    with path.open("rb") as handle:
        while block := handle.read(4 * 1024 * 1024):
            digest.update(block)
            size += len(block)
    return digest.hexdigest(), size


def _residue_label(residue: Any) -> str:
    chain_id = str(getattr(residue.chain, "chain_id", "") or "")
    insertion = str(getattr(residue, "insertion_code", "") or "")
    return f"{chain_id}:{residue.resSeq}{insertion}:{residue.name}"


def _write_csv(path: Path, headers: list[str], rows: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=headers, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


class CoordinateFluctuations:
    def __init__(self, atom_count: int):
        self.count = 0
        self.mean = np.zeros((atom_count, 3), dtype=np.float64)
        self.squared_deviations = np.zeros((atom_count, 3), dtype=np.float64)

    def update(self, coordinates):
        coordinates = np.asarray(coordinates, dtype=np.float64)
        if coordinates.shape != self.mean.shape or not np.isfinite(coordinates).all():
            raise ValueError("RMSF coordinates must be finite and match the selected atoms.")
        self.count += 1
        difference = coordinates - self.mean
        self.mean += difference / self.count
        self.squared_deviations += difference * (coordinates - self.mean)

    def rmsf(self):
        if self.count < 1:
            raise ValueError("RMSF needs at least one selected frame.")
        return np.sqrt(np.maximum(0., self.squared_deviations.sum(axis=1) / self.count))


def radius_of_gyration(coordinates, masses):
    coordinates = np.asarray(coordinates, dtype=np.float64)
    masses = np.asarray(masses, dtype=np.float64)
    if (coordinates.shape != (len(masses), 3) or not len(masses) or not np.isfinite(coordinates).all()
            or not np.isfinite(masses).all() or np.any(masses <= 0)):
        raise ValueError("Radius of gyration requires finite coordinates and positive atomic masses.")
    center = np.average(coordinates, axis=0, weights=masses)
    return float(np.sqrt(np.average(np.sum((coordinates - center) ** 2, axis=1), weights=masses)))


def _periodic_molecules(topology, protein_indices, ligand_indices):
    molecules = topology.find_molecules()
    groups = [{int(atom.index) for atom in molecule} for molecule in molecules]
    protein = set(map(int, protein_indices))
    ligand = set(map(int, ligand_indices))
    anchor_indices = [i for i, group in enumerate(groups) if len(protein.intersection(group)) > 1]
    connected_protein = set().union(*(protein.intersection(groups[i]) for i in anchor_indices))
    if connected_protein != protein:
        raise ValueError("Topology lacks bond connectivity for every selected protein atom; cannot safely unwrap periodic coordinates.")
    connected_ligand = set().union(*(ligand.intersection(group) for group in groups if len(ligand.intersection(group)) > 1))
    if len(ligand) > 1 and connected_ligand != ligand:
        raise ValueError("Topology lacks bond connectivity for every selected ligand atom; cannot safely unwrap periodic coordinates.")
    if not anchor_indices:
        raise ValueError("Topology has no bonded protein molecule for PBC imaging.")
    anchor_set = set(anchor_indices)
    return [molecules[i] for i in anchor_indices], [molecule for i, molecule in enumerate(molecules) if i not in anchor_set]


def _resolve_ligand_selection(topology, selection, residue_name_hint):
    if selection.casefold() == "none":
        return ""
    if selection:
        return selection
    solutes = [residue for residue in topology.residues
               if not residue.is_protein and not residue.is_water and residue.name not in {"ACE", "NME", "NHE"}]
    recorded = [residue for residue in solutes
                if residue.name == residue_name_hint and re.fullmatch(r"[A-Za-z0-9_]{1,16}", residue.name)]
    if len(recorded) == 1:
        return f"resname {recorded[0].name}"
    if recorded:
        raise ValueError(f"Several residues are named {residue_name_hint}. Choose the ligand with an explicit atom selection.")
    candidates = [residue for residue in solutes if sum(1 for _ in residue.atoms) > 1]
    if not candidates:
        return ""
    if len(candidates) == 1 and re.fullmatch(r"[A-Za-z0-9_]{1,16}", candidates[0].name):
        return f"resname {candidates[0].name}"
    raise ValueError("A unique ligand could not be identified. Enter an explicit ligand atom selection or use 'none'.")


def _measure_frame(coordinates, box, *, reference, backbone, ligand, protein_heavy, ligand_heavy,
                   residue_indices, cutoff, reference_centroid, fluctuation_indices, gyration_indices,
                   gyration_masses, classifier):
    aligned, protein_rmsd = kabsch_align(coordinates, reference, backbone)
    row = {"protein_aligned_backbone_rmsd_angstrom": protein_rmsd,
           **{name + "_rg_angstrom": radius_of_gyration(aligned[indices], gyration_masses[name])
              for name, indices in gyration_indices.items()}}
    if classifier is None:
        return row, {}, aligned[fluctuation_indices], None
    ligand_delta = aligned[ligand] - reference[ligand]
    ligand_rmsd = float(np.sqrt(np.mean(np.sum(ligand_delta * ligand_delta, axis=1))))
    distances = residue_contact_metrics(aligned[protein_heavy], aligned[ligand_heavy], residue_indices, cutoff)
    displacement = float(np.linalg.norm(aligned[ligand_heavy].mean(axis=0) - reference_centroid))
    minimum_distance = min(distances.values())
    row.update({
        "ligand_rmsd_angstrom": ligand_rmsd,
        "protein_ligand_minimum_distance_angstrom": minimum_distance,
        "ligand_centroid_displacement_angstrom": displacement,
        "reference_site_retained": int(displacement <= SITE_DISPLACEMENT_CUTOFF_ANGSTROM and minimum_distance <= cutoff),
        "geometric_residue_contacts": sum(distance <= cutoff for distance in distances.values()),
    })
    return row, distances, aligned[fluctuation_indices], classifier.frame(coordinates, box=box)


_WORKER_MEASURE = None


def _init_frame_worker(measure):
    global _WORKER_MEASURE
    _WORKER_MEASURE = measure


def _worker_measure_frame(coordinates, box):
    return _WORKER_MEASURE(coordinates, box)


def _measure_in_order(frames, measure, workers):
    if workers == 1:
        for frame in frames:
            yield frame, measure(frame[2], frame[3])
        return

    # Keep a bounded queue across read chunks. Results reduce in source order
    # even when workers finish out of order, so scalar and occupancy sums agree.
    pending = deque()
    # A standalone, single-threaded Linux worker can share its topology and
    # reference by copy-on-write. Embedded callers may already have native threads.
    task_dir = Path("/proc/self/task")
    context = get_context("fork" if task_dir.is_dir() and len(list(task_dir.iterdir())) == 1 else "spawn")
    with ProcessPoolExecutor(max_workers=workers, mp_context=context,
                             initializer=_init_frame_worker, initargs=(measure,)) as pool:
        for frame in frames:
            pending.append((frame, pool.submit(_worker_measure_frame, frame[2], frame[3])))
            if len(pending) >= 2 * workers:
                oldest, result = pending.popleft()
                yield oldest, result.result()
        while pending:
            oldest, result = pending.popleft()
            yield oldest, result.result()


def analyze(config: dict[str, Any]) -> dict[str, Any]:
    """Analyze a source trajectory in streaming chunks and write tabular outputs."""
    try:
        import mdtraj as md
    except ImportError as exc:
        raise RuntimeError("MDTraj is not available in the bundled MD runtime image.") from exc

    topology_path = Path(str(config["topology_path"]))
    trajectory_path = Path(str(config["trajectory_path"]))
    output_dir = Path(str(config["output_dir"]))
    if not topology_path.is_file() or not trajectory_path.is_file():
        raise FileNotFoundError("The mounted topology or trajectory is missing.")
    ligand_selection = str(config.get("ligand_selection") or "").strip()
    protein_selection = str(config.get("protein_selection") or "protein").strip()
    stride = config.get("stride", 1)
    if type(stride) is not int or stride < 1:
        raise ValueError("Stride must be a positive integer.")
    start_ns = _finite_positive(config.get("start_ns", 0.0), "Start time", allow_zero=True)
    end_ns = config.get("end_ns")
    end_ns = None if end_ns in (None, "") else _finite_positive(end_ns, "End time", allow_zero=True)
    if end_ns is not None and end_ns <= start_ns:
        raise ValueError("End time must be greater than start time.")
    cutoff = _finite_positive(config.get("contact_cutoff_angstrom", 4.5), "Contact cutoff")
    chunk_size = config.get("chunk_size", 100)
    if type(chunk_size) is not int or chunk_size < 1:
        raise ValueError("Chunk size must be a positive integer.")
    cpu_cores = config.get("cpu_cores", 1)
    if type(cpu_cores) is not int or not 1 <= cpu_cores <= 256:
        raise ValueError("CPU cores must be between 1 and 256.")
    pbc_mode = str(config.get("pbc_mode") or "auto").lower()
    if pbc_mode not in {"auto", "none", "require"}:
        raise ValueError("PBC mode must be 'auto', 'none', or 'require'.")
    is_dcd = trajectory_path.suffix.casefold() == ".dcd"
    dcd_timing = _dcd_timing(
        trajectory_path,
        frame_interval_ps=config.get("dcd_frame_interval_ps"),
        first_time_ps=config.get("dcd_first_time_ps"),
    ) if is_dcd else None

    # MDTraj topology parsing and selection validation happen on a single frame;
    # this keeps memory bounded independently of trajectory length.
    first = md.load_frame(str(trajectory_path), 0, top=str(topology_path))
    atom_count = int(first.n_atoms)
    ligand_selection = _resolve_ligand_selection(first.topology, ligand_selection, config.get("ligand_resname_hint"))
    has_ligand = bool(ligand_selection)
    ligand_indices = np.asarray(first.topology.select(ligand_selection) if has_ligand else [], dtype=np.int64)
    protein_indices = np.asarray(first.topology.select(protein_selection), dtype=np.int64)
    backbone_indices = np.asarray(first.topology.select(f"({protein_selection}) and backbone"), dtype=np.int64)
    if has_ligand and len(ligand_indices) == 0:
        raise ValueError(f"Ligand selection matched no atoms: {ligand_selection!r}.")
    if len(protein_indices) == 0:
        raise ValueError(f"Protein selection matched no atoms: {protein_selection!r}.")
    if np.intersect1d(ligand_indices, protein_indices).size:
        raise ValueError("Ligand and protein selections overlap; choose disjoint atom selections.")
    if len(backbone_indices) < 3:
        raise ValueError("Protein selection must contain at least three backbone atoms for alignment.")
    protein_heavy = np.asarray(
        [index for index in protein_indices if str(first.topology.atom(int(index)).element).lower() not in {"h", "hydrogen"}],
        dtype=np.int64,
    )
    ligand_heavy = np.asarray(
        [index for index in ligand_indices if str(first.topology.atom(int(index)).element).lower() not in {"h", "hydrogen"}],
        dtype=np.int64,
    )
    if len(protein_heavy) == 0 or (has_ligand and len(ligand_heavy) == 0):
        raise ValueError("Each selected protein or ligand must contain heavy atoms.")
    ca_indices = np.asarray([index for index in protein_indices
        if first.topology.atom(int(index)).name == "CA" and first.topology.atom(int(index)).residue.is_protein], dtype=np.int64)
    fluctuation_indices = np.concatenate((ca_indices, ligand_heavy))
    fluctuations = CoordinateFluctuations(len(fluctuation_indices))
    gyration_indices = {"protein": protein_heavy}
    if has_ligand:
        gyration_indices.update(ligand=ligand_heavy, complex=np.concatenate((protein_heavy, ligand_heavy)))
    gyration_masses = {name: np.asarray([float(first.topology.atom(int(index)).element.mass) for index in indices])
        for name, indices in gyration_indices.items()}
    residue_indices = np.asarray(
        [int(first.topology.atom(int(index)).residue.index) for index in protein_heavy],
        dtype=np.int64,
    )
    try:
        from mn_molecular_design_studio.md_residue_numbering import (
            author_label, numbering_metadata, protein_residue_name, validate_residue_mapping,
        )
    except ModuleNotFoundError:
        from md_residue_numbering import (
            author_label, numbering_metadata, protein_residue_name, validate_residue_mapping,
        )

    source_labels = {}
    mapping = config.get("residue_mapping")
    if mapping:
        mapping = validate_residue_mapping(mapping)
        residues = [residue for residue in first.topology.residues if residue.is_protein]
        rows = mapping["residues"]
        if len(residues) != len(rows) or any(
            protein_residue_name(residue.name) != protein_residue_name(row["structure_residue_name"])
            for residue, row in zip(residues, rows)
        ):
            raise ValueError("The saved author residue map does not match the trajectory's ordered protein residues.")
        source_labels = {int(residue.index): author_label(row) for residue, row in zip(residues, rows, strict=True)}

    def residue_label(residue):
        return source_labels.get(int(residue.index)) or _residue_label(residue)

    tracked_residues = set(residue_indices.tolist())
    residue_labels = {
        int(residue.index): residue_label(residue)
        for residue in first.topology.residues
        if int(residue.index) in tracked_residues
    }

    interactions = trajectory_classifier(
        first.topology, topology_path, protein_heavy, ligand_heavy, residue_label, cutoff,
        formal_charge_override=config.get("ligand_formal_charges"), ligand_smiles=config.get("source_ligand_smiles"),
    ) if has_ligand else None

    output_dir.mkdir(parents=True, exist_ok=True)
    frame_archive = frame_view_error = None
    if has_ligand:
        try:
            frame_archive = ContactFrameArchive(output_dir / "interaction_frames", first, protein_heavy, ligand_heavy,
                                                author_labels=source_labels)
        except (OSError, ValueError) as exc:
            frame_view_error = str(exc)
    before_hashes = {}
    for name, path in (("topology", topology_path), ("trajectory", trajectory_path)):
        digest, size = _sha256(path)
        before_hashes[name] = {"path": str(config.get(f"{name}_source_path") or path), "sha256": digest, "size_bytes": size}
    expected_hashes = config.get("expected_source_sha256")
    if expected_hashes is not None and (not isinstance(expected_hashes, dict)
            or set(expected_hashes) != {"topology", "trajectory"}
            or any(before_hashes[name]["sha256"] != expected_hashes[name] for name in before_hashes)):
        raise ValueError("MD source bytes changed after the pipeline selected them; submit a fresh source selection.")

    first_selected = None
    contacts: dict[int, dict[str, float | int]] = {
        resid: {"minimum_distance_angstrom": math.inf, "distance_sum_angstrom": 0.0, "contact_frames": 0}
        for resid in residue_labels if has_ligand
    }
    backbone_rmsd_sum = ligand_rmsd_sum = contact_count_sum = 0.0
    backbone_rmsd_max = ligand_rmsd_max = 0.0
    total_frame_count = 0
    selected_frame_count = 0
    selected_start_ns = selected_end_ns = None
    pbc_observed = False
    pbc_applied = False
    pbc_notes: list[str] = []
    raw_frame_index = 0
    frame_path = output_dir / "timeseries.csv"
    frame_headers = [
        "frame_index_after_stride", "time_ns", "protein_aligned_backbone_rmsd_angstrom",
    ]
    if has_ligand:
        frame_headers.extend([
            "ligand_rmsd_angstrom", "protein_ligand_minimum_distance_angstrom",
            "ligand_centroid_displacement_angstrom", "reference_site_retained", "geometric_residue_contacts",
            "protein_rg_angstrom", "ligand_rg_angstrom", "complex_rg_angstrom",
            *(kind + "_residues" for kind in KINDS if kind != "contact"),
        ])
    else:
        frame_headers.append("protein_rg_angstrom")
    def selected_frames():
        nonlocal first_selected, total_frame_count, pbc_observed, pbc_applied, raw_frame_index
        previous_time_ns = None
        periodic_molecules = None
        # Decode and validate the source stream in order. Only selected frames
        # need periodic imaging and per-frame measurements.
        for chunk in md.iterload(str(trajectory_path), top=str(topology_path), chunk=chunk_size, stride=1):
            if int(chunk.n_atoms) != atom_count:
                raise ValueError("Trajectory atom count changed between chunks.")
            total_frame_count += int(chunk.n_frames)
            has_cell = chunk.unitcell_vectors is not None
            pbc_observed = pbc_observed or has_cell
            if pbc_mode == "require" and not has_cell:
                raise ValueError("PBC mode is 'require' but the trajectory has no periodic box vectors.")
            image = has_cell and pbc_mode != "none"
            if image and periodic_molecules is None:
                try:
                    periodic_molecules = _periodic_molecules(chunk.topology, protein_indices, ligand_indices)
                except Exception as exc:
                    raise ValueError(f"Periodic imaging failed; coordinates were not analyzed: {exc}") from exc
            elif not has_cell and pbc_mode == "auto" and not pbc_notes:
                pbc_notes.append("Trajectory has no unit-cell vectors; used stored coordinates without PBC correction.")

            picked = []
            for local_index in range(int(chunk.n_frames)):
                source_index = raw_frame_index
                raw_frame_index += 1
                if is_dcd:
                    assert dcd_timing is not None
                    time_ps = dcd_timing["first_time_ps"] + source_index * dcd_timing["frame_interval_ps"]
                else:
                    time_ps = float(chunk.time[local_index])
                time_ns = time_ps / 1000.0
                if not math.isfinite(time_ns):
                    raise ValueError("Trajectory contains a non-finite frame time.")
                if previous_time_ns is not None and time_ns <= previous_time_ns:
                    raise ValueError("Trajectory frame times must be strictly increasing.")
                previous_time_ns = time_ns
                # Include nominal boundary frames despite single precision timestamps.
                tolerance = max(1e-9, 1e-7 * max(abs(time_ns), abs(start_ns), abs(end_ns or 0.0)))
                in_window = time_ns + tolerance >= start_ns and (end_ns is None or time_ns <= end_ns + tolerance)
                if source_index % stride == 0 and in_window:
                    picked.append((local_index, source_index, time_ns))
            if not picked:
                continue
            if len(picked) != chunk.n_frames:
                chunk = chunk[[item[0] for item in picked]]
            if image:
                try:
                    anchors, others = periodic_molecules
                    chunk.image_molecules(inplace=True, anchor_molecules=anchors, other_molecules=others)
                except Exception as exc:
                    raise ValueError(f"Periodic imaging failed; coordinates were not analyzed: {exc}") from exc
                pbc_applied = True
            if first_selected is None:
                first_selected = chunk[0]
            boxes = np.asarray(chunk.unitcell_vectors) * 10.0 if image else None
            for index, (_, source_index, time_ns) in enumerate(picked):
                coordinates = np.asarray(chunk.xyz[index], dtype=np.float64) * 10.0
                yield source_index, time_ns, coordinates, boxes[index] if boxes is not None else None

    workers = 1
    with frame_path.open("w", newline="", encoding="utf-8") as frame_handle, closing(selected_frames()) as frames:
        frame_writer = csv.DictWriter(frame_handle, fieldnames=frame_headers)
        frame_writer.writeheader()
        first_frame = next(frames, None)
        if first_frame is not None:
            selected_start_ns = first_frame[1]
            reference = first_frame[2]
            # Bound additional frame copies in the parent and IPC queues for large systems.
            workers = min(cpu_cores, max(1, (128 * 1024**2) // (3 * reference.nbytes)))
            measure = partial(_measure_frame, reference=reference, backbone=backbone_indices, ligand=ligand_indices,
                              protein_heavy=protein_heavy, ligand_heavy=ligand_heavy, residue_indices=residue_indices,
                              cutoff=cutoff, reference_centroid=reference[ligand_heavy].mean(axis=0) if has_ligand else None,
                              fluctuation_indices=fluctuation_indices, gyration_indices=gyration_indices,
                              gyration_masses=gyration_masses, classifier=interactions.classifier if interactions else None)
            with closing(_measure_in_order(chain((first_frame,), frames), measure, workers)) as measured:
                for (source_index, time_ns, coordinates, _), (row, distances, rmsf_coordinates, hits) in measured:
                    fluctuations.update(rmsf_coordinates)
                    for residue_index, distance in distances.items():
                        aggregate = contacts[residue_index]
                        aggregate["minimum_distance_angstrom"] = min(float(aggregate["minimum_distance_angstrom"]), distance)
                        aggregate["distance_sum_angstrom"] = float(aggregate["distance_sum_angstrom"]) + distance
                        if distance <= cutoff:
                            aggregate["contact_frames"] = int(aggregate["contact_frames"]) + 1
                    if interactions:
                        classified = interactions.update(hits)
                        row.update({key: value for key, value in classified.items() if key != "contact_residues"})
                    if frame_archive is not None:
                        try:
                            frame_archive.add(source_index, time_ns, coordinates, hits)
                        except OSError as exc:
                            frame_archive = None
                            frame_view_error = str(exc)
                    row.update(frame_index_after_stride=selected_frame_count, time_ns=time_ns)
                    frame_writer.writerow(row)
                    backbone_rmsd = row["protein_aligned_backbone_rmsd_angstrom"]
                    backbone_rmsd_sum += backbone_rmsd
                    backbone_rmsd_max = max(backbone_rmsd_max, backbone_rmsd)
                    if has_ligand:
                        ligand_rmsd = row["ligand_rmsd_angstrom"]
                        ligand_rmsd_sum += ligand_rmsd
                        ligand_rmsd_max = max(ligand_rmsd_max, ligand_rmsd)
                        contact_count_sum += row["geometric_residue_contacts"]
                    selected_frame_count += 1
                    selected_end_ns = time_ns

    if frame_archive is not None:
        try:
            frame_archive.flush()
        except OSError as exc:
            frame_archive = None
            frame_view_error = str(exc)

    if dcd_timing is not None and dcd_timing.get("nset") is not None and raw_frame_index != dcd_timing["nset"]:
        raise ValueError(
            f"DCD header frame count ({dcd_timing['nset']}) does not match decoded trajectory frame count ({raw_frame_index})."
        )

    if selected_frame_count == 0:
        raise ValueError("No trajectory frames fall inside the selected time range.")
    if not all(math.isfinite(value) for value in (
        backbone_rmsd_sum, ligand_rmsd_sum, backbone_rmsd_max, ligand_rmsd_max, contact_count_sum,
    )):
        raise ValueError("Analysis produced a non-finite scalar summary metric.")
    scalar_metrics = {
        "backbone_rmsd_mean_angstrom": backbone_rmsd_sum / selected_frame_count,
        "backbone_rmsd_max_angstrom": backbone_rmsd_max,
        "selected_frame_count": int(selected_frame_count),
    }
    if has_ligand:
        scalar_metrics.update(ligand_rmsd_mean_angstrom=ligand_rmsd_sum / selected_frame_count,
                              ligand_rmsd_max_angstrom=ligand_rmsd_max, contact_count_mean=contact_count_sum / selected_frame_count)
    # Check inputs again after analysis so a source replacement/modification is
    # reported instead of yielding results tied to ambiguous bytes.
    after_hashes = {}
    for name, path in (("topology", topology_path), ("trajectory", trajectory_path)):
        digest, size = _sha256(path)
        after_hashes[name] = {"path": str(config.get(f"{name}_source_path") or path), "sha256": digest, "size_bytes": size}
    if before_hashes != after_hashes:
        raise RuntimeError("A source topology or trajectory changed while MD analysis was running.")

    contact_rows = []
    for residue_index, aggregate in contacts.items():
        contacting_frames = int(aggregate["contact_frames"])
        contact_rows.append({
            "residue": residue_labels[residue_index],
            "residue_index": residue_index,
            "minimum_distance_angstrom": aggregate["minimum_distance_angstrom"],
            "mean_minimum_distance_angstrom": float(aggregate["distance_sum_angstrom"]) / selected_frame_count,
            "contact_frames": contacting_frames,
            "selected_frames": selected_frame_count,
            "contact_occupancy_fraction": contacting_frames / selected_frame_count,
            "contact_occupancy_percent": 100.0 * contacting_frames / selected_frame_count,
            "contact_cutoff_angstrom": cutoff,
            "contact_definition": "minimum heavy-atom distance <= cutoff; geometric contact, not a hydrogen bond",
        })
    interaction_report = {}
    if interactions:
        contact_path = output_dir / "residue_contacts.csv"
        _write_csv(contact_path, list(contact_rows[0].keys()) if contact_rows else [], contact_rows)
        interaction_report = interactions.report()
        interaction_report["analysis_window"].update(trajectory_stride=stride, start_ns=selected_start_ns, end_ns=selected_end_ns)
        (output_dir / "ligand_interactions.json").write_text(json.dumps(interaction_report, indent=2), encoding="utf-8")
        _write_csv(output_dir / "ligand_atom_pairs.csv", list(PAIR_COLUMNS), interactions.pair_rows())
    rmsf_values = fluctuations.rmsf()
    rmsf_rows = [{"selection": "protein_ca" if position < len(ca_indices) else "ligand_heavy",
        "atom_index": int(atom_index), "atom": first.topology.atom(int(atom_index)).name,
        "residue": residue_label(first.topology.atom(int(atom_index)).residue),
        "rmsf_angstrom": float(rmsf_values[position]), "selected_frames": selected_frame_count}
        for position, atom_index in enumerate(fluctuation_indices)]
    _write_csv(output_dir / "rmsf.csv", ["selection", "atom_index", "atom", "residue", "rmsf_angstrom", "selected_frames"], rmsf_rows)

    representative_path = output_dir / "representative_frame.pdb"
    representative_saved = False
    ligand_block_saved = False
    ligand_residues = {first.topology.atom(int(index)).residue for index in ligand_heavy}
    if first_selected is not None:
        if len(ligand_residues) == 1 and len(ligand_heavy) <= 300:
            ligand_path = output_dir / "selected_ligand.pdb"
            try:
                first_selected.atom_slice(ligand_heavy).save_pdb(str(ligand_path))
                ligand_block_saved = ligand_path.is_file()
            except (OSError, ValueError) as exc:
                pbc_notes.append(f"Ligand diagram coordinates could not be saved: {exc}")
    if first_selected is not None and atom_count <= int(config.get("representative_atom_limit", 250_000)):
        try:
            representative = first_selected
            representative.save_pdb(str(representative_path))
            representative_saved = representative_path.is_file()
        except Exception as exc:
            pbc_notes.append(f"Representative PDB could not be saved: {exc}")
    summary = {
        "schema_version": 1,
        "success": True,
        "analysis": ("RMSD, RMSF, radius of gyration and classified protein–ligand interactions" if has_ligand
                     else "Protein RMSD, RMSF and radius of gyration"),
        "ligand_present": has_ligand,
        "analysis_version": 2,
        "units": {
            "time": "ns", "distance": "angstrom", "rmsd": "angstrom",
            "selected_frame_count": "frames",
            **({"contact_count_mean": "geometric heavy-atom residue contacts per analyzed frame"} if has_ligand else {}),
            "rmsf": "angstrom", "radius_of_gyration": "angstrom",
        },
        "metrics": scalar_metrics,
        "source": {"topology": after_hashes["topology"], "trajectory": after_hashes["trajectory"]},
        "source_segments": config.get("source_segments") or [],
        "source_time": ({
            **dcd_timing,
            "time_formula": "(first_step + frame_index * step_interval) * delta_akma * 0.04888821 ps",
            "time_unit": "ps",
        } if dcd_timing is not None else {
            "source": "trajectory_native_timestamps",
            "time_unit": "ps",
        }),
        "trajectory_atom_count": atom_count,
        "trajectory_frames_seen": total_frame_count,
        "trajectory_frames_seen_after_stride": (total_frame_count + stride - 1) // stride,
        "selected_frame_count": selected_frame_count,
        "native_frame_execution": {"cpu_budget": cpu_cores, "workers": min(workers, selected_frame_count)},
        "interaction_frames": ({
            "directory": "artifacts/md_analysis/interaction_frames",
            "count": frame_archive.count,
            "frames_per_chunk": frame_archive.frames_per_chunk,
            **({"author_labels": frame_archive.author_labels} if frame_archive.author_labels else {}),
        } if frame_archive is not None else {"error": frame_view_error}),
        "selected_time_range_ns": {"start": selected_start_ns, "end": selected_end_ns},
        "selection": {"ligand": ligand_selection, "ligand_residue_names": sorted({residue.name for residue in ligand_residues}),
                      "protein": protein_selection, "alignment": f"({protein_selection}) and backbone"},
        "parameters": {
            "analysis_version": 2,
            "stride": stride, "chunk_size": chunk_size, "start_ns": start_ns,
            "end_ns": end_ns, "contact_cutoff_angstrom": cutoff,
            "pbc_mode_requested": pbc_mode, "periodic_unit_cell_present": pbc_observed,
            "pbc_imaging_applied": pbc_applied,
        },
        "ligand_interaction_methods": interaction_report.get("methods", {}),
        "residue_numbering": numbering_metadata("source_author" if mapping else "trajectory_internal", mapping),
        **({"contact_map_semantics": "Per-residue minimum distance among selected heavy atoms; occupancy is the fraction of selected frames with distance <= cutoff. This is a geometric contact measure, not a hydrogen-bond analysis."} if has_ligand else {}),
        "rmsf_semantics": ("Population RMSF about the selected-window mean coordinates after backbone alignment to the first selected frame. "
                           + ("Protein Cα and ligand heavy atoms only. " if has_ligand else "Protein Cα atoms only. ")
                           + "One frame gives zero fluctuation, not evidence of stability."),
        "radius_of_gyration_semantics": ("Mass-weighted heavy-atom radius of gyration for protein, ligand and complex."
                                        if has_ligand else "Mass-weighted heavy-atom radius of gyration for the selected protein."),
        "artifacts": {
            "timeseries_csv": "artifacts/md_analysis/timeseries.csv",
            "residue_contacts_csv": "artifacts/md_analysis/residue_contacts.csv" if has_ligand else None,
            "rmsf_csv": "artifacts/md_analysis/rmsf.csv",
            "selected_ligand_pdb": "artifacts/md_analysis/selected_ligand.pdb" if ligand_block_saved else None,
            "ligand_interactions_json": "artifacts/md_analysis/ligand_interactions.json" if has_ligand else None,
            "ligand_atom_pairs_csv": "artifacts/md_analysis/ligand_atom_pairs.csv" if has_ligand else None,
            "representative_frame_pdb": "artifacts/md_analysis/representative_frame.pdb" if representative_saved else None,
        },
        "warnings": pbc_notes,
    }
    summary_path = output_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    args = parser.parse_args(argv)
    config_path = Path(args.config)
    output_path = Path(str(json.loads(config_path.read_text(encoding="utf-8")).get("output_dir") or ".")) / "summary.json"
    try:
        payload = analyze(json.loads(config_path.read_text(encoding="utf-8")))
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        return 0
    except Exception as exc:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps({"success": False, "error": str(exc), "traceback": traceback.format_exc()}, indent=2) + "\n", encoding="utf-8")
        raise


if __name__ == "__main__":
    raise SystemExit(main())
