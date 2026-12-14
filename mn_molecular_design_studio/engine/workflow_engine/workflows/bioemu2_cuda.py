"""Studio adapter for the native CUDA BioEmu2 sampler."""

from __future__ import annotations

import hashlib
import json
import secrets
import shutil
from itertools import chain as chain_ids, count
from pathlib import Path
from string import ascii_uppercase
from tempfile import TemporaryDirectory
from typing import Literal

from mn_molecular_design_studio.bioemu2_structures import (
    annotate_ligand_entities, parse_ligand_ccd_overrides, read_coordinate_cif, rename_ligand_residues,
)
from mn_molecular_design_studio.cofolding_msa import validated_text
from mn_molecular_design_studio.engine.workflow_engine.core.docker_runner import run_docker_job
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import create_job, finish_job, write_json
from mn_molecular_design_studio.engine.workflow_engine.core.manifests import load_manifest
from mn_molecular_design_studio.engine.workflow_engine.runtime import reference_root
from mn_molecular_design_studio.engine.workflow_engine.workflows.bioemu2 import Mode, Sampler, starting_structures, validate_mode_inputs
from mn_molecular_design_studio.native_cuda_prediction import CCD_PATH, REFERENCE_SUBDIR, SOURCE_COMMIT


TOOL = "bioemu2_cuda"
WORKFLOW = "simulation.bioemu2_cuda"
LABEL = "BioEmu-2 (CUDA)"
IMAGE = f"mn-localfold-cuda:bioemu2-{SOURCE_COMMIT[:7]}-cu128"
WEIGHTS_DIR = REFERENCE_SUBDIR.parent / "bioemu2"
WEIGHTS = WEIGHTS_DIR / "af3am-bioemu2/bioemu2.int8.bin.zst"
CCD = REFERENCE_SUBDIR / CCD_PATH
STEREOCHEMISTRY = WEIGHTS_DIR / ".cache/alphafold3/bioemu2/stereo_chemistry.7846769.yaml"


def required_references(sampler: str = "edm") -> tuple[str, ...]:
    paths = (WEIGHTS, WEIGHTS.with_name(".source"), CCD)
    if sampler != "edm":
        paths += (STEREOCHEMISTRY,)
    return tuple(path.as_posix() for path in paths)


def validate_sampling(mode: str, sampler: str, num_steps: int) -> None:
    if mode == "propagate" and sampler != "edm":
        raise ValueError("BioEmu-2 (CUDA) propagation uses the EDM sampler.")
    if not 2 <= num_steps <= 2000:
        raise ValueError("BioEmu-2 (CUDA) requires 2 to 2000 denoising steps.")


def _stage_starting_frame(source: Path, destination: Path, ligand_overrides: dict[str, str] | None = None
                          ) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    import gemmi

    if source.suffix.lower() in {".cif", ".mmcif"}:
        structure = gemmi.make_structure_from_block(read_coordinate_cif(source).sole_block())
    else:
        structure = gemmi.read_structure(str(source))
    if len(structure) != 1:
        raise ValueError("A starting structure must contain one coordinate model.")
    structure.remove_waters()
    structure.remove_alternative_conformations()
    structure.remove_hydrogens()
    structure.setup_entities()
    rename_ligand_residues(structure, ligand_overrides or {})
    staged_model = gemmi.Model("1")
    chains = []
    ligand_residues = []
    for chain in structure[0]:
        protein_residues = []
        for residue in chain:
            kind = gemmi.find_tabulated_residue(residue.name)
            if residue.entity_type == gemmi.EntityType.Polymer or (residue.het_flag == "A" and kind.is_amino_acid()):
                if not kind.is_standard() or not kind.is_amino_acid():
                    raise ValueError(f"Chain {chain.name} must contain standard protein residues for CUDA propagation.")
                protein_residues.append(residue)
            elif residue.entity_type == gemmi.EntityType.NonPolymer:
                ligand_residues.append(residue)
            else:
                raise ValueError(f"Unable to identify component {residue.name} at {chain.name}:{residue.seqid}.")
        if not protein_residues:
            continue
        chain_id = chain.name
        if not chain_id or any(not (char.isascii() and char.isalnum()) for char in chain_id):
            raise ValueError(f"Chain ID {chain_id!r} must contain letters or digits for CUDA propagation.")
        chains.append((chain_id, gemmi.one_letter_code([residue.name for residue in protein_residues])))
        staged_chain = gemmi.Chain(chain_id)
        for index, original in enumerate(protein_residues, 1):
            residue = original.clone()
            residue.seqid = gemmi.SeqId(index, " ")
            residue.label_seq = index
            residue.subchain = chain_id
            residue.entity_type = gemmi.EntityType.Polymer
            staged_chain.add_residue(residue)
        staged_model.add_chain(staged_chain)
    protein_ids = {chain_id for chain_id, _ in chains}
    if not chains or len(protein_ids) != len(chains):
        raise ValueError("The starting structure must have protein chains with unique IDs.")

    ligands = []
    free_ids = (value for value in chain_ids(ascii_uppercase, (f"L{n}" for n in count(1))) if value not in protein_ids)
    for original in ligand_residues:
        chain_id = next(free_ids)
        ligand = original.clone()
        ligand.seqid = gemmi.SeqId(1, " ")
        ligand.label_seq = None
        ligand.subchain = chain_id
        ligand.het_flag = "H"
        staged_chain = gemmi.Chain(chain_id)
        staged_chain.add_residue(ligand)
        staged_model.add_chain(staged_chain)
        ligands.append((chain_id, ligand.name))

    staged = gemmi.Structure()
    staged.name = structure.name
    staged.add_model(staged_model)
    staged.setup_entities()
    for index, entity in enumerate(staged.entities, 1):
        entity.name = str(index)
    document = staged.make_mmcif_document()
    annotate_ligand_entities(staged, document.sole_block())
    document.write_file(str(destination))
    return chains, ligands


def _job_proteins(chains: list[tuple[str, str]], reference: Path, use_cached_msa: bool) -> list[dict]:
    proteins = []
    for chain_id, sequence in chains:
        protein = {"id": chain_id, "sequence": sequence}
        if use_cached_msa:
            digest = hashlib.sha256(sequence.encode()).hexdigest()
            a3m = reference / "msa_cache" / f"{digest}.a3m"
            if a3m.is_file():
                protein["unpairedMsa"] = validated_text(a3m.read_text(), sequence, depth=4092)
        proteins.append({"protein": protein})
    return proteins


def _ensemble_files(directory: Path, samples: int) -> None:
    from openmm.app import PDBxFile, XTCFile
    from openmm import unit
    import numpy as np

    files = [directory / "sample.cif"] + [directory / f"sample_sample-{index}.cif" for index in range(1, samples)]
    with TemporaryDirectory(dir=directory) as staging:
        staged = Path(staging)
        for path in files:
            read_coordinate_cif(path).write_file(str(staged / path.name))
        first = PDBxFile(str(staged / files[0].name))
        topology = first.getTopology()
        atom_keys = [(atom.residue.chain.id, atom.residue.id, atom.name) for atom in topology.atoms()]
        if not atom_keys:
            raise ValueError("The CUDA engine returned an empty topology.")
        # Frame order indexes independent samples. The propagation lag belongs in run metadata.
        trajectory = XTCFile(str(staged / "samples.xtc"), topology, 1 * unit.picosecond)
        for index, path in enumerate(files):
            frame = first if index == 0 else PDBxFile(str(staged / path.name))
            keys = [(atom.residue.chain.id, atom.residue.id, atom.name) for atom in frame.getTopology().atoms()]
            positions = frame.getPositions(asNumpy=True)
            if keys != atom_keys or not np.isfinite(positions.value_in_unit(unit.nanometers)).all():
                raise ValueError(f"CUDA sample {index + 1} has inconsistent atoms or non-finite coordinates.")
            trajectory.writeModel(positions)
        shutil.copyfile(staged / files[0].name, staged / "topology.cif")
        for path in staged.iterdir():
            path.replace(directory / path.name)


def run_bioemu2_cuda(
    mode: Mode = "propagate",
    structure_paths: list[Path] | None = None,
    protein_sequences: list[str] | None = None,
    num_samples: int = 8,
    lag_time_ns: float = 1.0,
    sampler: Sampler = "edm",
    precision: Literal["fast", "exact"] = "fast",
    num_steps: int = 200,
    seed: int = 0,
    use_cached_msa: bool = True,
    job_name: str = "bioemu2-cuda-sampling",
    cpu_cores: int = 4,
    gpu_device: str = "auto",
    source_run_dir: Path | None = None,
    candidates_jsonl: Path | None = None,
    ligand_ccd_overrides: str = "",
) -> Path:
    """Sample structures or propagate protein–ligand complexes with native CUDA."""
    structures = starting_structures(structure_paths, source_run_dir, candidates_jsonl)
    sequences = ["".join(sequence.split()).upper() for sequence in protein_sequences or [] if sequence.strip()]
    validate_mode_inputs(mode, has_structures=bool(structures), protein_count=len(sequences))
    ligand_overrides = parse_ligand_ccd_overrides(ligand_ccd_overrides, mode)
    validate_sampling(mode, sampler, num_steps)
    if not 1 <= num_samples <= 256 or cpu_cores < 1:
        raise ValueError("Choose 1 to 256 samples and at least one CPU core.")
    if mode == "propagate" and not 0 < lag_time_ns <= 1000:
        raise ValueError("Choose a propagation lag above 0 and at most 1000 ns.")
    if any(set(sequence) - set("ACDEFGHIKLMNPQRSTVWYX") for sequence in sequences):
        raise ValueError("Protein sequences contain unsupported amino-acid characters.")
    reference = reference_root()
    missing = [path for path in required_references(sampler) if not (reference / path).is_file()]
    if missing:
        raise FileNotFoundError("Missing BioEmu-2 CUDA references: " + ", ".join(missing))
    seed = seed or secrets.randbelow(2_147_483_646) + 1
    inputs = {"structure_paths": [str(path) for path in structures], "protein_chain_count": len(sequences)}
    if source_run_dir:
        inputs.update(source_run_dir=str(source_run_dir), candidates_jsonl=str(candidates_jsonl))
    job = create_job("simulation", "bioemu2_cuda_sampling", TOOL, inputs, {
        **inputs, "protein_sequences": sequences, "mode": mode, "num_samples": num_samples,
        "lag_time_ns": lag_time_ns, "sampler": sampler, "precision": precision, "num_steps": num_steps,
        "ligand_ccd_overrides": ligand_ccd_overrides,
        "seed": seed, "use_cached_msa": use_cached_msa, "job_name": job_name, "cpu_cores": cpu_cores,
        "gpu_device": gpu_device, "docker_image": IMAGE, "source_commit": SOURCE_COMMIT,
        "weights": WEIGHTS.as_posix(),
    })
    run = job.run_dir
    input_root = run / "artifacts/input"
    output_root = run / "artifacts/bioemu2"
    input_root.mkdir(parents=True, exist_ok=True)
    records = []

    def mounted(path: Path) -> str:
        return f"/work/{path.relative_to(run).as_posix()}"

    try:
        for index, source in enumerate(structures or [None], 1):
            output = output_root / f"system-{index:03d}"
            output.mkdir(parents=True, exist_ok=True)
            job_file = input_root / f"system-{index:03d}.json"
            native_mode = "structure" if mode == "predict-structure" else "equilibrium"
            args = [f"--job={mounted(job_file)}", f"--out={mounted(output / 'sample.cif')}",
                    "--weights-dir=/weights", f"--ccd=/ccd/{CCD.name}",
                    f"--mode={native_mode}", f"--sampler={sampler}", f"--samples={num_samples}",
                    f"--steps={num_steps}", f"--seed={seed + index - 1}"]
            if precision == "exact":
                args.append("--exact")
            if source is not None:
                staged_frame = input_root / f"starting-{index:03d}.cif"
                chains, ligands = _stage_starting_frame(source, staged_frame, ligand_overrides)
                args.extend((f"--propagate-from={mounted(staged_frame)}", f"--lag-ns={lag_time_ns}"))
            else:
                chains = [(chr(65 + offset), sequence) for offset, sequence in enumerate(sequences)]
                ligands = []
            proteins = _job_proteins(chains, reference, use_cached_msa)
            components = proteins + [{"ligand": {"id": chain, "ccdCodes": [code]}} for chain, code in ligands]
            write_json(job_file, {"name": f"system-{index:03d}", "sequences": components, "modelSeeds": [seed + index - 1],
                                  "dialect": "alphafold3", "version": 2})
            code = run_docker_job(run, load_manifest(TOOL), args, gpu_device=gpu_device,
                                  extra_mounts=[(reference / WEIGHTS_DIR, "/weights", False),
                                                (reference / CCD.parent, "/ccd", True)],
                                  environment={"HOME": "/weights"}, append_logs=index > 1, use_host_user=True)
            if code:
                raise RuntimeError(f"BioEmu-2 (CUDA) exited with code {code} on system {index}. See the native logs.")
            _ensemble_files(output, num_samples)
            records.append({"input": staged_frame.relative_to(run).as_posix() if source is not None else "sequence system",
                            "output": output.relative_to(run).as_posix(),
                            "ligand_ccd_codes": [code for _, code in ligands],
                            "cached_msa_chains": sum(bool(entry["protein"].get("unpairedMsa")) for entry in proteins)})
        summary = output_root / "studio_summary.json"
        write_json(summary, {"mode": mode, "records": records, "num_samples_per_system": num_samples,
                             "engine": TOOL, "source_commit": SOURCE_COMMIT, "image": IMAGE})
        finish_job(run, True, {
            "outputs": {"ensemble_root": str(output_root), "summary": str(summary)},
            "metrics": {"mode": mode, "systems": len(records), "samples_per_system": num_samples,
                        "total_sampled_structures": len(records) * num_samples,
                        "lag_time_ns": lag_time_ns if mode == "propagate" else None},
        })
    except Exception as exc:
        with (run / "stderr.log").open("a") as stderr:
            stderr.write(f"BioEmu-2 CUDA workflow error: {type(exc).__name__}: {exc}\n")
        finish_job(run, False, {"error": f"{type(exc).__name__}: {exc}"})
    return run
