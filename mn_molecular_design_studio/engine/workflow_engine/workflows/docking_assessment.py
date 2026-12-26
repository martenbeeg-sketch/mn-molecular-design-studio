"""Dock and assess one compound batch on the same workstation."""

from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Literal

from mn_molecular_design_studio.cluster.config import artifact_uri, identity
from mn_molecular_design_studio.collection_policy import collection_scope
from mn_molecular_design_studio.engine.workflow_engine.core.candidates import (
    candidates_jsonl_path, read_candidates, write_candidates,
)
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import (
    JobPaths, adopt_next_job_creation, create_job, finish_job, read_json, update_status, write_json,
)
from mn_molecular_design_studio.evaluations import file_digest
from mn_molecular_design_studio.ligand_compounds import load_compound_set
from mn_molecular_design_studio.target_residue_numbering import author_labels, transfer_target_residue_numbering


def verified_image_pins(pins):
    if pins is None:
        return {}
    if not isinstance(pins, dict) or not pins:
        raise ValueError("Supply the saved Docker image fingerprints by workstation.")
    for node_id, fingerprint in pins.items():
        if (not isinstance(node_id, str) or not re.fullmatch(r"[a-f0-9]{8}(?:-[a-f0-9]{4}){3}-[a-f0-9]{12}", node_id)
                or not isinstance(fingerprint, str) or not re.fullmatch(r"sha256:[0-9a-f]{64}", fingerprint)):
            raise ValueError("Hybrid docking image pins require workstation IDs and SHA-256 fingerprints.")
    return pins


def validate_request(parameters, *, require_files):
    from .ligand_tools import validate_ligand_tool_request
    from mn_molecular_design_studio.docked_pose_shortlist import normalize_contact_rules

    mode = parameters.get("docking_mode", "hybrid")
    if mode not in {"classic", "hybrid"}:
        raise ValueError("Choose Classic or Hybrid docking.")
    if not parameters.get("reference_ligand_sdf"):
        raise ValueError("Choose the reference ligand for alignment and the native control.")
    validate_ligand_tool_request("ligand.docking.unidock_pro",
        {**parameters, "mode": mode, "num_modes": 1, "align_longest_axis_to_x": True,
         "alignment_ligand_sdf": parameters.get("reference_ligand_sdf")}, require_files=require_files)
    verified_image_pins(parameters.get("docking_image_pins"))
    if not 1 <= parameters.get("relax_repeats", 1) <= 5 or not 0 <= parameters.get("pocket_radius", 6.) <= 12:
        raise ValueError("Choose 1–5 relax repeats and a side-chain radius of 0–12 Å.")
    numbering_file = parameters.get("target_numbering_file")
    residue = parameters.get("contact_residue")
    if residue:
        normalize_contact_rules([{"residue": residue, "region": "side_chain", "mode": "prefer",
                                  "interaction": "hydrogen_bond"}])
        if not numbering_file:
            raise ValueError("Supply the saved author residue map when measuring a target contact.")
    if not (require_files and numbering_file):
        return
    labels = author_labels(read_json(Path(numbering_file)), file_digest(Path(parameters["target_pdb"])))
    if residue and residue not in labels.values():
        raise ValueError("The chosen author residue is absent from the verified target map.")


def control_reference(dock, ligand, mode):
    """Match the native control to the docked frame without adding a guide to Classic scoring."""
    inputs = dock / "artifacts/input"
    if mode == "hybrid":
        return inputs / "reference_ligand.sdf"
    from .ligand_tools import transform_sdf_coordinates

    transformed = dock.parent / "aligned_control.sdf"
    transform_sdf_coordinates(ligand, transformed, read_json(inputs / "alignment_transform.json"))
    return transformed


def _contact_profile(file):
    from mn_molecular_design_studio.ligand_pose_contacts import protein_atom_region

    with file.open(newline="") as stream:
        return {(row["author_residue"], row["interaction"], protein_atom_region(row["protein_atom"]))
                for row in csv.DictReader(stream) if row["author_residue"]}


def _comparison_metrics(observed, reference):
    residues = {item[0] for item in observed}
    reference_residues = {item[0] for item in reference}
    return {"trbeta_t3_contact_coverage_pct": 100 * len(residues & reference_residues) / len(reference_residues),
            "trbeta_t3_interaction_similarity_pct": 100 * len(observed & reference) / len(observed | reference)}


def run_unidock_pro_assessment(
    target_pdb: Path, compound_set_file: Path, reference_ligand_sdf: Path,
    center_x: float, center_y: float, center_z: float, size_x: float = 30.,
    size_y: float = 20., size_z: float = 20., target_numbering_file: Path | None = None,
    contact_residue: str = "", search_mode: str = "balance", seed: int = 42,
    scrub_ph: float = 7.4, scrub_protocol: str = "molscrub_0_1_0", scrub_skip_tautomer: bool = True,
    relax_repeats: int = 1, pocket_radius: float = 6., cpu_cores: int = 16, gpu_device: str = "0",
    job_name: str = "Docking and pose assessment", docking_image_pins: dict[str, str] | None = None,
    docking_mode: Literal["hybrid", "classic"] = "hybrid",
) -> Path:
    """Uni-Dock Pro docking, FastRelax, PoseBusters, native contacts and Pharmit with a minimized native control."""
    from .ligand_tools import run_ligand_unidock_pro
    from .quality import run_docked_pose_assess
    from .quality_ligands import docking_candidates
    from mn_molecular_design_studio.docked_pose_shortlist import assessment_table, normalize_contact_rules

    docking = dict(target_pdb=target_pdb, compound_set_file=compound_set_file,
                   reference_ligand_sdf=reference_ligand_sdf, center_x=center_x, center_y=center_y, center_z=center_z,
                   size_x=size_x, size_y=size_y, size_z=size_z, mode=docking_mode, num_modes=1,
                   search_mode=search_mode, seed=seed, scrub_ph=scrub_ph, scrub_protocol=scrub_protocol,
                   scrub_skip_tautomer=scrub_skip_tautomer, cpu_cores=cpu_cores, gpu_device=gpu_device,
                   align_longest_axis_to_x=True, alignment_ligand_sdf=reference_ligand_sdf,
                   preserve_box_size_after_alignment=True, job_name=job_name)
    validate_request({**docking, "docking_mode": docking_mode, "target_numbering_file": target_numbering_file, "contact_residue": contact_residue,
                      "relax_repeats": relax_repeats, "pocket_radius": pocket_radius,
                      "docking_image_pins": docking_image_pins}, require_files=True)
    image_fingerprint = None
    if docking_image_pins:
        import json
        import subprocess
        from mn_molecular_design_studio.cluster.capabilities import image_content_fingerprint
        from mn_molecular_design_studio.engine.workflow_engine.core.manifests import load_manifest

        tag = load_manifest("unidock_pro")["image"]
        image, = json.loads(subprocess.check_output(["docker", "image", "inspect", tag], text=True, timeout=10))
        image_fingerprint = image_content_fingerprint(image)
        if docking_image_pins.get(identity()) != image_fingerprint:
            raise ValueError("Uni-Dock Pro does not match the saved image fingerprint for this workstation.")
    numbering = read_json(target_numbering_file) if target_numbering_file else None
    rules = normalize_contact_rules([{"residue": contact_residue, "region": "side_chain", "mode": "prefer",
                                      "interaction": "hydrogen_bond"}]) if contact_residue else []
    compounds = load_compound_set(compound_set_file)["compounds"]
    job = create_job("ligand-docking", "ligand_docking", "unidock_pro_assessment",
                     {key: str(path) for key, path in (("target_pdb", target_pdb), ("compound_set_file", compound_set_file),
                       ("reference_ligand_sdf", reference_ligand_sdf), ("target_numbering_file", target_numbering_file)) if path},
                     {**{key: value for key, value in docking.items() if not isinstance(value, Path)},
                      "contact_residue": contact_residue, "pocket_radius": pocket_radius, "relax_repeats": relax_repeats,
                      "docking_image_fingerprint": image_fingerprint})
    run = job.run_dir
    dock = run / "artifacts/docking"
    assessment = run / "artifacts/assessment"
    dock.mkdir(parents=True, exist_ok=True)
    assessment.mkdir(parents=True, exist_ok=True)
    allocation = read_json(run / "metadata.json")
    # The nested docking job uses the GPU already reserved by its batch.
    write_json(dock / "metadata.json", {key: allocation[key] for key in
                                       ("scheduler_backend", "resource_allocation") if key in allocation})
    update_status(run, "running", current_phase=f"Uni-Dock Pro {docking_mode.title()}")
    with collection_scope("none"), adopt_next_job_creation(JobPaths("ligand-docking", job.run_id, dock)):
        run_ligand_unidock_pro(**docking)
    dock_result = read_json(dock / "result.json")
    rows = []
    control = {}
    if dock_result.get("success"):
        receptor = dock / "artifacts/input/receptor.pdb"
        reference = control_reference(dock, reference_ligand_sdf, docking_mode)
        if numbering:
            numbering = transfer_target_residue_numbering(numbering, target_pdb, receptor)
        candidates = docking_candidates(dock)
        for candidate in candidates:
            raw = candidate["raw_metadata"]
            pose = Path(candidate["complex_pdb"])
            raw.update(shortlist_pose_id=candidate["candidate_id"],
                       shortlist_docking_score=candidate["metrics"]["best_score_kcal_mol"],
                       shortlist_docking_protocol={"engine": "Uni-Dock Pro", "mode": docking_mode, "units": "kcal/mol"},
                       docking_pose_locator={"workstation_id": identity(), "job_reference": f"{job.task_group}/{job.run_id}",
                           "artifact": artifact_uri(identity(), job.task_group, job.run_id, str(pose.relative_to(run))),
                           "sha256": raw["source_structure_digest"]},
                       pose_shortlist_contact_rules=rules)
            if numbering:
                raw["target_residue_numbering"] = numbering
        if candidates:
            update_status(run, "running", current_phase="Minimize native ligand control")
            query, control = _native_reference(run / "artifacts/native_reference", receptor, reference,
                                                numbering, relax_repeats, pocket_radius)
            write_json(run / "artifacts/native_reference.json", control)
            write_candidates(dock, "unidock_pro", candidates)
            update_status(run, "running", current_phase="Minimize and assess docked poses")
            with collection_scope("none"), adopt_next_job_creation(JobPaths("analysis", job.run_id, assessment)):
                run_docked_pose_assess(dock, candidates_jsonl_path(dock), cpu_cores=cpu_cores,
                                       relax_repeats=relax_repeats, pocket_radius=pocket_radius,
                                       run_plip=False, run_pandamap=False, pharmacophore_query=query)
            rows = read_candidates(candidates_jsonl_path(assessment))
            native = assessment / "artifacts/steps/native_ligand_interactions/artifacts/analysis"
            native_items = {item["candidate_id"]: item["id"]
                            for item in read_json(native / "batch_manifest.json").get("items", [])}
            reference_profile = {tuple(contact) for contact in control.get("contacts", [])}
            for row in rows:
                raw = row["raw_metadata"]
                native_id = native_items.get(row["candidate_id"] + "_rosetta_fastrelax")
                if reference_profile and native_id:
                    recorded = native / native_id / "author_contacts.csv"
                    if recorded.is_file():
                        row["metrics"].update(_comparison_metrics(_contact_profile(recorded), reference_profile))
                if uri := raw.get("worker_structure"):
                    prefix = artifact_uri(identity(), "analysis", job.run_id) + "/"
                    if not uri.startswith(prefix):
                        raise ValueError("The minimized structure is outside its assessment batch.")
                    relative = assessment.relative_to(run) / uri.removeprefix(prefix)
                    raw["worker_structure"] = artifact_uri(identity(), job.task_group, job.run_id, str(relative))

    assess_by_compound = {row["raw_metadata"]["compound_id"]: row for row in rows}
    dock_table = dock / "artifacts/docking_scores.csv"
    docking_errors = {}
    if dock_table.is_file():
        with dock_table.open(newline="") as stream:
            docking_errors = {row["compound_id"]: row.get("error") for row in csv.DictReader(stream)}
    output = []
    for compound in compounds:
        identifier = compound["compound_id"]
        row = assess_by_compound.get(identifier) or {
            "stage": "analysis", "raw_metadata": {"compound_id": identifier, "ligand_smiles": compound["smiles"]},
            "metrics": {"shortlist_status": "unresolved", "docking_error": docking_errors.get(identifier)
                        or "No usable docking pose was produced."},
        }
        row["candidate_id"] = identifier
        row["source_tool"] = "unidock_pro_assessment"
        metrics = row["metrics"]
        metrics.update({key: value for key, value in compound["properties"].items() if key.startswith("tralpha_")})
        if (score := row["raw_metadata"].get("shortlist_docking_score")) is not None:
            metrics["trbeta_vina_score"] = score
            if "tralpha_vina_score" in metrics:
                metrics["vina_score_delta_beta_minus_alpha"] = score - metrics["tralpha_vina_score"]
        if "pharmit_fraction_matched" in metrics:
            metrics["trbeta_t3_pharmit_match_pct"] = metrics["pharmit_fraction_matched"] * 100
        if contact_residue and metrics.get("shortlist_preferred_contacts_evaluated") == 1:
            metrics["target_side_chain_hydrogen_bond"] = bool(metrics["shortlist_preferred_contacts_matched"])
        if "rosetta_ligand_interface_reu" in metrics:
            metrics["rosetta_interface_delta_vs_native_reu"] = (
                metrics["rosetta_ligand_interface_reu"] - control["interface_reu"]
            )
        output.append(row)
    write_candidates(run, "unidock_pro_assessment", output)
    records = list(assessment_table(output))
    columns = list(dict.fromkeys(key for row in records for key in row))
    with (run / "artifacts/pose_assessment.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(records)
    partial = len(rows) < len(compounds) or read_json(assessment / "result.json").get("scientific_status") != "valid"
    finish_job(run, True, {"scientific_status": "partial" if partial else "valid",
        "metrics": {"candidate_count": len(output), "assessed_count": len(rows),
                    "unavailable_docking_poses": len(compounds) - len(rows)},
        "outputs": {"docking": dock_result.get("metrics", {}), "native_reference": control},
        "downstream_artifacts": {"candidates_jsonl": str(candidates_jsonl_path(run).relative_to(run)),
                                 "pose_assessment": "artifacts/pose_assessment.csv"}})
    return run


def _native_reference(directory, receptor, ligand, numbering, relax_repeats, pocket_radius):
    from rdkit import Chem
    from mn_molecular_design_studio.pose_comparison_reference import _image_id, _reference_features
    from mn_molecular_design_studio.quality_tools import TOOLS
    from .quality import run_quality
    from .rosetta_fastrelax import same_backbone_frame

    molecule, = Chem.SDMolSupplier(str(ligand))
    if molecule is None or not molecule.GetNumConformers():
        raise ValueError("The native control needs a coordinate-bearing SDF.")
    write_candidates(directory, "native_control", [{"candidate_id": "native-control",
        "complex_pdb": str(ligand), "target_pdb": str(receptor),
        "raw_metadata": {"ligand_smiles": Chem.MolToSmiles(molecule),
                         **({"target_residue_numbering": numbering} if numbering else {})}}])
    minimized = directory / "fastrelax"
    minimized.mkdir(parents=True, exist_ok=True)
    with collection_scope("none"), adopt_next_job_creation(JobPaths("analysis", directory.name, minimized)):
        run_quality(directory, candidates_jsonl_path(directory), tool="rosetta_fastrelax", cpu_cores=1,
                    settings={"relax_repeats": relax_repeats, "pocket_radius": pocket_radius})
    files = minimized / "artifacts/analysis/item_000000"
    rows = read_candidates(candidates_jsonl_path(minimized))
    if len(rows) != 1 or not same_backbone_frame(receptor, files / "refined_receptor.pdb"):
        raise ValueError("The minimized native control must retain the docking backbone frame.")
    query = directory / "pharmit.json"
    image = _image_id(TOOLS["pharmit_pose_match"]["image"])
    points = _reference_features(files, image)
    write_json(query, {"points": points, "frame": {"receptor_sha256": file_digest(receptor)}})
    control = {"ligand_sha256": file_digest(files / "refined_ligand.sdf"),
               "query_sha256": file_digest(query), "features": len(points),
               "interface_reu": rows[0]["metrics"]["rosetta_ligand_interface_reu"]}
    for tool in ("posebusters", "native_ligand_interactions"):
        analysis = directory / tool
        analysis.mkdir(parents=True, exist_ok=True)
        with collection_scope("none"), adopt_next_job_creation(JobPaths("analysis", directory.name, analysis)):
            run_quality(minimized, candidates_jsonl_path(minimized), tool=tool, cpu_cores=1, settings={})
        measurements = read_candidates(candidates_jsonl_path(analysis))
        if measurements:
            control[tool] = measurements[0]["metrics"]
    contact_file = directory / "native_ligand_interactions/artifacts/analysis/item_000000/author_contacts.csv"
    if numbering and contact_file.is_file():
        control["contacts"] = sorted(_contact_profile(contact_file))
    return query, control
