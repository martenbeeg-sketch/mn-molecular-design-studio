"""Generate and assess one compound batch on the producing workstation."""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Literal

from mn_molecular_design_studio.cluster.config import artifact_uri, identity
from mn_molecular_design_studio.collection_policy import collection_scope
from mn_molecular_design_studio.docked_pose_shortlist import assessment_table
from mn_molecular_design_studio.engine.workflow_engine.core.candidates import (
    candidates_jsonl_path, read_candidates, write_candidates,
)
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import (
    JobPaths, adopt_next_job_creation, create_job, finish_job, read_json, update_status, write_json,
)
from mn_molecular_design_studio.evaluations import file_digest
from mn_molecular_design_studio.ligand_compounds import load_compound_set
from mn_molecular_design_studio.target_residue_numbering import (
    author_labels, map_to_verified_target, transfer_target_residue_numbering,
)

WORKFLOW = "ligand.docking.redock_assess"
TOOL = "pose_redocking"
ENGINE_WORKFLOWS = {
    "unidock_pro": "ligand.docking.unidock_pro",
    "rosetta_ligand": "ligand.docking.rosetta_ligand",
    "alphafold3": "refolding.optimized_prediction",
    "mol1": "refolding.optimized_prediction",
}
COFOLD_ENGINES = {"alphafold3", "mol1"}


def validate_request(parameters, *, require_files):
    from .ligand_tools import validate_target_pdb, validate_ligand_sdf

    engine = parameters["engine"]
    if parameters.get("docking_mode", "hybrid") not in {"hybrid", "classic"}:
        raise ValueError("Choose Classic or Hybrid docking.")
    if engine not in ENGINE_WORKFLOWS:
        raise ValueError("Select one supported docking or cofolding engine.")
    if engine == "alphafold3" and not parameters.get("accept_alphafold3_terms"):
        raise ValueError("Confirm the official AlphaFold 3 weight terms.")
    if not 1 <= parameters.get("relax_repeats", 1) <= 5 or not 0 <= parameters.get("pocket_radius", 6.) <= 12.:
        raise ValueError("Choose 1–5 relax repeats and a side-chain radius of 0–12 Å.")
    if require_files:
        receptor = Path(parameters["target_pdb"])
        validate_target_pdb(receptor)
        validate_ligand_sdf(Path(parameters["reference_ligand_sdf"]))
        author_labels(read_json(Path(parameters["target_numbering_file"])), file_digest(receptor))
        load_compound_set(Path(parameters["compound_set_file"]))
        query = read_json(Path(parameters["pharmacophore_query"]))
        if not query.get("points"):
            raise ValueError("The Pharmit reference contains no feature points.")
        reference_digest = (query.get("frame") or {}).get("receptor_sha256")
        if reference_digest and reference_digest != file_digest(receptor):
            raise ValueError("The saved Pharmit features use a different receptor frame.")


def _protein_chain(path, chain_id):
    from Bio.PDB import MMCIFParser, PDBParser
    from Bio.SeqUtils import seq1

    parser = MMCIFParser(QUIET=True) if path.suffix.lower() in {".cif", ".mmcif"} else PDBParser(QUIET=True)
    structure = parser.get_structure("receptor", str(path))
    residues = [residue for residue in structure[0][chain_id]
                if residue.has_id("CA") and seq1(residue.resname) != "X"]
    return structure, residues, seq1("".join(residue.resname for residue in residues))


def _align_cofolded_pose(candidate, reference, guide, destination, chain_id, numbering):
    import numpy as np
    from Bio.PDB import PDBIO
    from Bio.SVDSuperimposer import SVDSuperimposer
    from rdkit import Chem

    source = Path(candidate["complex_pdb"])
    structure, residues, sequence = _protein_chain(source, "A")
    _, target, target_sequence = _protein_chain(reference, chain_id)
    if not target_sequence or sequence != target_sequence:
        raise ValueError("The cofolded receptor does not match the reference chain sequence.")
    ligand = Chem.SDMolSupplier(str(guide), removeHs=True)[0]
    if ligand is None or ligand.GetNumConformers() != 1:
        raise ValueError("A coordinate-bearing reference ligand is required.")
    fixed = np.array([residue["CA"].coord for residue in target])
    moving = np.array([residue["CA"].coord for residue in residues])
    reference_ligand = ligand.GetConformer().GetPositions()
    pocket = np.min(np.linalg.norm(fixed[:, None, :] - reference_ligand[None, :, :], axis=2), axis=1) <= 8.0
    if np.count_nonzero(pocket) < 6:
        raise ValueError("The reference pocket has too few Cα atoms for a reliable fit.")
    fit = SVDSuperimposer()
    fit.set(fixed[pocket], moving[pocket])
    fit.run()
    rotation, translation = fit.get_rotran()
    for atom in structure.get_atoms():
        atom.transform(rotation, translation)
    for residue in structure.get_residues():
        if len(residue.resname) > 3 and not residue.has_id("CA"):
            residue.resname = "LIG"
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(destination))
    candidate["complex_pdb"] = str(destination)
    candidate["metrics"]["reference_pocket_alignment_rmsd_angstrom"] = float(fit.get_rms())
    return map_to_verified_target(destination, reference, numbering, chain_pairs={"A": chain_id})


def run_pose_redocking(
    engine: Literal["unidock_pro", "rosetta_ligand", "alphafold3", "mol1"],
    target_pdb: Path, compound_set_file: Path, reference_ligand_sdf: Path,
    target_numbering_file: Path, pharmacophore_query: Path,
    center_x: float, center_y: float, center_z: float, target_chain_id: str = "A",
    size_x: float = 30., size_y: float = 20., size_z: float = 20.,
    relax_repeats: int = 1, pocket_radius: float = 6., seed: int = 42,
    cpu_cores: int = 4, gpu_device: str = "auto", accept_alphafold3_terms: bool = False,
    job_name: str = "Redock and assess poses", contact_residue: str = "",
    contact_atom: str = "", export_pose_geometry: bool = False,
    docking_mode: Literal["hybrid", "classic"] = "hybrid",
) -> Path:
    """Dock or cofold, minimize, and assess poses against a registered reference."""
    from .ligand_tools import run_ligand_rosetta_ligand, run_ligand_unidock_pro
    from .optimized_prediction import run_optimized_prediction
    from .quality import run_docked_pose_assess
    from .quality_ligands import docking_candidates
    from .rosetta_fastrelax import same_backbone_frame
    from .graph_pipeline import _optimized_prediction_tasks

    from mn_molecular_design_studio.connected_ligand_screen import pose_evidence
    from mn_molecular_design_studio.docked_pose_shortlist import normalize_contact_rules

    validate_request(locals(), require_files=True)
    rules = normalize_contact_rules([{"residue": contact_residue, "atom": contact_atom,
                                     "region": "either", "mode": "prefer",
                                     "interaction": "hydrogen_bond"}]) if contact_residue else []
    if engine == "rosetta_ligand":
        gpu_device = "none"
    compounds = load_compound_set(compound_set_file)["compounds"]
    numbering = read_json(target_numbering_file)
    protocol = {"engine": engine}
    if engine == "unidock_pro":
        protocol["mode"] = docking_mode
    job = create_job("ligand-docking", "ligand_docking", TOOL,
                     {"target_pdb": str(target_pdb), "compound_set_file": str(compound_set_file),
                      "reference_ligand_sdf": str(reference_ligand_sdf), "pharmacophore_query": str(pharmacophore_query)},
                     {**protocol, "job_name": job_name, "cpu_cores": cpu_cores, "gpu_device": gpu_device,
                      "relax_repeats": relax_repeats, "pocket_radius": pocket_radius, "seed": seed})
    run = job.run_dir
    poses = run / "artifacts" / "prediction"
    poses.mkdir(parents=True, exist_ok=True)
    allocation = read_json(run / "metadata.json")
    write_json(poses / "metadata.json", {key: allocation[key] for key in
                                       ("scheduler_backend", "resource_allocation") if key in allocation})
    update_status(run, "running", current_phase=engine)
    complex_prediction = engine in COFOLD_ENGINES
    prediction_group = "refolding-validation" if complex_prediction else job.task_group
    with collection_scope("none"), adopt_next_job_creation(JobPaths(prediction_group, job.run_id, poses)):
        if complex_prediction:
            _, _, sequence = _protein_chain(target_pdb, target_chain_id)
            source = {"molecule_task": {"task_type": "protein_ligand", "target_protein_sequences": sequence,
                       "target_pdb": str(target_pdb), "target_chain_id": target_chain_id,
                       "compound_set_file": str(compound_set_file)}}
            tasks = _optimized_prediction_tasks(engine, source, {"use_target_template": True, "target_use_msa": True})
            run_optimized_prediction(engine, job_name=job_name, tasks=tasks, samples=1, seed=seed,
                                     cpu_cores=cpu_cores, gpu_device=gpu_device, target_use_msa=True,
                                     accept_alphafold3_terms=accept_alphafold3_terms)
        else:
            common = {"target_pdb": target_pdb, "compound_set_file": compound_set_file,
                      "reference_ligand_sdf": reference_ligand_sdf, "center_x": center_x, "center_y": center_y,
                      "center_z": center_z, "cpu_cores": cpu_cores, "job_name": job_name}
            if engine == "unidock_pro":
                run_ligand_unidock_pro(**common, mode=docking_mode, num_modes=1, seed=seed, gpu_device=gpu_device,
                                      size_x=size_x, size_y=size_y, size_z=size_z, align_longest_axis_to_x=False)
            else:
                run_ligand_rosetta_ligand(**common, protocol="vsx", seed_start=1001)
    result = read_json(poses / "result.json")
    path = candidates_jsonl_path(poses)
    predicted = (read_candidates(path) if path.is_file() else []) if complex_prediction else (
        docking_candidates(poses) if result.get("success") else [])
    failures = {}
    prediction_metrics = {}
    ready = []
    receptor_digest = file_digest(target_pdb)
    for index, row in enumerate(predicted):
        raw = row["raw_metadata"]
        compound = str(raw.get("compound_id") or raw.get("source_compound_id") or "")
        if not compound:
            continue
        prediction_metrics[compound] = {
            "prediction_" + key: value for key, value in row["metrics"].items()
            if isinstance(value, (bool, float, int))
        }
        model = Path(row["complex_pdb"])
        raw["docking_pose_locator"] = {
            "workstation_id": identity(), "job_reference": f"{job.task_group}/{job.run_id}",
            "artifact": artifact_uri(identity(), job.task_group, job.run_id, str(model.relative_to(run))),
            "sha256": file_digest(model),
        }
        try:
            if complex_prediction:
                aligned = poses / "aligned" / f"pose_{index:06d}.pdb"
                aligned.parent.mkdir(exist_ok=True)
                mapping = _align_cofolded_pose(row, target_pdb, reference_ligand_sdf, aligned,
                                               target_chain_id, numbering)
            else:
                docked_receptor = Path(row["target_pdb"])
                if file_digest(docked_receptor) != receptor_digest and not same_backbone_frame(target_pdb, docked_receptor):
                    raise ValueError("The docking receptor backbone has moved relative to the reference frame.")
                mapping = transfer_target_residue_numbering(numbering, target_pdb, docked_receptor)
        except (ValueError, KeyError, OSError, RuntimeError) as exc:
            failures[compound] = str(exc)
            continue
        row["candidate_id"] = compound
        raw.update(compound_id=compound, shortlist_pose_id=compound, target_residue_numbering=mapping,
                   shortlist_docking_protocol=protocol, pose_shortlist_contact_rules=rules)
        ready.append(row)

    assessed = {}
    if ready:
        directory = run / "artifacts" / "assessment"
        directory.mkdir()
        write_candidates(poses, TOOL, ready)
        update_status(run, "running", current_phase="FastRelax, native interactions and Pharmit")
        with collection_scope("none"), adopt_next_job_creation(JobPaths("analysis", job.run_id, directory)):
            run_docked_pose_assess(poses, path, cpu_cores=cpu_cores, relax_repeats=relax_repeats,
                                  pocket_radius=pocket_radius, run_plip=False, run_pandamap=False,
                                  pharmacophore_query=pharmacophore_query,
                                  _aligned_reference_sha256=receptor_digest)
        for row in read_candidates(candidates_jsonl_path(directory)):
            raw = row["raw_metadata"]
            if uri := raw.get("worker_structure"):
                relative = uri.removeprefix(artifact_uri(identity(), "analysis", job.run_id) + "/")
                if relative == uri:
                    raise ValueError("The minimized structure is outside the assessment batch.")
                raw["worker_structure"] = artifact_uri(identity(), job.task_group, job.run_id,
                                                        str(directory.relative_to(run) / relative))
                if export_pose_geometry:
                    minimized_ligand = (directory / relative).with_name("refined_ligand.sdf")
                    try:
                        geometry = pose_evidence(minimized_ligand)
                    except (OSError, ValueError, RuntimeError, KeyError) as exc:
                        row["metrics"]["pose_geometry_error"] = str(exc)
                    else:
                        if geometry:
                            raw["pose_reference_sha256"] = receptor_digest
                            raw["pose_geometry"] = geometry
                            raw["pose_file_digests"] = {"complex": file_digest(directory / relative),
                                                        "ligand": file_digest(minimized_ligand)}
            assessed[raw["compound_id"]] = row

    output = []
    for compound in compounds:
        key = compound["compound_id"]
        row = assessed.get(key) or {"candidate_id": key, "stage": "analysis",
            "raw_metadata": {"compound_id": key, "compound_name": compound["compound_name"], "ligand_smiles": compound["smiles"]},
            "metrics": {"shortlist_status": "unresolved", "pose_error": failures.get(key) or "No usable pose was produced."}}
        row["source_tool"] = TOOL
        row["raw_metadata"]["ligand_smiles"] = compound["smiles"]
        row["metrics"].update(prediction_metrics.get(key, {}), pose_engine=engine)
        output.append(row)
    write_candidates(run, TOOL, output)
    records = list(assessment_table(output))
    columns = list(dict.fromkeys(key for row in records for key in row))
    with (run / "artifacts/pose_assessment.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(records)
    assessed_count = sum(bool(row["raw_metadata"].get("worker_structure")) for row in output)
    completed_analysis_count = sum(
        bool(analyses) and all(analysis.get("qc_status") == "completed" for analysis in analyses.values())
        for row in output if (analyses := row["raw_metadata"].get("shortlist_analysis"))
    )
    finish_job(run, bool(assessed_count), {
        "scientific_status": "valid" if completed_analysis_count == len(compounds) else "partial",
        "metrics": {"candidate_count": len(output), "assessed_count": assessed_count,
                    "completed_analysis_count": completed_analysis_count, "pose_engine": engine},
        "outputs": {"prediction": result.get("metrics", {}),
                    "assessment": read_json(run / "artifacts/assessment/result.json").get("outputs", {}).get("stages", {})},
        "downstream_artifacts": {"candidates_jsonl": str(candidates_jsonl_path(run).relative_to(run)),
                                 "pose_assessment": "artifacts/pose_assessment.csv"},
    })
    return run
