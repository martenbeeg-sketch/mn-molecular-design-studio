"""Prepare and reuse the exact Dataset control for a docked-pose assessment."""

import fcntl
import math
import re
import subprocess
from pathlib import Path

from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json, write_json
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
from mn_molecular_design_studio.evaluations import file_digest


FIELD = "pose_comparison_reference"
_MODEL_FILES = ("refined_complex.pdb", "refined_ligand.sdf")
_CONTROL_ASSESSMENTS = ("native_ligand_interactions", "posebusters")


def compare_interface_energy(rows, receipt):
    """Include the control measurement without treating it as a candidate."""
    metric = "rosetta_ligand_interface_reu"
    reference = (receipt.get("metrics") or {}).get(metric)
    if not isinstance(reference, (int, float)) or not math.isfinite(reference):
        return
    for row in rows:
        metrics = row["metrics"]
        candidate = metrics.get(metric)
        if isinstance(candidate, (int, float)) and math.isfinite(candidate):
            metrics["rosetta_interface_delta_vs_reference_reu"] = candidate - reference


def _image_id(image):
    result = subprocess.run(["docker", "image", "inspect", image, "--format", "{{.Id}}"],
                            check=True, capture_output=True, text=True, timeout=10)
    digest = result.stdout.strip()
    if not re.fullmatch(r"sha256:[0-9a-f]{64}", digest):
        raise ValueError(f"Could not identify the installed {image} image for reference preparation.")
    return digest


def _reference_input(query, receptor, user, database, project_id):
    from mn_molecular_design_studio.datasets import project_references
    from mn_molecular_design_studio.md_artifacts import safe_artifact_path
    from mn_molecular_design_studio.molecular_database_results import _authorized_run
    from mn_molecular_design_studio.runtime import runs_root

    source = query["source"]
    run_id = source["contact_analysis_run_id"]
    if not isinstance(run_id, str) or not re.fullmatch(r"[a-zA-Z0-9_-]+", run_id):
        raise ValueError("The Dataset reference needs an exact saved contact analysis.")
    structure_id = source["structure_id"]
    molecule_id = database.accessible_structure_molecule_id(user, structure_id)
    record = database._complex_reference_structure(user, molecule_id, structure_id)
    if record["group"]["id"] != source["dataset_id"]:
        raise ValueError("The selected reference structure belongs to a different Dataset.")
    if project_id and project_id != record["group"]["project_id"] and project_id not in project_references(record["group"]):
        raise PermissionError("Reference the control's Dataset from this project before using it in a shared run.")
    run, _, _, _, _ = _authorized_run(runs_root() / "analysis" / run_id, user)
    manifest = read_json(safe_artifact_path(run, "artifacts/analysis/batch_manifest.json"))
    frame = query["frame"]
    if file_digest(receptor) != frame["receptor_sha256"]:
        raise ValueError("The native control belongs to a different docking receptor.")
    items = [item for item in manifest.get("items", [])
             if item.get("model_id") == structure_id
             and item.get("source_structure_digest") == record["digest"]
             and item.get("ligand_pose_digest") == source.get("ligand_sdf_sha256")
             and item.get("receptor_digest") == frame.get("reference_receptor_sha256")]
    if len(items) != 1 or not re.fullmatch(r"item_[0-9]+", str(items[0].get("id"))):
        raise ValueError("The Dataset control does not match the saved ligand and receptor in the reference analysis.")
    item = items[0]
    directory = "artifacts/input/" + item["id"]
    ligand = safe_artifact_path(run, directory + "/ligand.sdf")
    crystallographic_receptor = safe_artifact_path(run, directory + "/receptor.pdb")
    if file_digest(ligand) != item["ligand_pose_digest"] or file_digest(crystallographic_receptor) != item["receptor_digest"]:
        raise ValueError("The saved reference analysis inputs changed after preparation.")
    return record, molecule_id, item, ligand, crystallographic_receptor


def _aligned_ligand(ligand, reference, receptor, output):
    import numpy as np
    from Bio.SVDSuperimposer import SVDSuperimposer
    from rdkit import Chem

    def alpha_carbons(path):
        atoms = [row for row in path.read_text().splitlines()
                 if row.startswith("ATOM  ") and row[12:16].strip() == "CA"]
        if len({row[21:27] for row in atoms}) != len(atoms):
            raise ValueError("The comparison receptor has ambiguous alpha-carbon coordinates.")
        return ([row[21] + row[17:20] for row in atoms],
                np.array([[float(row[i:i + 8]) for i in (30, 38, 46)] for row in atoms]))

    a, moving = alpha_carbons(reference)
    b, fixed = alpha_carbons(receptor)
    if a != b or len(a) < 20:
        raise ValueError("The reference and docking receptors need matching chains and residue identities.")
    fit = SVDSuperimposer()
    fit.set(fixed, moving)
    fit.run()
    rmsd = float(fit.get_rms())
    if rmsd > 0.1:
        raise ValueError("The reference receptor cannot be placed reliably in the saved docking frame.")
    rotation, translation = fit.get_rotran()
    molecule = Chem.SDMolSupplier(str(ligand), removeHs=False)[0]
    if molecule is None or molecule.GetNumConformers() != 1:
        raise ValueError("The Dataset control needs one coordinate-bearing ligand.")
    conformer = molecule.GetConformer()
    for index, position in enumerate(conformer.GetPositions() @ rotation + translation):
        conformer.SetAtomPosition(index, tuple(position))
    with Chem.SDWriter(str(output)) as writer:
        writer.write(molecule)
    return {"aligned_ca_atoms": len(a), "alignment_rmsd_angstrom": rmsd}


def _reference_features(directory, image):
    from mn_molecular_design_studio.engine.workflow_engine.workflows.pharmit_pose import points
    from mn_molecular_design_studio.engine.workflow_engine.workflows.quality import docker_user_args

    subprocess.run(["docker", "run", "--rm", "--network", "none", *docker_user_args(),
                    "-v", f"{directory}:/control", image, "pharmit", "pharma",
                    "-in", "/control/refined_ligand.sdf", "-out", "/control/control_features.json"],
                   check=True, capture_output=True, text=True, timeout=60)
    result = read_json(directory / "control_features.json")
    points(result)
    return result["points"]


def _reuse(database, user, record, signature):
    from mn_molecular_design_studio.engine.workflow_engine.workflows.pharmit_pose import points

    for structure in record["record"].get("representations", []):
        if structure["group_id"] != record["group"]["id"]:
            continue
        prepared = structure.get("context", {}).get(FIELD) or {}
        if prepared.get("signature") != signature:
            continue
        try:
            path = database.structure_file(user, structure["id"])
            if file_digest(path) != prepared.get("complex_sha256"):
                continue
            points({"points": prepared.get("points")})
        except (OSError, ValueError):
            continue
        return {**prepared, "structure_id": structure["id"], "status": "reused"}
    return None


def _relax(directory, record, ligand, crystallographic_receptor, receptor, signature, item):
    from mn_molecular_design_studio.collection_policy import collection_scope
    from mn_molecular_design_studio.engine.workflow_engine.core import candidates, jobs
    from mn_molecular_design_studio.engine.workflow_engine.workflows.quality import run_quality
    from mn_molecular_design_studio.engine.workflow_engine.workflows.rosetta_fastrelax import same_backbone_frame

    directory.mkdir(parents=True, exist_ok=True)
    aligned = directory / "native_control.sdf"
    alignment = _aligned_ligand(ligand, crystallographic_receptor, receptor, aligned)
    candidates.write_candidates(directory, "dataset_control", [{
        "candidate_id": "native-control",
        "complex_pdb": str(aligned),
        "target_pdb": str(receptor),
        "raw_metadata": {"ligand_smiles": item["ligand_identity"]["smiles"]},
    }])
    collection = candidates.candidates_jsonl_path(directory)
    run_dir = directory / "fastrelax"
    with collection_scope("none"), jobs.adopt_next_job_creation(jobs.JobPaths("analysis", directory.name, run_dir)):
        run = run_quality(directory, collection, tool="rosetta_fastrelax", settings=signature["settings"], cpu_cores=1)
    result = candidates.read_candidates(candidates.candidates_jsonl_path(run))
    files = run / "artifacts/analysis/item_000000"
    if len(result) != 1 or not all((files / name).is_file() for name in _MODEL_FILES):
        raise ValueError("FastRelax did not produce the native Dataset control. See the reference preparation logs.")
    if result[0]["raw_metadata"].get("image_digest") != signature["rosetta_image"]:
        raise ValueError("The Rosetta image changed during reference preparation.")
    if not same_backbone_frame(receptor, files / "refined_receptor.pdb"):
        raise ValueError("FastRelax changed the native control's docking backbone frame.")
    payload = {"status": "prepared", "signature": signature, "alignment": alignment,
               "ligand_identity": item["ligand_identity"], "metrics": result[0]["metrics"],
               "complex_sha256": file_digest(files / "refined_complex.pdb"),
               "ligand_sha256": file_digest(files / "refined_ligand.sdf"),
               "points": _reference_features(files, signature["pharmit_image"]),
               "source_structure_id": record["structure"]["id"]}
    return payload, files / "refined_complex.pdb"


def _assess_control(user, group_id, molecule_id, control):
    """Reuse exact analyses of the minimized control, or run the missing tools."""
    from mn_molecular_design_studio.auth import can_access_job
    from mn_molecular_design_studio.collection_policy import collection_scope
    from mn_molecular_design_studio.complex_analysis_sources import apply_database_analysis_source
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import candidates_jsonl_path, read_candidates
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import submission_tags
    from mn_molecular_design_studio.engine.workflow_engine.workflows.quality import protocol_revision, run_quality
    from mn_molecular_design_studio.job_catalog import database_analysis_jobs
    from mn_molecular_design_studio.quality_tools import TOOLS
    from mn_molecular_design_studio.workspace import mark_studio_job

    identity = {"molecule_id": molecule_id, "structure_id": control["structure_id"],
                "model_id": control["structure_id"], "group_id": group_id}
    # FastRelax exports the selected ligand on the first spare chain as LIG 1.
    # The assigned chain is verified on the saved complex below.
    ligand_selection = control["refined_ligand_selection"]
    sources = database_analysis_jobs(user, [{**identity, "structure_digest": control["complex_sha256"]}])
    assessments = {}
    for tool in _CONTROL_ASSESSMENTS:
        image = _image_id(TOOLS[tool]["image"])
        match = next((row for row in sources if row["tool"] == tool and row["status"] in {"completed", "succeeded"}
                      and can_access_job(user, row)
                      and not row["database_analysis"]["invalid"]
                      and row["database_analysis"]["item_status"] == "completed"
                      and row["database_analysis"]["ligand_selection"] == ligand_selection
                      and row["database_analysis"]["protocol"].get("protocol_revision") == protocol_revision()
                      and row["database_analysis"]["protocol"].get("image_digest") == image
                      and candidates_jsonl_path(row["run_dir"]).is_file()), None)
        if match:
            run = match["run_dir"]
        else:
            request = apply_database_analysis_source({"workflow": "analysis." + tool,
                "parameters": {}, "database_source": {**identity, "ligand_selection": ligand_selection}}, user, None)
            parameters = request["parameters"]
            with collection_scope("none"), submission_tags(studio_owner_id=user["id"], studio_project_id=""):
                run = run_quality(tool=tool, settings={}, cpu_cores=1, **parameters)
            mark_studio_job({"run_dir": str(run)}, project_id=None, owner_id=user["id"], allow_private_source=True)
        rows = read_candidates(candidates_jsonl_path(run))
        metrics = rows[0]["metrics"] if len(rows) == 1 else {}
        if metrics.get("qc_status") != "completed":
            raise ValueError(f"{TOOLS[tool]['name']} did not return a usable analysis for the minimized control.")
        assessments[tool] = {"run_id": run.name, "status": "reused" if match else "measured",
                             "metrics": {key: value for key, value in metrics.items()
                                         if key.startswith(("native_ligand_", "posebusters_"))}}
    return assessments


def prepare_reference(directory, query_path, target, settings, user, *, project_id=""):
    """Return a runtime query and its receipt for an explicitly linked Dataset control."""
    from mn_molecular_design_studio.engine.workflow_engine.workflows.pharmit_pose import load_reference
    from mn_molecular_design_studio.engine.workflow_engine.workflows.quality import protocol_revision
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from mn_molecular_design_studio.quality_tools import TOOLS

    query = load_reference(query_path)
    source = query.get("source")
    if not isinstance(source, dict) or not {"dataset_id", "structure_id", "contact_analysis_run_id"} <= source.keys():
        return None

    directory.mkdir(parents=True, exist_ok=True)
    receipt_path = directory / "control.json"
    effective_query = directory / "pharmit.json"
    request = {"query_sha256": file_digest(query_path),
               "receptor_sha256": target["receptor_sha256"],
               "settings": {key: settings[key] for key in ("relax_repeats", "pocket_radius")}}
    receipt = read_json(receipt_path)
    if (receipt.get("request") == request and effective_query.is_file()
            and (not receipt.get("structure_id") or receipt.get("assessments"))
            and file_digest(effective_query) == receipt.get("effective_query_sha256")):
        return effective_query, receipt

    database = MolecularDatabase()
    receptor = resolve_stored_path(target["target_pdb"], must_exist=True)
    if receptor is None:
        raise ValueError("The prepared docking receptor for the Dataset control is unavailable.")
    record, molecule_id, item, ligand, crystal_receptor = _reference_input(query, receptor, user, database, project_id)
    signature = {"receptor_sha256": request["receptor_sha256"], "settings": request["settings"],
                 "structure_sha256": record["digest"],
                 "input_ligand_sha256": item["ligand_pose_digest"], "input_receptor_sha256": item["receptor_digest"],
                 "protocol_revision": protocol_revision(),
                 "rosetta_image": _image_id(TOOLS["rosetta_fastrelax"]["image"]),
                 "pharmit_image": _image_id(TOOLS["pharmit_pose_match"]["image"])}
    lock_root = database.root / "pose_comparison_locks"
    lock_root.mkdir(exist_ok=True, mode=0o700)
    with (lock_root / (record["digest"] + ".lock")).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        record = database._complex_reference_structure(user, molecule_id, source["structure_id"])
        control = _reuse(database, user, record, signature)
        if control is None:
            control, path = _relax(directory, record, ligand, crystal_receptor, receptor, signature, item)
            try:
                database.group(source["dataset_id"], user, write=True)
            except PermissionError:
                pass
            else:
                from mn_molecular_design_studio.preparation_history import extend_history
                from mn_molecular_design_studio.target_residue_numbering import transfer_target_residue_numbering
                from mn_molecular_design_studio.target_residue_numbering_database import saved_target_residue_numbering

                representation = {
                    "name": path.name, "content": path.read_bytes(), "label": "Rosetta FastRelax · native comparison control",
                    "input_source": "verified_reference", "coordinate_partner_type": "protein_ligand", "dimensions": 3,
                    "derived_from_structure_id": source["structure_id"],
                    "preparation_history": extend_history(None, record["digest"], control["complex_sha256"], [
                        {"label": "Align native ligand to the saved docking receptor", "details": control["alignment"]},
                        {"label": "Rosetta FastRelax", "details": {**request["settings"], "score_function": "ref2015",
                                    "image_digest": signature["rosetta_image"], "fixed_receptor_backbone": True}},
                    ]),
                    FIELD: control,
                }
                numbering = saved_target_residue_numbering(database, user, request["receptor_sha256"])
                if numbering:
                    representation["target_residue_numbering"] = transfer_target_residue_numbering(numbering, receptor, path)
                control["structure_id"] = database.attach_structure(source["dataset_id"], molecule_id, representation)
        if control.get("structure_id"):
            polished = database.structure_file(user, control["structure_id"])
            residues = {(line[21], line[22:26].strip()) for line in polished.read_text().splitlines()
                        if line.startswith("HETATM") and line[17:20].strip() == "LIG"}
            if len(residues) != 1:
                raise ValueError("The minimized control does not have one exact ligand residue.")
            chain, residue = residues.pop()
            control["refined_ligand_selection"] = {"chain": chain, "residue_key": f"{chain}:{residue}", "ccd": "LIG",
                                                   "smiles": item["ligand_identity"]["smiles"]}
            control["assessments"] = _assess_control(user, source["dataset_id"], molecule_id, control)
    # The effective points are already in the exact docking receptor frame.
    # Keep the crystal and minimized reference provenance available to Results.
    write_json(effective_query, {"points": control["points"],
        "frame": {"receptor_sha256": request["receptor_sha256"]},
        "source": source, FIELD: {key: control[key] for key in
                                  ("source_structure_id", "ligand_sha256", "complex_sha256")}})
    receipt = {**control, "source": source, "dataset_name": record["group"]["name"], "request": request,
               "effective_query_sha256": file_digest(effective_query)}
    write_json(receipt_path, {key: value for key, value in receipt.items() if key != "points"})
    return effective_query, receipt
