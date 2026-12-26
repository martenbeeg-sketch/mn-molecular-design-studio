"""One scheduled batch per collection for QC and diversity analysis."""
from __future__ import annotations

import copy
import csv
import hashlib
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
from functools import lru_cache

import pandas as pd

from mn_molecular_design_studio.quality_tools import TOOLS
from mn_molecular_design_studio.target_residue_numbering import FIELD, author_labels, transfer_target_residue_numbering
from mn_molecular_design_studio.target_residue_numbering_database import numbering_lookup_for_job
from mn_molecular_design_studio.measurement_status import measurement_outcome, measurement_summary
from mn_molecular_design_studio.engine.workflow_engine.core.candidates import read_candidates, write_candidates
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import finish_job, read_json, write_json
from mn_molecular_design_studio.engine.workflow_engine.core.scheduler import apply_docker_cpu_limits_to_steps
from mn_molecular_design_studio.engine.workflow_engine.workflows.analysis import _analysis_job, _allocated_cpu_cores, _resolve_path


_INTERACTION_SCRIPT = Path(__file__).resolve().parents[1] / "tools" / "ligand_interactions.py"
_PLIP_REPORT_SCRIPT = _INTERACTION_SCRIPT.with_name("plip_report.py")
_POSE_ASSESSMENT_SCRIPTS = tuple(Path(__file__).with_name(name)
                                 for name in ("ligand_pose_assessment.py", "ligand_torsions.py"))


def _digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


@lru_cache(maxsize=1)
def protocol_revision():
    """Hash the exact local QC runtime sources used for Evaluation reuse."""
    module = Path(__file__).parent
    runtime_files = [module / "quality.py", module / "quality_runner.py", module / "quality_ligands.py",
                     *sorted((module / "qc_ovo").glob("*.py")), *sorted((module / "qc_ovo").glob("*.json"))]
    source_root = module.parents[2]
    runtime_files.extend((_INTERACTION_SCRIPT, _PLIP_REPORT_SCRIPT, *_POSE_ASSESSMENT_SCRIPTS, module / "pharmit_pose.py", module / "rosetta_fastrelax.py",
                          source_root / "target_residue_numbering.py", source_root / "ligand_pose_contacts.py",
                          source_root / "docked_pose_shortlist.py", source_root / "interaction_profile.py"))
    digest = hashlib.sha256()
    for path in runtime_files:
        digest.update(path.name.encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def docker_user_args():
    """Rootless Docker's container root already maps to the invoking host user."""
    info = subprocess.run(["docker", "info", "--format", "{{json .SecurityOptions}}"], capture_output=True, text=True, check=False)
    return [] if "rootless" in info.stdout else ["--user", f"{os.getuid()}:{os.getgid()}"]


def run_quality(source_run_dir, candidates_jsonl, *, tool, settings, cpu_cores=4, gpu_device=None,
                candidate_ids=None, selected_structure_path=None, selected_model_id=None,
                selected_model_ids=None, binder_chains=None, target_chains=None,
                ligand_selection=None, ligand_selections=None, source_job_reference=None,
                source_workstation_id=None, source_workstation=None, pharmacophore_query=None,
                execution_root=None, _aligned_reference_sha256=None):
    if tool not in TOOLS:
        raise ValueError("Unknown QC tool.")
    for field in ("ph", "contact_distance", "similarity_threshold", "coverage"):
        if field in settings:
            value = float(settings[field])
            low, high = (0., 14.) if field == "ph" else (.1, 20.) if field == "contact_distance" else (.01, 1.)
            if not low <= value <= high:
                raise ValueError(f"{field} must be between {low} and {high}.")
    source_run_dir = Path(source_run_dir)
    profile = TOOLS[tool]
    if candidates_jsonl is None and profile["kind"] == "ligand":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.quality_ligands import docking_candidates
        candidates = docking_candidates(source_run_dir, candidate_ids,
            source_job_reference=str(source_job_reference or ""),
            source_node_id=str(source_workstation_id or ""),
            source_workstation=str(source_workstation or ""))
        candidates_jsonl = source_run_dir / "artifacts/normalized_candidates/candidates.jsonl"
    else:
        candidates = read_candidates(Path(candidates_jsonl))
    if candidate_ids is not None:
        requested = [str(value).strip() for value in candidate_ids if str(value).strip()]
        if not requested or len(requested) != len(set(requested)):
            raise ValueError("candidate_ids must contain one or more unique candidate IDs.")
        by_id = {str(row.get("candidate_id") or ""): row for row in candidates}
        missing = [identifier for identifier in requested if identifier not in by_id]
        if missing:
            raise ValueError("Selected candidate IDs are unavailable in the source collection: " + ", ".join(missing))
        candidates = [by_id[identifier] for identifier in requested]
    if selected_structure_path is not None and len(candidates) != 1:
        raise ValueError("An exact selected structure can only be applied to one candidate per analysis request.")
    if selected_model_ids is not None:
        if not isinstance(selected_model_ids, dict):
            raise ValueError("selected_model_ids must map selected candidate IDs to model identities.")
        if selected_model_id:
            raise ValueError("Use either selected_model_id or selected_model_ids, not both.")
        allowed_ids = {str(row.get("candidate_id") or "") for row in candidates}
        selected_model_ids = {str(key): str(value or "").strip() for key, value in selected_model_ids.items()}
        if set(selected_model_ids) != allowed_ids or any(not value for value in selected_model_ids.values()):
            raise ValueError("selected_model_ids must identify every selected candidate exactly once.")
    if ligand_selections is not None:
        if profile["kind"] != "ligand" or not isinstance(ligand_selections, dict):
            raise ValueError("ligand_selections is supported only by ligand analysis workflows.")
        allowed = {"chain", "residue_key", "ccd", "smiles"}
        allowed_ids = {str(row.get("candidate_id") or "") for row in candidates}
        if set(map(str, ligand_selections)) != allowed_ids:
            raise ValueError("ligand_selections must identify every selected candidate exactly once.")
        normalized_selections = {}
        for candidate_id, value in ligand_selections.items():
            if not isinstance(value, dict) or set(value) - allowed:
                raise ValueError("Each ligand selection must contain only chain, residue_key, ccd and smiles.")
            selection = {key: str(value.get(key) or "").strip() for key in allowed if value.get(key)}
            if not (selection.get("chain") or selection.get("residue_key")) or not selection.get("smiles"):
                raise ValueError("Each ligand needs an exact residue identity and a recorded SMILES.")
            normalized_selections[str(candidate_id)] = selection
        ligand_selections = normalized_selections
    if ligand_selection is not None:
        if profile["kind"] != "ligand" or not isinstance(ligand_selection, dict):
            raise ValueError("An exact ligand selection is supported only by a ligand analysis workflow.")
        allowed = {"chain", "residue_key", "ccd", "smiles"}
        if set(ligand_selection) - allowed:
            raise ValueError("The ligand selection contains unsupported fields.")
        ligand_selection = {key: str(value or "").strip() for key, value in ligand_selection.items() if key in allowed}
        if not (ligand_selection.get("chain") or ligand_selection.get("residue_key")):
            raise ValueError("Select a ligand by its source chain and residue identity.")
        if len(candidates) != 1 and ligand_selections is None:
            raise ValueError("An exact ligand selection can only be applied to one candidate per analysis request.")
        if ligand_selections is not None:
            raise ValueError("Use either one ligand_selection or the per-candidate ligand_selections map.")
    selected_structure = Path(selected_structure_path).expanduser().resolve(strict=True) if selected_structure_path is not None else None
    if selected_structure is not None:
        try:
            selected_structure.relative_to(source_run_dir.resolve())
        except ValueError as exc:
            raise ValueError("The selected structure must belong to the authorized source Results job.") from exc
        if not selected_structure.is_file():
            raise ValueError("The selected structure is no longer available.")
    if profile["kind"] == "interface":
        for name, chains in (("binder_chains", binder_chains), ("target_chains", target_chains)):
            if chains is not None:
                normalized = [str(chain).strip() for chain in chains if str(chain).strip()]
                if not normalized or len(normalized) != len(set(normalized)):
                    raise ValueError(f"{name} must contain one or more unique chain identifiers.")
                if name == "binder_chains":
                    binder_chains = normalized
                else:
                    target_chains = normalized
        if binder_chains is not None and target_chains is not None and set(binder_chains) & set(target_chains):
            raise ValueError("The two interface chain groups must not overlap.")
    if not candidates:
        raise ValueError("Select a nonempty collection of candidates.")
    if len(candidates) > 100000:
        raise ValueError("QC batches support at most 100,000 candidates.")
    workers = _allocated_cpu_cores(cpu_cores)
    settings = {**settings, "workers": workers}
    references = []
    if profile.get("references"):
        from mn_molecular_design_studio.runtime import reference_root
        from mn_molecular_design_studio.evaluations import file_digest
        for relative in profile["references"]:
            path = reference_root() / relative
            if not path.is_file():
                raise ValueError("Required analysis checkpoint is missing: " + relative)
            references.append(path)
        settings["checkpoint_sha256"] = {path.name: file_digest(path) for path in references}
    settings["protocol_revision"] = protocol_revision()
    if tool == "pharmit_pose_match":
        from .pharmit_pose import parse_reference

        query_path = Path(pharmacophore_query)
        if query_path.stat().st_size > 2_000_000:
            raise ValueError("The Pharmit query exceeds 2 MB.")
        query_content = query_path.read_bytes()
        parse_reference(query_content)
        settings.update(pharmacophore_sha256=hashlib.sha256(query_content).hexdigest(),
                        pharmacophore_mode="positions_only")
    module = Path(__file__).parent
    job = _analysis_job(source_run_dir, Path(candidates_jsonl), tool=tool, params={**settings, "cpu_cores": workers},
                        note="One collection, one batch job; per-item progress is in artifacts/analysis/batch_status.json.", mode="docker-batch")
    run = job.run_dir
    output = run / "artifacts/analysis"
    output.mkdir(parents=True, exist_ok=True)
    collection_manifest = source_run_dir / "complex_analysis_collection.json"
    if collection_manifest.is_file():
        shutil.copyfile(collection_manifest, output / "complex_analysis_collection.json")
    lookup_numbering = numbering_lookup_for_job(run) if profile["kind"] in {"ligand", "interface"} else None
    items, enhanced = [], copy.deepcopy(candidates)
    for index, candidate in enumerate(enhanced):
        identifier = f"item_{index:06d}"
        raw = candidate.get("raw_metadata") or {}
        candidate_id = str(candidate.get("candidate_id") or identifier)
        candidate_model_id = (selected_model_ids.get(candidate_id) if selected_model_ids is not None
                              else str(selected_model_id or raw.get("model_index") or ""))
        candidate_ligand_selection = (ligand_selections.get(candidate_id) if ligand_selections is not None
                                      else ligand_selection)
        if selected_structure is not None:
            candidate["complex_pdb"] = str(selected_structure)
        selected_source_path = _resolve_path(source_run_dir, str(candidate.get("complex_pdb") or candidate.get("binder_pdb") or ""))
        source_structure_digest = _digest(selected_source_path) if selected_source_path and selected_source_path.is_file() else ""
        if selected_structure is not None or candidate_model_id:
            raw = candidate.get("raw_metadata") if isinstance(candidate.get("raw_metadata"), dict) else {}
            raw["complex_analysis_selection"] = {
                "structure_path": str(selected_structure or candidate.get("complex_pdb") or ""),
                "model_id": str(candidate_model_id),
            }
            if source_structure_digest:
                raw["complex_analysis_selection"]["structure_digest"] = source_structure_digest
        if candidate_ligand_selection is not None:
            raw = candidate.get("raw_metadata") if isinstance(candidate.get("raw_metadata"), dict) else raw
            raw["complex_analysis_selection"] = {
                **(raw.get("complex_analysis_selection") if isinstance(raw.get("complex_analysis_selection"), dict) else {}),
                "ligand_selection": dict(candidate_ligand_selection),
            }
            candidate["raw_metadata"] = raw
        if binder_chains is not None:
            candidate["binder_chains"] = list(binder_chains)
        if target_chains is not None:
            candidate["target_chains"] = list(target_chains)
        item = {"id": identifier, "candidate_id": str(candidate.get("candidate_id") or identifier),
                "sequence": candidate.get("binder_sequence") or "",
                "binder_chains": candidate.get("binder_chains") or [], "target_chains": candidate.get("target_chains") or []}
        protein_chains = raw.get("protein_chains")
        if (profile["kind"] == "sequence" and not item["sequence"] and selected_structure is None
                and len(item["binder_chains"]) <= 1 and isinstance(protein_chains, list)):
            requested_chains = item["binder_chains"]
            recorded_chains = [chain for chain in protein_chains if isinstance(chain, dict)
                               and (not requested_chains or chain.get("id") in requested_chains)]
            if len(recorded_chains) == 1 and isinstance(recorded_chains[0].get("sequence"), str):
                chain = recorded_chains[0]
                item["sequence"] = chain["sequence"]
                candidate["raw_metadata"] = {**raw, "analysis_sequence_source": {
                    "kind": "recorded_protein_chain", "chain_id": chain.get("id"),
                }}
        if candidate_ligand_selection is not None:
            item["ligand_selection"] = dict(candidate_ligand_selection)
        for key in ("complex_pdb", "binder_pdb", "target_pdb"):
            path = _resolve_path(source_run_dir, str(candidate.get(key) or ""))
            if path and path.is_file():
                suffixes = path.suffixes
                extension = "".join(suffixes[-2:]) if len(suffixes) >= 2 and suffixes[-1].casefold() == ".gz" else path.suffix
                staged = run / "artifacts/input" / identifier / (key + extension)
                staged.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(path, staged)
                candidate[key] = str(staged)
            else:
                candidate[key] = None
        path = candidate.get("complex_pdb") or candidate.get("binder_pdb")
        if path and Path(path).is_file():
            item["structure"] = "/work/" + str(Path(path).relative_to(run))
            item["structure_digest"] = _digest(path)
        elif profile["kind"] != "sequence":
            item["input_error"] = "The selected candidate has no accessible structure."
        # Do not assume equal residue numbers across unrelated structures.
        target_path = candidate.get("target_pdb")
        item["target_key"] = _digest(target_path) if target_path and Path(target_path).is_file() else raw.get("target_structure_digest", "")
        if source_structure_digest:
            item["source_structure_digest"] = source_structure_digest
        if candidate_model_id:
            item["model_id"] = str(candidate_model_id)
        if profile["kind"] == "interface" and (not item["binder_chains"] or not item["target_chains"]):
            item["input_error"] = "Declare binder and target chain groups before interface analysis."
        if profile["kind"] == "interface" and raw.get(FIELD) and path and not item.get("input_error"):
            try:
                author_labels(raw[FIELD], item["structure_digest"])
            except ValueError as exc:
                raw.pop(FIELD)
                item["target_numbering_issue"] = str(exc)
            else:
                item[FIELD] = raw[FIELD]
        if profile["kind"] == "ligand" and not item.get("input_error"):
            from mn_molecular_design_studio.engine.workflow_engine.workflows.quality_ligands import prepare
            try:
                preparation_options = {"keep_interaction_context": True} if tool in {"native_ligand_interactions", "pharmit_pose_match", "rosetta_fastrelax"} else {}
                source_coordinates = {key: candidate.get(key) for key in ("complex_pdb", "binder_pdb", "target_pdb")}
                if tool == "ligand_pose_assessment":
                    preparation_options["verify_ligand_identity"] = True
                prepare(item, candidate, run, ligand_selection=candidate_ligand_selection, **preparation_options)
                item["structure_digest"] = _digest(candidate["complex_pdb"])
                item["target_key"] = _digest(candidate["target_pdb"])
                if tool in {"pharmit_pose_match", "native_ligand_interactions"} and raw.get("shortlist_frame_receptor_pdb"):
                    from .rosetta_fastrelax import same_backbone_frame

                    anchor = _resolve_path(source_run_dir, raw["shortlist_frame_receptor_pdb"])
                    actual = run / "artifacts/input" / item["id"] / "receptor.pdb"
                    if anchor and anchor.is_file() and same_backbone_frame(anchor, actual):
                        item["verified_pose_frame_receptor_sha256"] = (
                            _aligned_reference_sha256 if tool == "pharmit_pose_match" else None) or _digest(anchor)
                if tool == "pharmit_pose_match":
                    candidate.update(source_coordinates)
                    candidate["binder_chains"] = item["binder_chains"]
                    candidate["target_chains"] = item["target_chains"]
                    item["structure_digest"] = _digest(path)
            except (OSError, ValueError, RuntimeError, StopIteration) as exc:
                item["input_error"] = str(exc)
        if lookup_numbering is not None and not item.get("input_error") and FIELD not in item:
            digest = item.get("receptor_digest") if profile["kind"] == "ligand" else item.get("structure_digest")
            try:
                numbering = lookup_numbering(digest)
            except (OSError, ValueError, sqlite3.Error) as exc:
                item["target_numbering_issue"] = str(exc)
            else:
                if numbering:
                    item[FIELD] = numbering
                    candidate.setdefault("raw_metadata", {})[FIELD] = numbering
        candidate["raw_metadata"] = {**(candidate.get("raw_metadata") or raw), "source_candidate": copy.deepcopy(candidates[index]),
                                     "analysis_tool": tool, "analysis_subject": "ligand" if profile["kind"] == "ligand" else "protein", "result_kind": "app_reanalysis"}
        items.append(item)
    # Freeze each verified mapping once, even when thousands of poses share the receptor.
    numbering_by_digest = {}
    for item in items:
        if numbering := item.pop(FIELD, None):
            digest = numbering["model_sha256"]
            existing = numbering_by_digest.setdefault(digest, numbering)
            if existing["residues"] != numbering["residues"] or existing["reference_sha256"] != numbering["reference_sha256"]:
                raise ValueError("The batch contains conflicting author mappings for the same coordinates.")
            item["target_numbering_digest"] = digest
    selection_manifest = {"candidate_ids": [str(row.get("candidate_id") or "") for row in enhanced],
                          "structure_path": str(selected_structure) if selected_structure else "",
                          "model_id": str(selected_model_id or ""),
                          "binder_chains": list(binder_chains or []), "target_chains": list(target_chains or [])}
    if selected_model_ids is not None:
        selection_manifest["model_ids"] = dict(selected_model_ids)
    if ligand_selection is not None:
        selection_manifest["ligand_selection"] = dict(ligand_selection)
    if ligand_selections is not None:
        selection_manifest["ligand_selections"] = dict(ligand_selections)
    manifest = {"schema": "studio.qc.v1", "tool": tool, "items": items, "settings": settings,
                "selection": selection_manifest, "output": "/work/artifacts/analysis"}
    if tool == "pharmit_pose_match":
        (output / "pharmacophore_query.json").write_bytes(query_content)
        manifest["settings"] = {**settings, "pharmacophore_query": "/work/artifacts/analysis/pharmacophore_query.json"}
    if numbering_by_digest:
        manifest["target_numbering_by_digest"] = numbering_by_digest
    write_json(output / "batch_manifest.json", manifest)
    runtime = run / "artifacts/runtime"
    runtime.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(module / "quality_runner.py", runtime / "quality_runner.py")
    shutil.copyfile(module / "quality_ligands.py", runtime / "quality_ligands.py")
    if tool == "native_ligand_interactions":
        shutil.copyfile(_INTERACTION_SCRIPT, runtime / _INTERACTION_SCRIPT.name)
    if tool == "plip":
        shutil.copyfile(_PLIP_REPORT_SCRIPT, runtime / _PLIP_REPORT_SCRIPT.name)
    if tool == "pharmit_pose_match":
        shutil.copyfile(module / "pharmit_pose.py", runtime / "pharmit_pose.py")
    if tool == "rosetta_fastrelax":
        shutil.copyfile(module / "rosetta_fastrelax.py", runtime / "rosetta_fastrelax.py")
    if tool == "ligand_pose_assessment":
        for script in _POSE_ASSESSMENT_SCRIPTS:
            shutil.copyfile(script, runtime / script.name)
    shutil.copyfile(Path(__file__), runtime / "quality.py")
    shutil.copytree(module / "qc_ovo", runtime / "qc_ovo", dirs_exist_ok=True, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    gpu_args = []
    reference_args = []
    if profile.get("gpu"):
        from mn_molecular_design_studio.engine.workflow_engine.core.gpu import docker_gpu_args
        gpu_args = docker_gpu_args(gpu_device or "0")
        from mn_molecular_design_studio.runtime import reference_root
        reference_args = ["-v", f"{reference_root()}/esm_models:/reference/esm_models:ro", "-e", "TORCH_HOME=/reference"]
    command = ["docker", "run", "--rm", "--network", "none", "--entrypoint", profile.get("python", "python3"), *docker_user_args(), *gpu_args, *reference_args,
               "-e", "OMP_NUM_THREADS=1", "-e", "OPENBLAS_NUM_THREADS=1", "-e", "NUMBA_CACHE_DIR=/tmp/studio-numba-cache",
               "-v", f"{run}:/work", "-v", f"{runtime}:/opt/studio-qc:ro",
               "-w", "/work/artifacts/analysis", profile["image"], "/opt/studio-qc/quality_runner.py", "--manifest", "/work/artifacts/analysis/batch_manifest.json"]
    required_metrics = profile["metrics"]
    if tool == "ligand_pose_assessment":
        from .ligand_pose_assessment import ROSETTA_METRIC
        from .ligand_torsions import MAX_PENALTY
        required_metrics = [metric for enabled, metric in (
            (settings["buried_polar_atoms"], ROSETTA_METRIC), (settings["torsions"], MAX_PENALTY)
        ) if enabled]
        command[command.index("python3")] = "/opt/conda/envs/openvs/bin/python"
        command.insert(2, "--pull=never")
    if execution_root is not None:
        command[2:2] = ["-v", f"{execution_root}:/studio-execution:ro"]
    command = apply_docker_cpu_limits_to_steps(execution_root or run, [{"name": tool + "-batch", "command": command}])[0]["command"]
    inspected = subprocess.run(["docker", "image", "inspect", profile["image"], "--format", "{{.Id}}"], capture_output=True, text=True, check=False)
    image_digest = inspected.stdout.strip() if inspected.returncode == 0 else ""
    if image_digest:
        command[command.index(profile["image"])] = image_digest
    write_json(run / "command.json", {"mode": "docker-batch", "command": command, "schema": manifest["schema"],
               "cpu_workers": workers, "candidate_count": len(items), "image": profile["image"], "image_digest": image_digest})
    with (run / "stdout.log").open("a") as stdout, (run / "stderr.log").open("a") as stderr:
        try:
            return_code = subprocess.run(command, stdout=stdout, stderr=stderr, check=False).returncode
        except OSError as exc:
            stderr.write(str(exc))
            return_code = 127
    status = read_json(output / "batch_status.json")
    results = {item["id"]: item for item in status.get("items", [])}
    table = []
    outcomes = []
    refined = []
    for source, item in zip(enhanced, items):
        result = results.get(item["id"], {"status": "failed", "metrics": {}, "error": f"Container exited {return_code} without an item result; see Logs."})
        if tool == "rosetta_fastrelax" and result["status"] == "completed":
            pose_directory = output / item["id"]
            ligand = pose_directory / "refined_ligand.sdf"
            receptor = pose_directory / "refined_receptor.pdb"
            complex_path = pose_directory / "refined_complex.pdb"
            if not all(path.is_file() for path in (ligand, receptor, complex_path)):
                result = {"status": "failed", "error": "FastRelax did not publish the refined ligand, receptor and complex."}
        numbering = numbering_by_digest.get(item.get("target_numbering_digest"))
        measured = dict(result.get("metrics") or {})
        if numbering and result["status"] == "completed":
            measured.update(_save_author_contact_export(run, tool, item, numbering,
                            rules=source["raw_metadata"].get("pose_shortlist_contact_rules")))

        requested = required_metrics
        if tool == "ligand_pose_assessment":
            measured = {**dict.fromkeys(required_metrics), **measured}
            if measured.get("torsions_status") == "not_applicable":
                requested = [metric for metric in required_metrics if metric != MAX_PENALTY]
        outcome = measurement_outcome(measured, requested,
            result.get("error") or ("QC item did not complete: " + str(result["status"]) if result["status"] != "completed" else ""),
            boolean_fields=("posebusters_passed_all", "pharmit_all_features_matched"))
        outcomes.append(outcome)
        measured.update(qc_status=result["status"], qc_error=outcome["error"], analysis_status=outcome["status"])
        if tool == "native_ligand_interactions":
            from mn_molecular_design_studio.interaction_profile import PROFILE, capture

            source["raw_metadata"].pop(PROFILE, None)
            if outcome["status"] == "measured":
                capture(run, item, source["raw_metadata"], numbering=numbering)
        source.update(candidate_id=item["candidate_id"] + "_" + tool, source_tool=tool, tool=tool, stage="analysis", metrics=measured,
                      parents=[item["candidate_id"]])
        source["raw_metadata"].update(analysis_parameters=settings, image_digest=image_digest, measurement_status=outcome,
                                      clustering_run_id=str(run) if profile.get("cohort") else "",
                                      structure_digest=item.get("structure_digest", ""), target_structure_digest=item["target_key"])
        if tool == "rosetta_fastrelax" and outcome["status"] == "measured":
            source["raw_metadata"].pop("native_interaction_profile", None)
            source.update(complex_pdb=str(ligand), target_pdb=str(receptor), binder_pdb=None)
            source["raw_metadata"].update(refined_complex_pdb=str(complex_path),
                structure_digest=_digest(complex_path), target_structure_digest=_digest(receptor),
                ligand_provenance={**item["ligand_provenance"], "pose_coordinates_sha256": _digest(ligand),
                                   "receptor_coordinates_sha256": _digest(receptor)})
            numbering = source["raw_metadata"].pop(FIELD, None)
            if numbering:
                original_receptor = run / "artifacts/input" / item["id"] / "receptor.pdb"
                try:
                    source["raw_metadata"][FIELD] = transfer_target_residue_numbering(numbering, original_receptor, receptor)
                except (OSError, RuntimeError, ValueError) as exc:
                    source["raw_metadata"]["target_numbering_issue"] = str(exc)
            frame_directory = output / "frame_receptors"
            frame_directory.mkdir(exist_ok=True)
            anchor = frame_directory / (item["receptor_digest"] + ".pdb")
            if not anchor.is_file():
                shutil.copyfile(run / "artifacts/input" / item["id"] / "receptor.pdb", anchor)
            source["raw_metadata"]["shortlist_frame_receptor_pdb"] = str(anchor)
            refined.append(source)
        table.append({"candidate_id": source["candidate_id"], "name": source["raw_metadata"].get("compound_name") or source["raw_metadata"].get("name") or item["candidate_id"],
                      "compound_id": source["raw_metadata"].get("compound_id") or "", "smiles": item.get("smiles") or "",
                      "source_candidate_id": item["candidate_id"], "status": result["status"], **measured})
    pd.DataFrame(table).to_csv(output / "qc_metrics.csv", index=False)
    normalized = write_candidates(run, tool, refined if tool == "rosetta_fastrelax" else enhanced)
    counts = measurement_summary(outcomes)
    completed = counts["scored_count"]
    if tool == "ligand_pose_assessment":
        counts["measurement_counts"] = {key: sum(row.get(key) is not None for row in table) for key in required_metrics}
        completed = sum(outcome["status"] == "measured" or any(row.get(key) is not None for key in required_metrics)
                        for row, outcome in zip(table, outcomes, strict=True))
        counts["partial_count"] = completed - counts["scored_count"]
        if completed and counts["scored_count"] < len(items):
            counts["scientific_status"] = "partial"
    write_json(output / "qc_summary.json", {"schema": "studio.qc.v1", "tool": tool, **counts,
               "completed_count": completed, "failed_count": len(items) - completed, "settings": settings,
               "image_digest": image_digest, "representative_policy": "first source item in each cluster; native ranks are unchanged"})
    artifacts = [{"name": path.name, "path": str(path.relative_to(run)), "type": "analysis"} for path in output.rglob("*") if path.is_file()]
    finish_job(run, completed > 0, {"outputs": {"artifacts": artifacts, "candidates": normalized},
        "execution_status": "completed" if return_code == 0 else "failed", "scientific_status": counts["scientific_status"],
        "metrics": counts,
        "downstream_artifacts": {"candidates_jsonl": "artifacts/normalized_candidates/candidates.jsonl"}})
    return run


def _save_author_contact_export(run, tool, item, numbering, *, rules=None):
    from io import StringIO

    from mn_molecular_design_studio.ligand_pose_contacts import POSE_METHODS, author_contact_csv, pose_atoms, pose_contacts

    if tool not in POSE_METHODS:
        return {}
    identifier = item["id"]
    analysis = run / "artifacts/analysis" / identifier
    inputs = run / "artifacts/input" / identifier
    native = tool == "native_ligand_interactions"
    reported = analysis / ("ligand_atom_pairs.csv" if native else "interactions.csv")
    viewed = inputs / "analyzed_complex.pdb" if native else analysis / "prepared" / (identifier + ".complex.pdb")
    if not reported.is_file() or not viewed.is_file():
        return {}
    try:
        labels = transfer_target_residue_numbering(numbering, inputs / "receptor.pdb", viewed)["residues"]
        pair_csv = reported.read_text()
        header = set(csv.DictReader(StringIO(pair_csv)).fieldnames or [])
        required = ({"interaction", "protein_residue", "protein_atom"} if native
                    else {"interaction_type", "protein_residue_number", "protein_residue_name"})
        if not required <= header:
            return {}
        text = author_contact_csv(tool, pair_csv, labels, numbering["reference_label"],
                                  numbering["reference_sha256"])
        (analysis / "author_contacts.csv").write_text(text)
        if rules:
            from mn_molecular_design_studio.docked_pose_shortlist import contact_metrics

            atoms = pose_atoms(viewed.read_text())
            if not atoms:
                return {}
            contacts = pose_contacts(tool, pair_csv, atoms, limit=None)
            return contact_metrics(rules, labels, ({
                "author_residue": labels.get(contact.residue, ""), "protein_atom": contact.protein_atom,
                "protein_region": contact.protein_region, "interaction": contact.kind,
                "evidence": contact.evidence,
            } for contact in contacts), method=tool)
    except (OSError, RuntimeError, ValueError):
        # The unmodified engine result remains usable even if its output
        # receptor labels fail validation against the analyzed input.
        return {}

    return {}


def run_sequence_qc(source_run_dir: Path, candidates_jsonl: Path, ph: float = 7.4, cpu_cores: int = 4,
                    candidate_ids: list[str] | None = None,
                    selected_structure_path: Path | None = None,
                    selected_model_id: str | None = None,
                    binder_chains: list[str] | None = None,
                    target_chains: list[str] | None = None) -> Path:
    """Sequence composition, charge at the declared pH, pI, entropy, GRAVY and aromaticity."""
    return run_quality(source_run_dir, candidates_jsonl, tool="sequence_qc", settings={"ph": ph},
                       cpu_cores=cpu_cores, candidate_ids=candidate_ids,
                       selected_structure_path=selected_structure_path,
                       selected_model_id=selected_model_id,
                       binder_chains=binder_chains, target_chains=target_chains)


def run_proteinsol(source_run_dir: Path, candidates_jsonl: Path, cpu_cores: int = 4,
                   candidate_ids: list[str] | None = None,
                   selected_structure_path: Path | None = None,
                   selected_model_id: str | None = None,
                   binder_chains: list[str] | None = None,
                   target_chains: list[str] | None = None) -> Path:
    """Protein-Sol sequence solubility prediction; minimum sequence length 21."""
    return run_quality(source_run_dir, candidates_jsonl, tool="proteinsol", settings={}, cpu_cores=cpu_cores,
                       candidate_ids=candidate_ids, selected_structure_path=selected_structure_path,
                       selected_model_id=selected_model_id, binder_chains=binder_chains,
                       target_chains=target_chains)


def run_biotite_interface(source_run_dir: Path, candidates_jsonl: Path, contact_distance: float = 5.0,
                          cpu_cores: int = 4, candidate_ids: list[str] | None = None,
                          selected_structure_path: Path | None = None,
                          selected_model_id: str | None = None,
                          selected_model_ids: dict[str, str] | None = None,
                          binder_chains: list[str] | None = None,
                          target_chains: list[str] | None = None) -> Path:
    """Run the existing interface evaluator on selected candidate/model and chain groups."""
    model_parameters = {"selected_model_ids": selected_model_ids} if selected_model_ids is not None else {}
    return run_quality(source_run_dir, candidates_jsonl, tool="biotite_interface",
        settings={"contact_distance": contact_distance}, cpu_cores=cpu_cores,
        candidate_ids=candidate_ids, selected_structure_path=selected_structure_path,
        selected_model_id=selected_model_id, **model_parameters,
        binder_chains=binder_chains, target_chains=target_chains)


def run_sequence_clustering(source_run_dir: Path, candidates_jsonl: Path, similarity_threshold: float = .8, cpu_cores: int = 4) -> Path:
    """Single-linkage clusters from global aligned identity divided by the longer sequence length."""
    return run_quality(source_run_dir, candidates_jsonl, tool="sequence_clustering", settings={"similarity_threshold": similarity_threshold}, cpu_cores=cpu_cores)


def run_interface_clustering(source_run_dir: Path, candidates_jsonl: Path, similarity_threshold: float = .5, contact_distance: float = 5., cpu_cores: int = 4) -> Path:
    """Cluster identical-target binding epitopes using Jaccard similarity of contacted target residues."""
    return run_quality(source_run_dir, candidates_jsonl, tool="interface_clustering", settings={"similarity_threshold": similarity_threshold, "contact_distance": contact_distance}, cpu_cores=cpu_cores)


def run_foldseek(source_run_dir: Path, candidates_jsonl: Path, similarity_threshold: float = .5, coverage: float = .8, cpu_cores: int = 4) -> Path:
    """Foldseek 10-941cd33 structure clustering on the declared binder chains."""
    return run_quality(source_run_dir, candidates_jsonl, tool="foldseek", settings={"similarity_threshold": similarity_threshold, "coverage": coverage}, cpu_cores=cpu_cores)


def run_pep_patch(source_run_dir: Path, candidates_jsonl: Path, ph: float = 7.4, cpu_cores: int = 4,
                  candidate_ids: list[str] | None = None, selected_structure_path: Path | None = None,
                  selected_model_id: str | None = None, selected_model_ids: dict[str, str] | None = None,
                  binder_chains: list[str] | None = None) -> Path:
    """Hydrophobic and electrostatic surface patches on the declared binder chains."""
    model_parameters = {"selected_model_ids": selected_model_ids} if selected_model_ids is not None else {}
    return run_quality(source_run_dir, candidates_jsonl, tool="pep_patch", settings={"ph": ph}, cpu_cores=cpu_cores,
        candidate_ids=candidate_ids, selected_structure_path=selected_structure_path,
        selected_model_id=selected_model_id, **model_parameters,
        binder_chains=binder_chains)


def run_esm1v_score(source_run_dir: Path, candidates_jsonl: Path, cpu_cores: int = 4, gpu_device: str = "0") -> Path:
    """Five-model ensemble mean native amino-acid probability (unmasked wild-type marginals; not pseudo-likelihood)."""
    return run_quality(source_run_dir, candidates_jsonl, tool="esm1v_score", settings={}, cpu_cores=cpu_cores, gpu_device=gpu_device)


def run_esmif_score(source_run_dir: Path, candidates_jsonl: Path, cpu_cores: int = 4, gpu_device: str = "0") -> Path:
    """Native sequence conditional log likelihood using the selected complex backbone as context."""
    return run_quality(source_run_dir, candidates_jsonl, tool="esmif_score", settings={}, cpu_cores=cpu_cores, gpu_device=gpu_device)


def run_plip(source_run_dir: Path, candidates_jsonl: Path | None = None, cpu_cores: int = 4,
             candidate_ids: list[str] | None = None, selected_structure_path: Path | None = None,
             selected_model_id: str | None = None, ligand_selection: dict | None = None,
             ligand_selections: dict[str, dict] | None = None,
             binder_chains: list[str] | None = None, target_chains: list[str] | None = None,
             source_job_reference: str | None = None, source_workstation_id: str | None = None,
             source_workstation: str | None = None) -> Path:
    """PLIP interactions on the best docking pose per compound or declared cofolded complexes."""
    if binder_chains or target_chains:
        raise ValueError("PLIP selects one ligand residue and does not accept protein interface chain groups.")
    ligand_parameters = {"ligand_selections": ligand_selections} if ligand_selections is not None else {}
    return run_quality(source_run_dir, candidates_jsonl, tool="plip", settings={}, cpu_cores=cpu_cores,
        candidate_ids=candidate_ids, selected_structure_path=selected_structure_path,
        selected_model_id=selected_model_id, ligand_selection=ligand_selection,
        source_job_reference=source_job_reference, source_workstation_id=source_workstation_id,
        source_workstation=source_workstation, **ligand_parameters)


def run_native_ligand_interactions(
    source_run_dir: Path, candidates_jsonl: Path | None = None, cpu_cores: int = 4,
    candidate_ids: list[str] | None = None, selected_structure_path: Path | None = None,
    selected_model_id: str | None = None, selected_model_ids: dict[str, str] | None = None,
    ligand_selection: dict | None = None, ligand_selections: dict[str, dict] | None = None,
    source_job_reference: str | None = None, source_workstation_id: str | None = None,
    source_workstation: str | None = None,
) -> Path:
    """Classify protein–ligand interactions in selected docking or cofolding poses."""
    return run_quality(
        source_run_dir, candidates_jsonl, tool="native_ligand_interactions", settings={},
        cpu_cores=cpu_cores, candidate_ids=candidate_ids, selected_structure_path=selected_structure_path,
        selected_model_id=selected_model_id, selected_model_ids=selected_model_ids,
        ligand_selection=ligand_selection, ligand_selections=ligand_selections,
        source_job_reference=source_job_reference, source_workstation_id=source_workstation_id,
        source_workstation=source_workstation,
    )


def run_pandamap(source_run_dir: Path, candidates_jsonl: Path | None = None, cpu_cores: int = 4,
                 candidate_ids: list[str] | None = None, selected_structure_path: Path | None = None,
                 selected_model_id: str | None = None, ligand_selection: dict | None = None,
                 ligand_selections: dict[str, dict] | None = None,
                 binder_chains: list[str] | None = None, target_chains: list[str] | None = None,
                 source_job_reference: str | None = None, source_workstation_id: str | None = None,
                 source_workstation: str | None = None) -> Path:
    """PandaMap interactions on selected ligand poses, preserving source receptor residue numbering."""
    if binder_chains or target_chains:
        raise ValueError("PandaMap selects one ligand residue and does not accept protein interface chain groups.")
    ligand_parameters = {"ligand_selections": ligand_selections} if ligand_selections is not None else {}
    return run_quality(source_run_dir, candidates_jsonl, tool="pandamap", settings={}, cpu_cores=cpu_cores,
        candidate_ids=candidate_ids, selected_structure_path=selected_structure_path,
        selected_model_id=selected_model_id, ligand_selection=ligand_selection,
        source_job_reference=source_job_reference, source_workstation_id=source_workstation_id,
        source_workstation=source_workstation, **ligand_parameters)


def run_posebusters(source_run_dir: Path, candidates_jsonl: Path | None = None, cpu_cores: int = 4,
                    candidate_ids: list[str] | None = None, selected_structure_path: Path | None = None,
                    selected_model_id: str | None = None, ligand_selection: dict | None = None,
                    ligand_selections: dict[str, dict] | None = None,
                    binder_chains: list[str] | None = None, target_chains: list[str] | None = None,
                    source_job_reference: str | None = None, source_workstation_id: str | None = None,
                    source_workstation: str | None = None) -> Path:
    """PoseBusters geometry/chemistry checks using a SMILES-matched native ligand pose and receptor."""
    if binder_chains or target_chains:
        raise ValueError("PoseBusters selects one ligand residue and does not accept protein interface chain groups.")
    ligand_parameters = {"ligand_selections": ligand_selections} if ligand_selections is not None else {}
    return run_quality(source_run_dir, candidates_jsonl, tool="posebusters", settings={}, cpu_cores=cpu_cores,
        candidate_ids=candidate_ids, selected_structure_path=selected_structure_path,
        selected_model_id=selected_model_id, ligand_selection=ligand_selection,
        source_job_reference=source_job_reference, source_workstation_id=source_workstation_id,
        source_workstation=source_workstation, **ligand_parameters)


def run_pharmit_pose_match(source_run_dir: Path, pharmacophore_query: Path, candidates_jsonl: Path | None = None,
                           cpu_cores: int = 4, candidate_ids: list[str] | None = None,
                           source_job_reference: str | None = None, source_workstation_id: str | None = None,
                           source_workstation: str | None = None, job_name: str = "Pharmit pose match") -> Path:
    """Score positions of enabled Pharmit features without moving docked poses."""
    return run_quality(source_run_dir, candidates_jsonl, tool="pharmit_pose_match", settings={"job_name": job_name},
        pharmacophore_query=pharmacophore_query, cpu_cores=cpu_cores, candidate_ids=candidate_ids,
        source_job_reference=source_job_reference, source_workstation_id=source_workstation_id,
        source_workstation=source_workstation)


def run_rosetta_fastrelax(source_run_dir: Path, candidates_jsonl: Path | None = None,
                         relax_repeats: int = 1, pocket_radius: float = 0.0, cpu_cores: int = 4,
                         candidate_ids: list[str] | None = None, source_job_reference: str | None = None,
                         source_workstation_id: str | None = None, source_workstation: str | None = None) -> Path:
    """Refine saved ligand poses in parallel with a fixed receptor backbone."""
    if type(relax_repeats) is not int or not 1 <= relax_repeats <= 5:
        raise ValueError("Choose between 1 and 5 FastRelax repeats.")
    if not 0 <= pocket_radius <= 12:
        raise ValueError("Choose a pocket radius between 0 and 12 Å. Use 0 for a fixed receptor.")
    return run_quality(source_run_dir, candidates_jsonl, tool="rosetta_fastrelax",
                       settings={"relax_repeats": relax_repeats, "pocket_radius": pocket_radius},
                       cpu_cores=cpu_cores, candidate_ids=candidate_ids, source_job_reference=source_job_reference,
                       source_workstation_id=source_workstation_id, source_workstation=source_workstation)


def run_docked_pose_assess(
    source_run_dir: Path, candidates_jsonl: Path, cpu_cores: int = 4,
    relax_repeats: int = 1, pocket_radius: float = 6.0,
    run_plip: bool = True, run_pandamap: bool = True, pharmacophore_query: Path | None = None,
    contact_rule_method: str = "native_ligand_interactions", *, _aligned_reference_sha256: str | None = None,
) -> Path:
    """Assess a pose batch where FastRelax runs and publish only tabular candidate records.

    An internal caller can provide the query frame after verifying its incoming pose alignment.
    The Pharmit stage additionally verifies that FastRelax preserved each pose's receptor backbone.
    """
    from mn_molecular_design_studio.cluster.config import artifact_uri, identity
    from mn_molecular_design_studio.collection_policy import collection_scope
    from mn_molecular_design_studio.docked_pose_shortlist import CONTACT_METHODS, assessment_table, assessment_tools, rank
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import candidates_jsonl_path
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import JobPaths, adopt_next_job_creation, update_status
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path

    tools = assessment_tools({"run_plip": run_plip, "run_pandamap": run_pandamap,
                              "pharmacophore_query": pharmacophore_query})
    if contact_rule_method not in CONTACT_METHODS or contact_rule_method not in tools:
        raise ValueError("Enable the interaction method selected for contact filtering.")
    source = read_candidates(candidates_jsonl)
    pose_ids = [row['raw_metadata'].get('shortlist_pose_id') for row in source]
    if not source or not all(pose_ids) or len(set(pose_ids)) != len(source):
        raise ValueError("Connect a nonempty collection of uniquely identified docking poses.")
    job = _analysis_job(source_run_dir, candidates_jsonl, tool="docked_pose_assess",
        params={"cpu_cores": cpu_cores, "relax_repeats": relax_repeats, "pocket_radius": pocket_radius,
                "analysis_tools": tools, "contact_rule_method": contact_rule_method,
                "pharmacophore_query": str(pharmacophore_query) if pharmacophore_query else None},
        note="Coordinate files stay on the batch workstation.", mode="worker-local-batch")
    run = job.run_dir
    stage_sources = []
    statuses = {}
    fastrelax = None
    with collection_scope("none"):
        for tool in tools:
            if fastrelax is not None and not stage_sources[0][1]:
                statuses[tool] = {"status": "skipped", "reason": "No poses were minimized."}
                continue
            update_status(run, "running", current_phase=TOOLS[tool]["name"])
            stage = run / "artifacts" / "steps" / tool
            stage.mkdir(parents=True, exist_ok=True)
            write_json(stage / "metadata.json", {"run_id": job.run_id, "task_group": job.task_group,
                         "status": "running", "tool": tool})
            with adopt_next_job_creation(JobPaths(job.task_group, job.run_id, stage)):
                result = run_quality(fastrelax or source_run_dir,
                    candidates_jsonl_path(fastrelax) if fastrelax else candidates_jsonl,
                    tool=tool, settings={"relax_repeats": relax_repeats, "pocket_radius": pocket_radius}
                    if tool == "rosetta_fastrelax" else {}, cpu_cores=cpu_cores,
                    pharmacophore_query=pharmacophore_query if tool == "pharmit_pose_match" else None,
                    execution_root=run,
                    _aligned_reference_sha256=_aligned_reference_sha256 if tool == "pharmit_pose_match" else None)
            if tool == "rosetta_fastrelax":
                fastrelax = result
            path = candidates_jsonl_path(result)
            stage_sources.append((tool, read_candidates(path) if path.is_file() else []))
            receipt = read_json(result / "result.json")
            statuses[tool] = {"status": "completed" if receipt.get("success") else "failed",
                              "metrics": receipt.get("metrics", {}), "directory": str(stage.relative_to(run))}

    merged = {row['raw_metadata']['shortlist_pose_id']: row for row in rank(stage_sources, 0, contact_rule_method)}
    failed_poses = {}
    if fastrelax is not None:
        table = fastrelax / "artifacts" / "analysis" / "qc_metrics.csv"
        if table.is_file():
            with table.open(newline="") as handle:
                failed_poses = {row["source_candidate_id"]: row.get("qc_error")
                                for row in csv.DictReader(handle) if row.get("qc_error")}

    def scalars(values):
        return {key: value for key, value in values.items() if isinstance(value, (str, bool, int, float))}

    summary = []
    for input_row, pose_id in zip(source, pose_ids):
        input_meta = input_row["raw_metadata"]
        assessed = merged.get(pose_id)
        metrics = scalars(assessed["metrics"] if assessed else input_row["metrics"])
        if assessed is None:
            metrics.update(shortlist_status="unresolved", fastrelax_error=failed_poses.get(input_row["candidate_id"], "FastRelax produced no usable pose."))
        metrics.pop("shortlist_rank", None)
        metrics.pop("shortlist_selected", None)
        info = {key: input_meta[key] for key in ("shortlist_pose_id", "shortlist_docking_score", "shortlist_docking_source",
                "shortlist_docking_protocol", "docking_pose_locator", "compound_id", "compound_name", "ligand_smiles") if key in input_meta}
        if assessed is not None:
            evidence = assessed["raw_metadata"]
            if "native_interaction_profile" in evidence:
                info["native_interaction_profile"] = evidence["native_interaction_profile"]
            info["shortlist_analysis"] = {tool: scalars(values) for tool, values in evidence["shortlist_analysis"].items()}
            artifact = resolve_stored_path(evidence.get("refined_complex_pdb"), run_dir=fastrelax, must_exist=True)
            if artifact is not None and artifact.is_relative_to(run):
                info["worker_structure"] = artifact_uri(identity(), job.task_group, job.run_id, str(artifact.relative_to(run)))
        summary.append({"candidate_id": input_row["candidate_id"], "stage": "analysis", "metrics": metrics,
                        "raw_metadata": info, "source_tool": "docked_pose_assess"})
    write_candidates(run, "docked_pose_assess", summary)
    pd.DataFrame(assessment_table(summary)).to_csv(run / "artifacts" / "pose_assessment.csv", index=False)
    partial = len(summary) != len(merged) or any(entry["status"] != "completed" for entry in statuses.values())
    finish_job(run, True, {"outputs": {"stages": statuses},
        "scientific_status": "partial" if partial else "valid",
        "metrics": {"candidate_count": len(summary), "minimized_count": len(merged),
                    "unminimized_count": len(summary) - len(merged)},
        "downstream_artifacts": {"candidates_jsonl": "artifacts/normalized_candidates/candidates.jsonl",
                                 "pose_assessment": "artifacts/pose_assessment.csv"}})
    return run


def run_ligand_pose_assessment(
    source_run_dir: Path, candidates_jsonl: Path | None = None, cpu_cores: int = 4,
    buried_polar_atoms: bool = True, torsions: bool = False,
    candidate_ids: list[str] | None = None, selected_structure_path: Path | None = None,
    selected_model_id: str | None = None, selected_model_ids: dict[str, str] | None = None,
    ligand_selection: dict | None = None, ligand_selections: dict[str, dict] | None = None,
    source_job_reference: str | None = None, source_workstation_id: str | None = None,
    source_workstation: str | None = None,
) -> Path:
    """Report buried unsatisfied polar atoms and optional RDKit torsion penalties."""
    from .ligand_pose_assessment import validate_options
    settings = {"buried_polar_atoms": buried_polar_atoms, "torsions": torsions}
    validate_options(settings)
    return run_quality(
        source_run_dir, candidates_jsonl, tool="ligand_pose_assessment", settings=settings, cpu_cores=cpu_cores,
        candidate_ids=candidate_ids, selected_structure_path=selected_structure_path,
        selected_model_id=selected_model_id, selected_model_ids=selected_model_ids,
        ligand_selection=ligand_selection, ligand_selections=ligand_selections,
        source_job_reference=source_job_reference, source_workstation_id=source_workstation_id,
        source_workstation=source_workstation,
    )
