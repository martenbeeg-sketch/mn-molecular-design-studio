"""Typed, read-only MD sources and analysis outputs for visual pipelines."""
from __future__ import annotations

import hashlib
import json
import math
import re
from pathlib import Path
from urllib.parse import urlsplit


SOURCE_FIELDS = ("source_run_dir", "option_id", "topology_relative_path")


def source_selections(params):
    """Keep the original single-source graph format and validate ordered selections."""
    selections = params.get("md_selections", [])
    if not isinstance(selections, list):
        raise ValueError("MD trajectory selections must be a list.")
    if not selections:
        legacy = {key: params.get(key, "") for key in SOURCE_FIELDS}
        selections = [legacy] if any(legacy.values()) else []
    seen = set()
    for item in selections:
        if (not isinstance(item, dict) or set(item) != set(SOURCE_FIELDS)
                or not all(isinstance(item[key], str) and item[key].strip() for key in SOURCE_FIELDS)):
            raise ValueError("Choose a completed MD job, recorded segment and matching topology in Saved MD run.")
        relative = item["topology_relative_path"]
        if Path(relative).is_absolute() or ".." in Path(relative).parts or "://" in relative or "\\" in relative:
            raise ValueError("Choose a topology path relative to the selected MD run.")
        identity = tuple(item[key] for key in SOURCE_FIELDS)
        if identity in seen:
            raise ValueError("Each trajectory and topology pair can be selected once.")
        seen.add(identity)
    return selections


def validate_source_selections(params, *, owner_id, project_id):
    for selection in source_selections(params):
        resolve_source(selection, owner_id=owner_id, project_id=project_id)


def source_workstation(reference):
    from mn_molecular_design_studio.cluster.config import identity

    return urlsplit(reference).netloc if reference.startswith("cluster://") else identity()


def recorded_ligand_resname(study):
    if not isinstance(study, dict):
        return ""
    name = str(study.get("ligand_resname") or study.get("selected_ligand_resname") or "").strip()
    return name if re.fullmatch(r"[A-Za-z0-9_]{1,16}", name) else ""


def parse_ligand_formal_charges(value):
    """Validate a JSON object mapping exact topology atom names to charges."""
    if value is None or (isinstance(value, str) and not value.strip()):
        return None
    if isinstance(value, str):
        try:
            value = json.loads(value)
        except ValueError:
            raise ValueError("Ligand formal charges must be a JSON object of atom names and integers.") from None
    if not isinstance(value, dict) or any(not isinstance(name, str) or not name.strip()
            or name != name.strip() or type(charge) is not int for name, charge in value.items()):
        raise ValueError("Ligand formal charges must map exact atom names to integer charges.")
    return value


def md_analysis_cpu_cores(requested: int | None = None) -> int:
    from mn_molecular_design_studio.workspace import parallel_cpu_workers

    if requested is not None and (type(requested) is not int or not 1 <= requested <= 256):
        raise ValueError("CPU cores must be between 1 and 256.")
    limit = parallel_cpu_workers()
    return min(requested, limit) if requested is not None else limit


def validate_analysis_parameters(params):
    params = dict(params)
    charges = parse_ligand_formal_charges(params.pop("ligand_formal_charges_json", None))
    if charges is not None:
        params["ligand_formal_charges"] = charges
    for field in ("end_ns", "dcd_frame_interval_ps", "dcd_first_time_ps"):
        try:
            if isinstance(params.get(field), bool):
                raise ValueError("Boolean timing value")
            params[field] = float(params[field]) if str(params.get(field) or "").strip() else None
        except (ValueError, TypeError):
            raise ValueError("MD Analysis " + field + " must be a number or blank.") from None
    if not str(params.get("protein_selection") or "").strip():
        raise ValueError("MD Analysis needs a protein atom selection.")
    for field, maximum in (("stride", 100000), ("chunk_size", 10000)):
        value = params.get(field)
        if type(value) is not int or not 1 <= value <= maximum:
            raise ValueError("MD Analysis " + field + " must be a positive integer within its supported range.")
    cpu_cores = params.get("cpu_cores", 0)
    if type(cpu_cores) is not int or not 0 <= cpu_cores <= 256:
        raise ValueError("MD Analysis CPU cores must be between 0 and 256.")
    if cpu_cores == 0:
        params.pop("cpu_cores", None)
    for field in ("start_ns", "contact_cutoff_angstrom", "end_ns", "dcd_frame_interval_ps", "dcd_first_time_ps"):
        value = params.get(field)
        if value is None and field in {"end_ns", "dcd_frame_interval_ps", "dcd_first_time_ps"}:
            continue
        if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value) or value < 0:
            raise ValueError("MD Analysis " + field + " must be finite and non-negative.")
    if params["contact_cutoff_angstrom"] <= 0 or params.get("end_ns") is not None and params["end_ns"] <= params["start_ns"]:
        raise ValueError("MD Analysis needs a positive contact cutoff and an end time greater than its start time.")
    if (params.get("dcd_frame_interval_ps") is None) != (params.get("dcd_first_time_ps") is None):
        raise ValueError("MD Analysis DCD timing overrides require both interval and first-frame time.")
    if params.get("dcd_frame_interval_ps") is not None and params["dcd_frame_interval_ps"] <= 0:
        raise ValueError("MD Analysis DCD interval must be positive.")
    if params.get("pbc_mode") not in {"auto", "require", "none"}:
        raise ValueError("MD Analysis periodic-boundary handling must be auto, require or none.")
    return params


def _digest(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def resolve_source(params, *, owner_id, project_id):
    from mn_molecular_design_studio.auth import development_user, is_development_mode, list_users, require_job_access
    from mn_molecular_design_studio.engine.workflow_engine.workflows.md_analysis import _resolve_source_paths
    from mn_molecular_design_studio.job_catalog import get_job_access_record
    from mn_molecular_design_studio.md_sources import discover_source_options
    from mn_molecular_design_studio.engine.workflow_engine.runtime import runs_root
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path

    resolved = resolve_stored_path(params["source_run_dir"], must_exist=True)
    if resolved is None:
        raise ValueError("The MD source job is unavailable on this workstation.")
    root = Path(resolved).resolve(strict=True)
    relative = root.relative_to(runs_root().resolve())
    if len(relative.parts) != 2:
        raise ValueError("Choose one managed local MD Results job.")
    access = get_job_access_record(*relative.parts)
    actor = next((user for user in list_users() if user["id"] == owner_id and not user.get("disabled")), None)
    if actor is None and is_development_mode() and development_user()["id"] == owner_id:
        actor = development_user()
    if actor is None:
        raise PermissionError("The pipeline owner is no longer an active account.")
    require_job_access(actor, access)
    if not access or str(access.get("project_id") or "") != str(project_id):
        raise ValueError("The source MD job must belong to this pipeline project.")
    options = discover_source_options({"run_dir": str(root)})
    option = next((row for row in options if row["option_id"] == params["option_id"]), None)
    if option is None:
        raise ValueError("The recorded MD production segment is no longer available.")
    topology = root / params["topology_relative_path"]
    if topology.resolve() not in option["topology_paths"]:
        raise ValueError("The topology does not belong to the selected MD trajectory.")
    source, topology, trajectory = _resolve_source_paths(root, topology, option["trajectory_path"])
    return source, topology, trajectory, relative, option


def source_output(params, *, owner_id, project_id):
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json

    source, topology, trajectory, relative, option = resolve_source(params, owner_id=owner_id, project_id=project_id)
    segment = option.get("segment") or {}
    lineage = {**segment, "study_id": (option.get("study") or {}).get("study_id"),
        "source_run_relative_path": relative.as_posix()}
    from mn_molecular_design_studio.md_residue_numbering import source_residue_mapping

    paths = [source / "metadata.json", topology, trajectory]
    mapping = source_residue_mapping(source, trajectory)
    if mapping:
        paths.append(source / mapping["artifact"]["relative_path"])
    manifest = source / "artifacts/md/study.json"
    if manifest.is_file():
        paths.append(manifest)
    digests = {str(path): _digest(path) for path in paths}
    return {"md_source": {"source_run_dir": str(source), "topology_path": str(topology),
        "trajectory_path": str(trajectory), "source_segments": [lineage],
        "expected_source_sha256": {"topology": digests[str(topology)], "trajectory": digests[str(trajectory)]}},
        "source_run_dir": str(source), "target": {},
        "content_manifest": digests,
        "source_metadata": {"run_id": source.name, "task_group": source.parent.name,
            "status": read_json(source / "metadata.json").get("status"), "label": option["label"],
            "source_result_path": option.get("source_result_path"),
            "ligand_resname": recorded_ligand_resname(option.get("study"))}}


def selected_source_output(params, *, owner_id, project_id):
    outputs = [source_output(selection, owner_id=owner_id, project_id=project_id)
               for selection in source_selections(params)]
    if len(outputs) == 1:
        return outputs[0]
    return {"md_sources": outputs, "target": {}, "content_manifest": {
        path: checksum for output in outputs for path, checksum in output["content_manifest"].items()
    }}


def analysis_output(child):
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json, read_json_raw
    from mn_molecular_design_studio.md_artifacts import safe_artifact_path

    child = Path(child).resolve()
    result = read_json(child / "result.json")
    metadata = read_json(child / "metadata.json")
    summary = read_json_raw(child / "artifacts/md_analysis/summary.json")
    if result.get("success") is not True or summary.get("success") is not True:
        raise ValueError("MD analysis did not produce a successful numerical result.")
    paths = [child / "result.json", child / "artifacts/md_analysis/summary.json"]
    for relative in summary.get("artifacts", {}).values():
        if relative:
            paths.append(safe_artifact_path(child, relative))
    return {"run_dir": str(child), "target": {}, "analysis_run": {
        "kind": "md_analysis", "task_group": metadata.get("task_group") or child.parent.name, "run_id": child.name,
        "run_dir": str(child), "success": True, "summary_path": "artifacts/md_analysis/summary.json",
        "source_study_id": summary.get("source_study_id"), "source": summary.get("source"),
        "source_segments": summary.get("source_segments"), "metrics": summary.get("metrics") or {}},
        "content_manifest": {str(path): _digest(path) for path in paths}}


def initialize_analysis_batches(parent, node, source, params, key, settings, make_request):
    """Freeze exact input pairs and per-trajectory ligand hints for each scheduler job."""
    from mn_molecular_design_studio.candidate_execution import digest
    from mn_molecular_design_studio.cluster.config import atomic_json, identity

    trajectories = source["md_sources"]
    size = settings["batch_size"] if settings["mode"] == "sharded" else len(trajectories)
    directory = Path(parent) / "candidate_batches" / node["id"] / key
    directory.mkdir(parents=True, exist_ok=True)
    batches = []
    owner_node = identity()
    if (settings["placement"] not in {"auto", "local", owner_node}
            or settings.get("workstation_pool") and owner_node not in settings["workstation_pool"]):
        raise ValueError("The workstation holding the selected MD trajectories must be allowed by Pipeline settings.")
    for offset in range(0, len(trajectories), size):
        selected = trajectories[offset:offset + size]
        batch_id = f"b{offset:06d}"
        label = f"{node['data']['label']} · {batch_id}"
        requests = [make_request("md_analysis", params, item, label) for item in selected]
        for request, item in zip(requests, selected):
            request["parameters"].update(cpu_cores=settings["cpu_cores"], job_name=item["source_metadata"]["label"])
        request = requests[0]
        if len(requests) > 1:
            request = {**request, "parameters": [item["parameters"] for item in requests]}
        hashes = {path: checksum for item in selected for path, checksum in item["content_manifest"].items()}
        manifest = {"schema_version": 1, "pipeline": str(parent), "node": node["id"], "batch_id": batch_id,
                    "offset": offset, "unit_count": len(selected), "unit_kind": "md_trajectory",
                    "scientific_key": key, "source_node_id": owner_node, "request": request,
                    "input_hashes": hashes, "policy": settings}
        manifest["sha256"] = digest(manifest)
        path = directory / f"{batch_id}.json"
        if not path.exists():
            atomic_json(path, manifest)
        elif json.loads(path.read_text()) != manifest:
            raise ValueError("The saved MD batch inputs changed. Submit a new pipeline.")
        batches.append({"batch_id": batch_id, "offset": offset, "unit_count": len(selected), "manifest": str(path),
                        "manifest_sha256": manifest["sha256"], "status": "pending", "attempts": []})
    return batches


def collect_analysis_batch(batch, child, result):
    """Retain one analysis receipt per successful item, including partial native batches."""
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path

    count = batch["unit_count"]
    child = Path(child).resolve()
    if count == 1:
        from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json

        runs = [(child, {"label": read_json(child / "input.json").get("params", {}).get("job_name")})]
    else:
        items = result.get("outputs", {}).get("batch_items", [])
        if not isinstance(items, list) or len(items) != count:
            raise ValueError("The MD batch did not report every selected trajectory.")
        item_root = (child / "artifacts/batch_items").resolve()
        if not item_root.is_relative_to(child):
            raise ValueError("The MD batch artifacts are outside their Results job.")
        runs, seen = [], set()
        for item in items:
            if item.get("status") != "completed":
                continue
            path = resolve_stored_path(item.get("run_dir"), run_dir=child, must_exist=True)
            path = path.resolve() if path is not None else None
            if path is None or not path.is_dir() or path.parent != item_root or path in seen:
                raise ValueError("The MD batch reported an invalid analysis directory.")
            seen.add(path)
            runs.append((path, {"batch_run_id": child.name, "batch_task_group": child.parent.name,
                                "batch_item_relative": path.relative_to(child).as_posix(), "label": item.get("name")}))
    analyses = []
    for path, lineage in runs:
        report = analysis_output(path)
        report["analysis_run"].update(lineage, pipeline_batch_id=batch["batch_id"])
        analyses.append(report)
    batch.update(analysis_runs=[item["analysis_run"] for item in analyses],
                 output_hashes={path: checksum for item in analyses for path, checksum in item["content_manifest"].items()},
                 completed_units=len(analyses))
    if len(analyses) < count:
        batch.update(status="partial" if analyses else "failed",
                     error=f"{count - len(analyses)} of {count} MD analyses did not complete successfully.")
