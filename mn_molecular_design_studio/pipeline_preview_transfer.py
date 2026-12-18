"""Small, read-only structure previews served by the workstation holding Results."""
from __future__ import annotations

from functools import lru_cache
import hashlib
import json
from pathlib import Path
from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, StringConstraints, model_validator


SHA256 = Annotated[str, StringConstraints(pattern=r"^[a-f0-9]{64}$")]
Key = Annotated[str, StringConstraints(pattern=r"^[a-zA-Z0-9_-]{1,100}$")]
ACTION = "pipeline_structure_preview"


class OutputPort(BaseModel):
    model_config = ConfigDict(extra="forbid")
    step: Key
    port: Key
    lineage: SHA256


class PreviewQuery(BaseModel):
    model_config = ConfigDict(extra="forbid")
    kind: Literal["pipeline", "collection", "md"] = "pipeline"
    pipeline: Annotated[str, StringConstraints(pattern=r"^[a-f0-9]{32}$")] | None = None
    outputs: list[OutputPort] = Field(default_factory=list, max_length=50)
    pose_ids: list[Annotated[str, StringConstraints(min_length=1, max_length=160)]] = Field(default_factory=list, max_length=1000)
    option_id: Annotated[str, StringConstraints(min_length=1, max_length=1000)] | None = None
    topology: Annotated[str, StringConstraints(min_length=1, max_length=1000)] | None = None
    selection: SHA256 | None = None

    @model_validator(mode="after")
    def check_fields(self):
        if self.kind == "pipeline":
            valid = self.pipeline and self.outputs and not (self.pose_ids or self.option_id or self.topology)
            valid = valid and len({(item.step, item.port) for item in self.outputs}) == len(self.outputs)
        elif self.kind == "md":
            valid = self.option_id and self.topology and not (self.pipeline or self.outputs or self.pose_ids)
        else:
            valid = not (self.pipeline or self.outputs or self.option_id or self.topology)
        if not valid:
            raise ValueError("Provide the recorded source of this structure preview.")
        return self


@lru_cache(maxsize=256)
def _file_identity(path, size, mtime_ns, ctime_ns):
    from mn_molecular_design_studio.cache_provenance import file_digest

    return file_digest(path)


def portable_lineage(graph, *, allow_file):
    """Match staged inputs by content and saved runs by workstation-qualified identity."""
    from mn_molecular_design_studio.cluster import config
    from mn_molecular_design_studio.cluster.bundles import stage_reference_input
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import is_operational_path_key
    from mn_molecular_design_studio.pipeline_input_previews import _lineage, _path
    from mn_molecular_design_studio.runtime import reference_root, runs_root

    runs, references = runs_root().resolve(), reference_root().resolve()
    local = config.identity()

    def normalize(value, key=""):
        if isinstance(value, dict):
            return {name: normalize(item, name) for name, item in value.items()}
        if isinstance(value, list):
            return [normalize(item, key) for item in value]
        if not isinstance(value, str) or not value or not is_operational_path_key(key):
            return value
        path = _path(value)
        if path is None:
            return value
        path = path.resolve()
        if path.is_relative_to(runs):
            return f"cluster://{local}/{path.relative_to(runs).as_posix()}"
        if path.is_relative_to(references) and not stage_reference_input(path, key):
            return "reference:///" + path.relative_to(references).as_posix()
        if not path.is_file() or not allow_file(path):
            return value
        stat = path.stat()
        if stat.st_size > 32 * 1024 * 1024:
            return value
        return "sha256:" + _file_identity(path, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)

    return _lineage(graph, normalize=normalize)


def _reader(user, job):
    from mn_molecular_design_studio.auth import accessible_project_ids, user_input_root
    from mn_molecular_design_studio.cluster import config
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json_raw
    from mn_molecular_design_studio.job_catalog import path_is_within_accessible_job
    from mn_molecular_design_studio.pipeline_input_previews import _path
    from mn_molecular_design_studio.runtime import reference_root

    root = Path(job["run_dir"]).resolve()
    owner = str(job.get("owner_id") or user["id"])
    staging = config.home().resolve() / "accepted-inputs"
    safe_roots = (root, reference_root().resolve(), user_input_root(owner))
    project_ids = accessible_project_ids(user)
    saved_job_id = read_json_raw(root / "metadata.json").get("cluster_job_id")

    def own_staging_path(path):
        if not saved_job_id or not path.is_relative_to(staging):
            return False
        parts = path.relative_to(staging).parts
        if len(parts) < 3 or parts[1] != "inputs":
            return False
        receipt = read_json_raw(config.home() / "receipts" / (parts[0] + ".json"))
        return receipt.get("job_id") == saved_job_id

    @lru_cache(maxsize=256)
    def readable(value, formats=None):
        path = _path(value)
        if path is None or not path.is_file() or (formats and path.suffix.lower().lstrip(".") not in formats):
            return None
        path = path.resolve()
        if any(path.is_relative_to(base) for base in safe_roots) or own_staging_path(path) or path_is_within_accessible_job(
            path, access_owner_id=user["id"], accessible_project_ids=project_ids,
        ):
            return path
        return None

    return readable


def _pipeline_sources(root, query, reader):
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json, read_json_raw
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_managed_paths
    from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
    from mn_molecular_design_studio.pipeline_input_previews import STRUCTURE_TYPES, _structures

    snapshot = read_json(root / "graph_snapshot.json", preserve_foreign=True)
    if not snapshot:
        snapshot = (read_json(root / "input.json", preserve_foreign=True).get("params") or {}).get("graph") or {}
    if snapshot.get("id") != query.pipeline:
        return []
    execution = read_json_raw(root / "graph_execution.json").get("nodes") or {}
    nodes = {node["id"]: node["data"]["kind"] for node in snapshot["nodes"]}
    lineage = portable_lineage(snapshot, allow_file=reader)
    groups = []
    for item in query.outputs:
        state = execution.get(item.step) or {}
        if state.get("status") not in {"completed", "cached", "partial"} or item.step not in nodes:
            continue
        if lineage(item.step) != item.lineage:
            continue
        spec = NODE_CATALOG.get(nodes[item.step], {})
        port = next((p for p in spec.get("outputs", ()) if p["id"] == item.port), None)
        if port is None or port["type"] not in STRUCTURE_TYPES:
            continue
        result = state.get("output") or {}
        selected = (result.get("port_outputs") or {}).get(item.port, result if item.port == "out" else {})
        selected = resolve_managed_paths(selected, run_dir=root, preserve_foreign=True)
        groups.append((item.step, item.port, _structures(selected, port["type"], root, read_path=reader)))
    return groups


def _saved_sources(root, query, job, user, reader):
    from mn_molecular_design_studio.pipeline_input_previews import _candidate_structures, _collection, _docking_structures, _md_structures

    if query.kind == "md":
        from mn_molecular_design_studio.md_pipeline import resolve_source

        run, topology, trajectory, _, option = resolve_source(
            {"source_run_dir": str(root), "option_id": query.option_id, "topology_relative_path": query.topology},
            owner_id=user["id"], project_id=job["project_id"],
        )
        output = {"md_source": {"source_run_dir": run, "topology_path": topology, "trajectory_path": trajectory},
                  "source_metadata": {"label": option.get("label"), "source_result_path": option.get("source_result_path")}}
        choices = _md_structures(output, read_path=reader)
    elif query.pose_ids:
        from mn_molecular_design_studio.cluster.config import identity

        choices = _docking_structures(root, {**job, "node_id": identity(), "selected_pose_ids": query.pose_ids}, read_path=reader)
    else:
        choices = _candidate_structures(_collection(root), read_path=reader)
    return [("", "", choices)]


def _identifier(step, port, item):
    fields = [step, port, item.label, str(item.path), str(item.receptor or ""), item.archive_member]
    return hashlib.sha256(json.dumps(fields, ensure_ascii=False).encode()).hexdigest()


def execute(command):
    from zipfile import BadZipFile
    from mn_molecular_design_studio.auth import is_development_mode, require_job_access
    from mn_molecular_design_studio.cluster import transport
    from mn_molecular_design_studio.cluster.candidate_batches import actor
    from mn_molecular_design_studio.engine.workflow_engine.services.local_automation import resolve_job
    from mn_molecular_design_studio.job_catalog import get_job_access_record
    from mn_molecular_design_studio.pipeline_input_previews import FORMATS, PREVIEW_BYTES, Structure, _coordinates

    parameters = dict(command["payload"])
    job = resolve_job(parameters.pop("local_reference"), include_hidden=True)
    query = PreviewQuery.model_validate(parameters)
    user = actor(command["owner_id"], command["project_id"], allow_development=is_development_mode())
    record = get_job_access_record(job["task_group"], job["run_id"])
    require_job_access(user, record)
    if not record or record.get("project_id") != command["project_id"]:
        raise PermissionError("The Results job belongs to another project.")
    job = {**job, "owner_id": record.get("owner_id"), "project_id": record["project_id"]}
    if query.kind == "pipeline" and job["tool"] != "visual_pipeline":
        raise ValueError("The selected Results job is not a pipeline run.")
    root = Path(job["run_dir"]).resolve()
    reader = _reader(user, job)
    groups = (_pipeline_sources(root, query, reader) if query.kind == "pipeline"
              else _saved_sources(root, query, job, user, reader))
    results = []
    for step, port, choices in groups:
        options = []
        for item in choices:
            formats = ("zip",) if item.archive_member else (*FORMATS, "pdbqt")
            path = reader(item.path, formats)
            if path is None or (not item.archive_member and path.stat().st_size > PREVIEW_BYTES):
                continue
            identifier = _identifier(step, port, item)
            if query.selection != identifier:
                options.append({"id": identifier, "label": item.label, "name": item.archive_member or item.path.name})
                continue
            try:
                coordinates = _coordinates(item, read_path=reader)
                receptor = _coordinates(Structure(item.receptor, ""), read_path=reader) if item.receptor else ""
            except (OSError, ValueError, BadZipFile, KeyError) as exc:
                raise ValueError("The recorded structure cannot be read for MolView.") from exc
            if not coordinates:
                raise ValueError("The recorded structure is unavailable for MolView.")
            model = json.dumps({
                "coordinates": coordinates, "name": item.archive_member or item.path.name,
                "receptor": receptor, "receptor_name": item.receptor.name if item.receptor else "",
            }, ensure_ascii=False, separators=(",", ":")).encode()
            if len(model) > 2 * PREVIEW_BYTES:
                raise ValueError("The recorded structure exceeds the MolView preview limit.")
            result = transport.node_request("/blobs", binary=model, method="POST", timeout=60)
            if result.get("blob_id") != hashlib.sha256(model).hexdigest():
                raise ValueError("The transferred preview did not match its saved checksum.")
            return {**result, "name": "molview.json"}
        results.append({"step": step, "port": port, "choices": options})
    if query.selection is not None:
        raise ValueError("The connected structure is no longer available for preview.")
    return {"outputs": results}
