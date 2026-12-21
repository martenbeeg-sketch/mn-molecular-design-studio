"""Read an exact selection on its owning workstation. No caller-supplied paths."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
from pathlib import Path
import time
from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, StringConstraints, model_validator

from . import result_registration as reg
from .cluster import config, transport
from .result_evaluation_store import digest

Hash = Annotated[str, StringConstraints(pattern=r"^[a-f0-9]{64}$")]


class Query(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    kind: Literal["pose", "candidate", "prediction"]
    selections: list[Hash] = Field(min_length=1, max_length=1000)
    revision: Hash | None = None
    inputs: bool = False

    @model_validator(mode="after")
    def unique(self):
        if self.inputs and not self.revision:
            raise ValueError("Review the records before requesting files.")
        if len(set(self.selections)) != len(self.selections):
            raise ValueError("Select each result only once.")
        return self


@dataclass(frozen=True)
class Job:
    jid: str
    node: str
    reference: str
    project: str
    owner: str
    name: str

    @classmethod
    def from_row(cls, row):
        return cls(row["cluster_job_id"], row["node_id"], row["local_reference"],
                   row.get("project_id") or "", row["owner_id"], config.display_name(row.get("node_name") or "Workstation"))


def origin(row):
    if (row.get("status") in {"completed", "succeeded"} and row.get("availability") == "online"
            and all(row.get(k) for k in ("cluster_job_id", "node_id", "local_reference", "owner_id"))):
        return Job.from_row(row)


def _key(kind, row):
    if kind == "pose":
        # _pose_file is an owner-side path locally and a relative artifact on a peer.
        return digest([row["_score_row_index"], {k: v for k, v in row.items() if not k.startswith("_")}])
    return digest([reg._candidate_key(row), *(row.get(k) for k in (
        "complex_pdb", "binder_pdb", "binder_sequence", "sequence", "metrics"))])


def _rows(root, query):
    if query.kind == "pose":
        from . import docking_results as docking

        table = reg._check_file(root, root / "artifacts/docking_scores.csv")
        with table.open(newline="", encoding="utf-8-sig", errors="replace") as stream:
            rows = docking.pose_rows(stream, lambda raw: docking.local_pose(root, raw))
    else:
        reg._check_file(root, reg.candidates_jsonl_path(root))
        rows = reg.read_candidates(root)
        if query.kind == "prediction":
            from .cofolding_results import presentation_candidate

            rows = (presentation_candidate(root, r, same_job_only=True) for r in rows)
    found = dict.fromkeys(query.selections)
    for row in rows:
        key = _key(query.kind, row)
        if key in found:
            if found[key] is not None:
                raise ValueError("A selected record is ambiguous.")
            found[key] = row
    if None in found.values():
        raise ValueError("The selection changed. Reload the results from the workstation.")
    return list(found.values())


def execute(command):
    """The agent resolves selection hashes only inside the authorized local job."""
    from .auth import is_development_mode
    from .cluster.candidate_batches import actor
    from .runtime import runs_root
    from .result_continuation import analysis, _poses
    from .quality_tools import WORKFLOWS

    params = dict(command["payload"])
    reference = params.pop("local_reference")
    query = Query.model_validate(params)
    user = actor(command["owner_id"], command["project_id"], allow_development=is_development_mode())
    root = (Path(runs_root()) / reference).resolve(strict=True)
    root, owner, project = reg._authorize(reg.Source(root, query.kind, []), user)
    if (command["node_id"] != config.identity() or project != (command["project_id"] or "")
            or reference != f"{root.parent.name}/{root.name}"):
        raise PermissionError("The source job has moved. Reopen it from My Results.")
    plan = reg.review(reg.Source(root, query.kind, _rows(root, query)), user)
    revision = digest([command["node_id"], command["job_id"], plan.revision, query.selections])
    if query.revision and query.revision != revision:
        raise ValueError("A selected result changed. Reload the source job.")
    records = [{"identity": list(e.identity), "model": e.context.get("model_id", ""),
                "components": e.record["components"], "name": e.record["name"],
                "primary": e.record["files"][0]["validated_content_sha256"] if e.record.get("files") else ""}
               for e in plan.entries]
    result = {"job": command["job_id"], "node": command["node_id"], "project": project,
              "owner": owner, "revision": revision, "keys": query.selections, "entries": records,
              "structures": plan.structures, "receptor": plan.receptor_digest}
    if query.inputs:
        return {**result, **_transfer(plan)}
    try:
        native, methods = analysis(plan, WORKFLOWS)
    except ValueError:
        result.update(ids=[], methods=[])
    else:
        result.update(ids=native["candidate_ids"], methods=list(methods))
        if query.kind == "pose":
            # The Run reader keys poses by workstation-qualified source reference.
            result["run_ids"] = _poses(plan, source_job_reference=config.identity() + ":" + reference,
                                       source_node_id=config.identity())
    return result


def _request(job, query, token):
    if not token:
        raise PermissionError("Sign in again to continue with remote results.")
    base = "/api/v1/cluster"
    path = base + "/jobs/" + job.jid
    try:
        row = transport.request(path, token=token)
        if origin(row) != job:
            raise ValueError("The workstation is offline or the job has moved. Refresh My Results and try again.")
        operation = transport.request(path + "/actions", {"action": "result_selection",
            "parameters": query.model_dump(exclude_none=True)}, token=token, method="POST")
        deadline = time.monotonic() + 25
        while time.monotonic() < deadline:
            reply = transport.request(base + "/commands/" + operation["command_id"], token=token)
            if reply["status"] == "completed":
                return {**reply["response"], "operation": operation["command_id"]}
            if reply["status"] in {"failed", "cancelled"}:
                raise ValueError("The workstation could not verify the selection. Reload the results and check access.")
            time.sleep(0.35)
    except (transport.ClusterUnavailable, PermissionError, LookupError) as exc:
        raise ValueError("Cannot reach these results. Check access and that both workstations are updated.") from exc
    raise ValueError("The workstation is still busy. Retry to check the same selection.")


@dataclass
class Review:
    source: reg.Source
    revision: str
    project: str
    entries: list[reg.Entry]
    structures: int
    ids: list[str]
    methods: list[str]
    run_ids: list[str]
    receptor_digest: str
    receptor: None = None


def review(source, user, token, revision=None, *, inputs=False):
    job = source.peer
    if not user.get("id") or user.get("disabled") or (job.owner != user["id"] and user.get("role") != "admin"):
        raise PermissionError("Only the owner or an administrator can continue with this selection.")
    if not 0 < len(source.rows) <= 1000:
        raise ValueError("Choose between 1 and 1,000 records to continue from this workstation.")
    query = Query(kind=source.kind, selections=[_key(source.kind, row) for row in source.rows],
                  revision=revision, inputs=inputs)
    result = _request(job, query, token)
    if (result.get("node") != job.node or result.get("job") != job.jid or result.get("owner") != job.owner
            or result.get("project") != job.project or result.get("keys") != query.selections
            or len(result.get("entries", [])) != len(query.selections)
            or not result.get("revision") or revision and result["revision"] != revision):
        raise ValueError("The response does not match the reviewed selection. Refresh My Results.")
    entries = []
    for item in result["entries"]:
        files = [{"validated_content_sha256": item["primary"]}] if item["primary"] else []
        record = {"components": item["components"], "name": item["name"], "files": files}
        entries.append(reg.Entry(tuple(item["identity"]), record, "", {}, {"model_id": item["model"]}))
    plan = Review(source, result["revision"], job.project, entries, result["structures"],
                  result.get("ids", []), result.get("methods", []), result.get("run_ids", []), result["receptor"])
    if inputs:
        return plan, _download(plan, result, token)
    return plan


def _transfer(plan):
    """Use the expiring command file channel. Never export a directory or a pose as a receptor."""
    from .cluster.bundles import MAX_BYTES
    from .molecule_imports import MAX_BYTES as MAX_STRUCTURE

    files = {}
    if plan.receptor:
        files[plan.receptor_digest] = plan.receptor
    if plan.source.kind in ("candidate", "prediction"):
        for entry in plan.entries:
            if entry.record.get("files"):
                primary = entry.record["files"][0]
                files[primary["validated_content_sha256"]] = Path(primary["path"])
    if not files:
        return {}
    content = bytearray()
    manifest = []
    for checksum, path in files.items():
        path = reg._check_file(plan.source.run_dir, path)
        size = path.stat().st_size
        if size > MAX_STRUCTURE or len(content) + size > MAX_BYTES:
            raise ValueError("Choose fewer or smaller structures.")
        data = path.read_bytes()
        if len(data) != size or hashlib.sha256(data).hexdigest() != checksum:
            raise ValueError("The selection changed during transfer.")
        content.extend(data)
        manifest.append([checksum, path.suffix.lower(), size])
    uploaded = transport.node_request("/blobs", binary=bytes(content), method="POST", timeout=90)
    if uploaded.get("blob_id") != hashlib.sha256(content).hexdigest():
        raise ValueError("The input transfer could not be verified.")
    return {"blob_id": uploaded["blob_id"], "size_bytes": len(content), "files": manifest}


def _download(plan, response, token):
    from .cluster.bundles import MAX_BYTES
    from .molecule_imports import MAX_BYTES as MAX_STRUCTURE

    wanted = {plan.receptor_digest} if plan.receptor_digest else set()
    if plan.source.kind in ("candidate", "prediction"):
        wanted.update(f["validated_content_sha256"] for entry in plan.entries for f in entry.record["files"])
    if not wanted:
        return {}
    size = response.get("size_bytes")
    if type(size) is not int or not 0 < size <= MAX_BYTES:
        raise ValueError("The selected files exceed the transfer limit or are unavailable.")
    data = transport.request("/api/v1/cluster/commands/" + response["operation"] + "/file",
                             raw=True, token=token, timeout=90)
    if len(data) != size or hashlib.sha256(data).hexdigest() != response["blob_id"]:
        raise ValueError("The received files do not match the reviewed selection.")
    offset, files = 0, {}
    for checksum, suffix, length in response.get("files", []):
        if (type(length) is not int or not 0 < length <= MAX_STRUCTURE or checksum not in wanted
                or suffix not in {".pdb", ".ent", ".cif", ".mmcif"}):
            raise ValueError("Unexpected input in the transfer.")
        content = data[offset:offset + length]
        if len(content) != length or hashlib.sha256(content).hexdigest() != checksum:
            raise ValueError("A received structure failed verification.")
        files[checksum] = (suffix, content)
        wanted.remove(checksum)
        offset += length
    if wanted or offset != size:
        raise ValueError("The workstation returned an incomplete selection.")
    return files
