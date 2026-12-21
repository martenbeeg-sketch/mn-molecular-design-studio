"""Read an exact selection on its owning workstation. No caller-supplied paths."""
from __future__ import annotations

from dataclasses import dataclass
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

    @model_validator(mode="after")
    def unique(self):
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
    from .result_continuation import analysis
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
                "molecule": e.molecule} for e in plan.entries]
    result = {"job": command["job_id"], "node": command["node_id"], "project": project,
              "owner": owner, "revision": revision, "keys": query.selections, "entries": records,
              "structures": plan.structures}
    try:
        native, methods = analysis(plan, WORKFLOWS)
    except ValueError:
        result.update(ids=[], methods=[])
    else:
        result.update(ids=native["candidate_ids"], methods=list(methods))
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
                return reply["response"]
            if reply["status"] in {"failed", "cancelled"}:
                raise ValueError("The workstation could not verify the selection. Reload the results and check access.")
            time.sleep(0.35)
    except (transport.ClusterUnavailable, PermissionError, LookupError) as exc:
        raise ValueError("Cannot reach these results. Check access and that both workstations are updated.") from exc
    raise ValueError("The workstation is still busy. Retry to check the same selection.")


@dataclass
class Entry:
    identity: tuple
    context: dict
    molecule: str


@dataclass
class Review:
    source: reg.Source
    revision: str
    project: str
    entries: list[Entry]
    structures: int
    ids: list[str]
    methods: list[str]


def review(source, user, token, revision=None):
    job = source.peer
    if not user.get("id") or user.get("disabled") or (job.owner != user["id"] and user.get("role") != "admin"):
        raise PermissionError("Only the owner or an administrator can continue with this selection.")
    if not 0 < len(source.rows) <= 1000:
        raise ValueError("Choose between 1 and 1,000 records to continue from this workstation.")
    query = Query(kind=source.kind, selections=[_key(source.kind, row) for row in source.rows], revision=revision)
    result = _request(job, query, token)
    if (result.get("node") != job.node or result.get("job") != job.jid or result.get("owner") != job.owner
            or result.get("project") != job.project or result.get("keys") != query.selections
            or len(result.get("entries", [])) != len(query.selections)
            or not result.get("revision") or revision and result["revision"] != revision):
        raise ValueError("The response does not match the reviewed selection. Refresh My Results.")
    entries = [Entry(tuple(e["identity"]), {"model_id": e["model"]}, e["molecule"]) for e in result["entries"]]
    return Review(source, result["revision"], job.project, entries, result["structures"], result["ids"], result["methods"])
