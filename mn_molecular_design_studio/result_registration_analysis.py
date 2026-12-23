"""Completed, explicitly sourced analyses of the exact reviewed coordinates."""
from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path

from . import job_catalog, molecular_database_ingest as ingest, molecular_database_results as results
from . import scope_reports
from .engine.workflow_engine.core.candidates import candidates_jsonl_path, read_candidates
from .molecular_database import _id, _json
from .result_evaluation_store import digest


@dataclass
class Analysis:
    source: tuple
    root: Path
    tool: str
    candidate: dict
    report: str
    report_bytes: int = 0
    coordinate_digest: str = ""
    coordinate_bytes: int = 0

    @property
    def key(self):
        return digest([self.source, self.root.name, self.tool, self.candidate, self.report])


def _direct_jobs(plan, user):
    from .auth import accessible_project_ids

    source = plan.source.run_dir.resolve()
    cursor = None
    while True:
        page = job_catalog.search_jobs(
            task_group="analysis", owner_id=plan.owner, project_id=plan.project or None,
            statuses=["completed", "complete", "success", "succeeded"], access_owner_id=user["id"],
            accessible_project_ids=accessible_project_ids(user) if user.get("role") != "admin" else [],
            access_admin=user.get("role") == "admin", upstream_task_group=source.parent.name,
            upstream_run_id=source.name, cursor=cursor)
        for job in page["items"]:
            run = Path(job["run_dir"])
            if run.parent != source.parent.parent / "analysis":
                continue
            try:
                root, _, _, owner, project = results._authorized_run(run, user)
            except (OSError, ValueError):
                continue
            if (owner, project) != (plan.owner, plan.project):
                continue
            meta = ingest._read(root / "metadata.json")
            if (meta.get("upstream_run_id") != source.name or meta.get("upstream_task_group") != source.parent.name
                    or not ingest._is_completed_success(meta, ingest._read(root / "result.json"))):
                continue
            yield root
        cursor = page.get("next_cursor")
        if not cursor:
            return


def _match_pose(raw, plan, index, table_digest):
    original = raw.get("source_candidate") or {}
    receipt = original.get("raw_metadata") or {}
    hashes = receipt.get("source_artifact_sha256") or {}
    if (receipt.get("source_job_id") != plan.source.run_dir.name or not plan.receptor_digest
            or hashes.get("receptor") != plan.receptor_digest or hashes.get("docking_scores") != table_digest
            or hashes.get("pose") != receipt.get("source_structure_digest")):
        return None
    entry = index.get((str(receipt.get("compound_id")), hashes.get("pose")))
    if not entry:
        return None
    row = entry.context["row"]
    for field in ("replicate", "attempt_index", "pose_rank"):
        if str(receipt.get(field) or "") != str(row.get(field) or ""):
            return None
    return entry


def _match_candidate(candidate, plan, index):
    raw = candidate["raw_metadata"]
    route = raw.get("complex_analysis_entry") or {}
    source = raw.get("source_candidate") or {}
    if route:
        run = route.get("source_run_dir") or route.get("source_run")
        if not run or Path(run).name != plan.source.run_dir.name:
            return None
    identifier = source.get("candidate_id") or route.get("candidate_id")
    entry = index.get((identifier, route.get("structure_sha256") or raw.get("structure_digest")))
    if not entry:
        return None
    for field in ("binder_chains", "target_chains"):
        if list(candidate.get(field) or []) != list(entry.candidate.get(field) or []):
            return None
    if source.get("binder_sequence") and source["binder_sequence"] != entry.candidate.get("binder_sequence"):
        return None
    model = results._candidate_model_id(entry.candidate)
    evidence = {m for obj in (candidate, route, source) if (m := results._candidate_model_id(obj))}
    if (model and not evidence) or (evidence and evidence != {entry.context.get("model_id")}):
        return None
    return entry


def discover(plan, user):
    """Do not infer links from a compound name, a score, or a common sequence."""
    if plan.source.kind not in {"candidate", "prediction", "pose"}:
        return []
    index = {}
    pose = plan.source.kind == "pose"
    for entry in plan.entries:
        files = entry.record["files"]
        if files:
            key = entry.identity[0], files[0]["validated_content_sha256"]
            index[key] = None if key in index else entry
    if not index:
        return []
    table_digest = ingest._file_sha256(plan.source.run_dir / "artifacts/docking_scores.csv") if pose else ""
    linked = {}
    for run in _direct_jobs(plan, user):
        path = candidates_jsonl_path(run)
        if path.resolve() != path or not path.is_file():
            continue
        try:
            candidates = read_candidates(path)
        except (ValueError, OSError, TypeError):
            plan.unverified = True
            continue
        for candidate in candidates:
            raw = candidate.get("raw_metadata") or {}
            status = (raw.get("measurement_status") or {}).get("status") or candidate["metrics"].get("analysis_status")
            if status and str(status).casefold() not in {"completed", "measured", "ok", "success", "succeeded", "passed"}:
                continue
            tool = candidate.get("source_tool")
            if not tool or not candidate.get("metrics"):
                continue
            entry = _match_pose(raw, plan, index, table_digest) if pose else _match_candidate(candidate, plan, index)
            if not entry:
                continue
            report = ""
            bundle = None
            if tool == scope_reports.METHOD:
                try:
                    bundle = scope_reports.evaluation_files(run, candidate)
                    report = bundle[0] if bundle else ""
                except (KeyError, OSError, TypeError, ValueError):
                    pass
                if not report:
                    plan.unverified = True
            analysis = Analysis(entry.identity, run, tool, candidate, report)
            if bundle:
                analysis.report_bytes = len(bundle[3]) + len(_json(bundle[1]).encode())
                analysis.coordinate_digest = bundle[1]["digest"]
                analysis.coordinate_bytes = len(bundle[2])
            linked[analysis.key] = analysis
    return list(linked.values())


def attach(db, conn, plan, stamp):
    """Attach measurements to the original representation, also on an existing selection."""
    for link in plan.analyses:
        record = _id("registered-", _json([plan.group_id, link.source]))
        original = conn.execute(
            "SELECT molecule_id,context FROM molecule_observations WHERE group_id=? AND id=?",
            (plan.group_id, _id("score-", record + ":metrics"))).fetchone()
        if not original:
            raise ValueError("The original record is no longer in this collection.")
        source = json.loads(original["context"])
        raw = link.candidate["raw_metadata"]
        context = {k: source[k] for k in ("project_id", "owner_id", "workstation", "target_molecule_id",
                       "target_structure_id", "target_structure_digest", "model_id", "representation_id") if k in source}
        context.update(task_group="analysis", run_id=link.root.name, workflow_role="post_analysis",
                       source_run_id=plan.source.run_dir.name, source_structure_id=source["representation_id"],
                       source_structure_digest=source["structure_digest"], source_molecule_id=original["molecule_id"],
                       structure_digest=raw.get("structure_digest") or source["structure_digest"],
                       result_analysis=link.key, result_record=record, tool=link.tool, status="completed",
                       image_digest=raw.get("image_digest"), settings=raw.get("analysis_parameters") or {},
                       candidate_id=link.candidate["candidate_id"],
                       candidate={"candidate_id": link.candidate["candidate_id"], "stage": "analysis",
                                  "source_tool": link.tool})
        if link.report:
            from . import analysis_files as files

            stored = files.representation(conn, plan.group_id, original["molecule_id"], source["representation_id"])
            report = scope_reports.retain_evaluation(db.root, link.root, link.candidate,
                                                     representation=stored, expected=link.report)
            if not report:
                raise ValueError("The interaction report changed. Review the selection again.")
            context["native_report"] = report
        db.add_observation(plan.group_id, original["molecule_id"], link.tool, link.root.name, link.candidate["metrics"],
                           context=context, source_key=record + ":analysis:" + link.key, created_at=stamp)


def contact_report(database, user, observation):
    """Read the retained bundle under the observation ACL, including a peer's remapped group."""
    from . import analysis_files as files
    from .cluster import config

    with database.connection() as conn:
        row = conn.execute("SELECT group_id,molecule_id,context FROM molecule_observations WHERE id=? AND namespace=?",
                           (observation, scope_reports.METHOD)).fetchone()
        if not row:
            return None
        database._group(conn, row["group_id"], user)
        context = json.loads(row["context"])
        stored = files.representation(conn, row["group_id"], row["molecule_id"], context.get("representation_id"))
    identifier = context.get("native_report")
    if not identifier:
        return None
    path = files.location(database.root, context.get("_replica_node") or config.identity(), identifier)
    info = json.loads(files.read(path, "report.json") or "{}")
    if not info or info.get("digest") != context.get("structure_digest"):
        raise ValueError("The original report could not be verified.")
    pdb, pairs = scope_reports.read_report(path, files.Report(info, database.root, stored))
    return pdb, pairs, info
