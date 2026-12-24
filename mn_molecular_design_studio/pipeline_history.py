"""Read-only evidence for the monitor of an already authorized pipeline.

Resolve links on the workstation that owns the pipeline. Only small display
fields travel with an inspection, never a child's full report or file paths.
"""
from contextlib import closing
import json
from pathlib import Path
import sqlite3

from . import job_catalog
from .cluster import config
from .logical_runs import TERMINAL


def _reference(value, root):
    if not isinstance(value, str) or not value:
        return None
    if value.startswith("runs:///"):
        relative = Path(value.removeprefix("runs:///"))
    else:
        try:
            relative = Path(value).relative_to(root)
        except ValueError:
            return None
    if relative.is_absolute() or len(relative.parts) != 2 or ".." in relative.parts:
        return None
    return relative.as_posix()


def _children(parent, root, refs):
    """Match the exact child, parent, owner, project, workstation and storage root."""
    if not refs:
        return {}
    with closing(sqlite3.connect(job_catalog.catalog_path().as_uri() + "?mode=ro", uri=True, timeout=.2)) as db:
        db.row_factory = sqlite3.Row
        rows = db.execute(
            "SELECT task_group, run_id, run_relative_path, tool, status, pipeline_parent_node_id "
            "FROM jobs WHERE storage_root_id=? AND owner_id=? AND project_id=? AND campaign_id=? AND hidden=0",
            (job_catalog._root_id(root), parent["owner_id"], parent["project_id"], parent["run_id"]),
        )
        identity = config.home() / "node-id"
        local = identity.read_text().strip() if identity.is_file() else None
        children = {}
        for row in rows:
            ref = row["run_relative_path"]
            if (ref in refs and ref == f"{row['task_group']}/{row['run_id']}"
                    and (not row["pipeline_parent_node_id"] or row["pipeline_parent_node_id"] == local)):
                children[ref] = row if ref not in children else None
        return children


def _report(root, ref, child, stop):
    if not child or child["tool"] != stop.get("generator_tool"):
        return None
    path = root / ref / "artifacts/distributed_campaign/summary.json"
    try:
        if path.resolve() != path or not path.is_file():
            return None
        with path.open("rb") as stream:
            raw = stream.read(1024 * 1024 + 1)
        if len(raw) > 1024 * 1024:
            return None
        report = json.loads(raw)
    except (OSError, ValueError, RuntimeError, RecursionError):
        return None
    if not isinstance(report, dict):
        return None
    if report.get("accepted_target") is not None and report.get("accepted_target") != stop.get("passing_design_target"):
        return None
    # Deliberately exclude private text, artifact references and attempt lists.
    summary = {k: v for k in ("accepted_target", "objective_count", "objective_target", "unique_accepted",
                               "designs_authorized", "generated_candidates", "validated_accepted_candidates",
                               "rejected_candidates", "pending_validation_candidates")
               if type(v := report.get(k)) is int and v >= 0}
    counters = report.get("counters")
    if isinstance(counters, dict):
        for key in ("designs_authorized", "generated_candidates", "validated_accepted_candidates",
                    "rejected_candidates", "pending_validation_candidates"):
            if type(counters.get(key)) is int and counters[key] >= 0:
                summary.setdefault(key, counters[key])
    from .pipeline_monitor import _CAMPAIGN_OUTCOMES
    for key in ("termination_reason", "status"):
        value = report.get(key)
        if isinstance(value, str) and value in _CAMPAIGN_OUTCOMES:
            summary[key] = value
    if summary and report.get("acceptance_level") == "validated":
        summary["acceptance_level"] = "validated"
    if summary and report.get("objective_type") in ("accepted", "generated", "time"):
        summary["objective_type"] = report["objective_type"]
    return summary


def read_history(parent, execution, run_dir):
    """Read only missing evidence for finished runs. Never write back to a job."""
    if (parent.get("status") not in TERMINAL or not run_dir or
            not all(parent.get(k) for k in ("owner_id", "project_id", "run_id"))):
        return {}
    nodes = execution.get("nodes") or {}
    missing = {}
    if not execution.get("shared_campaign"):
        for key, state in nodes.items():
            stop = state.get("campaign_stop") if isinstance(state, dict) else None
            if (isinstance(stop, dict) and not stop.get("campaign_summary")
                    and isinstance(stop.get("generator_node"), str)):
                generator = nodes.get(stop.get("generator_node")) or {}
                if isinstance(generator, dict):
                    missing[key] = (stop, generator.get("job_run_dir"))
    if not missing:
        return {}
    try:
        root = job_catalog._results_root()
        directory = Path(run_dir)
        if (directory.parent != root / "campaign" or directory.name != parent["run_id"]
                or directory.resolve() != directory):
            return {}
        refs = {key: _reference(value, root) for key, (_, value) in missing.items()}
        children = _children(parent, root, set(refs.values()) - {None})
        reports = {}
        for key, ref in refs.items():
            if summary := _report(root, ref, children.get(ref), missing[key][0]):
                reports[key] = summary
        return {"campaigns": reports} if reports else {}
    except (OSError, ValueError, RuntimeError, sqlite3.Error):
        return {}


def with_history(execution, history):
    """Overlay verified fields without changing the execution used for recovery."""
    if not history:
        return execution
    nodes = dict(execution.get("nodes") or {})
    for key, report in history.get("campaigns", {}).items():
        state = nodes.get(key) or {}
        stop = state.get("campaign_stop")
        if isinstance(stop, dict) and not stop.get("campaign_summary"):
            nodes[key] = dict(state, campaign_stop=dict(stop, campaign_summary=report, from_linked_job=True))
    return dict(execution, nodes=nodes)
