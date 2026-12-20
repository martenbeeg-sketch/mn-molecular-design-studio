"""Identify the saved sources behind a study's plots. No file or trajectory access."""
from __future__ import annotations

from collections import defaultdict

from .md_browser import report_choices, report_key
from .md_plot_matrix import replica_ids, validate_report_sources
from .md_results_ui import _finite


def linked_productions(report, observations):
    """Match the report's run and replica to exactly one authorized production."""
    replicas = report.get("replicas")
    if not isinstance(replicas, list) or not all(isinstance(item, dict) for item in replicas):
        raise ValueError("This report does not identify its source production replicas.")
    by_run = defaultdict(list)
    for row in observations:
        context = row["context"]
        run = context.get("source_production_run_id")
        if row["namespace"] == "md.production" and run:
            by_run[str(run)].append(row)
    unique = {run: rows[0] for run, rows in by_run.items() if len(rows) == 1}
    validate_report_sources(report, {run: str(row["context"].get("replica_index"))
                                     for run, row in unique.items()})
    if report.get("success") is False:
        return {}
    completed = set(replica_ids(report))
    linked = {}
    for item in replicas:
        if item["replica"] in completed:
            row = unique[str(item["run_id"])]
            status = str(row["context"].get("production_status") or "").lower()
            if status and status not in {"completed", "success", "succeeded"}:
                raise ValueError("A source segment is not marked complete in this study.")
            linked[item["replica"]] = row
    return linked


def segment_reports(observations, replica, run):
    """An aggregate has observations for different replicas. Route to its study-level ID."""
    if replica is None or not run:
        return []
    other_replicas = {report_key(row) for row in observations if row["namespace"] == "md.analysis"
                      and row["context"].get("replica_index") is not None
                      and str(row["context"]["replica_index"]) != str(replica)}
    keys = {report_key(row) for row in report_choices(observations, category="analysis",
                                                     replica=replica, production_id=run)} & other_replicas
    return [row for row in report_choices(observations, category="analysis") if report_key(row) in keys]


def report_labels(choices):
    labels = {}
    for position, row in enumerate(choices):
        context = row["context"]
        date = str(context.get("source_completed_at") or context.get("source_created_at") or row["created_at"])
        labels[row["id"]] = f"Report {len(choices)-position} · {date[:16].replace('T', ' ')}"
    return labels


def window_label(report):
    window = report.get("analysis_window")
    if isinstance(window, dict):
        start, end = (_finite(window.get(key)) for key in ("start_ns", "end_ns"))
        if start is not None and end is not None and end >= start:
            return f"{start:g}–{end:g} ns"
    return "Window not recorded"


def replica_series(report, linked):
    """Use only the original time axis for each unambiguously identified series."""
    candidates = defaultdict(list)
    rows = report.get("replica_series")
    for row in rows if isinstance(rows, list) else ():
        replica = row.get("replica") if isinstance(row, dict) else None
        if type(replica) is int and replica in linked:
            candidates[replica].append(row)
    series = {}
    for replica, matches in sorted(candidates.items()):
        if len(matches) != 1:
            continue
        row = matches[0]
        if row.get("run_id") and row["run_id"] != linked[replica]["context"]["source_production_run_id"]:
            continue
        series[replica] = row
    return series
