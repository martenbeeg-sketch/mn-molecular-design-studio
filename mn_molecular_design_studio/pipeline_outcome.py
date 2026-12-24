"""Pipeline outcome labels. Never change scheduler state or the run's success flag."""
import json
from pathlib import Path
import re

from .logical_runs import SUCCESS, is_visual_pipeline


WITH_ISSUES = "Completed with issues"
ISSUES = {"failed", "blocked", "cancelled", "canceled", "interrupted", "partial", "lost", "aborted", "error"}


def _affected(steps):
    if not isinstance(steps, dict):
        return False
    for step in steps.values():
        if not isinstance(step, dict):
            continue
        if str(step.get("status")) in ISSUES:
            return True
        batches = step.get("batches")
        if isinstance(batches, list) and any(
                isinstance(batch, dict) and str(batch.get("status")) in ISSUES for batch in batches):
            return True
    return False


def _local_issue(row, root):
    """Bound list reads even for ledgers containing tens of MB of outputs."""
    run_id = row.get("run_id")
    if (row.get("task_group") != "campaign" or not isinstance(run_id, str)
            or run_id in {"", ".", ".."} or Path(run_id).name != run_id):
        return False
    directory = root / "campaign" / run_id
    if str(directory) != row.get("run_dir"):
        return False
    path = directory / "graph_execution.json"
    try:
        if path.resolve() != path or not path.is_file():
            return False
        # The controller writes sorted keys, placing comparison_status first.
        # Only parse a whole document for small legacy ledgers without that key.
        with path.open("rb") as stream:
            prefix = stream.read(256)
            match = re.match(rb'\s*\{\s*"comparison_status"\s*:\s*"([^"]+)"\s*[,}]', prefix)
            if match and match[1] == b"partial":
                return True
            raw = prefix + stream.read(65537 - len(prefix))
        if len(raw) > 65536:
            return False
        execution = json.loads(raw)
        return isinstance(execution, dict) and (
            execution.get("comparison_status") == "partial" or _affected(execution.get("nodes")))
    except (OSError, RuntimeError, TypeError, ValueError):
        return False


def completed_with_issues(row, *, result=None, local_root=None):
    """Use only the final step/batch outcomes, never superseded retry attempts."""
    if row.get("status") not in SUCCESS or not is_visual_pipeline(row):
        return False
    if row.get("pipeline_with_issues") is True:
        return True
    result = result if isinstance(result, dict) else {}
    for metrics in (row.get("metrics"), result.get("metrics")):
        failed = metrics.get("failed_steps") if isinstance(metrics, dict) else None
        if type(failed) is int and failed > 0:
            return True
    outputs = result.get("outputs")
    if isinstance(outputs, dict) and (outputs.get("comparison_status") == "partial"
                                     or _affected(outputs.get("pipeline_nodes"))):
        return True
    return local_root is not None and _local_issue(row, local_root)


def display_status(row, **evidence):
    if completed_with_issues(row, **evidence):
        return WITH_ISSUES
    return str(row.get("status") or "unknown").replace("_", " ").title()
