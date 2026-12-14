"""Read-side projection of a pipeline's saved graph and worker receipts."""

import json
import math
from graphlib import CycleError, TopologicalSorter
from pathlib import Path

from mn_molecular_design_studio import logical_runs
from mn_molecular_design_studio.engine.workflow_engine.core.candidates import candidates_jsonl_path
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path


PREVIEW_LIMIT = 100
PREVIEW_BYTES = 8 * 1024 * 1024
INLINE_CANDIDATE_BYTES = 4 * 1024 * 1024


def docked_pose_shortlist_path(run_dir):
    """Find a ranked output as soon as the pipeline writes it."""
    from mn_molecular_design_studio.docked_pose_shortlist import SHORTLIST_CSV

    root = Path(run_dir).resolve()
    try:
        path = (root / SHORTLIST_CSV).resolve(strict=True)
        if path.is_relative_to(root) and path.is_file() and path.stat().st_size:
            return path
    except OSError:
        pass
    return None


def has_large_candidate_collection(run_dir):
    try:
        return candidates_jsonl_path(run_dir).stat().st_size >= INLINE_CANDIDATE_BYTES
    except OSError:
        return False


def _ordered_nodes(graph, states):
    nodes = {node["id"]: node.get("data") or {} for node in graph.get("nodes") or []
             if isinstance(node, dict) and isinstance(node.get("id"), str)}
    order = dict.fromkeys([*nodes, *states])
    sorter = TopologicalSorter({node: [] for node in order})
    for edge in graph.get("edges") or []:
        if not isinstance(edge, dict):
            continue
        source, target = edge.get("source"), edge.get("target")
        if source in order and target in order:
            sorter.add(target, source)
    try:
        return list(sorter.static_order()), nodes
    except CycleError:
        return list(order), nodes


def _job_reference(value, parent_ref, run_dir, remote_node):
    if not value or run_dir is None:
        return None
    try:
        if parent_ref.startswith("cluster:"):
            from mn_molecular_design_studio.cluster import config
            if not remote_node:
                return None
            relative = (Path(value.removeprefix("runs:///")) if isinstance(value, str) and value.startswith("runs:///")
                        else Path(value).relative_to(run_dir.parent.parent))
            if len(relative.parts) != 2 or ".." in relative.parts:
                return None
            reference = "cluster:" + config.job_id(remote_node, relative.as_posix())
            return reference if reference != parent_ref else None
        path = resolve_stored_path(value, run_dir=run_dir)
        if path is None:
            return None
        relative = path.resolve().relative_to(run_dir.parent.parent.resolve())
        if len(relative.parts) == 2 and (path / "metadata.json").is_file():
            return relative.as_posix() if relative.as_posix() != parent_ref else None
    except (OSError, ValueError):
        pass
    return None


def _batch_results(batches, parent_ref, run_dir, remote_node):
    rows = []
    for index, entry in enumerate(batches, 1):
        batch, worker = entry["receipt"], entry["worker"]
        attempts = batch.get("attempts") or []
        attempt = attempts[-1] if attempts else {}
        cluster_id = entry["cluster_job_id"]
        reference = f"cluster:{cluster_id}" if cluster_id else _job_reference(
            batch.get("job_run_dir") or attempt.get("run_dir"), parent_ref, run_dir, remote_node,
        )
        trajectories = (batch.get("tile_run") or {}).get("trajectory_paths") or []
        rows.append({
            "number": index, "result_reference": reference if reference != parent_ref else None,
            "status": entry["status"], "output_count": len(trajectories) or batch.get("candidate_count"),
            "input_count": batch.get("unit_count"),
            "workstation_id": worker.get("node_id") or batch.get("worker") or attempt.get("worker"),
            "workstation_name": worker.get("node_name"),
            "attempt_count": len(attempts), "detail": batch.get("error") or attempt.get("error") or batch.get("wait_reason") or "",
        })
    return rows


def _candidate_path(run_dir, state):
    value = (state.get("output") or {}).get("candidates_jsonl")
    if not value or run_dir is None:
        return None
    try:
        path = resolve_stored_path(value, run_dir=run_dir)
        if path is not None and path.resolve().is_relative_to(run_dir.resolve()) and path.is_file():
            return path
    except (OSError, ValueError):
        pass
    return None


def candidate_preview(run_dir, execution, step_id):
    """Read the first collected candidates, with no structure or artifact loading."""
    path = _candidate_path(run_dir, (execution.get("nodes") or {}).get(step_id) or {})
    if path is None:
        return None
    rows = []
    truncated = False
    try:
        with path.open("rb") as stream:
            remaining = PREVIEW_BYTES
            while line := stream.readline(remaining + 1):
                remaining -= len(line)
                if remaining < 0:
                    truncated = True
                    break
                if not line.strip():
                    continue
                candidate = json.loads(line)
                if not isinstance(candidate, dict):
                    continue
                if len(rows) == PREVIEW_LIMIT:
                    truncated = True
                    break
                metrics = candidate.get("metrics")
                measurements = [(key, value) for key, value in metrics.items()
                                if isinstance(value, (int, float)) and
                                (not isinstance(value, float) or math.isfinite(value))] if isinstance(metrics, dict) else []
                rows.append({"candidate_id": candidate.get("candidate_id"), "source_tool": candidate.get("source_tool"),
                             "metrics": dict(measurements[:12])})
    except (OSError, ValueError):
        return {"rows": [], "truncated": False, "error": "The collected candidate file could not be read."}
    return {"rows": rows, "truncated": truncated}


def linked_jobs(runs, parent):
    """Select the jobs of this specific authorized controller, including retries."""
    from mn_molecular_design_studio.cluster import config
    identity = logical_runs.reference({**parent, "node_id": parent.get("node_id") or config.identity()})
    matching = next((run for run in runs if logical_runs.reference(run["root"]) == identity
                     and run["root"].get("owner_id") == parent.get("owner_id")
                     and run["root"].get("project_id") == parent.get("project_id")), None)
    return matching["jobs"] if matching else []


def project_steps(parent_ref, parent, graph, execution, linked=(), *, run_dir=None, step_id=None):
    """Return step summaries and, when selected, the step's linked tool and batch results."""
    states = execution.get("nodes") or {}
    order, nodes = _ordered_nodes(graph, states)
    target_groups = execution.get("target_groups") or []
    labels = {}
    if target_groups:
        order = [step for group in target_groups for step in (group.get("step_order") or group["nodes"])]
        labels = {step: (group["id"], label) for group in target_groups for step, label in group["nodes"].items()}
    summaries = {step["id"]: step for step in logical_runs.pipeline_step_summary(execution, parent, linked)}
    steps = []
    for node in order:
        summary = summaries.get(node) or {}
        output = (states.get(node) or {}).get("output") or {}
        ensemble_count = sum(len(tile.get("trajectory_paths") or []) for tile in output.get("tile_runs") or [])
        target_group, grouped_label = labels.get(node, ("", ""))
        steps.append({
            "id": node, "label": grouped_label or nodes.get(node, {}).get("label") or summary.get("label") or node,
            "status": summary.get("status") or "pending", "ensemble_count": ensemble_count,
            "candidate_count": summary.get("collected_candidate_count"),
            "worker_batch_statuses": summary.get("worker_batch_statuses") or {},
            **({"target_group": target_group} if target_group else {}),
        })
    if step_id is None:
        return {"steps": steps, **({"target_groups": target_groups} if target_groups else {})}
    selected = next((step for step in steps if step["id"] == step_id), None)
    if selected is None:
        return {"steps": steps}
    state = states.get(step_id) or {}
    output = state.get("output") or {}
    remote = parent_ref.startswith("cluster:")
    remote_node = parent.get("node_id") if remote else None
    batches = _batch_results(summaries.get(step_id, {}).get("batches") or [], parent_ref, run_dir, remote_node)
    direct = None
    if not batches:
        direct = _job_reference(
            state.get("job_run_dir") or (output.get("tile_run") or {}).get("run_dir")
            or (output.get("analysis_run") or {}).get("run_dir") or output.get("run_dir"),
            parent_ref, run_dir, remote_node,
        )
        if direct is None:
            recorded = [job for job in linked if job.get("graph_node_id") == step_id
                        and logical_runs.reference(job) != logical_runs.reference(parent)
                        and job.get("owner_id") == parent.get("owner_id")
                        and job.get("project_id") == parent.get("project_id")]
            if len(recorded) == 1:
                direct = logical_runs.source_reference(recorded[0])
    return {"steps": steps, **({"target_groups": target_groups} if target_groups else {}), "step": {
        **selected, "error": state.get("error"), "result_reference": direct, "batches": batches,
        **({"refold_selection": output["refold_selection"]} if output.get("refold_selection") else {}),
        "candidate_preview_available": not remote and _candidate_path(run_dir, state) is not None,
    }}
