"""Read-side projection of a pipeline's saved graph and worker receipts."""

import hashlib
import json
import math
import re
from graphlib import CycleError, TopologicalSorter
from pathlib import Path

from mn_molecular_design_studio import logical_runs, result_operations, result_views
from mn_molecular_design_studio.pipeline_display import step_labels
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
        if not isinstance(edge, dict) or edge.get("loop_back"):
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
        allocation = attempt.get("allocation") or {}
        detail = batch.get("error") or attempt.get("error") or batch.get("wait_reason") or ""
        if entry["status"] == "unconfirmed":
            last = str(batch.get("status") or "unknown").replace("_", " ")
            detail = f"Last recorded as {last}. No final worker status was available."
        rows.append({
            "number": index, "result_reference": reference if reference != parent_ref else None,
            "status": entry["status"], "output_count": len(trajectories) or batch.get("candidate_count"),
            "input_count": batch.get("unit_count"), "completed_count": batch.get("completed_units"),
            "cpu_cores": allocation.get("cpu_cores"), "gpu_device": allocation.get("gpu_device"),
            "workstation_id": worker.get("node_id") or batch.get("worker") or attempt.get("worker"),
            "workstation_name": worker.get("node_name"),
            "attempt_count": len(attempts), "detail": detail,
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


def saved_input_steps(graph, execution):
    """Identify recorded input steps without opening any data files."""
    states = execution.get("nodes") or {}
    return [node["id"] for node in graph.get("nodes") or []
            if isinstance(node, dict) and isinstance(node.get("id"), str)
            and (node.get("data") or {}).get("kind") == "compound_set_input"
            and ((states.get(node["id"]) or {}).get("output") or {}).get("tile_artifact")]


def saved_input_rows(run_dir, execution, step_id):
    """Read the content-addressed copy in this run, never the live database or a cached sibling."""
    unavailable = "The saved input copy is unavailable for this run."
    state = (execution.get("nodes") or {}).get(step_id) or {}
    artifact = (state.get("output") or {}).get("tile_artifact")
    recorded = artifact.get("path") if isinstance(artifact, dict) else None
    if not isinstance(recorded, str) or not re.fullmatch(r"[a-zA-Z0-9_-]+", step_id):
        raise ValueError(unavailable)
    filename = Path(recorded).name
    if not re.fullmatch(r"[0-9a-f]{64}[.]json", filename):
        raise ValueError(unavailable)
    try:
        root = Path(run_dir).resolve(strict=True)
        expected = root / "artifacts" / "pipeline_inputs" / step_id / filename
        if root / recorded != expected or expected.resolve(strict=True) != expected or not expected.is_file():
            raise ValueError(unavailable)
        with expected.open("rb") as stream:
            data = stream.read(PREVIEW_BYTES + 1)
    except (OSError, RuntimeError) as exc:
        raise ValueError(unavailable) from exc
    if len(data) > PREVIEW_BYTES:
        raise ValueError("This input exceeds the 8 MB preview limit. Download the original JSON from Files.")
    if hashlib.sha256(data).hexdigest() != expected.stem:
        raise ValueError("The saved input copy has changed since submission. Its checksum does not match.")
    invalid = "The saved input copy has an invalid format."
    try:
        payload = json.loads(data)
    except (ValueError, RecursionError) as exc:
        raise ValueError(invalid) from exc
    if not isinstance(payload, dict) or payload.get("record_type") != "compound_set":
        raise ValueError(invalid)
    compounds = payload.get("compounds")
    if not isinstance(compounds, list) or payload.get("compound_count", len(compounds)) != len(compounds):
        raise ValueError(invalid)
    rows, fields = [], set()
    for item in compounds:
        if not isinstance(item, dict) or not isinstance(item.get("properties", {}), dict):
            raise ValueError(invalid)
        row = {"Compound ID": item.get("compound_id"), "Name": item.get("compound_name"), "SMILES": item.get("smiles")}
        for field, value in item.get("properties", {}).items():
            if field == "compound_id" and value == row["Compound ID"]:
                continue
            row[f"Property · {field}"] = json.dumps(value, ensure_ascii=False) if isinstance(value, (list, dict)) else value
        fields.update(row)
        # Sparse JSON can expand to a much larger rectangular table on export.
        if len(fields) * len(compounds) > 500_000 or len(fields) > 500:
            raise ValueError("This input is too large for a table. Download the original JSON from Files.")
        rows.append(row)
    return rows


def candidate_preview(run_dir, execution, step_id, *, include_sources=False):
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
                if include_sources:
                    metadata = candidate.get("raw_metadata")
                    source = metadata.get("pipeline_source_node") if isinstance(metadata, dict) else None
                    rows[-1]["source_node"] = source if isinstance(source, str) else None
    except (OSError, ValueError):
        return {"rows": [], "truncated": False, "error": "The collected candidate file could not be read."}
    return {"rows": rows, "truncated": truncated}


def group_controllers(rows, local_node_id):
    """Attach nested pipeline controllers only by recorded, unambiguous parent IDs.

    Local catalogs can contain a separate visual_pipeline row for the screening
    part of a mixed run. Two launches of the same draft remain independent.
    """
    def identity(row):
        return (row.get("project_id"), row.get("owner_id"), row.get("node_id") or local_node_id)

    records = [dict(row, children=[]) for row in rows]
    by_run = {}
    for index, row in enumerate(records):
        if row.get("run_id"):
            by_run.setdefault((identity(row), row["run_id"]), []).append(index)
    parents = {}
    for index, row in enumerate(records):
        project, owner, node = identity(row)
        parent_id = row.get("parent_run_id") or row.get("campaign_id")
        parent_node = row.get("pipeline_parent_node_id") or row.get("parent_node_id") or node
        candidates = by_run.get(((project, owner, parent_node), parent_id), [])
        if len(candidates) == 1 and index != candidates[0]:
            parents[index] = candidates[0]
    roots = []
    for index, row in enumerate(records):
        root, seen = index, set()
        while root in parents and root not in seen:
            seen.add(root)
            root = parents[root]
        if root == index or root in seen:
            roots.append(row)
        else:
            records[root]["children"].append(row)
    return roots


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
    names = step_labels(graph)
    target_groups = execution.get("target_groups") or []
    labels = {}
    if target_groups:
        from .grouped_dataset_inputs import runtime_node_id

        order = [step for group in target_groups for step in (group.get("step_order") or group["nodes"])]
        labels = {step: (group["id"], label) for group in target_groups for step, label in group["nodes"].items()}
        expanded = {runtime: data for group in target_groups for key, data in nodes.items()
                    if (runtime := runtime_node_id(group["id"], key)) in group["nodes"]}
        nodes.update(expanded)
    summaries = {step["id"]: step for step in logical_runs.pipeline_step_summary(execution, parent, linked)}
    steps = []
    for node in order:
        summary = summaries.get(node) or {}
        state = states.get(node) or {}
        output = state.get("output") or {}
        ensemble_count = sum(len(tile["trajectory_paths"]) for tile in output.get("tile_runs") or []
                             if isinstance(tile, dict) and isinstance(tile.get("trajectory_paths"), list))
        kind = nodes.get(node, {}).get("kind") or state.get("kind") or ""
        kind = kind if isinstance(kind, str) else ""
        operation = result_operations.for_operation(kind)
        count = summary.get("collected_candidate_count")
        target_group, grouped_label = labels.get(node, ("", ""))
        steps.append({
            "id": node, "label": grouped_label or names.get(node) or summary.get("label") or node,
            "status": summary.get("status") or ("not_reached" if parent.get("status") in {
                "cancelled", "canceled", "stopped", "failed", "lost"} else "pending"),
            "ensemble_count": ensemble_count,
            "candidate_count": count,
            "result_label": operation.label if operation else "",
            "review": result_views.operation_review(kind, operation) if operation else None,
            "output_summary": result_operations.output_summary(kind, state, count, ensemble_count),
            "worker_batch_statuses": summary.get("worker_batch_statuses") or {},
            **({"target_group": target_group} if target_group else {}),
        })
    if step_id is None:
        return {"steps": steps, **({"target_groups": target_groups} if target_groups else {})}
    selected = next((step for step in steps if step["id"] == step_id), None)
    if selected is None:
        return {"steps": steps, **({"target_groups": target_groups} if target_groups else {})}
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
