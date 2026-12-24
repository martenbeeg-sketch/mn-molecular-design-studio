"""Resume a failed, locally owned pipeline from verified terminal receipts."""
from __future__ import annotations

import fcntl
import hashlib
import json
from pathlib import Path

from mn_molecular_design_studio.engine.workflow_engine.core import jobs
from mn_molecular_design_studio.pipeline_display import step_labels


def _version(state):
    return hashlib.sha256(json.dumps(state, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def recovery_plan(graph, state):
    """Describe the exact scope without resolving paths, probing workers or launching jobs."""
    if state.get("status") != "failed" or state.get("graph_id") != graph.get("id"):
        raise ValueError("This run has no failed controller checkpoint.")
    if graph.get("shared_campaign") or state.get("target_groups") or any(
            edge.get("loop_back") for edge in graph.get("edges", [])):
        raise ValueError("Grouped runs, shared campaigns and screening loops need a new run.")
    steps = state.get("nodes") or {}
    names = step_labels(graph)
    labels = {n["id"]: names.get(n["id"], n["id"]) for n in graph.get("nodes", [])}
    if set(steps) != set(labels):
        raise ValueError("The controller did not finish recording all steps.")
    failed, keep, blocked, batches = [], [], [], []
    for key, step in steps.items():
        status = step.get("status")
        if status in {"completed", "cached", "skipped"} and step.get("output") and not step.get("partial"):
            keep.append(key)
        elif status == "blocked" and not step.get("job_run_dir") and not step.get("batches"):
            blocked.append(key)
        elif status == "failed" and not step.get("incremental_groups") and (step.get("batches") or not step.get("output")):
            failed.append(key)
            if step.get("batches"):
                for batch in step["batches"]:
                    if batch.get("status") == "completed":
                        continue
                    if (batch.get("status") != "failed" or batch.get("quarantined") or batch.get("cluster_job_id")
                            or batch.get("objective_stop") or batch.get("completed_units") or batch.get("rows_path")
                            or not batch.get("attempts") or not batch.get("job_run_dir")):
                        raise ValueError("A batch is partial, remote or awaiting reconciliation. Its outputs are protected.")
                    batches.append((key, batch["batch_id"]))
                if not any(node == key for node, _ in batches):
                    raise ValueError("All batches finished. Inspect the collection error before starting a new run.")
            elif not step.get("job_run_dir"):
                raise ValueError("No confirmed failed child job is recorded. Review the step settings before running again.")
        else:
            raise ValueError("A step is active, incomplete or has partial results. A safe resume is unavailable.")
    if not failed or any(e["source"] in failed + blocked and e["target"] in keep for e in graph.get("edges", [])):
        raise ValueError("A completed branch depends on the failed work. Review the results before starting a new run.")
    return {"failed": failed, "keep": keep, "blocked": blocked, "batches": batches,
            "labels": labels, "version": _version(state)}


def _stopped(metadata):
    from mn_molecular_design_studio.candidate_execution import execution_status
    from mn_molecular_design_studio.engine.workflow_engine.core.scheduler import _pid_alive

    if (metadata.get("status") != "failed" or _pid_alive(metadata.get("worker_pid"))
            or execution_status(metadata) != "failed"):
        raise ValueError("The scheduler has not confirmed that the previous attempt stopped.")


def _verify_child(folder, key, path, batch=None):
    child = Path(path).resolve()
    if child.parent.parent != folder.parent.parent or child == folder:
        raise ValueError("The failed child is outside this workstation's job catalog.")
    metadata = jobs.read_json(child / "metadata.json")
    expected = key
    if batch:
        attempt = batch["attempts"][-1]
        if (attempt.get("status") != "failed" or attempt.get("cluster_job_id")
                or Path(attempt.get("run_dir") or "").resolve() != child
                or metadata.get("candidate_batch_id") != batch["batch_id"]):
            raise ValueError("The recorded batch attempt could not be verified.")
        expected = f"{key}_{batch['batch_id']}_a{len(batch['attempts'])-1}"
    if metadata.get("parent_run_id") != folder.name or metadata.get("graph_node_id") != expected:
        raise ValueError("The failed worker does not belong to this step.")
    _stopped(metadata)


def preserved_outputs(state, keep):
    """Recheck retained files both before queuing and in the worker after any queue delay."""
    from mn_molecular_design_studio.cache_provenance import file_digest

    outputs = {}
    for key in keep:
        step = state["nodes"][key]
        output = step["output"]
        manifest = output.get("content_manifest") or {}
        if output.get("candidates_jsonl") and not manifest:
            raise ValueError("A completed collection has no recorded checksums.")
        for path, digest in manifest.items():
            if not Path(path).is_file() or file_digest(Path(path)) != digest:
                raise ValueError("A completed step's saved input or output changed. Start a new run.")
        artifact = (output.get("tile_artifact") or {}).get("path")
        if artifact and not manifest:
            path = Path(artifact)
            if not path.is_file() or file_digest(path) != path.stem:
                raise ValueError("A saved input no longer matches its recorded checksum.")
        outputs[key] = output
    return outputs


def _prepare(folder, state, plan):
    from mn_molecular_design_studio import candidate_execution

    preserved_outputs(state, plan["keep"])
    previous = {}
    for key in plan["failed"]:
        step = state["nodes"][key]
        previous[key] = {field: step[field] for field in ("job_run_dir", "job_code", "error", "status", "started_at")
                         if field in step}
        if step.get("batches"):
            for batch in step["batches"]:
                candidate_execution.read_manifest(batch)
                if batch["status"] == "completed":
                    if not candidate_execution.output_valid(batch):
                        raise ValueError("A completed batch failed its checksum check.")
                    continue
                _verify_child(folder, key, batch["job_run_dir"], batch)
                # Retain all attempts. The controller derives the next submission key from their count.
                for field in ("job_run_dir", "submission_key", "wait_reason", "error", "completed_at"):
                    batch.pop(field, None)
                batch.update(status="retrying")
            step["candidate_progress"] = candidate_execution.progress(step["batches"])
            step.pop("output", None)
            step.pop("partial", None)
        else:
            _verify_child(folder, key, step["job_run_dir"])
            step.pop("started_at", None)
        for field in ("error", "job_run_dir", "job_code", "completed_at"):
            step.pop(field, None)
        step["status"] = "pending"
    for key in plan["blocked"]:
        state["nodes"][key] = {"status": "pending"}
    state.setdefault("recovery_history", []).append({
        "requested_at": jobs.utc_now(), "previous": previous, "kept": plan["keep"], "batches": plan["batches"],
        "version": plan["version"],
    })
    state.pop("comparison_status", None)
    state.update(status="queued", updated_at=jobs.utc_now())


def queue_recovery(folder, owner_id, project_id, version):
    """Re-read under a per-controller lock. A stale browser cannot enqueue another attempt."""
    from mn_molecular_design_studio.cluster.workstation_access import require_local
    from mn_molecular_design_studio.project_lifecycle import require_mutable_project

    folder = Path(folder).resolve()
    if not owner_id or not project_id or folder.parent.name != "campaign":
        raise ValueError("Recovery requires a local pipeline with an owner and project.")
    require_mutable_project(project_id)
    require_local(owner_id)
    with (folder / ".pipeline-recovery.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        metadata = jobs.read_json(folder / "metadata.json")
        request = jobs.read_json(folder / "worker_request.json")
        args = request.get("kwargs") or {}
        if (metadata.get("tool") != "visual_pipeline" or metadata.get("pipeline_parent_run_dir")
                or metadata.get("cluster_job_id") or request.get("kind") != "workflow_call"
                or request.get("module") != "mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline"
                or request.get("function") != "run_graph_pipeline"
                or args.get("owner_id") != owner_id or args.get("project_id") != project_id):
            raise ValueError("Only the original local pipeline controller can resume this run.")
        _stopped(metadata)
        path = folder / "graph_execution.json"
        raw = jobs.read_json_raw(path)
        if _version(raw) != version:
            raise ValueError("Run progress changed. Refresh the run and review the new status.")
        snapshot = jobs.read_json_raw(folder / "graph_snapshot.json")
        if snapshot != args.get("graph"):
            raise ValueError("The saved request has changed. Start a new run.")
        plan = recovery_plan(snapshot, raw)
        state = jobs.read_json(path)
        _prepare(folder, state, plan)
        jobs.write_json(path, state)
        try:
            jobs.resume_job(folder)
        except Exception:
            # Once queued, an ambiguous dispatch must be reconciled, never submitted twice.
            if (jobs.read_json(folder / "metadata.json") == metadata and jobs.read_json(path) == state):
                jobs.write_json(path, raw)
            raise
        return {"status": "accepted", "steps": len(plan["failed"]), "batches": len(plan["batches"])}
