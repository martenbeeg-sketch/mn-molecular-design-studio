"""One discoverable job-control contract for local runs and workstation jobs."""
from __future__ import annotations

from pathlib import Path
from typing import Literal
from urllib.parse import quote, urlencode

from fastapi import APIRouter, Depends, HTTPException, Query, Request, Response
from pydantic import BaseModel, ConfigDict, Field

from mn_molecular_design_studio.candidate_table import CollectionChanged, TableQuery, read_page


class PipelineRecovery(BaseModel):
    model_config = ConfigDict(extra="forbid")
    version: str = Field(pattern=r"^[a-f0-9]{64}$")


class JobAction(BaseModel):
    model_config = ConfigDict(extra="forbid")
    action: Literal["inspect", "artifact", "cancel", "hide", "restore", "retry", "change_gpu", "md_source_options", "pause", "resume"]
    parameters: dict = Field(default_factory=dict)


ACTION_PARAMETERS = {
    "inspect": {}, "artifact": {"path": {"type": "string", "minLength": 1}},
    "cancel": {}, "hide": {}, "restore": {}, "retry": {},
    "change_gpu": {"gpu_id": {"type": "integer", "minimum": 0}},
    "md_source_options": {}, "pause": {}, "resume": {"gpu_device": {"type": "string"}},
}


def install(app, current_user, *, resolve_job, call):
    from mn_molecular_design_studio.cluster import config, service
    from mn_molecular_design_studio.cluster.store import Store, TERMINAL
    from mn_molecular_design_studio.cluster import workstation_access as access
    from mn_molecular_design_studio.engine.workflow_engine.services import local_automation as local
    from mn_molecular_design_studio.engine.workflow_engine.core import jobs
    router = APIRouter(prefix="/api/v1/executions", tags=["job control"])

    def coordinator_request(request, payload=None):
        from mn_molecular_design_studio.cluster import transport
        path = request.url.path + ("?" + request.url.query if request.url.query else "")
        bearer = request.headers.get("authorization", "").removeprefix("Bearer ")
        return call(transport.request, path, payload, token=bearer, method=request.method)

    @app.get("/api/v1/workstations", tags=["job control"])
    def workstations(request: Request, user=Depends(current_user)):
        if config.is_worker():
            from mn_molecular_design_studio.cluster import transport
            token = request.headers.get("authorization", "").removeprefix("Bearer ")
            return call(transport.request, "/api/v1/cluster/nodes", token=token)
        if config.enabled():
            return {"nodes": call(Store().workstation_reports, user["id"]), "local_node": config.identity()}
        from mn_molecular_design_studio.cluster.capabilities import resources
        scheduler_online, snapshot = call(resources)
        node = {"id": config.identity(), "name": config.load()["name"], "availability": "online",
                "snapshot": {"resources": snapshot, "scheduler_online": scheduler_online,
                             "accept_jobs": scheduler_online and config.load()["accept_jobs"]}}
        return {"nodes": [dict(node, activity=access.activity(node))], "local_node": node["id"]}

    @router.get("")
    def list_executions(request: Request, project_id: str | None = None, distributed: bool = True, query: str = "",
                        limit: int = Query(50, ge=1, le=1000), offset: int = Query(0, ge=0),
                        include_hidden: bool = False, user=Depends(current_user)):
        if distributed and config.is_worker():
            return coordinator_request(request)
        if distributed and config.enabled():
            page = call(Store().search, service.user_record(user), project_id=project_id, query=query,
                        limit=limit, offset=offset, include_hidden=include_hidden)
            page["items"] = [{**row, "reference": "cluster:" + row["cluster_job_id"]} for row in page["items"]]
        else:
            from mn_molecular_design_studio.auth import accessible_project_ids
            from mn_molecular_design_studio.job_catalog import search_jobs
            page = call(search_jobs, project_id=project_id, query=query, limit=limit, offset=offset,
                        include_hidden=include_hidden, access_owner_id=user["id"],
                        accessible_project_ids=accessible_project_ids(user), access_admin=user.get("role") == "admin")
            page["items"] = [{**row, "reference": "local:" + row["task_group"] + ":" + row["run_id"]} for row in page["items"]]
        return page

    def resolve(reference, user):
        if reference.startswith("cluster:"):
            if not config.enabled():
                raise HTTPException(503, "Workstation sharing is disabled.")
            store = Store()
            return call(store.job, reference[8:], service.user_record(user)), store
        return resolve_job(reference, user), None

    def actions_for(row, store):
        active = row.get("status") not in TERMINAL | {"completed", "succeeded", "paused", "stopped"}
        if store:
            accepted = bool(row.get("local_reference"))
            enabled = {"inspect": accepted, "artifact": accepted, "md_source_options": accepted,
                       "hide": not row.get("hidden"), "restore": bool(row.get("hidden")),
                       "cancel": active,
                       "retry": row.get("status") == "failed" and not accepted and row.get("error") ==
                           "The workstation's engine images, code, or checkpoints no longer match this submission.",
                       "change_gpu": row.get("status") == "waiting_for_workstation" and not accepted}
        else:
            resumable = (Path(row["run_dir"]) / "worker_request.json").is_file()
            campaign_finalization_recovery = False
            campaign_generation_recovery = False
            if resumable and row.get("status") in {"failed", "completed"}:
                try:
                    from mn_molecular_design_studio.engine.workflow_engine.workflows.distributed_campaign import (
                        can_resume_campaign_finalization,
                        can_resume_rfd4_campaign_generation,
                    )
                    campaign_finalization_recovery = can_resume_campaign_finalization(row["run_dir"])
                    campaign_generation_recovery = can_resume_rfd4_campaign_generation(row["run_dir"])
                except (OSError, RuntimeError, ValueError, KeyError, TypeError):
                    campaign_finalization_recovery = False
                    campaign_generation_recovery = False
            enabled = {"inspect": True, "hide": not row.get("hidden"), "restore": bool(row.get("hidden")),
                       "cancel": active or row.get("status") == "paused", "pause": active and resumable,
                       "resume": row.get("status") in {"paused", "stopped"} and resumable
                       or campaign_finalization_recovery or campaign_generation_recovery}
        return [{"action": name, "enabled": bool(available), "parameters_schema": {
                    "type": "object", "properties": ACTION_PARAMETERS[name], "additionalProperties": False,
                    "required": list(ACTION_PARAMETERS[name]) if name in {"artifact", "change_gpu"} else []},
                 "description": (
                     "Retry workstation acceptance after a compatibility failure; does not rerun a scientific calculation."
                     if name == "retry" else
                    "Resume finalization after campaign generation and accepted-output receipts are terminal."
                    if name == "resume" and row.get("status") == "failed" else
                    "Retry RFD4 batches proven never to have launched and continue within the original design budget."
                    if name == "resume" and campaign_generation_recovery else
                    "Repair missing campaign Results from already collected accepted outputs; no generation attempts will be launched."
                    if name == "resume" and row.get("status") == "completed" else
                    "Resource and job-state eligibility is checked again when requested."
                )}
                for name, available in enabled.items()]

    @router.get("/{reference}")
    def inspect(reference: str, request: Request, user=Depends(current_user)):
        if reference.startswith("cluster:") and config.is_worker():
            return coordinator_request(request)
        row, store = resolve(reference, user)
        details = {"job": row} if store else call(local.inspect_job, row["task_group"] + "/" + row["run_id"], include_hidden=True)
        return {"reference": reference, "distributed": store is not None, **details,
                "actions": actions_for(row, store)}

    @router.get("/{reference}/actions")
    def available_actions(reference: str, request: Request, user=Depends(current_user)):
        if reference.startswith("cluster:") and config.is_worker():
            return coordinator_request(request)
        row, store = resolve(reference, user)
        return {"reference": reference, "items": actions_for(row, store)}

    @router.get("/{reference}/results")
    def results(reference: str, request: Request, user=Depends(current_user)):
        if reference.startswith("cluster:") and config.is_worker():
            return coordinator_request(request)
        row, store = resolve(reference, user)
        if store:
            with store.connect() as db:
                latest = db.execute("SELECT id FROM commands WHERE job_id=? AND kind='inspect' ORDER BY created_at DESC LIMIT 1",
                                    (reference[8:],)).fetchone()
            if not latest:
                return {"reference": reference, "inspection_required": True,
                        "inspection_url": "/api/v1/executions/" + reference + "/results"}
            operation = call(store.command, latest["id"], service.user_record(user))
            return {"reference": reference, "pending": operation["status"] not in {"completed", "failed", "cancelled"},
                    "command": operation, "poll_url": "/api/v1/cluster/commands/" + latest["id"]}
        return {"reference": reference, "pending": False,
                **call(local.job_results, row["task_group"] + "/" + row["run_id"], include_hidden=True)}

    @router.post("/{reference}/results", status_code=202)
    def inspect_results(reference: str, request: Request, user=Depends(current_user)):
        if reference.startswith("cluster:") and config.is_worker():
            return coordinator_request(request, {})
        row, store = resolve(reference, user)
        if not store:
            return results(reference, request, user)
        operation = call(store.action, reference[8:], "inspect", {}, service.user_record(user))
        return {"reference": reference, "pending": True, **operation,
                "poll_url": "/api/v1/cluster/commands/" + operation["command_id"]}

    @router.post("/{reference}/candidate-table")
    def candidate_table(reference: str, query: TableQuery, request: Request, response: Response,
                        user=Depends(current_user)):
        """Query a saved candidate page locally or on the Results-owning workstation."""
        if reference.startswith("cluster:") and config.is_worker():
            result = coordinator_request(request, query.model_dump())
            if result.get("command_id"):
                response.status_code = 202
            return result
        row, store = resolve(reference, user)
        if store and row.get("node_id") != config.identity():
            if row.get("availability") != "online":
                raise HTTPException(503, "The Results-owning workstation is unavailable.")
            operation = call(store.action, reference[8:], "candidate_table", query.model_dump(),
                             service.user_record(user))
            response.status_code = 202
            return {**operation, "poll_url": "/api/v1/cluster/commands/" + operation["command_id"]}
        if store:
            if not row.get("local_reference"):
                raise HTTPException(409, "This job has not recorded local results yet.")
            row = resolve_job(row["local_reference"], user)
        try:
            page = read_page(Path(row["run_dir"]), query)
            export_ref = quote(f"local:{row['task_group']}:{row['run_id']}", safe="")
            return {**page, "export_url": f"/api/v1/jobs/{export_ref}/artifact?" +
                    urlencode({"path": "artifacts/normalized_candidates/candidates.jsonl"})}
        except CollectionChanged as exc:
            raise HTTPException(409, str(exc)) from exc
        except FileNotFoundError as exc:
            raise HTTPException(404, str(exc)) from exc
        except OSError as exc:
            raise HTTPException(503, "The workstation could not read the candidate table.") from exc
        except ValueError as exc:
            raise HTTPException(422, str(exc)) from exc

    @router.post("/{reference}/pipeline-recovery", status_code=202)
    def recover_pipeline(reference: str, payload: PipelineRecovery, user=Depends(current_user)):
        from mn_molecular_design_studio.pipeline_recovery import queue_recovery

        row, store = resolve(reference, user)
        if store or row.get("owner_id") != user["id"] or row.get("task_group") != "campaign":
            raise HTTPException(403, "Recovery is available to the owner on the original workstation.")
        return call(queue_recovery, row["run_dir"], user["id"], row.get("project_id"), payload.version)

    @router.post("/{reference}/actions", status_code=202)
    def action(reference: str, payload: JobAction, request: Request, user=Depends(current_user)):
        if reference.startswith("cluster:") and config.is_worker():
            return coordinator_request(request, payload.model_dump())
        row, store = resolve(reference, user)
        contract = next((a for a in actions_for(row, store) if a["action"] == payload.action), None)
        if not contract or not contract["enabled"]:
            raise HTTPException(409, "This action is unavailable in the job's current state.")
        params = payload.parameters
        schema = contract["parameters_schema"]
        if set(params) - set(schema["properties"]) or set(schema["required"]) - set(params):
            raise HTTPException(422, "Use the parameters from this job's action schema.")
        if payload.action == "change_gpu" and (type(params["gpu_id"]) is not int or params["gpu_id"] < 0):
            raise HTTPException(422, "gpu_id must be a non-negative integer.")
        if payload.action == "artifact" and (not isinstance(params["path"], str) or not params["path"].strip()):
            raise HTTPException(422, "Provide an artifact path from job inspection.")
        if store:
            return call(store.action, reference[8:], payload.action, params, service.user_record(user))
        folder = Path(row["run_dir"])
        canonical = row["task_group"] + "/" + row["run_id"]
        if payload.action == "inspect":
            return call(local.inspect_job, canonical, include_hidden=True)
        if payload.action == "cancel":
            return call(local.cancel_job, canonical)
        if payload.action in {"hide", "restore"}:
            from mn_molecular_design_studio.job_catalog import set_job_hidden
            call(set_job_hidden, row["task_group"], row["run_id"], payload.action == "hide")
        elif payload.action == "pause":
            call(jobs.pause_job, folder, reason="Paused through Studio API")
        elif payload.action == "resume":
            call(access.require_local, user["id"])
            if row.get("owner_id") and row["owner_id"] != user["id"]:
                call(access.require_local, row["owner_id"])
            if "gpu_device" in params and not isinstance(params["gpu_device"], str):
                raise HTTPException(422, "gpu_device must be a string.")
            try:
                from mn_molecular_design_studio.engine.workflow_engine.workflows.distributed_campaign import (
                    can_resume_rfd4_campaign_generation,
                    resume_rfd4_campaign_generation,
                )
                if can_resume_rfd4_campaign_generation(folder):
                    call(resume_rfd4_campaign_generation, folder)
                else:
                    call(jobs.resume_job, folder, **params)
            except (OSError, RuntimeError, ValueError, KeyError, TypeError) as exc:
                raise HTTPException(409, f"Could not safely resume this campaign: {exc}") from exc
        return {"reference": reference, "action": payload.action, "status": "accepted"}

    app.include_router(router)
