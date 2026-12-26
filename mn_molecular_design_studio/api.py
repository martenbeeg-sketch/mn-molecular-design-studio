"""Local REST API for Molecular Design Studio workflows and jobs."""

from __future__ import annotations

import json
import os
import sqlite3
import tempfile
from pathlib import Path
from typing import Annotated, Any, Callable, Literal

from mn_molecular_design_studio.workspace import ensure_studio_workspace, mark_studio_job, validate_project_id

ensure_studio_workspace()

from fastapi import Body, Depends, FastAPI, Header, HTTPException, Query, Response, status
from fastapi.security import HTTPAuthorizationCredentials, HTTPBearer
from pydantic import BaseModel

from mn_molecular_design_studio.auth import (
    accessible_project_ids,
    authenticate,
    change_password,
    create_mcp_pairing,
    development_user,
    is_development_mode,
    redeem_mcp_pairing,
    require_job_access,
    require_project_access,
    resolve_session,
    revoke_mcp_sessions,
    user_input_root,
)
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import (
    is_user_input_path_key as _is_path_input_key,
    is_portable_path,
    resolve_stored_path,
)
from mn_molecular_design_studio.engine.workflow_engine.runtime import reference_root
from mn_molecular_design_studio.job_catalog import (
    job_artifacts,
    job_list_facets,
    path_is_within_accessible_job,
    search_jobs,
)
from mn_molecular_design_studio.engine.workflow_engine.services.local_automation import (
    AutomationError,
    cancel_job,
    inspect_resolved_job,
    job_results,
    load_campaign_request,
    resolve_job,
    submit_design_campaign_request,
)
from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import (
    submit_workflow_request,
    validate_workflow_request,
    workflow_catalog,
    workflow_schema,
)
from mn_molecular_design_studio.release import release_info
from mn_molecular_design_studio import workshop_identity


app = FastAPI(
    title="Molecular Design Studio API",
    version="0.1.0",
    description="Local API for discovering, validating, and submitting molecular design workflows.",
)
_cors_origins = [value.strip() for value in os.environ.get("STUDIO_API_CORS_ORIGINS", "").split(",") if value.strip()]
if _cors_origins:
    from fastapi.middleware.cors import CORSMiddleware
    app.add_middleware(CORSMiddleware, allow_origins=_cors_origins,
                       allow_methods=["GET", "POST", "PUT", "PATCH", "DELETE"],
                       allow_headers=["Authorization", "Content-Type", "Idempotency-Key", "Range"],
                       expose_headers=["Content-Disposition", "Content-Length", "Content-Range", "Accept-Ranges", "X-Studio-Submission-State"])
_bearer = HTTPBearer(auto_error=False)


@app.exception_handler(workshop_identity.Unavailable)
async def workshop_unavailable(request, exc):
    from fastapi.responses import JSONResponse
    return JSONResponse(status_code=503, content={"detail": str(exc)})


@app.middleware("http")
async def refresh_workspace_settings(request, call_next):
    # The Streamlit settings page and API are separate processes. Reload the
    # configured results directory for every request so a saved change applies
    # without restarting the API server.
    ensure_studio_workspace()
    return await call_next(request)


class CancelRequest(BaseModel):
    reason: str = "Cancelled through Molecular Design Studio API"


class LoginRequest(BaseModel):
    username: str
    password: str


class PasswordChangeRequest(BaseModel):
    new_password: str
    current_password: str | None = None


class MCPPairingRequest(BaseModel):
    code: str


def _session_user(credentials: HTTPAuthorizationCredentials | None = Depends(_bearer)) -> dict[str, Any]:
    from mn_molecular_design_studio.cluster import config as cluster_config
    if cluster_config.is_worker():
        user = resolve_session(credentials.credentials if credentials else None)
        if user is None:
            raise HTTPException(status_code=401, detail="Sign in with your coordinator account.")
        return user
    if is_development_mode():
        return development_user()
    if credentials is None or credentials.scheme.casefold() != "bearer":
        raise HTTPException(status_code=status.HTTP_401_UNAUTHORIZED, detail="Sign in is required.")
    user = resolve_session(credentials.credentials)
    if user is None:
        raise HTTPException(status_code=status.HTTP_401_UNAUTHORIZED, detail="Session expired or invalid. Sign in again.")
    return user


def _current_user(user: dict[str, Any] = Depends(_session_user)) -> dict[str, Any]:
    if user.get("must_change_password"):
        raise HTTPException(status_code=403, detail="Change your temporary password before using the API.")
    return user


def _can_administer(user: dict[str, Any]) -> bool:
    return user.get("role") == "admin" and not user.get("mcp_session")


def _admin_user(user: dict[str, Any] = Depends(_current_user)) -> dict[str, Any]:
    if not _can_administer(user):
        raise HTTPException(status_code=status.HTTP_403_FORBIDDEN, detail="Admin access is required.")
    return user


def _require_api_job_access(user: dict[str, Any], row: dict[str, Any]) -> dict[str, Any]:
    from mn_molecular_design_studio.job_catalog import get_job_access_record

    record = get_job_access_record(str(row.get("task_group") or ""), str(row.get("run_id") or ""))
    try:
        require_job_access(user, record)
    except PermissionError as exc:
        # Return the same public response for an unknown and an inaccessible
        # job so references cannot be used to enumerate other users' runs.
        raise HTTPException(status_code=404, detail="Job not found.") from exc
    return record or {}


def _resolve_api_job(reference: str, user: dict[str, Any], *, include_hidden: bool = False) -> dict[str, Any]:
    if reference.startswith("local:"):
        parts = reference.split(":")
        if len(parts) != 3 or not all(parts[1:]):
            raise HTTPException(404, "Job not found.")
        reference = "/".join(parts[1:])
    try:
        row = resolve_job(reference, include_hidden=include_hidden)
    except AutomationError as exc:
        if user.get("role") != "admin":
            if "is ambiguous" in str(exc):
                raise HTTPException(status_code=409, detail="Job reference is ambiguous. Use a full run ID from your accessible jobs.") from exc
            raise HTTPException(status_code=404, detail="Job not found.") from exc
        raise _http_error(exc) from exc
    identity = _require_api_job_access(user, row)
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json_raw
    metadata = read_json_raw(Path(row["run_dir"]) / "metadata.json")
    return {**row, **identity, "hidden": bool(metadata.get("hidden"))}


def _http_error(exc: Exception) -> HTTPException:
    message = str(exc)
    from mn_molecular_design_studio.cluster.transport import ClusterUnavailable
    if isinstance(exc, ClusterUnavailable):
        return HTTPException(status_code=503, detail=message)
    if isinstance(exc, LookupError):
        return HTTPException(status_code=404, detail=message)
    if isinstance(exc, PermissionError):
        return HTTPException(status_code=403, detail=message)
    if isinstance(exc, AutomationError):
        if message.startswith("No job matches"):
            return HTTPException(status_code=404, detail=message)
        if "is ambiguous" in message:
            return HTTPException(status_code=409, detail="Job reference is ambiguous. Use a full run ID from your accessible jobs.")
        return HTTPException(status_code=422, detail=message)
    if isinstance(exc, (OSError, TypeError, ValueError)):
        return HTTPException(status_code=422, detail=message)
    return HTTPException(status_code=500, detail=message)


def _check_local_access(user, payload):
    from mn_molecular_design_studio.cluster import workstation_access as access
    _call(access.require_local, user["id"])
    _call(access.require_workers, payload, user["id"])


def _call(function: Callable[..., Any], *args: Any, **kwargs: Any) -> Any:
    try:
        return function(*args, **kwargs)
    except (AutomationError, OSError, RuntimeError, TypeError, ValueError, LookupError) as exc:
        raise _http_error(exc) from exc


def _with_request_file(
    payload: object,
    operation: Callable[[Path], Any],
    *,
    base_dir: str | None,
) -> Any:
    if not isinstance(payload, dict):
        raise HTTPException(status_code=422, detail="Request body must be a JSON object.")
    directory = Path(base_dir or Path.cwd()).expanduser().resolve()
    if not directory.is_dir():
        raise HTTPException(status_code=422, detail=f"base_dir is not a directory: {directory}")
    request_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            suffix=".json",
            prefix=".mn-molecular-design-studio-",
            dir=directory,
            delete=False,
        ) as request_file:
            json.dump(payload, request_file)
            request_path = Path(request_file.name)
        return _call(operation, request_path)
    except HTTPException:
        raise
    except OSError as exc:
        raise _http_error(exc) from exc
    finally:
        if request_path is not None:
            request_path.unlink(missing_ok=True)


def _request_directory(user: dict[str, Any], base_dir: str | None) -> Path:
    if _can_administer(user) and base_dir:
        directory = Path(base_dir).expanduser().resolve()
    else:
        if base_dir:
            raise HTTPException(status_code=403, detail="Choosing a server-side request directory requires an admin sign-in.")
        directory = user_input_root(str(user["id"])).parent / "requests"
        directory.mkdir(parents=True, exist_ok=True, mode=0o700)
        try:
            directory.chmod(0o700)
        except OSError:
            pass
    if not directory.is_dir():
        raise HTTPException(status_code=422, detail=f"Request directory is not a directory: {directory}")
    return directory.resolve()


def _path_is_within(path: Path, root: Path) -> bool:
    try:
        path.resolve().relative_to(root.expanduser().resolve())
        return True
    except (OSError, ValueError):
        return False


def _validate_user_path_values(value: Any, user: dict[str, Any], request_dir: Path, key: str = "") -> None:
    """Keep restricted workflow inputs inside their uploads or readable data."""
    if _can_administer(user):
        return
    if isinstance(value, dict):
        if key == "json_config":
            # RFdiffusion3 resolves each input by basename against input_files,
            # whose owned filesystem paths are checked separately. A spec's
            # input is a staged resource name, not a path under request_dir.
            for specification in value.values():
                if isinstance(specification, dict):
                    _validate_user_path_values({k: v for k, v in specification.items() if k != "input"}, user, request_dir)
            return
        for child_key, child_value in value.items():
            _validate_user_path_values(child_value, user, request_dir, str(child_key))
        return
    if isinstance(value, list):
        for child_value in value:
            _validate_user_path_values(child_value, user, request_dir, key)
        return
    if not isinstance(value, str) or not _is_path_input_key(key):
        return
    raw = value.strip()
    if not raw:
        return
    # These references are resolved by the cluster catalog/staging layer. They
    # are not local filesystem paths on the submitting workstation, so local
    # path authorization must not try to resolve a foreign run directory.
    if raw.startswith(("cluster://", "cluster-input:///")):
        return
    if key.casefold()=='model_weights':
        from mn_molecular_design_studio.generator_input import RF_MODELS
        if raw in RF_MODELS:return
    path_like = (
        is_portable_path(raw)
        or Path(raw).expanduser().is_absolute()
        or raw.startswith(".")
        or "/" in raw
        or "\\" in raw
        or Path(raw).suffix.casefold() in {".a3m", ".cif", ".csv", ".fa", ".fasta", ".json", ".jsonl", ".mmcif", ".msa", ".pdb", ".posp", ".sdf", ".tsv", ".yaml", ".yml", ".zip"}
        or key.casefold().endswith(("_path", "_file", "_dir", "_directory", "_root", "_folder", "_pdb", "_cif", "_mmcif", "_fasta", "_fa", "_json", "_jsonl", "_csv", "_tsv", "_yaml", "_yml", "_a3m", "_msa", "_posp", "_sdf", "_weights", "_repository", "_table"))
    )
    if not path_like:
        return
    if is_portable_path(raw):
        resolved = resolve_stored_path(raw, must_exist=True)
        if resolved is None:
            raise HTTPException(status_code=422, detail=f"{key} does not resolve to an existing managed file.")
        path = resolved.resolve()
    else:
        path = Path(raw).expanduser()
        if not path.is_absolute():
            path = request_dir / path
        path = path.resolve()
    allowed = (
        _path_is_within(path, user_input_root(str(user["id"])))
        or _path_is_within(path, reference_root())
        or path_is_within_accessible_job(
            path,
            access_owner_id=str(user["id"]),
            accessible_project_ids=accessible_project_ids(user),
        )
    )
    if not allowed:
        raise HTTPException(
            status_code=403,
            detail=f"{key} must refer to a file you uploaded, a shared reference file, or a job you can access.",
        )


def _guard_source_job(payload: dict[str, Any], user: dict[str, Any], *, project_id: str,
                      use_recorded_task_group: bool = False) -> None:
    parameters = payload.get("parameters")
    if isinstance(parameters, list):
        from mn_molecular_design_studio.batching import parameter_items
        for item in _call(parameter_items, parameters):
            _guard_source_job({**payload, "parameters": item}, user, project_id=project_id)
        return
    if payload.get("workflow") in {"sequence.mpnn", "sequence.abmpnn", "analysis.sabr", "sequence.esm_if1", "sequence.caliby", "sequence.boltzgen_inverse", "ligand.md.analysis"} and isinstance(parameters, dict) and parameters.get("source_run_dir"):
        from mn_molecular_design_studio.job_catalog import get_job_access_record
        run_dir = resolve_stored_path(parameters["source_run_dir"], must_exist=True)
        if not run_dir or not run_dir.is_dir():
            raise HTTPException(status_code=422, detail="The selected sequence-design source job is unavailable.")
        row = _resolve_api_job(f"{run_dir.parent.name}/{run_dir.name}", user)
        record = get_job_access_record(str(row.get("task_group") or run_dir.parent.name), run_dir.name)
        if not record or str(record.get("project_id") or "") != project_id:
            raise HTTPException(status_code=422, detail="The sequence-design source job must belong to the selected project.")
    sources = parameters.get("validation_sources") if isinstance(parameters, dict) else None
    if sources is not None:
        if not isinstance(sources, list) or not sources or len(sources) > 128:
            raise HTTPException(status_code=422, detail="Select between 1 and 128 design campaigns.")
        from mn_molecular_design_studio.job_catalog import get_job_access_record
        for source in sources:
            if not isinstance(source, dict):
                raise HTTPException(status_code=422, detail="Each design campaign must specify its run directory and design IDs.")
            run_dir = resolve_stored_path(source.get("source_run_dir"), must_exist=True)
            if not run_dir or not run_dir.is_dir():
                raise HTTPException(status_code=422, detail="A selected design campaign is unavailable.")
            task_group = run_dir.parent.name if use_recorded_task_group else "design"
            from . import selection_inputs
            reference = f"{task_group}/{run_dir.name}"
            row = _resolve_api_job(reference, user, include_hidden=selection_inputs.is_reference(reference))
            if Path(row["run_dir"]).resolve() != run_dir.resolve():
                raise HTTPException(status_code=422, detail="Select a managed design campaign.")
            record = get_job_access_record(task_group, run_dir.name)
            if not record or str(record.get("project_id") or "") != project_id:
                raise HTTPException(status_code=422, detail="Every selected design campaign must belong to the selected project.")
    source_job = payload.get("source_job")
    if source_job is None:
        return
    if not isinstance(source_job, str) or not source_job.strip():
        raise HTTPException(status_code=422, detail="source_job must be a visible job ID or code.")
    from . import selection_inputs
    row = _resolve_api_job(source_job, user, include_hidden=bool(payload.get("run_context")) or
                           selection_inputs.is_reference(source_job))
    from mn_molecular_design_studio.job_catalog import get_job_access_record

    record = get_job_access_record(str(row.get("task_group") or ""), str(row.get("run_id") or ""))
    source_project_id = str(record.get("project_id") or "") if record else ""
    if source_project_id != project_id:
        raise HTTPException(
            status_code=422,
            detail="The selected results job must belong to the same project as this analysis job.",
        )


def _request_payload_and_project(
    payload: dict[str, Any], user: dict[str, Any], *, allow_private_database_source: bool = False,
    allow_authorized_remote_source_project: bool = False,
    credentials: HTTPAuthorizationCredentials | None = None,
) -> tuple[dict[str, Any], str | None]:
    from mn_molecular_design_studio.api_files import resolve_references
    try:
        request_payload = resolve_references(dict(payload), user)
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(404, "Input file not found or inaccessible.") from exc
    requested_project_id = request_payload.pop("project_id", None)
    remote_source_project = False
    try:
        project_id = validate_project_id(requested_project_id)
    except ValueError as exc:
        from mn_molecular_design_studio.project_lifecycle import ProjectUnavailableError
        source_reference = str(request_payload.get("source_job") or "")
        if (not isinstance(exc, ProjectUnavailableError) and allow_authorized_remote_source_project and isinstance(requested_project_id, str)
                and source_reference.startswith("cluster:")):
            # A Results source on a connected workstation can belong to an
            # authorized project that is not provisioned in this workstation's
            # local project catalog. Accept that project ID only after the
            # cluster job resolver independently authorizes the exact source
            # job and confirms that it belongs to the requested project.
            remote_job_id = source_reference.removeprefix("cluster:")
            if not remote_job_id or "/" in remote_job_id or "\\" in remote_job_id:
                raise HTTPException(status_code=404, detail="Project not found.") from exc
            try:
                from mn_molecular_design_studio.cluster.service import lookup_job
                token = credentials.credentials if credentials else (
                    "development-mode" if is_development_mode() else ""
                )
                remote_source = lookup_job("cluster:" + remote_job_id, user, token)
            except Exception as remote_exc:
                raise HTTPException(status_code=404, detail="Project not found.") from remote_exc
            if str(remote_source.get("project_id") or "") != requested_project_id:
                raise HTTPException(status_code=404, detail="Project not found.") from exc
            project_id = requested_project_id
            remote_source_project = True
        elif user.get("role") == "admin":
            raise HTTPException(status_code=422, detail=str(exc)) from exc
        else:
            raise HTTPException(status_code=404, detail="Project not found.") from exc
    has_database_source = isinstance(request_payload.get("database_source"), dict)
    collections = [request_payload.get("interface_clustering_collection"),
                   request_payload.get("foldseek_collection"), request_payload.get("binderscope_collection")]
    private_database_collection = any(
        isinstance(collection, dict)
        and isinstance(collection.get("sources"), list)
        and bool(collection["sources"])
        and all(isinstance(item, dict) and str(item.get("kind") or "").casefold() == "database"
                for item in collection["sources"])
        for collection in collections
    )
    if project_id is None and not (allow_private_database_source and (has_database_source or private_database_collection)):
        raise HTTPException(status_code=422, detail="Select a project before submitting a job.")
    if project_id is not None and not remote_source_project:
        try:
            require_project_access(user, project_id)
        except PermissionError as exc:
            raise HTTPException(status_code=404, detail="Project not found.") from exc
    try:
        from mn_molecular_design_studio.localfold import apply_user_terms_acceptance
        request_payload = apply_user_terms_acceptance(request_payload, user_id=str(user.get("id") or ""))
    except (OSError, ValueError):
        # A saved-terms write failure must not prevent a request whose API body
        # already carries the required explicit acceptance flag.
        pass
    return request_payload, project_id


def _prepare_database_analysis_request(request_payload: dict[str, Any], user: dict[str, Any], project_id: str | None) -> dict[str, Any]:
    """Resolve a stable authorized Database structure into existing workflow inputs."""
    if "binderscope_collection" in request_payload:
        if (request_payload.get("workflow") != "analysis.binderscope" or request_payload.get("source_job")
                or request_payload.get("database_source")):
            raise HTTPException(status_code=422, detail="BinderScope requires one saved collection source, not mixed sources.")
        parameters = request_payload.get("parameters")
        if not isinstance(parameters, dict):
            raise HTTPException(status_code=422, detail="BinderScope requires one parameters object.")
        from mn_molecular_design_studio.complex_analysis_sources import build_saved_structure_collection
        try:
            adapter = build_saved_structure_collection(user, request_payload["binderscope_collection"],
                workflow_id="analysis.binderscope", project_id=project_id)
        except (PermissionError, FileNotFoundError) as exc:
            raise HTTPException(status_code=404, detail="A selected saved design is unavailable or access was denied.") from exc
        except (ValueError, OSError) as exc:
            raise HTTPException(status_code=422, detail=str(exc)) from exc
        updated = dict(request_payload)
        updated.pop("binderscope_collection")
        updated["parameters"] = {**parameters, "source_run_dir": adapter["source_run_dir"],
                                 "candidates_jsonl": adapter["candidates_jsonl"]}
        return updated
    if "database_source" not in request_payload:
        return request_payload
    from mn_molecular_design_studio.complex_analysis_sources import apply_database_analysis_source

    try:
        return apply_database_analysis_source(request_payload, user, project_id)
    except PermissionError as exc:
        raise HTTPException(status_code=404, detail="Database structure is unavailable or access was denied.") from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail="Database structure is unavailable or access was denied.") from exc
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    except OSError as exc:
        raise HTTPException(status_code=422, detail="Database structure could not be staged for analysis.") from exc


def _prepare_interface_clustering_collection_request(
    request_payload: dict[str, Any], user: dict[str, Any], project_id: str | None,
) -> dict[str, Any]:
    """Authorize stable saved-structure selectors and adapt them to QC inputs."""
    selection = request_payload.get("interface_clustering_collection")
    if selection is None:
        return request_payload
    if request_payload.get("workflow") != "analysis.interface_clustering":
        raise HTTPException(status_code=422, detail="Saved structure collections are supported only by Interface Clustering.")
    if request_payload.get("source_job"):
        raise HTTPException(status_code=422, detail="Use either a Results source job or a saved structure collection, not both.")
    parameters = request_payload.get("parameters")
    if not isinstance(parameters, dict):
        raise HTTPException(status_code=422, detail="Interface Clustering requires one parameter object.")
    from mn_molecular_design_studio.complex_analysis_sources import build_interface_clustering_collection

    try:
        adapter = build_interface_clustering_collection(user, selection, project_id=project_id)
    except (PermissionError, FileNotFoundError) as exc:
        raise HTTPException(status_code=404, detail="A selected saved structure is unavailable or access was denied.") from exc
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    except OSError as exc:
        raise HTTPException(status_code=422, detail="The saved structure collection could not be staged for analysis.") from exc
    updated = dict(request_payload)
    updated.pop("interface_clustering_collection", None)
    updated["parameters"] = {
        **parameters,
        "source_run_dir": adapter["source_run_dir"],
        "candidates_jsonl": adapter["candidates_jsonl"],
    }
    return updated


def _prepare_foldseek_collection_request(
    request_payload: dict[str, Any], user: dict[str, Any], project_id: str | None,
) -> dict[str, Any]:
    """Resolve authorized Compare selectors into the registered Foldseek inputs."""
    selection = request_payload.get("foldseek_collection")
    if selection is None:
        return request_payload
    if request_payload.get("workflow") != "analysis.foldseek":
        raise HTTPException(status_code=422, detail="Saved structure collections are supported by Foldseek only.")
    if request_payload.get("source_job"):
        raise HTTPException(status_code=422, detail="Use either a Results source job or a saved structure collection, not both.")
    parameters = request_payload.get("parameters")
    if not isinstance(parameters, dict):
        raise HTTPException(status_code=422, detail="Foldseek requires one parameter object.")
    from mn_molecular_design_studio.complex_analysis_sources import build_foldseek_collection

    try:
        adapter = build_foldseek_collection(user, selection, project_id=project_id)
    except (PermissionError, FileNotFoundError) as exc:
        raise HTTPException(status_code=404, detail="A selected saved structure is unavailable or access was denied.") from exc
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    except OSError as exc:
        raise HTTPException(status_code=422, detail="The Foldseek collection could not be staged for analysis.") from exc
    updated = dict(request_payload)
    updated.pop("foldseek_collection", None)
    updated["parameters"] = {
        **parameters,
        "source_run_dir": adapter["source_run_dir"],
        "candidates_jsonl": adapter["candidates_jsonl"],
    }
    return updated


@app.get("/api/v1/health")
def health() -> dict[str, str]:
    return {"status": "ok", "app": "mn-molecular-design-studio", "api_version": "v1", **release_info()}


@app.post("/api/v1/auth/login")
def login(payload: LoginRequest) -> dict[str, Any]:
    from mn_molecular_design_studio.cluster import config as cluster_config
    if cluster_config.is_worker():
        from mn_molecular_design_studio.cluster import transport
        return _call(transport.request, "/api/v1/auth/login", {"username": payload.username, "password": payload.password}, method="POST")
    if is_development_mode():
        user = development_user()
        return {
            "access_token": "development-mode",
            "token_type": "bearer",
            "expires_at": None,
            "user": {key: user[key] for key in ("id", "username", "display_name", "role", "must_change_password")},
        }
    authenticated = authenticate(payload.username, payload.password)
    if authenticated is None:
        raise HTTPException(status_code=401, detail="Username or password is incorrect, or the account is unavailable.")
    user, token, expires_at = authenticated
    return {
        "access_token": token,
        "token_type": "bearer",
        "expires_at": expires_at,
        "user": {key: user[key] for key in ("id", "username", "display_name", "role", "must_change_password")},
    }


@app.get("/api/v1/auth/me")
def who_am_i(user: dict[str, Any] = Depends(_session_user)) -> dict[str, Any]:
    return {**{key: user[key] for key in ("id", "username", "display_name", "role", "must_change_password")},
            **release_info(), "project_ids": accessible_project_ids(user), "session_expires_at": user.get("session_expires_at"),
            "development_mode": is_development_mode(), "mcp_session": bool(user.get("mcp_session"))}


def _require_pairing_host() -> None:
    from mn_molecular_design_studio.cluster import config as cluster_config
    if is_development_mode() or cluster_config.is_worker():
        raise HTTPException(403, "Pair Codex through your production Studio or coordinator.")


@app.post("/api/v1/auth/mcp/pair", include_in_schema=False)
def issue_codex_pairing(
    response: Response, credentials: HTTPAuthorizationCredentials = Depends(_bearer),
    user: dict[str, Any] = Depends(_current_user),
) -> dict[str, str]:
    _require_pairing_host()
    try:
        code, expires_at = create_mcp_pairing(credentials.credentials)
    except PermissionError as exc:
        raise HTTPException(403, str(exc)) from exc
    response.headers["Cache-Control"] = "no-store"
    return {"code": code, "expires_at": expires_at}


@app.post("/api/v1/auth/mcp/redeem", include_in_schema=False)
def redeem_codex_pairing(payload: MCPPairingRequest, response: Response) -> dict[str, Any]:
    _require_pairing_host()
    authenticated = redeem_mcp_pairing(payload.code)
    if authenticated is None:
        raise HTTPException(401, "This pairing code is invalid, expired or already used.")
    user, token = authenticated
    response.headers["Cache-Control"] = "no-store"
    return {"access_token": token, "token_type": "bearer", "user": {"id": user["id"]}}


@app.post("/api/v1/auth/mcp/disconnect", include_in_schema=False)
def disconnect_codex(
    credentials: HTTPAuthorizationCredentials = Depends(_bearer), user: dict[str, Any] = Depends(_current_user),
) -> dict[str, str]:
    _require_pairing_host()
    try:
        revoke_mcp_sessions(credentials.credentials)
    except PermissionError as exc:
        raise HTTPException(403, str(exc)) from exc
    return {"status": "disconnected"}


@app.post("/api/v1/auth/logout")
def logout(credentials: HTTPAuthorizationCredentials | None = Depends(_bearer), user: dict[str, Any] = Depends(_session_user)) -> dict[str, str]:
    from mn_molecular_design_studio.auth import revoke_session

    revoke_session(credentials.credentials if credentials is not None else None)
    return {"status": "signed_out"}


@app.post("/api/v1/auth/password")
def update_password(
    payload: PasswordChangeRequest,
    credentials: HTTPAuthorizationCredentials | None = Depends(_bearer),
    user: dict[str, Any] = Depends(_session_user),
) -> dict[str, str]:
    if user.get("mcp_session"):
        raise HTTPException(403, "Change your password from your Studio account.")
    try:
        change_password(
            str(user["id"]),
            payload.new_password,
            current_password=payload.current_password,
            forced=bool(user.get("must_change_password")),
            session_token=credentials.credentials if credentials else None,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    return {"status": "password_changed", "message": "All sessions were signed out. Sign in again with the new password."}


@app.get("/api/v1/workflows")
def get_workflows(category: str | None = None, user: dict[str, Any] = Depends(_current_user)) -> list[dict[str, Any]]:
    return _call(workflow_catalog, category=category)


@app.get("/api/v1/workflows/connections")
def get_tool_connections(
    view: Literal["tiles", "workflows", "operations", "connections", "handoffs"] = "tiles",
    query: str = "",
    operation: str = "",
    direction: Literal["both", "incoming", "outgoing"] = "both",
    artifact_type: str = "",
    offset: int = Query(0, ge=0),
    limit: int = Query(25, ge=1, le=100),
    port: str = "",
    user: dict[str, Any] = Depends(_current_user),
) -> dict[str, Any]:
    """Browse tool modes, workflow inputs, canvas ports and artifact handoffs."""
    from mn_molecular_design_studio.tool_connections import connection_catalog

    return connection_catalog(view=view, query=query, operation=operation, direction=direction,
                              artifact_type=artifact_type, offset=offset, limit=limit, port=port)


@app.get("/api/v1/workflows/{workflow_id}/schema")
def get_workflow_schema(workflow_id: str, user: dict[str, Any] = Depends(_current_user)) -> dict[str, Any]:
    return _call(workflow_schema, workflow_id)


@app.post("/api/v1/workflows/validate")
def validate_workflow(
    payload: dict[str, Any] = Body(...),
    base_dir: str | None = Query(default=None, description="Directory used to resolve relative input paths."),
    user: dict[str, Any] = Depends(_current_user),
    credentials: HTTPAuthorizationCredentials | None = Depends(_bearer),
) -> dict[str, Any]:
    request_payload, project_id = _request_payload_and_project(
        payload, user, allow_private_database_source=True, allow_authorized_remote_source_project=True,
        credentials=credentials,
    )
    is_database_source = isinstance(request_payload.get("database_source"), dict)
    is_interface_collection = isinstance(request_payload.get("interface_clustering_collection"), dict)
    is_foldseek_collection = isinstance(request_payload.get("foldseek_collection"), dict)
    is_binderscope_collection = isinstance(request_payload.get("binderscope_collection"), dict)
    if is_binderscope_collection:
        from mn_molecular_design_studio.binderscope_submission import validate_submission
        return _call(validate_submission, request_payload, user, project_id)
    request_payload = _prepare_database_analysis_request(request_payload, user, project_id)
    request_payload = _prepare_interface_clustering_collection_request(request_payload, user, project_id)
    request_payload = _prepare_foldseek_collection_request(request_payload, user, project_id)
    if str(request_payload.get("source_job") or "").startswith("run:"):
        from mn_molecular_design_studio import logical_runs, run_operations
        token = credentials.credentials if credentials else "development-mode" if is_development_mode() else ""
        run, output, sources, excluded = _call(run_operations.prepare, request_payload,
            logical_runs.catalog(user, project_id=project_id, token=token))
        children = _call(run_operations.requests, dict(request_payload, project_id=project_id), sources)
        validations = [validate_workflow(child, base_dir=base_dir, user=user, credentials=credentials) for child in children]
        return {"valid": all(item.get("valid") for item in validations), "run_id": run["id"],
                "source_output": output["reference"], "source_count": len(sources), "excluded_sources": excluded,
                "validation_scope": "all_selected_sources", "sources": validations}
    request_dir = _request_directory(user, base_dir)
    _validate_user_path_values(request_payload, user, request_dir)
    saved_collection = is_interface_collection or is_foldseek_collection or is_binderscope_collection
    from mn_molecular_design_studio.md_repetition import tile_submission
    repeated_md = _call(tile_submission, request_payload, project_id, request_dir)
    if repeated_md is not None:
        return validate_pipeline(repeated_md, user, credentials)
    remote = None if is_database_source or saved_collection else _cluster_submission(request_payload, project_id, user, request_dir, credentials, validate_only=True)
    if remote is not None:
        return remote
    if is_database_source or saved_collection:
        # Database structure bundles are local to the owning Studio instance.
        # Validate against the ordinary workflow schema after stripping the
        # UI's placement envelope, just as submission does below.
        request_payload.pop("execution", None)
    _guard_source_job(request_payload, user, project_id=project_id)
    return _with_request_file(request_payload, validate_workflow_request, base_dir=str(request_dir))


@app.post("/api/v1/workflows/placement-options")
def workflow_placement_options(
    payload: dict[str, Any] = Body(...),
    base_dir: str | None = Query(default=None, description="Directory used to resolve relative input paths."),
    user: dict[str, Any] = Depends(_current_user),
    credentials: HTTPAuthorizationCredentials | None = Depends(_bearer),
) -> dict[str, Any]:
    request_payload, project_id = _request_payload_and_project(payload, user, allow_private_database_source=True)
    is_database_source = isinstance(request_payload.get("database_source"), dict)
    is_interface_collection = isinstance(request_payload.get("interface_clustering_collection"), dict)
    is_foldseek_collection = isinstance(request_payload.get("foldseek_collection"), dict)
    is_binderscope_collection = isinstance(request_payload.get("binderscope_collection"), dict)
    if is_binderscope_collection:
        from mn_molecular_design_studio.binderscope_submission import validate_submission
        _call(validate_submission, request_payload, user, project_id)
        return {"placement": "local", "candidates": []}
    request_payload = _prepare_database_analysis_request(request_payload, user, project_id)
    request_payload = _prepare_interface_clustering_collection_request(request_payload, user, project_id)
    request_payload = _prepare_foldseek_collection_request(request_payload, user, project_id)
    request_dir = _request_directory(user, base_dir)
    _validate_user_path_values(request_payload, user, request_dir)
    if is_database_source or is_interface_collection or is_foldseek_collection or is_binderscope_collection:
        return {"placement": "local", "candidates": []}
    from mn_molecular_design_studio.cluster.service import placement_options_from_api
    token = credentials.credentials if credentials else "development-mode" if is_development_mode() else ""
    return _call(
        placement_options_from_api, dict(request_payload, project_id=project_id), user,
        request_dir=request_dir, token=token,
        authorize_path=lambda path: _validate_user_path_values(str(path), user, request_dir, "input_path"),
    )


@app.post("/api/v1/workflows", status_code=202)
def submit_workflow(
    payload: dict[str, Any] = Body(...),
    base_dir: str | None = Query(default=None, description="Directory used to resolve relative input paths."),
    user: dict[str, Any] = Depends(_current_user),
    credentials: HTTPAuthorizationCredentials | None = Depends(_bearer),
    idempotency_key: Annotated[str | None, Header(alias="Idempotency-Key")] = None,
) -> dict[str, Any]:
    request_payload, project_id = _request_payload_and_project(
        payload, user, allow_private_database_source=True, allow_authorized_remote_source_project=True,
        credentials=credentials,
    )
    is_database_source = isinstance(request_payload.get("database_source"), dict)
    is_interface_collection = isinstance(request_payload.get("interface_clustering_collection"), dict)
    is_foldseek_collection = isinstance(request_payload.get("foldseek_collection"), dict)
    is_binderscope_collection = isinstance(request_payload.get("binderscope_collection"), dict)
    if is_binderscope_collection:
        _check_local_access(user, request_payload)
        from mn_molecular_design_studio.binderscope_submission import queue_submission
        return _submit_once(request_payload, project_id, user, "workflow", idempotency_key,
                            lambda: _call(queue_submission, request_payload, user, project_id))
    request_payload = _prepare_database_analysis_request(request_payload, user, project_id)
    request_payload = _prepare_interface_clustering_collection_request(request_payload, user, project_id)
    request_payload = _prepare_foldseek_collection_request(request_payload, user, project_id)
    if str(request_payload.get("source_job") or "").startswith("run:"):
        from mn_molecular_design_studio import logical_runs, run_operations
        token = credentials.credentials if credentials else "development-mode" if is_development_mode() else ""
        def dispatch(child):
            return _dispatch_run_child(child, base_dir=base_dir, user=user, credentials=credentials, token=token)
        return _submit_once(request_payload, project_id, user, "run-operation", idempotency_key, lambda: _call(
            run_operations.submit, dict(request_payload, project_id=project_id),
            logical_runs.catalog(user, project_id=project_id, token=token), owner_id=str(user["id"]),
            validate=lambda child: validate_workflow(child, base_dir=base_dir, user=user, credentials=credentials),
            dispatch=dispatch, idempotency_key=idempotency_key or (request_payload.get("execution") or {}).get("idempotency_key")))
    request_dir = _request_directory(user, base_dir)
    _validate_user_path_values(request_payload, user, request_dir)
    from mn_molecular_design_studio.md_repetition import tile_submission
    repeated_md = _call(tile_submission, request_payload, project_id, request_dir)
    if repeated_md is not None:
        return run_visual_pipeline(repeated_md, user, credentials, idempotency_key)
    def perform():
        # Database structure bundles are staged on the owning Studio instance.
        # They use the normal local workflow queue; remote placement would
        # either lose that authorized path or require staging it as a Results
        # prediction artifact, which this source contract explicitly avoids.
        saved_collection = is_interface_collection or is_foldseek_collection or is_binderscope_collection
        remote = None if is_database_source or saved_collection else _cluster_submission(request_payload, project_id, user, request_dir, credentials)
        if remote is not None:
            return remote
        _check_local_access(user, request_payload)
        if is_database_source or saved_collection:
            # The existing scheduler request schema does not include the UI's
            # placement/idempotency envelope. _submit_once has already
            # consumed the idempotency key before this operation runs.
            request_payload.pop("execution", None)
        _guard_source_job(request_payload, user, project_id=project_id)
        # Durable ownership tags must exist before a queued controller can
        # start. Distributed child submissions can race the post-submit
        # project marker written below, so they read these tags from metadata.
        from mn_molecular_design_studio.engine.workflow_engine.core.jobs import submission_tags
        with submission_tags(
            studio_owner_id=str(user["id"]), studio_project_id=project_id or "",
            studio_development_mode=is_development_mode(),
        ):
            result = _with_request_file(request_payload, submit_workflow_request, base_dir=str(request_dir))
        return mark_studio_job(
            result, project_id=project_id if project_id is not None else None,
            owner_id=str(user["id"]), allow_private_source=project_id is None,
        )
    operation = perform
    if is_database_source:
        from mn_molecular_design_studio.scientific_admission import submit_database_assessment
        def validate_assessment():
            _guard_source_job(request_payload, user, project_id=project_id)
            _with_request_file({key: value for key, value in request_payload.items() if key != "execution"},
                               validate_workflow_request, base_dir=str(request_dir))
        operation = lambda: submit_database_assessment(user, project_id, request_payload, perform, validate=validate_assessment)
    return _submit_once(request_payload, project_id, user, "workflow", idempotency_key, operation)


@app.get("/api/v1/runs")
def get_runs(project_id: str | None = None, user: dict[str, Any] = Depends(_current_user),
             credentials: HTTPAuthorizationCredentials | None = Depends(_bearer)):
    from mn_molecular_design_studio import logical_runs
    if project_id:
        _call(require_project_access, user, project_id)
    token = credentials.credentials if credentials else "development-mode" if is_development_mode() else ""
    items = _call(logical_runs.catalog, user, project_id=project_id, token=token)
    return {"items": [logical_runs.public(run) for run in items], "total": len(items)}


def _authorized_run_output(reference, project_id, user, credentials):
    from mn_molecular_design_studio import logical_runs
    _call(require_project_access, user, project_id)
    token = credentials.credentials if credentials else "development-mode" if is_development_mode() else ""
    catalog = _call(logical_runs.catalog, user, project_id=project_id, token=token)
    run, output = _call(logical_runs.resolve, reference, catalog)
    return run, output, token


@app.get("/api/v1/runs/{reference}")
def get_run(reference: str, project_id: str, user: dict[str, Any] = Depends(_current_user),
            credentials: HTTPAuthorizationCredentials | None = Depends(_bearer)):
    from mn_molecular_design_studio import logical_runs
    run, output, _ = _authorized_run_output(reference, project_id, user, credentials)
    return {**logical_runs.public(run), "selected_output": output["reference"],
            "execution_jobs": run["jobs"], "source_jobs": output["sources"]}


@app.get("/api/v1/runs/{reference}/results")
def get_run_results(reference: str, project_id: str, export: str | None = None,
                    user: dict[str, Any] = Depends(_current_user),
                    credentials: HTTPAuthorizationCredentials | None = Depends(_bearer)):
    from mn_molecular_design_studio import run_results
    run, output, token = _authorized_run_output(reference, project_id, user, credentials)
    result = _call(run_results.collect, run, output, user, token=token)
    if export is None:
        from urllib.parse import quote, urlencode
        result["inspection_url"] = f"/api/v1/runs/{quote(reference, safe=':')}/results?" + urlencode({"project_id": project_id})
        return result
    if export not in {"jsonl", "csv"}:
        raise HTTPException(422, "Choose csv or jsonl export.")
    if not result["complete"]:
        raise HTTPException(409, "Some source results are pending or unavailable. Request inspection and wait for a complete result before exporting.")
    from fastapi.responses import Response
    if export == "jsonl":
        content = "".join(json.dumps(row, sort_keys=True) + "\n" for row in result["candidates"])
        media = "application/x-ndjson"
    else:
        import pandas as pd
        rows = [{**{key: row.get(key) for key in ("run_candidate_id", "candidate_id", "source_job", "source_node_id", "source_tool", "stage", "binder_sequence")},
                 **{"metric." + key: value for key, value in row.get("metrics", {}).items()}} for row in result["candidates"]]
        content = pd.DataFrame(rows).to_csv(index=False)
        media = "text/csv"
    return Response(content, media_type=media, headers={"Content-Disposition": f'attachment; filename="run-results.{export}"'})


@app.post("/api/v1/runs/{reference}/results", status_code=202)
def inspect_run_results(reference: str, project_id: str, user: dict[str, Any] = Depends(_current_user),
                        credentials: HTTPAuthorizationCredentials | None = Depends(_bearer)):
    from mn_molecular_design_studio import run_results
    run, output, token = _authorized_run_output(reference, project_id, user, credentials)
    return _call(run_results.collect, run, output, user, token=token, refresh=True, retry_failed=True)


@app.post("/api/v1/run-operations/{operation_id}/retry", status_code=202)
def retry_run_operation(operation_id: str, user: dict[str, Any] = Depends(_current_user),
                        credentials: HTTPAuthorizationCredentials | None = Depends(_bearer)):
    import re
    from mn_molecular_design_studio import logical_runs, run_operations
    from mn_molecular_design_studio.workspace import _studio_home
    if not re.fullmatch(r"op-[a-f0-9]{24}", operation_id):
        raise HTTPException(404, "Run operation not found.")
    path = _studio_home() / "run_operations" / (operation_id + ".json")
    if not path.is_file():
        raise HTTPException(404, "Run operation not found.")
    state = json.loads(path.read_text())
    if state["owner_id"] != user["id"]:
        raise HTTPException(404, "Run operation not found.")
    _call(require_project_access, user, state["project_id"])
    token = credentials.credentials if credentials else "development-mode" if is_development_mode() else ""
    def dispatch(child):
        return _dispatch_run_child(child, base_dir=None, user=user, credentials=credentials, token=token)
    return _call(run_operations.submit, state["payload"], logical_runs.catalog(user, project_id=state["project_id"], token=token),
        owner_id=str(user["id"]), validate=lambda child: validate_workflow(child, base_dir=None, user=user, credentials=credentials),
        dispatch=dispatch, idempotency_key=state["idempotency_key"])



def _dispatch_run_child(child, *, base_dir, user, credentials, token):
    child = dict(child)
    if str(child.get("source_job") or "").startswith("cluster:"):
        # Organizer receipts link outputs on older workers too. Source files
        # are read on their owner through the existing native workflow API.
        child.pop("run_context", None)
        from mn_molecular_design_studio.cluster.service import lookup_job
        from mn_molecular_design_studio.cluster import config
        source = lookup_job(child["source_job"], user, token)
        if source.get("hidden"):
            uri = config.artifact_uri(source["node_id"], source["task_group"], source["run_id"])
            source_paths = {"source_run_dir": uri, "candidates_jsonl": uri + "/artifacts/normalized_candidates/candidates.jsonl"}
            if child.get("workflow") == "campaign.validation_sequence":
                source_paths = {"initial_source": {"run_dir": uri, "candidates_jsonl": source_paths["candidates_jsonl"],
                                "run_id": source["run_id"], "task_group": source["task_group"], "tool": source.get("tool")}}
            child["parameters"] = {**child["parameters"], **source_paths}
            child.pop("source_job")
    return submit_workflow(child, base_dir=base_dir, user=user, credentials=credentials,
                           idempotency_key=child["execution"]["idempotency_key"])


def _submit_once(payload, project_id, user, kind, header_key, operation, *, dispatch_aware=False):
    from mn_molecular_design_studio.api_idempotency import Conflict, Rejected, submit_once
    execution = payload.get("execution") or {}
    if not isinstance(execution, dict):
        raise HTTPException(422, "execution must be an object.")
    execution_key = execution.get("idempotency_key")
    if header_key and execution_key and header_key != execution_key:
        raise HTTPException(422, "Header and execution idempotency keys must match.")
    try:
        from mn_molecular_design_studio.cluster.replication import locked
        from mn_molecular_design_studio.workspace import load_organization
        def guarded_operation():
            with locked():
                dispatched = False

                def on_dispatch():
                    nonlocal dispatched
                    dispatched = True

                try:
                    if project_id and any(row.get("id") == project_id for row in load_organization().get("projects", [])):
                        _call(validate_project_id, project_id)
                    if dispatch_aware:
                        return operation(on_dispatch)
                    on_dispatch()
                    return operation()
                except HTTPException as exc:
                    if dispatched:
                        raise
                    headers = {**(exc.headers or {}), "X-Studio-Submission-State": "rejected"}
                    raise Rejected(exc.status_code, exc.detail, headers) from exc
        return submit_once(user, kind, header_key or execution_key,
                           {"project_id": project_id, **payload}, guarded_operation)
    except Conflict as exc:
        raise HTTPException(409, str(exc)) from exc
    except Rejected as exc:
        raise HTTPException(**exc.response) from exc
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc
    except (sqlite3.Error, OSError, RuntimeError) as exc:
        raise HTTPException(503, "Submission state is unavailable; inspect the existing request before retrying.") from exc

def _cluster_submission(payload, project_id, user, request_dir, credentials, *, kind="workflow", validate_only=False, on_dispatch=None):
    from mn_molecular_design_studio.cluster.service import submit_from_api
    if kind == "pipeline" and "graph" in payload:
        from mn_molecular_design_studio.cluster.workstation_access import automatic_graph
        payload["graph"] = automatic_graph(payload["graph"])
    token = credentials.credentials if credentials else "development-mode" if is_development_mode() else ""
    response = _call(submit_from_api, dict(payload, project_id=project_id), user, request_dir=request_dir,
                     token=token, kind=kind, validate_only=validate_only, on_dispatch=on_dispatch,
                     authorize_path=lambda path: _validate_user_path_values(str(path), user, request_dir, "input_path"))
    payload.pop("execution", None)
    return response


@app.post("/api/v1/campaigns/validate")
def validate_campaign(
    payload: dict[str, Any] = Body(...),
    base_dir: str | None = Query(default=None, description="Directory used to resolve relative input paths."),
    user: dict[str, Any] = Depends(_current_user),
) -> dict[str, Any]:
    request_payload, _ = _request_payload_and_project(payload, user)
    request_dir = _request_directory(user, base_dir)
    _validate_user_path_values(request_payload, user, request_dir)
    return _with_request_file(request_payload, load_campaign_request, base_dir=str(request_dir))


@app.post("/api/v1/campaigns", status_code=202)
def submit_campaign(
    payload: dict[str, Any] = Body(...),
    base_dir: str | None = Query(default=None, description="Directory used to resolve relative input paths."),
    user: dict[str, Any] = Depends(_current_user),
    idempotency_key: Annotated[str | None, Header(alias="Idempotency-Key")] = None,
) -> dict[str, Any]:
    request_payload, project_id = _request_payload_and_project(payload, user)
    request_dir = _request_directory(user, base_dir)
    _validate_user_path_values(request_payload, user, request_dir)
    def perform():
        _check_local_access(user, request_payload)
        result = _with_request_file(request_payload, submit_design_campaign_request, base_dir=str(request_dir))
        return mark_studio_job(result, project_id=project_id, owner_id=str(user["id"]))
    return _submit_once(request_payload, project_id, user, "campaign", idempotency_key, perform)


def _pipeline_payload(payload: dict, user: dict, *, runnable=False):
    import re
    from mn_molecular_design_studio.pipeline_graph import clean_graph, execution_options, migrate_template_graph, validate_graph
    from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import (
        source_designs, source_generations, source_molecule_selection, source_project_designs,
    )

    request, project_id = _request_payload_and_project(payload, user)
    if set(request) - {"graph", "version", "reuse_completed", "gpu_device"}:
        raise HTTPException(status_code=422, detail="Unsupported pipeline request fields.")
    if runnable:
        _call(execution_options, request)
    raw_graph = request.get("graph")
    if runnable and isinstance(raw_graph, dict):
        raw_graph = _call(migrate_template_graph, raw_graph)
    graph = _call(clean_graph, raw_graph)
    _validate_user_path_values(graph, user, _request_directory(user, None))
    for node in graph["nodes"]:
        if runnable and node["data"]["kind"] == "molecule_source" and node["data"]["params"].get("grouped_inputs"):
            from mn_molecular_design_studio.grouped_dataset_inputs import resolve_groups
            from mn_molecular_design_studio.molecular_database import MolecularDatabase

            _call(resolve_groups, MolecularDatabase(), user, node["data"]["params"]["grouped_inputs"])
        if node["data"]["kind"] == "docked_pose_source":
            from mn_molecular_design_studio import screening_stages
            from mn_molecular_design_studio.docked_pose_shortlist import prepare_sources, source_info

            params = node["data"]["params"]
            if params["pose_input"] != screening_stages.SCORES:
                if runnable or params["source_job"]:
                    _call(screening_stages.resolve_stage, params, user, project_id)
                continue
            connected = any(e["target"] == node["id"] and e.get("targetHandle") == "screen"
                            for e in graph["edges"])
            if runnable and not connected:
                _call(prepare_sources, params, user, project_id)
            elif not connected:
                for rule in params.get("docking_sources", []):
                    _call(source_info, rule["source_job"], user, project_id)
        if node["data"]["kind"] == "run_source":
            params = node["data"]["params"]
            reference = params.get("run_reference")
            if reference:
                if runnable and params.get("selected_docking_poses") is not None:
                    from mn_molecular_design_studio.run_graph import load_source

                    _call(load_source, reference, owner_id=str(user["id"]), project_id=project_id,
                          selected_docking_poses=params["selected_docking_poses"], allow_development=is_development_mode())
                else:
                    from mn_molecular_design_studio import logical_runs

                    _call(logical_runs.resolve, reference, logical_runs.catalog(user, project_id=project_id))
        if node["data"].get("retained_run_dir") and node["data"].get("enabled", True):
            from mn_molecular_design_studio.candidate_pipeline import retained_source
            retained_path = resolve_stored_path(node["data"]["retained_run_dir"], must_exist=True)
            if retained_path is None:
                raise HTTPException(status_code=422, detail="Retained evidence is unavailable.")
            source_reference = f"{retained_path.parent.name}/{retained_path.name}"
            _guard_source_job({"source_job": source_reference}, user, project_id=project_id)
            source_job = _resolve_api_job(source_reference, user)
            if Path(source_job["run_dir"]).resolve() != retained_path.resolve():
                raise HTTPException(status_code=422, detail="Choose the exact managed retained run.")
            _call(retained_source, node, project_id)
        if node["data"]["kind"] in {"design_source","generation_source","backbone_source","molecule_source","project_design_source"} and node["data"]["params"].get("source_run_dir"):
            params = node["data"]["params"]
            kind=node['data']['kind']
            complex_results = kind == "project_design_source" and params.get("source_scope") == "complex_results"
            _guard_source_job({"parameters": {"validation_sources": [{"source_run_dir": params["source_run_dir"]}]}},
                              user, project_id=project_id,
                              use_recorded_task_group=kind == "molecule_source" or complex_results)
            loader=(source_molecule_selection if kind == 'molecule_source' else source_project_designs if kind == 'project_design_source' else source_generations if kind in {'generation_source','backbone_source'} else source_designs)
            extra={'stage':'generation.backbone' if kind=='backbone_source' else 'generation.backbone_sequence'} if kind in {'generation_source','backbone_source'} else {}
            if complex_results:
                extra["include_complex_results"] = True
            _call(loader, params["source_run_dir"], project_id, params.get("selected_candidate_ids"),**extra)
    if runnable:
        plan = _call(validate_graph, graph, require_inputs=True)
        graph = plan["graph"]
        from mn_molecular_design_studio.candidate_pipeline import preflight
        from mn_molecular_design_studio.grouped_dataset_inputs import graph_inputs

        grouped = graph_inputs(graph)
        grouped_target = grouped[1]["id"] if grouped else None
        if not grouped:
            _call(preflight, graph, plan, project_id)
        from mn_molecular_design_studio.rfdiffusion3_input import inventory
        for node in graph["nodes"]:
            if node["data"].get("enabled") is False:
                continue
            if node["data"]["kind"] == "md_source":
                from mn_molecular_design_studio.md_pipeline import validate_source_selections
                _call(validate_source_selections, node["data"]["params"], owner_id=str(user["id"]), project_id=project_id)
            if node["data"]["kind"] == "tile_affinity_nesso":
                from mn_molecular_design_studio.engine.workflow_engine.workflows.ligand_tools import require_nesso_references

                _call(require_nesso_references)
            if node["data"]["kind"] != "target" or node["id"] == grouped_target:
                continue
            params = node["data"]["params"]
            target_path = resolve_stored_path(params["target_pdb"], must_exist=True)
            if target_path is None or not target_path.is_file():
                raise HTTPException(status_code=422, detail="The target structure is unavailable.")
            available = _call(inventory, target_path)["chains"]
            chains = [c for c in re.split(r"[,;\s]+", params["target_chains"]) if c]
            if not chains or not set(chains).issubset(available):
                raise HTTPException(status_code=422, detail="Select existing chains from the target structure.")
        from mn_molecular_design_studio.binder_pipeline import (
            apply_step_interface, effective_interface_constraints, native_interface_parameters, step_interface_overrides,
        )
        from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
        from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import node_request
        from mn_molecular_design_studio.pipeline_molecule_inputs import molecular_task, sequence_collection, structure_collection
        from mn_molecular_design_studio.pipeline_tile_workflows import TILES
        nodes = {n["id"]: n for n in graph["nodes"]}
        target_contexts, known_inputs, molecular_tasks = {}, {}, {}
        for node_id in plan["order"]:
            current = nodes[node_id]
            current_kind = current["data"]["kind"]
            current_params = current["data"]["params"]
            parents = plan["incoming"][node_id]
            target = dict(target_contexts.get(parents[0], {})) if len(parents) == 1 else {}
            if current_kind == "target":
                target = {
                    "target_pdb": current_params.get("target_pdb", ""),
                    "target_chains": [c for c in re.split(r"[,;\s]+", current_params.get("target_chains", "")) if c],
                    "hotspots": current_params.get("hotspots", ""),
                    "coldspots": current_params.get("coldspots", ""),
                }
                if current_params.get("target_input") == "idr":
                    target["target_sequence"] = current_params["target_sequence"]
            elif current_kind == "binder_context":
                target.update(effective_interface_constraints(current_params, target))
            target_contexts[node_id] = target
            if current["data"].get("enabled") is False:
                continue
            if current_kind in {"target", "binder_context"} and node_id != grouped_target and target.get("target_pdb"):
                known_inputs[node_id] = {"target": target}
            elif current_kind == "compound_set_input":
                known_inputs[node_id] = {"tile_artifact": {"path": current_params["compound_set_file"]}}
            elif current_kind == "sequence_set_input":
                known_inputs[node_id] = {"sequence_set": _call(sequence_collection, current_params["sequences"])}
            elif current_kind == "structure_set_input":
                paths = _call(structure_collection, current_params["structure_paths"], require_files=True)
                known_inputs[node_id] = {"structure_paths": paths}
            elif current_kind == "cofold_input":
                links = plan["incoming_edges"][node_id]
                if all(edge["source"] in known_inputs for edge in links):
                    inputs = {edge["targetHandle"]: known_inputs[edge["source"]] for edge in links}
                    molecular_tasks[node_id] = _call(
                        molecular_task, current_params, inputs,
                        resolve_path=lambda value: resolve_stored_path(value, must_exist=True) or Path(value),
                    )
        for node in graph["nodes"]:
            data = node["data"]
            kind, params = data["kind"], data["params"]
            if data.get("enabled") is False or data.get("retained_run_dir"):
                continue
            overrides = step_interface_overrides(data)
            if not grouped and kind in TILES and TILES[kind].workflow.startswith("design."):
                inputs = {}
                for edge in plan["incoming_edges"][node["id"]]:
                    if edge.get("targetHandle") != "target":
                        continue
                    target = apply_step_interface(target_contexts[edge["source"]], overrides, kind, params)
                    inputs["target"] = {"target": target}
                    if not target.get("target_sequence"):
                        params = native_interface_parameters(kind, params, overrides)
                child_request = _call(node_request, kind, params, {"workflow_inputs": inputs}, graph["name"])
                _with_request_file(child_request, validate_workflow_request, base_dir=str(_request_directory(user, None)))
                continue
            structure_input = next((known_inputs.get(edge["source"]) for edge in plan["incoming_edges"][node["id"]]
                                    if nodes[edge["source"]]["data"]["kind"] == "structure_set_input"), None)
            if structure_input:
                source = {"workflow_inputs": {"structures": structure_input}} if kind in TILES else structure_input
                child_request = _call(node_request, kind, params, source, graph["name"])
                _with_request_file(child_request, validate_workflow_request, base_dir=str(_request_directory(user, None)))
                continue
            if NODE_CATALOG[kind]["category"] == "Structure prediction":
                incoming = plan["incoming_edges"][node["id"]]
                molecular = next((edge["source"] for edge in incoming if edge["targetHandle"] == "in"), None)
                if molecular in molecular_tasks:
                    from mn_molecular_design_studio.localfold import apply_user_terms_acceptance

                    source = {"molecule_task": molecular_tasks[molecular]}
                    template = next((edge for edge in incoming if edge.get("targetHandle") == "target"), None)
                    if template and params.get("use_target_template"):
                        source["target"] = target_contexts[template["source"]]
                    child_request = _call(node_request, kind, params, source, graph["name"])
                    child_request = apply_user_terms_acceptance(child_request, user_id=str(user["id"]), record=False)
                    _with_request_file(child_request, validate_workflow_request, base_dir=str(_request_directory(user, None)))
                continue
            if NODE_CATALOG[kind]["category"] == "Sequence design" and target_contexts[node["id"]].get("target_pdb"):
                parents = plan["incoming"][node["id"]]
                if parents and nodes[parents[0]]["data"]["kind"] in {"target", "binder_context"}:
                    child_request = _call(node_request, kind, params, {"target": target_contexts[node["id"]]}, graph["name"])
                    _with_request_file(child_request, validate_workflow_request, base_dir=str(_request_directory(user, None)))
                continue
            if NODE_CATALOG[kind]["category"] not in {"Design engine", "Design pipeline"} and kind != "surface_analysis":
                continue
            target = dict(target_contexts[node["id"]])
            if plan["incoming"][node["id"]]:
                target = apply_step_interface(target, overrides, kind, params)
                if not target.get("target_sequence"):
                    params = native_interface_parameters(kind, params, overrides)
            if not target.get("target_pdb") and params.get("target_pdb"):
                target["target_pdb"] = params["target_pdb"]
                target["target_chains"] = [c for c in re.split(r"[,;\s]+", params.get("target_chains", "")) if c]
            target.setdefault("target_chains", [])
            target.setdefault("hotspots", "")
            if kind in {"bindcraft2", "bindcraft2_generator", "turbocraft2"} and target.get("target_sequence"):
                from mn_molecular_design_studio.binder_pipeline import write_idr_fasta

                with tempfile.TemporaryDirectory(prefix="studio-binder-validation-") as directory:
                    target["target_fasta"] = _call(write_idr_fasta, target["target_sequence"], Path(directory))
                    child_request = _call(node_request, kind, params, {"target": target}, graph["name"])
                    _with_request_file(child_request, validate_workflow_request, base_dir=str(_request_directory(user, None)))
                continue
            child_request = _call(node_request, kind, params, {"target": target}, graph["name"])
            _with_request_file(child_request, validate_workflow_request, base_dir=str(_request_directory(user, None)))
    return graph, project_id, request


@app.get("/api/v1/pipelines/catalog")
def pipeline_node_catalog(user: dict[str, Any] = Depends(_current_user)):
    from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
    return NODE_CATALOG


@app.get("/api/v1/pipelines/compatibility")
def pipeline_workflow_compatibility(user: dict[str, Any] = Depends(_current_user)):
    """Return registered design routes grouped by graph workflow capability."""
    from mn_molecular_design_studio.workflow_modes import compatibility_catalog
    return _call(compatibility_catalog)


@app.get("/api/v1/pipelines/design-capabilities")
def pipeline_design_capabilities(target_input: str | None = None, binder_format: str | None = None,
                                 user: dict[str, Any] = Depends(_current_user)):
    from mn_molecular_design_studio.design_capabilities import catalogue

    return _call(catalogue, target_input=target_input, binder_format=binder_format)


@app.post("/api/v1/pipelines/save")
def save_pipeline(payload: dict[str, Any] = Body(...), user: dict[str, Any] = Depends(_current_user)):
    from mn_molecular_design_studio.pipeline_graph import PipelineDraftConflictError, save_definition
    payload = dict(payload)
    expected_revision = payload.pop("expected_revision", None)
    graph, project_id, request = _pipeline_payload(payload, user)
    if type(request.get("version", False)) is not bool:
        raise HTTPException(status_code=422, detail="version must be true or false.")
    try:
        return save_definition(graph, str(user["id"]), project_id,
                               version=request.get("version", False), expected_revision=expected_revision)
    except PipelineDraftConflictError as exc:
        raise HTTPException(409, str(exc)) from exc
    except (OSError, TypeError, ValueError, LookupError) as exc:
        raise _http_error(exc) from exc


@app.get("/api/v1/pipelines")
def list_saved_pipelines(project_id: str, include_archived: bool = False, include_trashed: bool = False,
                        user: dict[str, Any] = Depends(_current_user)):
    from mn_molecular_design_studio.pipeline_graph import list_definitions
    _require_pipeline_history_access(project_id, user)
    return _call(list_definitions, str(user["id"]), project_id,
                 include_archived=include_archived, include_trashed=include_trashed)


@app.post("/api/v1/pipelines/{pipeline_id}/archive")
def archive_pipeline(pipeline_id: str, payload: dict[str, Any] = Body(...), user: dict[str, Any] = Depends(_current_user)):
    from mn_molecular_design_studio.pipeline_graph import set_draft_archived

    request, project_id = _request_payload_and_project(payload, user)
    if set(request) != {"archived", "expected_revision"}:
        raise HTTPException(422, "Provide archived and the last opened draft revision.")
    return _change_saved_pipeline(set_draft_archived, user, project_id, pipeline_id, request)


def _change_saved_pipeline(operation, user, project_id, pipeline_id, request):
    from mn_molecular_design_studio.pipeline_graph import PipelineDraftConflictError
    try:
        return operation(str(user["id"]), project_id, pipeline_id, **request)
    except PipelineDraftConflictError as exc:
        raise HTTPException(409, str(exc)) from exc
    except (OSError, TypeError, ValueError, LookupError) as exc:
        raise _http_error(exc) from exc


@app.post("/api/v1/pipelines/{pipeline_id}/trash")
def trash_pipeline(pipeline_id: str, payload: dict[str, Any] = Body(...), user: dict[str, Any] = Depends(_current_user)):
    """Move a saved pipeline to Trash or restore it."""
    from mn_molecular_design_studio.pipeline_graph import set_draft_trashed

    request, project_id = _request_payload_and_project(payload, user)
    if set(request) != {"trashed", "expected_revision"}:
        raise HTTPException(422, "Provide trashed and the current pipeline revision.")
    return _change_saved_pipeline(set_draft_trashed, user, project_id, pipeline_id, request)


def _shared_template_editor(user: dict[str, Any] = Depends(_current_user)):
    from mn_molecular_design_studio.pipeline_graph import can_edit_shared_templates

    if not can_edit_shared_templates(user):
        raise HTTPException(403, "Only research_instructor can edit shared templates.")
    return user


@app.get("/api/v1/pipelines/template-library")
def pipeline_template_library(scope: str = "personal", project_id: str | None = None,
                              user: dict[str, Any] = Depends(_current_user)):
    """Personal and project entries. Lab and Studio entries use shared-templates."""
    from .pipeline_template_library import entries

    items, errors = _call(entries, user, scope, project_id)
    return {"items": items, "unavailable": len(errors)}


@app.post("/api/v1/pipelines/template-library/{template_id}/use")
def use_library_template(template_id: str, payload: dict[str, Any] = Body(...),
                         user: dict[str, Any] = Depends(_current_user)):
    from .pipeline_template_library import use

    if "scope" not in payload or set(payload) - {"scope", "project_id"}:
        raise HTTPException(422, "Choose Personal or a current project.")
    return {"graph": _call(use, user, template_id=template_id, **payload)}


@app.post("/api/v1/pipelines/template-library/save")
def save_library_template(payload: dict[str, Any] = Body(...), user: dict[str, Any] = Depends(_current_user)):
    from .pipeline_template_library import save

    return _change_library_template(save, user, payload, {"scope", "name", "graph"})


@app.post("/api/v1/pipelines/template-library/remove")
def remove_library_template(payload: dict[str, Any] = Body(...), user: dict[str, Any] = Depends(_current_user)):
    from .pipeline_template_library import remove

    return _change_library_template(remove, user, payload, {"scope", "template_id", "expected_revision"})


def _change_library_template(operation, user, payload, required):
    from .pipeline_graph import PipelineDraftConflictError

    if not required <= payload.keys() <= required | {"project_id"}:
        raise HTTPException(422, "Provide the template and its audience.")
    try:
        return operation(user, **payload)
    except PipelineDraftConflictError as exc:
        raise HTTPException(409, str(exc)) from exc
    except (OSError, ValueError, TypeError, LookupError) as exc:
        raise _http_error(exc) from exc


@app.get("/api/v1/pipelines/shared-templates")
def shared_pipeline_templates(user: dict[str, Any] = Depends(_current_user)):
    from mn_molecular_design_studio.pipeline_graph import list_shared_pipeline_templates

    return {"items": _call(list_shared_pipeline_templates)}


@app.get("/api/v1/pipelines/shared-templates/{template_id}")
def shared_pipeline_template(template_id: str, user: dict[str, Any] = Depends(_current_user)):
    from mn_molecular_design_studio.pipeline_graph import get_shared_pipeline_template

    return _call(get_shared_pipeline_template, template_id)


@app.post("/api/v1/pipelines/shared-templates/save")
def publish_shared_pipeline_template(payload: dict[str, Any] = Body(...),
                                     user: dict[str, Any] = Depends(_shared_template_editor)):
    from mn_molecular_design_studio.pipeline_graph import PipelineDraftConflictError, save_shared_pipeline_template

    if "graph" not in payload or set(payload) - {"graph", "template_id", "name", "expected_revision"}:
        raise HTTPException(422, "Provide the template graph and, for an edit, its template ID and revision.")
    try:
        return save_shared_pipeline_template(**payload)
    except PipelineDraftConflictError as exc:
        raise HTTPException(409, str(exc)) from exc
    except (OSError, TypeError, ValueError, LookupError) as exc:
        raise _http_error(exc) from exc


@app.post("/api/v1/pipelines/shared-templates/{template_id}/use")
def use_shared_pipeline_template(template_id: str, user: dict[str, Any] = Depends(_current_user)):
    from mn_molecular_design_studio.pipeline_graph import use_shared_pipeline_template as copy_template

    return {"graph": _call(copy_template, template_id)}


@app.post("/api/v1/pipelines/{pipeline_id}/template")
def publish_pipeline_template(pipeline_id: str, payload: dict[str, Any] = Body(...),
                              user: dict[str, Any] = Depends(_shared_template_editor)):
    """Publish a shared template from a specific saved project pipeline revision."""
    from mn_molecular_design_studio.pipeline_graph import save_pipeline_template

    request, project_id = _request_payload_and_project(payload, user)
    if set(request) != {"name", "expected_revision"}:
        raise HTTPException(422, "Provide a template name and the current pipeline revision.")
    return _change_saved_pipeline(save_pipeline_template, user, project_id, pipeline_id, request)


@app.get("/api/v1/pipelines/saved-templates")
def saved_pipeline_templates(project_id: str, user: dict[str, Any] = Depends(_current_user)):
    from mn_molecular_design_studio.pipeline_graph import list_pipeline_templates

    _require_pipeline_history_access(project_id, user)
    return {"items": _call(list_pipeline_templates, str(user["id"]), project_id)}


@app.post("/api/v1/pipelines/saved-templates/{template_id}/use")
def use_saved_pipeline_template(template_id: str, payload: dict[str, Any] = Body(...),
                                user: dict[str, Any] = Depends(_current_user)):
    """Create a separate editable pipeline from a saved project template."""
    from mn_molecular_design_studio.pipeline_graph import new_pipeline_from_template

    request, project_id = _request_payload_and_project(payload, user)
    if request:
        raise HTTPException(422, "Provide the template's project ID.")
    return {"graph": _call(new_pipeline_from_template, str(user["id"]), project_id, template_id)}


def _require_pipeline_history_access(project_id, user):
    from mn_molecular_design_studio.workspace import load_organization
    if not any(isinstance(project, dict) and project.get("id") == project_id and not project.get("deleted_at")
               for project in load_organization().get("projects", [])):
        raise HTTPException(404, "Project not found.")
    try:
        require_project_access(user, project_id)
    except PermissionError as exc:
        raise HTTPException(404, "Project not found.") from exc


@app.post("/api/v1/pipelines/validate")
def validate_pipeline(payload: dict[str, Any] = Body(...), user: dict[str, Any] = Depends(_current_user),
                      credentials: HTTPAuthorizationCredentials | None = Depends(_bearer)):
    from mn_molecular_design_studio.pipeline_graph import validate_graph
    request, project_id = _request_payload_and_project(payload, user)
    request_dir = _request_directory(user, None)
    _validate_user_path_values(request.get("graph"), user, request_dir)
    remote = _cluster_submission(request, project_id, user, request_dir, credentials, kind="pipeline", validate_only=True)
    if remote is not None:
        return remote
    payload = dict(request, project_id=project_id)
    graph, _, _ = _pipeline_payload(payload, user, runnable=True)
    plan = _call(validate_graph, graph, require_inputs=True)
    from mn_molecular_design_studio.candidate_pipeline import execution_plan
    from mn_molecular_design_studio.native_execution import tool_inventory
    return {"valid": True, "validation_scope": "local_inputs", "ready_to_run": True,
            "readiness": {"graph": "valid", "input_selectors": "valid", "source_files": "validated", "workstation": "local"},
            "order": plan["order"], "node_count": len(graph["nodes"]), "connection_count": len(graph["edges"]),
            "collection_execution_plan": execution_plan(graph),
            "native_tool_inventory": tool_inventory()}


@app.post("/api/v1/pipelines/run", status_code=202)
def run_visual_pipeline(payload: dict[str, Any] = Body(...), user: dict[str, Any] = Depends(_current_user),
                        credentials: HTTPAuthorizationCredentials | None = Depends(_bearer),
                        idempotency_key: Annotated[str | None, Header(alias="Idempotency-Key")] = None):
    from mn_molecular_design_studio.pipeline_graph import PipelineDraftConflictError, execution_options, require_active_draft, save_definition
    from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import enqueue_graph_pipeline
    from mn_molecular_design_studio.engine.workflow_engine.services.local_automation import job_reference
    request, selected_project = _request_payload_and_project(payload, user)
    request_dir = _request_directory(user, None)
    def perform(on_dispatch):
        local_request = dict(request)
        candidate = local_request.get("graph")
        if isinstance(candidate, dict):
            try:
                require_active_draft(str(user["id"]), selected_project, str(candidate.get("id", "")))
            except PipelineDraftConflictError as exc:
                raise HTTPException(409, str(exc)) from exc
            except (OSError, TypeError, ValueError) as exc:
                raise _http_error(exc) from exc
        _validate_user_path_values(candidate, user, request_dir)
        remote = _cluster_submission(local_request, selected_project, user, request_dir, credentials,
                                     kind="pipeline", on_dispatch=on_dispatch)
        if remote is not None:
            return remote
        _check_local_access(user, local_request)
        payload = dict(local_request, project_id=selected_project)
        graph, project_id, run_request = _pipeline_payload(payload, user, runnable=True)
        reuse, device = execution_options(run_request)
        try:
            version = save_definition(graph, str(user["id"]), project_id, for_run=True)
        except PipelineDraftConflictError as exc:
            raise HTTPException(409, str(exc)) from exc
        except (OSError, TypeError, ValueError, LookupError) as exc:
            raise _http_error(exc) from exc
        from mn_molecular_design_studio.engine.workflow_engine.core.jobs import submission_tags
        with submission_tags(
            studio_owner_id=str(user["id"]), studio_project_id=project_id,
            studio_development_mode=is_development_mode(),
        ):
            on_dispatch()
            run_dir = _call(enqueue_graph_pipeline, graph, pipeline_name=graph["name"], owner_id=str(user["id"]), project_id=project_id, reuse_completed=reuse, gpu_device=device)
        result = {"job": job_reference(run_dir), "revision": version["revision"]}
        return mark_studio_job(result, project_id=project_id, owner_id=str(user["id"]))
    return _submit_once(request, selected_project, user, "pipeline", idempotency_key, perform, dispatch_aware=True)


@app.post("/api/v1/pipelines/adopt-completed")
def adopt_completed_pipeline_groups(payload: dict[str, Any] = Body(...), user: dict[str, Any] = Depends(_current_user)):
    """Group already completed runs in Results without scheduling any work."""
    if set(payload) != {"project_id", "pipelines"} or not isinstance(payload.get("pipelines"), list):
        raise HTTPException(status_code=422, detail="Provide project_id and a pipelines list.")
    _, project_id = _request_payload_and_project({"project_id": payload.get("project_id")}, user)
    pipelines = payload["pipelines"]
    if not 1 <= len(pipelines) <= 8:
        raise HTTPException(status_code=422, detail="Adopt between 1 and 8 completed pipelines.")
    from mn_molecular_design_studio.job_catalog import get_job_access_record

    resolved_rows: dict[str, dict[str, Any]] = {}
    normalized: list[dict[str, Any]] = []
    all_refs: set[str] = set()
    for pipeline in pipelines:
        if not isinstance(pipeline, dict) or set(pipeline) != {"name", "steps"}:
            raise HTTPException(status_code=422, detail="Each pipeline needs exactly a name and three steps.")
        name = str(pipeline.get("name") or "").strip()
        steps = pipeline.get("steps")
        if not name or len(name) > 160 or not isinstance(steps, list) or len(steps) != 3:
            raise HTTPException(status_code=422, detail="Each pipeline needs a name and exactly three steps.")
        step_specs = []
        for index, spec in enumerate(steps):
            if not isinstance(spec, dict) or set(spec) != {"task_group", "run_id", "stage_label"}:
                raise HTTPException(status_code=422, detail="Each step needs task_group, run_id, and stage_label.")
            task_group = str(spec.get("task_group") or "").strip()
            run_id = str(spec.get("run_id") or "").strip()
            label = str(spec.get("stage_label") or "").strip()
            if task_group not in {"design", "refolding-validation"} or not run_id or "/" in run_id or ".." in run_id or not label or len(label) > 120:
                raise HTTPException(status_code=422, detail="A pipeline step has an invalid run reference or label.")
            ref = f"{task_group}/{run_id}"
            if ref in all_refs:
                raise HTTPException(status_code=422, detail="A completed job cannot be assigned to more than one adopted pipeline.")
            all_refs.add(ref)
            row = _resolve_api_job(ref, user)
            if str(row.get("status") or "").casefold() not in {"completed", "succeeded"} or row.get("success") is False:
                raise HTTPException(status_code=422, detail=f"{ref} is not a successful completed job.")
            record = get_job_access_record(task_group, run_id)
            if not record or str(record.get("owner_id") or "") != str(user["id"]) or str(record.get("project_id") or "") != project_id:
                raise HTTPException(status_code=422, detail=f"{ref} is not registered to the current user in the selected project.")
            resolved_rows[ref] = row
            step_specs.append({"task_group": task_group, "run_id": run_id, "stage_label": label})

        paths = [Path(resolved_rows[f"{step['task_group']}/{step['run_id']}"]["run_dir"]) for step in step_specs]
        inputs = [json.loads((path / "input.json").read_text(encoding="utf-8")) for path in paths]
        gen_meta = json.loads((paths[0] / "metadata.json").read_text(encoding="utf-8"))
        seq_meta = json.loads((paths[1] / "metadata.json").read_text(encoding="utf-8"))
        refold_meta = json.loads((paths[2] / "metadata.json").read_text(encoding="utf-8"))
        gen_tool = str(gen_meta.get("tool") or "")
        seq_params = inputs[1].get("params") if isinstance(inputs[1].get("params"), dict) else {}
        refold_params = inputs[2].get("params") if isinstance(inputs[2].get("params"), dict) else {}
        if gen_tool not in {"boltzgen_generator", "rfantibody"}:
            raise HTTPException(status_code=422, detail=f"{step_specs[0]['task_group']}/{step_specs[0]['run_id']} is not a BoltzGen or RFantibody generator run.")
        if str(seq_meta.get("tool") or "") != "ligandmpnn" or str(seq_params.get("model_type") or "") != "ab_mpnn" or str(seq_params.get("sabr_mode") or "") != "sabr":
            raise HTTPException(status_code=422, detail="The middle step must be an existing SAbR-annotated AbMPNN run.")
        if str(refold_meta.get("tool") or "") != "optimized_prediction_boltz2" or str(refold_params.get("engine") or "") != "boltz2":
            raise HTTPException(status_code=422, detail="The final step must be an existing Boltz-2 refold.")
        source_path = resolve_stored_path(seq_params.get("source_run_dir"), must_exist=True)
        if not source_path or source_path.resolve() != paths[0].resolve():
            raise HTTPException(status_code=422, detail="The AbMPNN run does not descend from the selected generator run.")
        selected_ids = seq_params.get("selected_candidate_ids")
        if not isinstance(selected_ids, list) or len(selected_ids) != 1:
            raise HTTPException(status_code=422, detail="The adopted AbMPNN run must select exactly one generated candidate.")
        gen_candidates = paths[0] / "artifacts" / "normalized_candidates" / "candidates.jsonl"
        try:
            gen_rows = [json.loads(line) for line in gen_candidates.read_text(encoding="utf-8").splitlines() if line.strip()]
        except (OSError, json.JSONDecodeError):
            gen_rows = []
        if not any(str(candidate.get("candidate_id")) in {str(value) for value in selected_ids} for candidate in gen_rows):
            raise HTTPException(status_code=422, detail="The selected AbMPNN candidate is absent from the generator outputs.")
        ab_candidates = paths[1] / "artifacts" / "normalized_candidates" / "candidates.jsonl"
        try:
            ab_rows = [json.loads(line) for line in ab_candidates.read_text(encoding="utf-8").splitlines() if line.strip()]
        except (OSError, json.JSONDecodeError):
            ab_rows = []
        binder_sequences = {str(candidate.get("binder_sequence") or "") for candidate in ab_rows if candidate.get("binder_sequence")}
        refold_inputs = inputs[2].get("inputs") if isinstance(inputs[2].get("inputs"), dict) else {}
        tasks = refold_inputs.get("tasks") if isinstance(refold_inputs.get("tasks"), list) else []
        protein_chains = tasks[0].get("protein_chains") if tasks and isinstance(tasks[0].get("protein_chains"), list) else []
        binder_sequences_in_refold = {str(chain.get("sequence") or "") for chain in protein_chains if chain.get("role") == "binder"}
        engine_options = refold_params.get("engine_options") if isinstance(refold_params.get("engine_options"), dict) else {}
        if not binder_sequences or not binder_sequences.intersection(binder_sequences_in_refold):
            raise HTTPException(status_code=422, detail="The Boltz-2 binder sequence does not match the AbMPNN output.")
        if engine_options.get("use_msa") is not True:
            raise HTTPException(status_code=422, detail="The adopted Boltz-2 run must have target MSA enabled.")
        if not tasks or tasks[0].get("has_target_structure") is not False or tasks[0].get("restraints"):
            raise HTTPException(status_code=422, detail="The adopted Boltz-2 run must have target structural templates disabled.")
        mapping_path = paths[2] / "artifacts" / "raw" / "optimized_prediction" / "input_mapping.json"
        try:
            mapping = json.loads(mapping_path.read_text(encoding="utf-8"))
            item_details = mapping["items"][0]["input_details"]
        except (OSError, json.JSONDecodeError, KeyError, IndexError, TypeError):
            raise HTTPException(status_code=422, detail="The Boltz-2 run is missing its input mapping needed to verify the template configuration.")
        if mapping["items"][0].get("raw_yaml") is not False or int(item_details.get("template_count") or 0) != 0:
            raise HTTPException(status_code=422, detail="The adopted Boltz-2 run must use sequence-only inputs with zero templates.")
        step_specs[0]["selected_candidate_ids"] = [str(value) for value in selected_ids]
        normalized.append({"name": name, "steps": step_specs})

    from mn_molecular_design_studio.engine.workflow_engine.workflows.pipeline_adoption import adopt_completed_pipelines
    return _call(adopt_completed_pipelines, normalized, owner_id=str(user["id"]), project_id=project_id, resolved_rows=resolved_rows)


@app.post("/api/v1/pipelines/adoptions/{run_id}/undo")
def undo_completed_pipeline_adoption(run_id: str, project_id: str, user: dict[str, Any] = Depends(_current_user)):
    _, selected_project = _request_payload_and_project({"project_id": project_id}, user)
    parent = _resolve_api_job(run_id, user)
    from mn_molecular_design_studio.job_catalog import get_job_access_record
    access = get_job_access_record(str(parent.get("task_group") or "campaign"), str(parent.get("run_id") or run_id))
    if not access or str(access.get("owner_id") or "") != str(user["id"]) or str(access.get("project_id") or "") != selected_project:
        raise HTTPException(status_code=404, detail="Pipeline not found.")
    from mn_molecular_design_studio.engine.workflow_engine.workflows.pipeline_adoption import undo_pipeline_adoption
    return _call(
        undo_pipeline_adoption,
        Path(parent["run_dir"]),
        owner_id=str(user["id"]),
        project_id=selected_project,
    )


@app.get("/api/v1/jobs")
def get_jobs(
    task_group: str | None = None,
    status: str | None = None,
    statuses: list[str] = Query(default=[]),
    tool: str | None = None,
    tools: list[str] = Query(default=[]),
    query: str = "",
    project_id: str | None = None,
    limit: int = Query(default=100, ge=1, le=1000),
    offset: int = Query(default=0, ge=0),
    cursor: str | None = None,
    include_hidden: bool = False,
    user: dict[str, Any] = Depends(_current_user),
) -> dict[str, Any]:
    selected_statuses = [*statuses, *([status] if status else [])]
    selected_tools = [*tools, *([tool] if tool else [])]
    return _call(
        search_jobs,
        task_group=task_group,
        statuses=selected_statuses,
        tools=selected_tools,
        query=query,
        project_id=project_id,
        access_owner_id=str(user["id"]),
        accessible_project_ids=accessible_project_ids(user),
        access_admin=user.get("role") == "admin",
        limit=min(limit, 1000),
        offset=offset,
        cursor=cursor,
        include_hidden=include_hidden,
    )


@app.get("/api/v1/jobs/facets")
def get_job_facets(user: dict[str, Any] = Depends(_current_user)) -> dict[str, list[str]]:
    return _call(
        job_list_facets,
        access_owner_id=str(user["id"]),
        accessible_project_ids=accessible_project_ids(user),
        access_admin=user.get("role") == "admin",
    )


@app.get("/api/v1/jobs/{reference}")
def get_job(reference: str, include_hidden: bool = False, user: dict[str, Any] = Depends(_current_user)) -> dict[str, Any]:
    row = _resolve_api_job(reference, user, include_hidden=include_hidden)
    return _call(inspect_resolved_job, row)


@app.get("/api/v1/jobs/{reference}/results")
def get_job_results(
    reference: str,
    include_candidates: bool = False,
    include_hidden: bool = False,
    user: dict[str, Any] = Depends(_current_user),
) -> dict[str, Any]:
    row = _resolve_api_job(reference, user, include_hidden=include_hidden)
    return _call(
        job_results,
        f"{row['task_group']}/{row['run_id']}",
        include_candidates=include_candidates,
        include_hidden=include_hidden,
    )


@app.get("/api/v1/jobs/{reference}/pipeline-steps")
def get_pipeline_steps(
    reference: str, step_id: str | None = None, include_candidates: bool = False,
    refresh_workers: bool = False, user: dict[str, Any] = Depends(_current_user),
    credentials: HTTPAuthorizationCredentials | None = Depends(_bearer),
) -> dict[str, Any]:
    """Read an authorized local pipeline's saved steps without loading complete result files."""
    from mn_molecular_design_studio import logical_runs, pipeline_run_results
    from mn_molecular_design_studio.pipeline_history import read_history, with_history
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json_raw

    parent = _resolve_api_job(reference, user)
    if not logical_runs.is_visual_pipeline(parent):
        raise HTTPException(404, "Pipeline steps are unavailable for this job.")
    if include_candidates and not step_id:
        raise HTTPException(422, "Select a pipeline step to read its candidate preview.")
    run_dir = Path(parent["run_dir"])
    graph = read_json_raw(run_dir / "graph_snapshot.json")
    execution = read_json_raw(run_dir / "graph_execution.json")
    execution = with_history(execution, read_history(parent, execution, run_dir))
    linked = []
    if refresh_workers and execution.get("nodes"):
        token = credentials.credentials if credentials else "development-mode" if is_development_mode() else ""
        runs = _call(logical_runs.catalog, user, project_id=parent.get("project_id"), token=token)
        linked = pipeline_run_results.linked_jobs(runs, parent)
    parent_ref = f"{parent['task_group']}/{parent['run_id']}"
    view = pipeline_run_results.project_steps(parent_ref, parent, graph, execution, linked, run_dir=run_dir, step_id=step_id)
    if step_id is not None and "step" not in view:
        raise HTTPException(404, "Pipeline step not found.")
    if include_candidates:
        view["step"]["candidate_preview"] = pipeline_run_results.candidate_preview(run_dir, execution, step_id)
    return {"reference": parent_ref, **view}


@app.get("/api/v1/jobs/{reference}/artifacts")
def get_job_artifacts(
    reference: str,
    include_hidden: bool = False,
    user: dict[str, Any] = Depends(_current_user),
) -> list[dict[str, Any]]:
    row = _resolve_api_job(reference, user, include_hidden=include_hidden)
    return _call(job_artifacts, str(row.get("task_group") or ""), str(row.get("run_id") or ""))


@app.post("/api/v1/jobs/{reference}/cancel")
def stop_job(
    reference: str,
    payload: CancelRequest | None = None,
    user: dict[str, Any] = Depends(_current_user),
) -> dict[str, Any]:
    reason = payload.reason if payload is not None else "Cancelled through Molecular Design Studio API"
    _resolve_api_job(reference, user)
    return _call(cancel_job, reference, reason=reason)


from mn_molecular_design_studio.cluster.routes import install as _install_cluster_routes
_install_cluster_routes(app, _current_user, _admin_user)

from mn_molecular_design_studio.molecular_database_api import install as _install_molecular_database_routes
_install_molecular_database_routes(app, _current_user)
from mn_molecular_design_studio.molecular_database_peer import install_routes as _install_molecular_peer_routes
_install_molecular_peer_routes(app)

from mn_molecular_design_studio.integration_api import install as _install_integration_routes
_install_integration_routes(app, _current_user, _admin_user,
    validate_paths=lambda value, user: _validate_user_path_values(value, user, _request_directory(user, None)))

from mn_molecular_design_studio.admin_api import install as _install_admin_routes
_install_admin_routes(app, _current_user, _admin_user)

from mn_molecular_design_studio.workflow_setup_api import install as _install_setup_routes
_install_setup_routes(app, _current_user,
    validate_paths=lambda value, user: _validate_user_path_values(value, user, _request_directory(user, None)),
    resolve_job=lambda ref, user: _resolve_api_job(ref, user, include_hidden=True))

from mn_molecular_design_studio.job_control_api import install as _install_job_control_routes
_install_job_control_routes(app, _current_user,
    resolve_job=lambda ref, user: _resolve_api_job(ref, user, include_hidden=True), call=_call)

from mn_molecular_design_studio.presentation_api import install as _install_presentation_routes
_install_presentation_routes(app, _current_user,
    resolve_job=lambda ref, user: _resolve_api_job(ref, user, include_hidden=True), call=_call)

from mn_molecular_design_studio.workspace_api import install as _install_workspace_routes
_install_workspace_routes(app, _current_user, _admin_user, _call)


@app.get("/api/v1/pipelines/{pipeline_id}/versions")
def pipeline_versions(pipeline_id: str, project_id: str, user=Depends(_current_user)):
    from mn_molecular_design_studio.pipeline_graph import list_versions
    _require_pipeline_history_access(project_id, user)
    return {"items": _call(list_versions, str(user["id"]), project_id, pipeline_id)}


@app.get("/api/v1/pipelines/{pipeline_id}/versions/{revision}")
def pipeline_version(pipeline_id: str, revision: str, project_id: str, user=Depends(_current_user)):
    versions = pipeline_versions(pipeline_id, project_id, user)["items"]
    version = next((v for v in versions if v["revision"] == revision), None)
    if version is None:
        raise HTTPException(404, "Pipeline revision not found.")
    return version


@app.get("/api/v1/capabilities")
def capabilities(user=Depends(_current_user)):
    """Public operation discovery; internal node credentials are never client tools."""
    operations = []
    for path, methods in app.openapi()["paths"].items():
        for method, operation in methods.items():
            if method not in {"get", "post", "put", "patch", "delete"}:
                continue
            admin_only = path.startswith("/api/v1/admin/") or (path == "/api/v1/cluster/nodes" and method == "post") or (path == "/api/v1/cluster/nodes/{node_id}" and method == "patch")
            if not _public_operation(path, method, user):
                continue
            operations.append({"method": method.upper(), "path": path,
                               "summary": operation.get("summary", ""), "admin_only": admin_only})
    return {"api_version": "v1", "development_mode": is_development_mode(),
            "file_reference_prefix": "studio-file:///", "operations": operations,
            "external_screening_page_limit": 1000, "final_database_import_limit": 0}


def _public_operation(path, method, user):
    if "/cluster/node/" in path or (path.startswith("/api/v1/auth/") and path != "/api/v1/auth/me"):
        return False
    admin = (path.startswith("/api/v1/admin/") or path == "/api/v1/cluster/nodes" and method == "post"
             or path == "/api/v1/cluster/nodes/{node_id}" and method == "patch")
    return not admin or _can_administer(user)


@app.get("/api/v1/operations/schema")
def operation_schema(path: str, method: str = "GET", user=Depends(_current_user)):
    """Discover the complete public operation contract and referenced JSON Schemas."""
    schema = app.openapi()
    operation = schema["paths"].get(path, {}).get(method.lower()) if method.lower() in {"get", "post", "put", "patch", "delete"} else None
    if not operation or not _public_operation(path, method.lower(), user):
        raise HTTPException(404, "Operation not found or inaccessible.")
    definitions = {}

    def collect(value):
        if isinstance(value, list):
            for child in value:
                collect(child)
        elif isinstance(value, dict):
            reference = value.get("$ref", "")
            if reference.startswith("#/components/schemas/"):
                name = reference.rsplit("/", 1)[-1]
                if name not in definitions:
                    definitions[name] = schema["components"]["schemas"][name]
                    collect(definitions[name])
            for child in value.values():
                collect(child)
    collect(operation)
    return {"path": path, "method": method.upper(), "operation": operation,
            "components": {"schemas": definitions}}


@app.get("/api/v1/jobs/{reference}/artifact")
def download_job_artifact(reference: str, path: str, user=Depends(_current_user)):
    """Stream an authorized run-relative artifact, including files over 512 MiB."""
    from fastapi.responses import FileResponse
    row = _resolve_api_job(reference, user)
    root = Path(row["run_dir"]).resolve()
    selected = (root / path).resolve()
    if Path(path).is_absolute() or not selected.is_relative_to(root) or not selected.is_file():
        raise HTTPException(404, "Artifact not found or inaccessible.")
    from mn_molecular_design_studio.artifact_integrity import retained_artifact_file
    verified = _call(retained_artifact_file, root, selected)
    return FileResponse(verified, filename=selected.name)
