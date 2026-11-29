from __future__ import annotations

import inspect
import os
import sys
from functools import wraps
from contextlib import contextmanager
from contextvars import ContextVar
from pathlib import Path
from typing import Any, Callable

from mn_molecular_design_studio.engine.workflow_engine.core.jobs import create_job, read_json, write_json
from mn_molecular_design_studio.engine.workflow_engine.core.local_worker import spawn_worker_for_run
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import portable_path
from mn_molecular_design_studio.engine.workflow_engine.core.scheduler import configured_cpu_slots


_EXECUTION_RESOURCES = ContextVar('studio_workflow_execution_resources', default={})


@contextmanager
def execution_resources(resources):
    token = _EXECUTION_RESOURCES.set(dict(resources or {}))
    try:
        yield
    finally:
        _EXECUTION_RESOURCES.reset(token)


_INPUT_KEYS = {
    "target_pdb",
    "compound_set_file",
    "reference_ligand_sdf",
    "complex_pdb",
    "ligand_sdf",
    "pocket_pdb",
    "framework_pdb",
    "target_chains",
    "source_run_dir",
    "candidates_jsonl",
    "candidates_csv",
    "chain_ids",
    "chain_id",
    "candidate_ids",
}


def _json_value(value: Any) -> Any:
    if isinstance(value, Path):
        return portable_path(value)
    if isinstance(value, dict):
        return {str(key): _json_value(child) for key, child in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_value(child) for child in value]
    if isinstance(value, set):
        return sorted(_json_value(child) for child in value)
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    raise TypeError(f"Workflow argument is not JSON serializable: {type(value).__name__}")


def _invocation_value(value: Any) -> Any:
    if isinstance(value, Path):
        return {"$path": portable_path(value)}
    if isinstance(value, dict):
        return {str(key): _invocation_value(child) for key, child in value.items()}
    if isinstance(value, (list, tuple)):
        return [_invocation_value(child) for child in value]
    if isinstance(value, set):
        return sorted(_invocation_value(child) for child in value)
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    raise TypeError(f"Workflow argument is not serializable for background execution: {type(value).__name__}")


def _bound_arguments(function: Callable[..., Any], args: tuple[Any, ...], kwargs: dict[str, Any]) -> dict[str, Any]:
    signature = inspect.signature(function)
    bound = signature.bind(*args, **kwargs)
    bound.apply_defaults()
    return {
        name: value
        for name, value in bound.arguments.items()
        if name not in {"existing_job", "progress_callback"}
    }


def _nested_cpu_thread_requests(value: Any) -> list[int]:
    requests: list[int] = []
    if isinstance(value, dict):
        for key, child in value.items():
            if str(key).lower() in {"num_threads", "nprocs", "pyrosetta_nprocs"}:
                try:
                    parsed = int(child)
                except (TypeError, ValueError):
                    parsed = 0
                if parsed > 0:
                    requests.append(parsed)
            requests.extend(_nested_cpu_thread_requests(child))
    elif isinstance(value, (list, tuple)):
        for child in value:
            requests.extend(_nested_cpu_thread_requests(child))
    return requests


def enqueue_workflow_call(
    function: Callable[..., Any],
    *,
    task_group: str,
    tool: str,
    job_type: str,
    args: tuple[Any, ...] = (),
    kwargs: dict[str, Any] | None = None,
    cpu_cores: int | None = None,
    gpu_device: object | None = None,
    dispatch: bool = True,
) -> Path:
    """Queue one normal workflow function and let it create its job in this run directory.

    ``dispatch=False`` lets an owning controller attach durable parent/attempt
    metadata before it makes the queued child visible to the scheduler.
    """
    module = str(getattr(function, "__module__", ""))
    function_name = str(getattr(function, "__name__", ""))
    if not module.startswith("mn_molecular_design_studio.engine.workflow_engine.workflows.") or not function_name.startswith("run_"):
        raise ValueError("Only app workflow run_* functions can be dispatched through the local worker.")

    call_kwargs = _bound_arguments(function, args, kwargs or {})
    # Shared refolding workflows expose a tool selector in their regular signature.
    # Keep their queue entry consistent with the backend that the worker will run.
    tool = str(call_kwargs.get("tool") or tool)
    distributed_config = call_kwargs.get("distributed_campaign")
    if isinstance(distributed_config, dict) and distributed_config.get("enabled"):
        campaign_generators = {"bindcraft2": "bindcraft2", "rfd4_proteina": "rfd4_proteina"}
        generator_id = campaign_generators.get(tool)
        if generator_id is None:
            raise ValueError(f"{tool} does not have a verified distributed-campaign adapter.")
        distributed_config = {**distributed_config, "generator_id": generator_id}
        configured_resources = distributed_config.get("resources")
        configured_resources = dict(configured_resources) if isinstance(configured_resources, dict) else {}
        configured_resources.setdefault("cpu_cores", int(call_kwargs.get("cpu_cores") or 8))
        distributed_config["resources"] = configured_resources
        from mn_molecular_design_studio.engine.workflow_engine.workflows.distributed_campaign import validate_campaign_config

        validate_campaign_config(distributed_config)
        call_kwargs["distributed_campaign"] = distributed_config
        gpu_device = "none"
        call_kwargs["gpu_device"] = "none"
        # The parent only coordinates attempts. Each generator child obtains its
        # own GPU and the configured per-attempt CPU allocation.
        call_kwargs["cpu_cores"] = 1
        cpu_cores = 1
    signature = inspect.signature(function)
    if gpu_device is None:
        gpu_device = call_kwargs.get("gpu_device")
    device_choice = str(call_kwargs.get("device") or "").lower()
    if gpu_device is None and device_choice in {"cuda", "auto"}:
        gpu_device = "all"
    elif gpu_device is None and device_choice == "cpu":
        gpu_device = "none"
    elif gpu_device is None:
        probe_params = {**call_kwargs, "gpu_device": ""}
        from mn_molecular_design_studio.engine.workflow_engine.core.jobs import _queue_resource_for

        gpu_device = "all" if _queue_resource_for(tool, probe_params) else "none"
    normalized_gpu = str(gpu_device)

    requested_cores = cpu_cores
    if requested_cores is None:
        value = call_kwargs.get("cpu_cores")
        if value not in (None, ""):
            requested_cores = int(value)
        else:
            requested_cores = max(
                _nested_cpu_thread_requests(call_kwargs),
                default=min(4, configured_cpu_slots()),
            )
    if int(requested_cores) < 1:
        raise ValueError("Queued workflow CPU allocation must be at least one slot.")
    if "cpu_cores" in signature.parameters:
        call_kwargs["cpu_cores"] = int(requested_cores)

    params = {key: _json_value(value) for key, value in call_kwargs.items()}
    params["cpu_cores"] = int(requested_cores)
    params["gpu_device"] = normalized_gpu
    input_payload = {key: value for key, value in call_kwargs.items() if key in _INPUT_KEYS}
    from mn_molecular_design_studio.collection_policy import collection_scope
    import_parameter = signature.parameters.get("import_to_database")
    default_import = (
        import_parameter.default
        if import_parameter and import_parameter.default is not inspect.Parameter.empty
        else True
    )
    import_to_database = call_kwargs.get("import_to_database", default_import)
    if type(import_to_database) is not bool:
        raise ValueError("Import into Database must be true or false.")
    # Restrict at creation, before a worker or a UI refresh can collect the job.
    with collection_scope("automatic" if import_to_database else "manual"):
        job = create_job(
            task_group, job_type, tool,
            {key: _json_value(value) for key, value in input_payload.items()}, params,
        )
    metadata = read_json(job.run_dir / "metadata.json")
    metadata["resource_request"] = {**_EXECUTION_RESOURCES.get(), "cpu_cores": int(requested_cores)}
    write_json(job.run_dir / "metadata.json", metadata)
    positional_only = {
        name
        for name, parameter in signature.parameters.items()
        if parameter.kind == inspect.Parameter.POSITIONAL_ONLY
    }
    positional_names = [name for name in call_kwargs if name in positional_only]
    serialized_kwargs = {
        name: _invocation_value(value)
        for name, value in call_kwargs.items()
        if name not in positional_only
    }
    serialized_args = [_invocation_value(call_kwargs[name]) for name in positional_names]
    write_json(
        job.run_dir / "worker_request.json",
        {
            "kind": "workflow_call",
            "module": module,
            "function": function_name,
            "args": serialized_args,
            "kwargs": serialized_kwargs,
            "resources": {**_EXECUTION_RESOURCES.get(), "cpu_cores": int(requested_cores), "gpu_device": normalized_gpu},
        },
    )
    write_json(
        job.run_dir / "command.json",
        {
            "mode": "local_worker",
            "environment": _submission_environment(),
            "working_directory": str(Path(__file__).resolve().parents[4]),
            "command": [
                sys.executable,
                "-m",
                "mn_molecular_design_studio.engine.workflow_engine.core.local_worker",
                "--run-dir",
                str(job.run_dir),
            ],
        },
    )
    if dispatch:
        spawn_worker_for_run(job.run_dir)
    return job.run_dir


def _submission_environment() -> dict[str, str]:
    """Bind managed input paths to the submitting workspace, not a bridge daemon."""
    from mn_molecular_design_studio.runtime import app_home, runs_root, reference_root
    from mn_molecular_design_studio.workspace import _studio_home
    return {
        "MN_MOLECULAR_DESIGN_STUDIO_HOME": str(_studio_home().resolve()),
        "MN_MOLECULAR_DESIGN_STUDIO_APP_HOME": str(app_home().resolve()),
        "MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR": str(runs_root().resolve()),
        "MN_MOLECULAR_DESIGN_STUDIO_REFERENCE_DIR": str(reference_root().resolve()),
        **({"PYTHONPATH": os.environ["PYTHONPATH"]} if os.environ.get("PYTHONPATH") else {}),
    }


def queued_workflow_alias(
    function: Callable[..., Any],
    *,
    task_group: str,
    tool: str,
    job_type: str,
) -> Callable[..., Path]:
    """Build a UI-facing alias that queues a workflow using its regular signature."""

    @wraps(function)
    def queue(*args: Any, **kwargs: Any) -> Path:
        requested_cpu_cores = kwargs.pop("queue_cpu_cores", None)
        return enqueue_workflow_call(
            function,
            task_group=task_group,
            tool=tool,
            job_type=job_type,
            args=args,
            kwargs=kwargs,
            cpu_cores=int(requested_cpu_cores) if requested_cpu_cores not in (None, "") else None,
        )

    return queue


def _restore_invocation_value(value: Any) -> Any:
    if isinstance(value, dict):
        if set(value) == {"$path"}:
            return Path(str(value["$path"])).expanduser()
        return {key: _restore_invocation_value(child) for key, child in value.items()}
    if isinstance(value, list):
        return [_restore_invocation_value(child) for child in value]
    return value


def run_workflow_call(run_dir: Path, request: dict[str, Any]) -> Path:
    """Execute a queued call; its first create_job() adopts the queue's run folder."""
    module_name = str(request.get("module") or "")
    function_name = str(request.get("function") or "")
    if not module_name.startswith("mn_molecular_design_studio.engine.workflow_engine.workflows.") or not function_name.startswith("run_"):
        raise ValueError("Worker request names an unsupported workflow function.")
    import importlib

    module = importlib.import_module(module_name)
    function = getattr(module, function_name, None)
    if not callable(function):
        raise ValueError(f"Workflow function is unavailable: {module_name}.{function_name}")
    call_args = [_restore_invocation_value(value) for value in request.get("args") or []]
    call_kwargs = {
        key: _restore_invocation_value(value)
        for key, value in (request.get("kwargs") or {}).items()
    }
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import JobPaths, adopt_next_job_creation

    metadata = read_json(run_dir / "metadata.json")
    job = JobPaths(
        task_group=str(metadata.get("task_group") or run_dir.parent.name),
        run_id=run_dir.name,
        run_dir=run_dir,
    )
    with adopt_next_job_creation(job):
        result = function(*call_args, **call_kwargs)
    if isinstance(result, (list, tuple)):
        return Path(result[0]) if result else run_dir
    return Path(result) if isinstance(result, (str, Path)) else run_dir
