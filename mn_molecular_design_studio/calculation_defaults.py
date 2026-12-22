"""Local starting values for supported jobs and the New pipeline action."""

import json

from . import candidate_execution, workspace

# Admission, placement, GPU IDs, batching and tool-specific options belong to the job.
PIPELINE_FIELDS = ("cpu_cores", "min_vram_gb", "max_in_flight", "ram_gb", "retries")


def factory():
    return _values({})


def _values(payload):
    saved = payload.get("pipeline_defaults", {})
    if not isinstance(saved, dict) or saved.keys() - set(PIPELINE_FIELDS):
        raise ValueError("Unsupported pipeline defaults in the local settings file.")
    policy = candidate_execution.policy(saved)
    for key in ("ram_gb", "min_vram_gb"):
        policy[key] = float(policy[key])
    workers = payload.get("parallel_cpu_workers", workspace.DEFAULT_PARALLEL_CPU_WORKERS)
    return {"parallel_cpu_workers": workspace.validate_workers(workers),
            **{name: policy[name] for name in PIPELINE_FIELDS}}


def load(home=None):
    try:
        payload = json.loads(((home or workspace._studio_home()) / "settings.json").read_text(encoding="utf-8"))
    except FileNotFoundError:
        payload = {}
    if not isinstance(payload, dict):
        raise ValueError("Check the local Studio settings file before saving.")
    return _values(payload)


def save(home, before, proposal):
    if proposal.keys() != factory().keys():
        raise ValueError("Choose only the supported calculation defaults.")
    pipeline = {k: proposal[k] for k in PIPELINE_FIELDS}
    updates = {"parallel_cpu_workers": proposal["parallel_cpu_workers"], "pipeline_defaults": pipeline}
    _values(updates)
    with workspace.edit_settings(home) as payload:
        if _values(payload) != before:
            raise ValueError("Another administrator saved new calculation defaults. Reload before editing.")
        payload.update(updates)


def new_pipeline_settings():
    """Only seed a brand-new builder draft. Old graphs never consult local preferences."""
    defaults = load()
    original = factory()
    return {k: defaults[k] for k in PIPELINE_FIELDS if defaults[k] != original[k]}
