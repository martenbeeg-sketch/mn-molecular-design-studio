"""Opt-in collection boundaries for bulk campaigns and their child jobs.

Policy-less historical jobs remain available in Results without automatic
Database ingestion. A restricted run can only be promoted through a separately
created, explicitly selected collection snapshot. Context scopes are
process-local: a scheduler controller must persist/inherit the policy before
dispatching a child; context variables do not cross processes.
"""
from __future__ import annotations

import json
from contextlib import contextmanager
from contextvars import ContextVar
from pathlib import Path
from functools import wraps
import inspect

_MODES = {"automatic": 0, "manual": 1, "none": 2}
_CURRENT = ContextVar("studio_database_collection_policy", default=None)
_DOCKING_OPT_IN = ContextVar("studio_docking_import_choice", default=None)
POLICY_KEY = "database_collection_policy"
PARENT_KEY = "database_collection_parent"
DOCKING_ADMISSION_KEY = "admit_scored_docking_outputs"


def controlled_import(function):
    """Apply a docking tile's import choice to synchronous/direct execution too."""
    signature = inspect.signature(function)

    @wraps(function)
    def wrapped(*args, **kwargs):
        parameter = signature.parameters.get("import_to_database")
        default = (
            parameter.default
            if parameter and parameter.default is not inspect.Parameter.empty
            else True
        )
        enabled = signature.bind_partial(*args, **kwargs).arguments.get("import_to_database", default)
        if type(enabled) is not bool:
            raise ValueError("Import into Database must be true or false.")
        token = _DOCKING_OPT_IN.set(enabled)
        try:
            with collection_scope("automatic" if enabled else "manual"):
                return function(*args, **kwargs)
        finally:
            _DOCKING_OPT_IN.reset(token)
    return wrapped


def validate_policy(mode):
    if not isinstance(mode, str) or mode not in _MODES:
        raise ValueError("Database collection policy must be automatic, manual, or none.")
    return mode


def default_policy_for_workflow(workflow_id):
    """Declare ingestion only for known workflow purposes; unknown stays Results-only."""
    workflow = str(workflow_id or "").strip().casefold()
    if workflow == "analysis.ligand_pose_assessment":
        return "manual"
    if workflow.startswith(("design.", "sequence.", "ligand.generation.")):
        return "automatic"
    if workflow.startswith(("analysis.", "refolding.", "ligand.docking.", "ligand.affinity.",
                            "ligand.md.", "simulation.")):
        return "automatic"
    return "manual"


def default_policy_for_job(metadata):
    """Infer purpose only from the job's explicit task group and job type."""
    group = str(metadata.get("task_group") or "").strip().casefold()
    job_type = str(metadata.get("job_type") or "").strip().casefold()
    if group == "analysis" and job_type == "analysis":
        return "manual" if metadata.get("tool") == "ligand_pose_assessment" else "automatic"
    if group == "design" and job_type in {"design_generation", "design_campaign", "sequence_design"}:
        return "automatic"
    if group == "refolding-validation" and job_type in {"complex_refolding", "monomer_refolding"}:
        return "automatic"
    if group == "refolding" and job_type == "rfd4_structure_prediction":
        return "automatic"
    if group == "ligand-docking" and job_type in {"ligand_docking", "ligand_affinity"}:
        return "automatic"
    if group in {"ligand-affinity", "ligand-md", "md-analysis", "simulation"}:
        return "automatic"
    return "manual"


@contextmanager
def collection_scope(mode="manual"):
    mode = validate_policy(mode)
    outer = _CURRENT.get()
    mode = max((mode, outer or "automatic"), key=_MODES.__getitem__)
    token = _CURRENT.set(mode)
    try:
        yield
    finally:
        _CURRENT.reset(token)


def tag_created_metadata(metadata):
    # New jobs must opt into output ingestion. A missing policy used to mean
    # automatic, which made every new workflow an implicit Database writer.
    mode = _CURRENT.get()
    if mode is None:
        mode = validate_policy(metadata.get(POLICY_KEY, default_policy_for_job(metadata)))
    existing = validate_policy(metadata.get(POLICY_KEY, mode))
    metadata[POLICY_KEY] = max((mode, existing), key=_MODES.__getitem__)
    import_choice = _DOCKING_OPT_IN.get()
    if import_choice is not None and metadata.get("job_type") == "ligand_docking":
        if import_choice and metadata[POLICY_KEY] == "automatic":
            metadata[DOCKING_ADMISSION_KEY] = True
        else:
            metadata.pop(DOCKING_ADMISSION_KEY, None)


def _object(path):
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return {}
    if not isinstance(data, dict):
        raise ValueError(f"Invalid collection policy metadata: {path}")
    return data


def _collection_parent(value):
    """Accept legacy absolute paths and local references written by jobs.write_json."""
    from .engine.workflow_engine.core.portable_paths import resolve_stored_path
    from .runtime import app_home, runs_root

    unavailable = "The collection-policy parent is unavailable."
    if not isinstance(value, str):
        raise ValueError(unavailable)
    path = Path(value)
    if not path.is_absolute():
        # A parent is a job directory, never a relative path or a remote artifact.
        scheme, separator, relative = value.partition(":///")
        roots = {"runs": runs_root, "app": app_home}
        if (scheme not in roots or not separator or not relative or relative.startswith("/")
                or ".." in Path(relative).parts or "?" in relative or "#" in relative):
            raise ValueError(unavailable)
        root = roots[scheme]()
        path = resolve_stored_path(value, must_exist=True)
        if path is None or not path.resolve().is_relative_to(root):
            raise ValueError(unavailable)
    if not (path / "metadata.json").is_file():
        raise ValueError(unavailable)
    return path


def policy_for_run(run_dir, _seen=None):
    run_dir = Path(run_dir).resolve()
    seen = set() if _seen is None else _seen
    if run_dir in seen or len(seen) >= 32:
        raise ValueError("Cycle or excessive depth in collection policy inheritance.")
    seen.add(run_dir)
    metadata = _object(run_dir / "metadata.json")
    marker = _object(run_dir / "molecular_design_studio.json")
    modes = [validate_policy(data[POLICY_KEY]) for data in (metadata, marker) if POLICY_KEY in data]
    if parent := metadata.get(PARENT_KEY):
        modes.append(policy_for_run(_collection_parent(parent), seen))
    # Policy-less historical runs stay available in Results but are not
    # treated as affirmative evidence that their outputs belong in Library.
    return max(modes or ["manual"], key=_MODES.__getitem__)


def automatic_collection_allowed(run_dir):
    return policy_for_run(run_dir) == "automatic"


def set_run_policy(run_dir, mode="manual", *, parent_run_dir=None):
    """Persist before execution/dispatch. Restriction cannot be loosened here."""
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json, write_json
    run_dir = Path(run_dir).resolve()
    metadata_path = run_dir / "metadata.json"
    if not metadata_path.is_file():
        raise ValueError("Create the job before assigning a collection policy.")
    metadata = read_json(metadata_path)
    modes = [validate_policy(mode), policy_for_run(run_dir)]
    if parent_run_dir is not None:
        parent = Path(parent_run_dir).resolve()
        if parent == run_dir or not (parent / "metadata.json").is_file():
            raise ValueError("Choose an existing, different parent job.")
        # Also checks for cycles through the prospective parent.
        modes.append(policy_for_run(parent, {run_dir}))
        metadata[PARENT_KEY] = str(parent)
    metadata[POLICY_KEY] = max(modes, key=_MODES.__getitem__)
    write_json(metadata_path, metadata)
    return metadata[POLICY_KEY]
