"""Private and curated OpenMM protocols with immutable revisions."""

import fcntl
import json
from uuid import uuid4

from mn_molecular_design_studio.auth import user_input_root
from mn_molecular_design_studio.cluster.config import atomic_json
from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.mn_ligand.openmm_protocols import (
    ROE_BROOKS, make_recipe_version, validate_recipe_version,
)
from mn_molecular_design_studio.runtime import app_home


def _library(owner_id):
    return user_input_root(owner_id).parent / "openmm-protocols"


def _versions(path):
    saved = json.loads(path.read_text(encoding="utf-8"))
    versions = saved.get("versions") if isinstance(saved, dict) else None
    if not isinstance(versions, list) or not versions:
        raise ValueError(f"Protocol {path.stem} has no saved versions.")
    return [validate_recipe_version(record) for record in versions]


def list_openmm_protocols(owner_id):
    """Return each protocol's latest revision. Saved pipeline snapshots pin older ones."""
    return _latest_versions(_library(owner_id))


def _shared_library():
    return app_home() / "shared-openmm-protocols"


def list_shared_openmm_protocols():
    return _latest_versions(_shared_library())


def _latest_versions(root):
    records = [_versions(path)[-1] for path in root.glob("*.json")]
    return sorted(records, key=lambda record: (record["name"].casefold(), record["id"]))


def save_openmm_protocol(owner_id, name, recipe, *, base=ROE_BROOKS, previous=None):
    return _save_protocol(_library(owner_id), name, recipe, base=base, previous=previous)


def publish_openmm_protocol(user, name, recipe, *, base, previous=None):
    from mn_molecular_design_studio.pipeline_graph import can_edit_shared_templates

    if not can_edit_shared_templates(user):
        raise PermissionError("Only Research Instructor can publish shared OpenMM protocols.")
    return _save_protocol(_shared_library(), name, recipe, base=base, previous=previous)


def _save_protocol(root, name, recipe, *, base, previous):
    previous = validate_recipe_version(previous) if previous is not None else None
    root.mkdir(mode=0o700, exist_ok=True)
    protocol_id = previous["id"] if previous else uuid4().hex
    path = root / f"{protocol_id}.json"
    with (root / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        history = _versions(path) if path.is_file() else []
        latest = history[-1] if history else None
        if previous and (not latest or latest["revision"] != previous["revision"] or base != latest["base"]):
            raise ValueError("This protocol has a newer saved version. Select the latest version and edit it again.")
        record = make_recipe_version(protocol_id, len(history) + 1, name, recipe, base=base)
        if latest and (latest["recipe"], latest["name"]) == (record["recipe"], record["name"]):
            return latest
        atomic_json(path, {"versions": [*history, record]})
    return record
