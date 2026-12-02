"""Versioned OpenMM recipes stored with Studio's replicated metadata."""

import json
import logging
import re
from uuid import uuid4

from mn_molecular_design_studio.cluster.replication import OPENMM_PROTOCOL_KIND, Replica, locked
from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.mn_ligand.openmm_protocols import (
    ROE_BROOKS, make_recipe_version, validate_recipe_version,
)
from mn_molecular_design_studio.runtime import app_home

RECORD_KIND = OPENMM_PROTOCOL_KIND
_MIGRATED = "openmm_protocol_json_import_v1"
_LOGGER = logging.getLogger(__name__)


def _scope_prefix(owner_id):
    if owner_id is None:
        return f"{RECORD_KIND}:shared:"
    if not isinstance(owner_id, str) or not re.fullmatch(r"[a-fA-F0-9_-]{1,128}", owner_id):
        raise ValueError("Invalid protocol owner ID.")
    return f"{RECORD_KIND}:private:{owner_id}:"


def _key(owner_id, record):
    return _scope_prefix(owner_id) + record["id"] + ":" + record["revision"]


def validate_replicated_protocol(key, value):
    """Keep immutable records in their declared account or shared scope."""
    if not isinstance(value, dict) or set(value) != {"owner_id", "protocol"}:
        raise ValueError("Invalid OpenMM protocol version record.")
    record = validate_recipe_version(value["protocol"])
    if key != _key(value["owner_id"], record):
        raise ValueError("OpenMM protocol identity does not match the synchronization key.")


def _store_version(replica, db, owner_id, record):
    key = _key(owner_id, record)
    if db.execute("SELECT 1 FROM records WHERE key=?", (key,)).fetchone() is None:
        replica._write(db, key, RECORD_KIND, {"owner_id": owner_id, "protocol": record})
        return True
    return False


def migrate_legacy_openmm_protocols(replica=None):
    """Import immutable versions from earlier workstation-local JSON catalogs."""
    replica = replica if replica is not None else Replica()
    if replica.state(_MIGRATED, False):
        return 0
    home = app_home()
    paths = [(None, path) for path in (home / "shared-openmm-protocols").glob("*.json")]
    paths.extend((path.parent.parent.name, path) for path in (home / "users").glob("*/openmm-protocols/*.json"))
    count = 0
    with locked(), replica.db() as db:
        if db.execute("SELECT 1 FROM state WHERE key=?", (_MIGRATED,)).fetchone() is not None:
            return 0
        for owner_id, path in paths:
            try:
                _scope_prefix(owner_id)
                versions = json.loads(path.read_text(encoding="utf-8"))["versions"]
                if not isinstance(versions, list) or not versions:
                    raise ValueError("Protocol has no saved versions.")
                records = [validate_recipe_version(record) for record in versions]
                if any(record["id"] != path.stem for record in records):
                    raise ValueError("Protocol version differs from its saved file identity.")
            except (OSError, KeyError, TypeError, ValueError) as exc:
                _LOGGER.warning("Could not import legacy OpenMM protocol %s: %s", path, exc)
                continue
            for record in records:
                count += _store_version(replica, db, owner_id, record)
        db.execute("INSERT INTO state VALUES (?, 'true')", (_MIGRATED,))
    return count


def _records(db, prefix):
    rows = db.execute(
        "SELECT value FROM records WHERE kind='openmm_protocol_version' AND key>=? AND key<?",
        (prefix, prefix + "\U0010ffff"),
    )
    return [json.loads(row[0])["protocol"] for row in rows]


def current_protocol_versions(records):
    latest = {}
    for record in records:
        latest[record["id"]] = max(latest.get(record["id"], 0), record["version"])
    # One revision per content digest, so concurrent saves can both survive.
    return sorted(
        (record for record in records if record["version"] == latest[record["id"]]),
        key=lambda record: (record["name"].casefold(), record["id"], record["revision"]),
    )


def openmm_protocol_catalog(owner_id=None, *, include_history=False):
    """Return shared presets and the signed-in account's personal versions."""
    replica = Replica()
    migrate_legacy_openmm_protocols(replica)
    with replica.db() as db:
        shared = _records(db, _scope_prefix(None))
        personal = _records(db, _scope_prefix(owner_id)) if owner_id else []
    if include_history:
        def sort_versions(records):
            return sorted(records, key=lambda record: (record["name"].casefold(), record["id"], -record["version"], record["revision"]))

        return sort_versions(shared), sort_versions(personal)
    return current_protocol_versions(shared), current_protocol_versions(personal)


def list_openmm_protocols(owner_id):
    return openmm_protocol_catalog(owner_id)[1]


def list_shared_openmm_protocols():
    return openmm_protocol_catalog()[0]


def save_openmm_protocol(owner_id, name, recipe, *, base=ROE_BROOKS, previous=None):
    if owner_id is None:
        raise ValueError("Sign in to save a personal OpenMM protocol.")
    return _save_protocol(owner_id, name, recipe, base=base, previous=previous)


def publish_openmm_protocol(user, name, recipe, *, base, previous=None):
    from mn_molecular_design_studio.pipeline_graph import can_edit_shared_templates

    if not can_edit_shared_templates(user):
        raise PermissionError("Only Research Instructor can publish shared OpenMM protocols.")
    return _save_protocol(None, name, recipe, base=base, previous=previous)


def _save_protocol(owner_id, name, recipe, *, base, previous):
    previous = validate_recipe_version(previous) if previous is not None else None
    protocol_id = previous["id"] if previous else uuid4().hex
    prefix = _scope_prefix(owner_id) + protocol_id + ":"
    replica = Replica()
    migrate_legacy_openmm_protocols(replica)
    with locked(), replica.db() as db:
        heads = current_protocol_versions(_records(db, prefix))
        if previous and (previous not in heads or base != previous["base"]):
            raise ValueError("This protocol has a newer saved version. Select the latest version and edit it again.")
        record = make_recipe_version(protocol_id, previous["version"] + 1 if previous else 1, name, recipe, base=base)
        if previous and (previous["recipe"], previous["name"]) == (record["recipe"], record["name"]):
            return previous
        _store_version(replica, db, owner_id, record)
    return record
