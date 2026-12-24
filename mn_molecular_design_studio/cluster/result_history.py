"""Presentation of historical Results records, independent of execution status."""
from __future__ import annotations

import hashlib
import json
import logging
import re
import time
from datetime import datetime
from functools import lru_cache
from pathlib import Path

from . import config

LABEL_KIND = "result_label"
LABEL_FEATURE = "result-labels.v1"
_LABELS = ("Retired", "Test")
_LEGACY_IMPORTED = "result-labels-imported.v1"

# Exact workstation + task group + run identities verified against temporary
# test workspaces in the December 2026 audit. Never infer intent from a title,
# a project name, an old date, or a missing folder.
_AUDITED_TESTS = {
    "c0cd114de36d8f428b70ccdb4cfeca7a63d02f29804c9290d0aba71164c78db4",
    "cd81848f3e48e74bc42c2170c17ba4876c5b44b7417c6f5862326bc9174674e3",
    "d100be5fb3e3ef3e28e48500b5a87cb703bd44846055bccbe98afdb31b948f37",
    "efd5d92039865cad42fe29cfa066635fbfa0c4614f4da58fab058bfdad677f95",
    "5c5a722b4818740ff30db224cba6ef50bb21ff5bd33d3debf9615fcb8248480e",
    "ccc7a72c1ab535a25f1b10abab6554c353c6a30a115cae6408bf9e1855b9ad46",
    "dd2713bf15272027217184afbc1dd148a24bb38944f4ba573dc432469841a540",
}


def fingerprint(node_id, reference):
    return hashlib.sha256(f"{node_id}/{reference}".encode()).hexdigest()


def identity(row):
    return fingerprint(row.get("node_id"), f"{row.get('task_group')}/{row.get('run_id')}")


def _component(value):
    return isinstance(value, str) and re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]*", value)


def _regular(path: Path) -> bool:
    # The supplied root is already resolved. Never follow provenance paths or
    # symlinks in the migration tree, even if they point back inside the root.
    try:
        return path.resolve() == path and path.is_file()
    except (OSError, RuntimeError):
        return False


def _read(path: Path) -> dict:
    try:
        if _regular(path):
            value = json.loads(path.read_text(encoding="utf-8"))
            if isinstance(value, dict):
                return value
    except (OSError, ValueError, RecursionError, RuntimeError):
        pass
    return {}


def _records(value):
    return [v for v in value if isinstance(v, dict)] if isinstance(value, list) else []


def _source_group(folder: Path, run: str, role: str) -> str | None:
    marker = _read(folder / "mn_ligand_migration.json")
    if (marker.get("source_application") != "MN-Ligand" or marker.get("source_run_id") != run
            or marker.get("role") != role):
        return None
    original = _read(folder / "metadata.json").get("legacy_migration")
    if not isinstance(original, dict) or original.get("source_run_id") != run:
        return None
    group = original.get("source_task_group")
    if not _component(group):
        return None
    if _regular(folder / "result.json"):
        return group
    # Some imported structure prerequisites predate result.json.
    if role == "dependency" and group == "structure-jobs" and _regular(folder / "artifacts.json"):
        if any(path.suffix.lower() in {".pdb", ".sdf", ".cif"} and _regular(path)
               for path in folder.rglob("*")):
            return group
    return None


def migration_targets(node_id: str) -> dict[str, str]:
    """Inspect only this workstation's Studio workdir on full catalog reports."""
    from mn_molecular_design_studio.runtime import runs_root

    root = runs_root()
    index = root / "_mn_ligand_migration" / "aggregate_index.json"
    try:
        if _regular(index):
            # Also recheck the underlying files when the index is unchanged.
            return _scan(node_id, root, index.stat().st_mtime_ns, int(time.monotonic() // 60))
    except (OSError, RuntimeError):
        pass
    return {}


@lru_cache(maxsize=2)
def _scan(node_id: str, root: Path, _mtime: int, _minute: int) -> dict[str, str]:
    index = _read(root / "_mn_ligand_migration" / "aggregate_index.json")
    mappings = index.get("source_run_to_job")
    if index.get("schema_version") != 1 or not isinstance(mappings, dict):
        return {}
    targets = {}
    seen = set()
    for entry in _records(index.get("jobs")):
        group, job = entry.get("task_group"), entry.get("job_id")
        if not (_component(group) and _component(job) and job.startswith("mnligand-")):
            continue
        reference = f"{group}/{job}"
        folder = root / reference
        if entry.get("path") != reference or not _regular(folder / "result.json"):
            continue
        ids = _read(folder / "mn_ligand_aggregate.json").get("source_run_ids")
        if not isinstance(ids, list) or ids != entry.get("source_run_ids"):
            continue
        for run in ids:
            if not _component(run):
                continue
            if run in seen:
                targets.pop(run, None)
                continue
            seen.add(run)
            source = _source_group(folder / "artifacts" / "replicates" / run, run, "result")
            mapping = mappings.get(run)
            if (source and isinstance(mapping, dict) and mapping.get("job_id") == job
                    and mapping.get("path") == reference):
                targets[run] = (f"{source}/{run}", fingerprint(node_id, reference))
    for entry in _records(index.get("dependencies")):
        group, run = entry.get("task_group"), entry.get("run_id")
        if not (_component(group) and _component(run)):
            continue
        if run in seen or run in mappings:
            targets.pop(run, None)
            continue
        seen.add(run)
        path = f"_mn_ligand_migration/dependencies/{group}/{run}"
        if entry.get("path") == path and _source_group(root / path, run, "dependency") == group:
            targets[run] = (f"{group}/{run}", "prerequisite")
    # Only the owner sends this to the coordinator. No source path or target
    # name is disclosed to a user who cannot read the replacement job.
    return dict(targets.values())


def valid_target(value):
    return isinstance(value, str) and (value == "prerequisite" or bool(re.fullmatch("[a-f0-9]{64}", value)))


def unconfirmed(row):
    """Keep ambiguous historical statuses distinct from cancellations and live work."""
    if (row.get("status") not in {"queued", "paused", "running"} or not row.get("node_id")
            or not row.get("run_id") or row.get("task_group") in (None, "pending")):
        return False
    idle_at = row.get("scheduler_idle_at")
    # Store verifies freshness at fetch time. Keep the category stable while
    # browsing the same snapshot, including on slow connections.
    if type(idle_at) not in (int, float):
        return False
    try:
        updated = datetime.fromisoformat(row.get("updated_at") or row.get("created_at"))
    except (TypeError, ValueError):
        return False
    return updated.tzinfo is not None and idle_at - updated.timestamp() >= 86400


def category(row, labels=None):
    if unconfirmed(row):
        return "Unconfirmed"
    if (row.get("status") not in ("completed", "succeeded", "failed", "cancelled", "canceled")
            or row.get("data_state") != "not_found"):
        return "Current"
    if valid_target(row.get("migration_target")):
        return "Migrated"
    key = identity(row)
    if key in _AUDITED_TESTS:
        return "Test"
    label = labels.get(key) if labels is not None else row.get("history_label")
    return label if label in _LABELS else "Unavailable"


def replacements(rows):
    """Resolve opaque targets only against the viewer's accessible current rows."""
    return {identity(row): row for row in rows
            if not row.get("hidden") and row.get("data_state", "present") == "present"
            and row.get("status") in {"completed", "succeeded"}
            and row.get("availability") == "online" and row.get("node_id")
            and row.get("task_group") and row.get("run_id")}


def replacement(row, lookup):
    target = lookup.get(row.get("migration_target")) if category(row, {}) == "Migrated" else None
    if target and target.get("node_id") == row.get("node_id"):
        reference = f"{target['task_group']}/{target['run_id']}"
        if target.get("local_reference", reference) == reference:
            return target
    return None


def validate_label_record(key, value):
    """Only share a workstation-qualified fingerprint and a label or clear."""
    if not re.fullmatch(LABEL_KIND + ":[0-9a-f]{64}", key):
        raise ValueError("Invalid Results label identity.")
    if value is not None and (not isinstance(value, dict) or set(value) != {"label"}
                              or value["label"] not in _LABELS):
        raise ValueError("Invalid Results label.")


def migrate_local_labels(replica):
    """Seed older JSON choices once without overwriting newer edits or clears."""
    from .replication import locked

    path = config.home() / "result-labels.json"
    if not path.is_file() or replica.state(_LEGACY_IMPORTED, False):
        return
    try:
        labels = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(labels, dict):
            raise ValueError("Invalid Results labels.")
    except (OSError, ValueError):
        logging.getLogger(__name__).warning("Could not import the previous Results labels. Will retry.")
        return
    with locked(), replica.db() as db:
        if db.execute("SELECT 1 FROM state WHERE key=?", (_LEGACY_IMPORTED,)).fetchone():
            return
        for digest, label in labels.items():
            key = LABEL_KIND + ":" + digest
            value = {"label": label}
            try:
                validate_label_record(key, value)
            except ValueError:
                logging.getLogger(__name__).warning("Skipping an invalid legacy Results label.")
                continue
            if not db.execute("SELECT 1 FROM records WHERE key=?", (key,)).fetchone():
                # Version 1 is reserved for old local preferences. A late
                # workstation upgrade cannot resurrect a cleared label.
                replica._write(db, key, LABEL_KIND, value, counter=1)
        db.execute("INSERT INTO state VALUES (?, 'true')", (_LEGACY_IMPORTED,))


def load_labels():
    from .replication import Replica

    replica = Replica()
    migrate_local_labels(replica)
    with replica.db() as db:
        return {key.split(":", 1)[1]: json.loads(value)["label"] for key, value in db.execute(
            "SELECT key,value FROM records WHERE key GLOB 'result_label:*' AND value!='null'"
        )}


def attach_labels(rows):
    """Decorate only the caller's authorized catalog page, never the job payload."""
    labels = None
    for row in rows:
        row.pop("history_label", None)
        if category(row, {}) != "Unavailable":
            continue
        if labels is None:
            labels = load_labels()
        if label := labels.get(identity(row)):
            row["history_label"] = label


def set_label(user, row, label, *, expected=None):
    from mn_molecular_design_studio.database_actions_ui import read_only_workspace
    from .replication import Replica, locked

    if user.get("role") != "admin" or user.get("mcp_session") or read_only_workspace():
        raise PermissionError("Only an administrator can edit Results labels.")
    if (category(row, {}) != "Unavailable" or label not in (*_LABELS, "Unavailable")
            or not all(row.get(field) for field in ("node_id", "task_group", "run_id"))):
        raise ValueError("Only unresolved history records can be labelled.")
    replica = Replica()
    migrate_local_labels(replica)
    key = LABEL_KIND + ":" + identity(row)
    with locked(), replica.db() as db:
        previous = db.execute("SELECT value FROM records WHERE key=?", (key,)).fetchone()
        current = (json.loads(previous[0]) if previous else None) or {}
        current_label = current.get("label", "Unavailable")
        if label == current_label:
            return
        if expected is not None and expected != current_label:
            raise ValueError("This label has changed. Refresh Results and try again.")
        # Reserve the lowest version for legacy imports even on an empty peer.
        db.execute("INSERT OR IGNORE INTO state VALUES ('clock','1')")
        value = None if label == "Unavailable" else {"label": label}
        replica._write(db, key, LABEL_KIND, value)
