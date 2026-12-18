"""Presentation of historical Results records, independent of execution status."""
from __future__ import annotations

import hashlib
import json
import re
import time
from functools import lru_cache
from pathlib import Path

from . import config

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


def category(row, labels):
    if (row.get("status") not in ("completed", "succeeded", "failed", "cancelled", "canceled")
            or row.get("data_state") != "not_found"):
        return "Current"
    if valid_target(row.get("migration_target")):
        return "Migrated"
    key = identity(row)
    if key in _AUDITED_TESTS:
        return "Test"
    return labels.get(key, "Unavailable")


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


def load_labels():
    """Admin classifications are presentation preferences for this installation."""
    try:
        labels = json.loads((config.home() / "result-labels.json").read_text(encoding="utf-8"))
    except FileNotFoundError:
        return {}
    if not isinstance(labels, dict) or any(v not in ("Test", "Retired") for v in labels.values()):
        raise ValueError("Invalid Results labels.")
    return labels


def set_label(user, row, label):
    import fcntl
    from mn_molecular_design_studio.database_actions_ui import read_only_workspace

    if user.get("role") != "admin" or read_only_workspace():
        raise PermissionError("Only an administrator can edit Results labels.")
    if (category(row, {}) != "Unavailable" or label not in ("Test", "Retired", "Unavailable")
            or not all(row.get(field) for field in ("node_id", "task_group", "run_id"))):
        raise ValueError("Only unresolved history records can be labelled.")
    path = config.home() / "result-labels.json"
    with path.with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        labels = load_labels()
        if label == "Unavailable":
            labels.pop(identity(row), None)
        else:
            labels[identity(row)] = label
        config.atomic_json(path, labels)
