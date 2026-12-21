"""Saved result receipts and local integrity checks. Never fetch missing peer files on inspection."""
from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
import socket

from . import molecular_database_results as results
from .molecular_database import _json
from .result_registration_analysis import contact_report


@dataclass
class Verification:
    records: int = 0
    structures: int = 0
    reports: int = 0
    analyses: int = 0
    missing: int = 0
    pending: int = 0


def verify(database, user, group_id):
    """Check links, owned bytes and copied report bundles without trusting an origin flag."""
    state = Verification()
    with database.connection() as conn:
        group = database._group(conn, group_id, user)
        receipt = group["origin"].get("result_registration")
        if not receipt:
            raise ValueError("This collection does not have a Results receipt.")
        rows = conn.execute(
            "SELECT id,context FROM molecule_observations WHERE group_id=? "
            "AND json_extract(context,'$.result_record') IS NOT NULL", (group_id,)).fetchall()
        reports, required, targets = [], set(), set()
        for row in rows:
            context = json.loads(row["context"])
            if context.get("result_analysis"):
                state.analyses += 1
            else:
                state.records += 1
            if context.get("native_report"):
                reports.append(row["id"])
            if ref := context.get("representation_id"):
                required.add(ref)
            if target := context.get("target_structure_id"):
                targets.add(target)
        state.missing += abs(receipt["count"] - state.records)
        state.missing += max(0, receipt.get("analyses", 0) - state.analyses)
        structures = []
        for row in conn.execute(
                "SELECT s.* FROM molecule_structures s WHERE s.group_id=? OR s.id IN (SELECT value FROM json_each(?))",
                (group_id, _json(sorted(targets)))):
            if row["group_id"] != group_id:
                try:
                    database._group(conn, row["group_id"], user)
                except PermissionError:
                    continue
            structures.append(row)
    retained = {row["id"] for row in structures if row["group_id"] == group_id}
    state.missing += max(len(required - retained), receipt["structures"] - len(retained))
    state.missing += len(targets - {r["id"] for r in structures})
    for row in structures:
        if row["path"].startswith("cluster-library://"):
            state.pending += 1
            continue
        path = Path(row["path"])
        try:
            if not path.resolve().is_relative_to((database.root / "molecular_files").resolve()):
                raise ValueError("Not retained locally")
            database._verified_structure_content(row, path)
        except (ValueError, OSError):
            state.missing += 1
        else:
            state.structures += 1
    for report in reports:
        try:
            if not contact_report(database, user, report):
                raise ValueError("Missing report")
        except (KeyError, OSError, TypeError, ValueError):
            state.missing += 1
        else:
            state.reports += 1
    return state


def source_reference(group, user):
    """Navigate only to the recorded owner. A same-named local run is never a peer fallback."""
    from .runtime import runs_root
    from .cluster import config

    origin = group["origin"]
    task, run_id = origin["task_group"], origin["run_id"]
    for part in (task, run_id):
        if not part or Path(part).name != part or part in (".", ".."):
            raise ValueError("Invalid source reference.")
    reference = f"{task}/{run_id}"
    if node := origin.get("_replica_node"):
        return "cluster:" + config.job_id(node, reference)
    if origin.get("source_workstation") != socket.gethostname():
        raise ValueError("This run is on another workstation.")
    _, _, _, owner, project = results._authorized_run(runs_root() / task / run_id, user)
    if owner != origin.get("owner_id") or project != origin.get("project_id"):
        raise PermissionError("The original run has changed ownership.")
    return reference
