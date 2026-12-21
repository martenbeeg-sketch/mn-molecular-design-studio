"""On-demand history of one visible result. Shared membership alone never proves derivation."""
from __future__ import annotations

from dataclasses import dataclass, field
import json

from . import browser_shortlist as lists
from .database_browser_labels import tool_label
from .small_molecule_scope import library_rows, measures, number


@dataclass(frozen=True)
class Event:
    title: str
    relation: str
    run: str = ""
    date: str = ""
    status: str = ""
    structure: str = ""
    observation: str = ""
    metrics: dict = field(default_factory=dict)
    other: bool = False
    replica: str = ""


def _metrics(values):
    # No raw contexts, filesystem locators, input parameters or report contents.
    return {k: v for k, v in values.items() if isinstance(v, bool) or (
        isinstance(v, (int, float)) and number(v) is not None)}


def _relation(context, sid, digest):
    if context.get("source_reference_kind") == "sequence":
        return "Sequence only", True
    source = context.get("source_structure_id")
    source_hash = context.get("source_structure_digest")
    representation = context.get("representation_id")
    calculation = context.get("calculation_structure_digest") or context.get("structure_digest")
    if sid and source == sid and digest and source_hash and source_hash != digest:
        return "Conflicting source reference", True
    if sid and representation == sid and digest and calculation and calculation != digest:
        return "Different coordinates", True
    if (sid and representation == sid) or (digest and calculation == digest):
        return "This structure", False
    if (source and source == sid) or (digest and source_hash == digest):
        return "Derived from this structure", False
    if source or representation or source_hash or calculation:
        return "Other model or pose" if sid else "Same molecule", True
    return "Structure unverified", True


def _observations(database, user, filters, evidence, pick):
    if not evidence.molecules or not database.path.is_file():
        return []
    sid = digest = oid = ""
    if pick.kind == "model":
        _, sid, _, _, _, oid, digest = pick.ref
    elif pick.kind == "pose":
        sid, digest, oid = pick.ref[2], pick.ref[3], pick.key
    groups = database._visible_ids(user, collection="all", **filters)
    if not evidence.groups.issubset(groups):
        raise ValueError("The saved result changed or access was removed.")
    source_ids = set(evidence.observations)
    events = []
    with database.connection() as conn:
        if not sid and len(evidence.structures) == 1 and not evidence.docking:
            sid = next(iter(evidence.structures))
        if sid and not evidence.docking:
            stored = database.selection_structures(conn, user, [sid])[sid]
            context = json.loads(stored["context"])
            actual = context.get("portable_sha256") or context.get("sha256")
            if digest and actual and digest != actual:
                raise ValueError("This saved structure changed.")
            digest = digest or actual
        rows = conn.execute("""SELECT id, namespace, run_id, created_at, metrics, context
            FROM molecule_observations
            WHERE molecule_id IN (SELECT value FROM json_each(?))
              AND group_id IN (SELECT value FROM json_each(?))
              AND (id IN (SELECT value FROM json_each(?))
                   OR json_extract(context, '$.task_group')='analysis'
                   OR json_extract(context, '$.workflow_role') IN ('post_analysis','design_validation')
                   OR namespace LIKE 'analysis.%')
            ORDER BY created_at,id""", (json.dumps(list(evidence.molecules)), json.dumps(groups),
                                       json.dumps(list(source_ids))))
        for row in rows:
            context = json.loads(row["context"])
            source = row["id"] in source_ids
            structure = context.get("representation_id") or ""
            if source and (not (sid or oid) or (row["id"] == oid if oid else structure == sid)):
                relation, other = ("Selected result" if sid or oid else "Saved result"), False
            elif source:
                relation, other = "Other model or pose", True
            else:
                relation, other = _relation(context, sid, digest)
                structure = context.get("source_structure_id") or structure
            method = row["namespace"]
            status, run, replica = context.get("status"), row["run_id"], ""
            if method.startswith("md.") and source:
                if context.get("replica_index") is not None:
                    replica = str(context["replica_index"])
                relation = "Replica " + replica if replica else "Study"
                if method == "md.production":
                    status = context.get("production_status") or status
                    run = context.get("source_production_run_id") or run
                elif method == "md.analysis":
                    run = context.get("analysis_run_id") or run
                else:
                    run = context.get("endpoint_run_id") or run
            events.append(Event(tool_label(method), relation, str(run), row["created_at"],
                                str(status or ""), structure, row["id"],
                                _metrics(json.loads(row["metrics"])), other, replica))
    return events


def _pose_events(database, user, groups, row):
    from . import scope_analysis, scope_interactions as interactions, scope_interactions_ui as ui
    from .cluster import config

    labels = {key.removeprefix("analysis."): name for key, (name, _) in scope_analysis.METHODS.items()}
    group = [(item, facts) for series in groups.values() for item, facts in series
             if item.run == row["run"] and item.owner == row["owner"]
             and (item.project or "") == (row["project"] or "")] if not row.get("group_id") else []
    more = []
    if row.get("checksum") and database.path.is_file():
        ref = scope_analysis.source_digest(row, row["checksum"])
        more = scope_analysis.followups(database, user, row["project"], ref)
    key = interactions.row_id(row)
    events = []
    try:
        local = config.identity()
        saved = interactions.saved_reports(group, database.root, local, ui._load)
        new, _ = interactions.additional([row], more, database.root, local)
    except (OSError, ValueError, KeyError):
        saved, new = {}, {}
        events.append(Event("Contact map", "Report unavailable", row["run"]))
    if not row.get("group_id"):
        metrics = {row.get("unit") or "Score": row["Score"]} if row.get("Score") is not None else {}
        events.append(Event(tool_label(row["engine"]), "Registered pose", row["run"],
                            status=str(row.get("status") or ""), metrics=metrics))
    for label, keys in (("Interactions", ("Interactions", "H-bonds")), ("PoseBusters", ("PoseBusters",)),
                        ("Pharmit", ("Pharmit (%)",)), ("Rescoring", ("Interface (REU)",))):
        values = {k: row[k] for k in keys if row.get(k) is not None}
        if values or (label == "Interactions" and key in saved):
            status = "Contact map" if label == "Interactions" and key in saved else str(values.get("PoseBusters", ""))
            events.append(Event(label, "Imported with pose", row["run"], status=status, metrics=values))
    for result in reversed(more):
        method = result["method"].removeprefix("analysis.")
        label = labels.get(method, tool_label(method))
        status = result.get("status") or ""
        if method == "native_ligand_interactions" and key in new and new[key][1]["evaluation"] == result["run"]:
            status = "Contact map"
        elif method == "posebusters":
            status = measures(result["metrics"])["PoseBusters"] or status
        events.append(Event(label, "Additional analysis", result["run"], date=result.get("date", ""),
                            status=str(status), observation=result["observation"], metrics=_metrics(result["metrics"])))
    return events


def focus(database, user, filters, anchor, page):
    """Recheck the focused version every time, including on Back."""
    e = anchor.evidence
    if e.screen:
        _, run, candidate, _ = e.screen
        return lists.Pick("screen", anchor.key, (run, candidate))
    if e.docking:
        pose = page.get("pose") or (e.reference[2], e.reference[3], e.reference[5])
        if pose[2] not in e.observations:
            raise ValueError("This pose is no longer available.")
        candidates = [lists.pose(r) for r in library_rows(database, user, filters, observation=pose[2])
                      if (r["molecule_id"], r["group_id"]) == tuple(pose[:2])]
        if len(candidates) != 1:
            raise ValueError("This pose is no longer available.")
        return candidates[0]
    ref = page.get("reference")
    if ref and (ref[2] not in e.molecules or ref[3] not in e.groups or (ref[1] and ref[1] not in e.structures)
                or (ref[5] and ref[5] not in e.observations)):
        raise ValueError("This model is no longer available.")
    return lists.result(anchor.key.removeprefix("result:"), ref)


def history(database, user, filters, groups, anchor, page):
    pick = focus(database, user, filters, anchor, page)
    if page.get("pick") and page["pick"] != pick:
        raise ValueError("This item has changed.")
    events = _observations(database, user, filters, anchor.evidence, pick)
    if pick.kind in {"screen", "pose"}:
        row = lists.resolve_poses([pick], groups, database, user, filters, measurements=True).get(pick)
        if not row:
            raise ValueError("This pose is no longer available.")
        pose_events = _pose_events(database, user, groups, row)
        attached = {e.observation for e in pose_events if e.observation}
        events = [e for e in events if e.observation not in attached] + pose_events
    if not any(not event.other for event in events):
        events.insert(0, Event(anchor.evidence.kind or "Result", "Saved result", date=anchor.date))
    return pick, events
