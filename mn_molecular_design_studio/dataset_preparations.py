"""Private, immutable review snapshots of one verified protein preparation."""
from __future__ import annotations

import json
import uuid

from mn_molecular_design_studio import datasets
from mn_molecular_design_studio.molecular_database import MolecularDatabase, _json, _now
from mn_molecular_design_studio.preparation_history import COORDINATE_SUFFIXES, sha256, validate_history


STATES = {"pending": "Awaiting review", "approved": "Approved", "declined": "Declined", "withdrawn": "Withdrawn"}


def release(group):
    return group["origin"].get("preparation_release") or {}


def _verified(database, user, gid, mid, sid):
    with database.connection() as connection:
        record = database.selection_structures(connection, user, [sid])[sid]
        if (record["group_id"], record["molecule_id"]) != (gid, mid):
            raise ValueError("Select the exact preparation in this dataset.")
        row = connection.execute("SELECT components FROM molecule_members WHERE group_id=? AND molecule_id=?",
                                 (gid, mid)).fetchone()
        if not any(item["type"] == "protein" for item in json.loads(row[0])):
            raise ValueError("Select a protein structure.")
    path = database.structure_file(user, sid)
    if path.suffix.lower() not in COORDINATE_SUFFIXES:
        raise ValueError("Select PDB or mmCIF coordinates.")
    return path, json.loads(record["context"])


def save_version(database, user, gid, mid, sid, name, *, submit=False):
    """Reuse the identity and snapshot exactly one file. Keep the parent dataset untouched."""
    writer = MolecularDatabase(database.root)
    source = writer.group(gid, user)
    path, context = _verified(writer, user, gid, mid, sid)
    origin = datasets.input_origin(user)
    digest = sha256(path.read_bytes())
    if not name.strip():
        raise ValueError("Give the version a name.")
    if submit:
        if source["owner_id"] != user["id"] or release(source):
            raise PermissionError("Save your own personal version before submitting it for review.")
        history = validate_history(context.get("preparation_history"), digest)
        origin["preparation_release"] = {
            "version": 1, "state": "pending", "sha256": digest, "submitted_at": _now(),
            "history_sha256": sha256(_json(history).encode()), "submitted_by": user["id"],
        }
        name = f"{name.strip()[:230]} · {digest[:10]}"
    key = writer.create_group_with_members(user, name, [mid], source_groups={mid: gid},
        source_structures=[(gid, mid, sid)], origin=origin,
        member_origins={mid: ["Preparation"]} if context.get("preparation_history") else None)
    return writer.group(key, user)


def review(database, user, gid, decision, *, expected_revision, note=""):
    """Approve, decline or withdraw a snapshot on its source node with an optimistic revision check."""
    writer = MolecularDatabase(database.root)
    with writer.connection() as connection:
        connection.execute("BEGIN IMMEDIATE")
        group = writer._group(connection, gid, user)
        info = release(group)
        if not info or group["origin"].get("_replica_node"):
            raise PermissionError("Review this preparation on its source workstation.")
        if datasets.source_revision(group) != expected_revision:
            raise datasets.DatasetConflictError("This review changed. Open the latest version before continuing.")
        admin = user.get("role") == "admin"
        if decision == "withdrawn":
            if not admin and group["owner_id"] != user["id"]:
                raise PermissionError("Only the submitter or an administrator can withdraw a version.")
            if info["state"] not in {"pending", "approved"}:
                raise ValueError("This version is no longer active.")
        elif decision in {"approved", "declined"}:
            if not admin:
                raise PermissionError("Only administrators can review lab preparations.")
            if info["state"] != "pending":
                raise ValueError("This version has already been reviewed.")
        else:
            raise ValueError("Unknown preparation review action.")
        if decision == "approved":
            rows = connection.execute("SELECT * FROM molecule_structures WHERE group_id=?", (gid,)).fetchall()
            if len(rows) != 1 or connection.execute(
                "SELECT count(*) FROM molecule_members WHERE group_id=?", (gid,)).fetchone()[0] != 1:
                raise ValueError("A review must cover exactly one structure.")
            content, _ = writer._read_authorized_structure(rows[0], user)
            history = validate_history(json.loads(rows[0]["context"]).get("preparation_history"), sha256(content))
            if info["sha256"] != sha256(content) or info["history_sha256"] != sha256(_json(history).encode()):
                raise ValueError("The reviewed coordinates or history have changed.")
        now = _now()
        details = {"state": decision, "by": user["id"], "at": now, "note": note.strip()[:500]}
        info = {**info, "state": decision, "decisions": [*info.get("decisions", []), details]}
        sharing = {"version": 1, "visibility": "lab" if decision == "approved" else "personal",
                   "projects": [], "updated_by": user["id"], "updated_at": now}
        registration = {**datasets.registration(group), "revision": uuid.uuid4().hex, "sharing": sharing}
        origin = {**group["origin"], "preparation_release": info, "dataset_registration": registration}
        connection.execute("UPDATE molecule_groups SET origin=?,updated_at=? WHERE id=?", (_json(origin), now, gid))
    return writer.group(gid, user)


def related_versions(database, user, gid, mid, sid):
    """Match only accessible coordinates by membership, accession or recorded ancestry."""
    from mn_molecular_design_studio.dataset_inventory import structure_accession, version_label

    group = database.group(gid, user)
    groups = {g["id"]: g for g in datasets.catalog(database, user)}
    if group["id"] not in groups:
        return {}
    with database.connection() as connection:
        selected = database.selection_structures(connection, user, [sid])[sid]
        if (selected["group_id"], selected["molecule_id"]) != (gid, mid):
            raise ValueError("The selected source changed.")
        context = json.loads(selected["context"])
        pdb = structure_accession(context, {})
        def hashes(ctx):
            return {v for v in (ctx.get("portable_sha256"), ctx.get("content_sha256"), ctx.get("sha256"),
                                (ctx.get("preparation_history") or {}).get("source_sha256")) if v}
        lineage = hashes(context)
        rows = connection.execute("""
            SELECT s.id,s.molecule_id,s.group_id,s.context,s.label,s.created_at
            FROM molecule_structures s JOIN molecule_members mm
            ON mm.molecule_id=s.molecule_id AND mm.group_id=s.group_id
            WHERE s.group_id IN (SELECT value FROM json_each(?)) AND s.id<>?
            AND lower(s.format) IN ('pdb','ent','cif','mmcif')
            AND EXISTS (SELECT 1 FROM json_each(mm.components) WHERE json_extract(value,'$.type')='protein')
            ORDER BY s.created_at DESC,s.id""", (_json(list(groups)), sid))
        options = {}
        for row in rows:
            ctx = json.loads(row["context"])
            if (row["molecule_id"] != mid and not lineage.intersection(hashes(ctx))
                    and not (pdb and structure_accession(ctx, {}) == pdb)):
                continue
            other = groups[row["group_id"]]
            state = STATES.get(release(other).get("state"), other["visibility"].title())
            label = version_label(ctx, row["label"])
            options[row["id"]] = f"{other['name']} · {label} · {state} · {row['created_at'][:10]} · {row['id'][-6:]}"
    return options
