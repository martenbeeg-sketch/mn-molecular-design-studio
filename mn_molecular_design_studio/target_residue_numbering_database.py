"""Store verified numbering as portable provenance on the author representation."""

import json

from mn_molecular_design_studio.target_residue_numbering import author_labels, build_target_residue_numbering


def saved_target_residue_numbering(database, user, model_sha256, *, output_project_id=None):
    """Return one consistent visible reference mapping for this exact digest."""
    if not model_sha256 or not user:
        return None
    with database.connection() as connection:
        rows = connection.execute("""
            SELECT s.group_id, s.context, m.value AS mapping
            FROM molecule_structures s, json_each(s.context, '$.target_numbering_maps') m
            WHERE m.key = ?
        """, (model_sha256,)).fetchall()
    result = None
    for row in rows:
        try:
            group = database.group(row["group_id"], user)
            # Do not publish a private reference as part of a shared run.
            if output_project_id is not None and group["project_id"] != output_project_id:
                continue
            mapping = json.loads(row["mapping"])
            labels = author_labels(mapping, model_sha256)
            context = json.loads(row["context"])
            reference_sha256 = context.get("portable_sha256") or context.get("sha256") or context.get("content_sha256")
            if reference_sha256 != mapping["reference_sha256"]:
                continue
        except (PermissionError, ValueError):
            continue
        if result and (result["reference_sha256"] != reference_sha256 or result["residues"] != labels):
            raise ValueError("This coordinate file has conflicting saved author mappings.")
        result = mapping
    return result


def save_target_residue_numbering(database, user, *, structure_id, model, model_filename, chain_pairs,
                                  reference_label):
    """Validate a mapping against verified Dataset bytes and store it once."""
    from mn_molecular_design_studio.molecular_database import _json, _now

    with database.connection() as connection:
        row = connection.execute("SELECT group_id, context FROM molecule_structures WHERE id=?", (structure_id,)).fetchone()
    if not row:
        raise FileNotFoundError("The author reference is unavailable.")
    database.group(row["group_id"], user, write=True)
    reference = database.structure_file(user, structure_id)
    mapping = build_target_residue_numbering(
        model, model_filename, reference.read_bytes(), reference.name, chain_pairs,
        reference_label=reference_label,
    )
    existing = saved_target_residue_numbering(database, user, mapping["model_sha256"])
    if existing is not None:
        if (existing["reference_sha256"], existing["residues"]) != (mapping["reference_sha256"], mapping["residues"]):
            raise ValueError("A different author mapping is already saved for these coordinates.")
        return existing
    with database.connection() as connection:
        connection.execute("BEGIN IMMEDIATE")
        context = json.loads(row["context"])
        recorded_digest = context.get("portable_sha256") or context.get("sha256") or context.get("content_sha256")
        if recorded_digest != mapping["reference_sha256"]:
            raise ValueError("The author representation no longer matches its saved identity.")
        key = '$.target_numbering_maps."' + mapping["model_sha256"] + '"'
        updated = connection.execute("""
            UPDATE molecule_structures SET context = json_set(context, ?, json(?))
            WHERE id=? AND context=?
        """, (key, _json(mapping), structure_id, row["context"]))
        if updated.rowcount != 1:
            raise ValueError("The author reference changed while saving. Reload and verify the mapping again.")
        connection.execute("UPDATE molecule_groups SET updated_at=? WHERE id=?", (_now(), row["group_id"]))
    return mapping
