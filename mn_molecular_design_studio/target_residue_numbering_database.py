"""Store verified numbering as portable provenance on the author representation."""

import json
import sqlite3

from mn_molecular_design_studio.target_residue_numbering import author_labels, build_target_residue_numbering


def saved_target_residue_numbering(database, user, model_sha256, *, output_project_id=None):
    """Return one consistent visible reference mapping for this exact digest."""
    if not model_sha256 or not user:
        return None
    try:
        with database.connection() as connection:
            rows = connection.execute("""
            SELECT s.group_id, s.context, m.value AS mapping, 1 AS author_record
            FROM molecule_structures s, json_each(s.context, '$.target_numbering_maps') m
            WHERE json_type(s.context, '$.target_numbering_maps') = 'object' AND m.key = ?
            UNION ALL
            SELECT group_id, context, json_extract(context, '$.target_residue_numbering'), 0
            FROM molecule_structures
            WHERE json_type(context, '$.target_residue_numbering') = 'object'
              AND coalesce(json_extract(context,'$.portable_sha256'), json_extract(context,'$.sha256'),
                           json_extract(context,'$.content_sha256')) = ?
            """, (model_sha256, model_sha256)).fetchall()
    except sqlite3.OperationalError as exc:
        if str(exc) != "no such table: molecule_structures":
            raise
        return None
    result = None
    for row in rows:
        try:
            group = database.group(row["group_id"], user)
            # Do not publish a private reference as part of a shared run.
            if output_project_id is not None and group["project_id"] != output_project_id:
                from mn_molecular_design_studio.datasets import project_references

                if output_project_id not in project_references(group):
                    continue
            mapping = json.loads(row["mapping"])
            labels = author_labels(mapping, model_sha256)
            context = json.loads(row["context"])
            recorded_sha256 = context.get("portable_sha256") or context.get("sha256") or context.get("content_sha256")
            reference_sha256 = mapping["reference_sha256"]
            if recorded_sha256 != (reference_sha256 if row["author_record"] else model_sha256):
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


def numbering_for_dataset_target(database, user, structure_id, target_path, *, chains=None):
    """Snapshot the selected Dataset representation and extend it through a verified trim."""
    from pathlib import Path

    from mn_molecular_design_studio.evaluations import file_digest
    from mn_molecular_design_studio.target_residue_numbering import map_to_verified_target, protein_residue_inventory

    def snapshot(identifier, seen):
        if identifier in seen:
            raise ValueError("The Dataset preparation history contains a circular link.")
        path = database.structure_file(user, identifier)
        digest = file_digest(path)
        retained = saved_target_residue_numbering(database, user, digest)
        if retained:
            return path, retained
        with database.connection() as connection:
            row = connection.execute("SELECT context FROM molecule_structures WHERE id=?", (identifier,)).fetchone()
        context = json.loads(row["context"]) if row else {}
        source_id = context.get("derived_from_structure_id")
        if source_id:
            original, previous = snapshot(source_id, seen | {identifier})
            current = protein_residue_inventory(path.read_bytes(), path.name)
            shared = {label.split(":", 1)[0] for label in previous["residues"]}
            chain_pairs = {chain: chain for chain in current if chain in shared}
            if chain_pairs:
                return path, map_to_verified_target(path, original, previous, chain_pairs=chain_pairs)
        content = path.read_bytes()
        inventory = protein_residue_inventory(content, path.name)
        return path, build_target_residue_numbering(content, path.name, content, path.name,
             {chain: chain for chain in inventory}, reference_label="Selected Dataset structure")

    source, numbering = snapshot(structure_id, set())
    target_path = Path(target_path)
    if numbering["model_sha256"] == file_digest(target_path):
        return numbering
    chain_ids = chains or list(protein_residue_inventory(target_path.read_bytes(), target_path.name))
    return map_to_verified_target(target_path, source, numbering, model_chains=chain_ids,
                                  chain_pairs={chain: chain for chain in chain_ids})

def numbering_lookup_for_job(run, *, restrict_project=True):
    """Resolve verified numbering visible to the authenticated job owner."""
    from functools import lru_cache

    from mn_molecular_design_studio.auth import development_user, list_users
    from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json

    metadata = read_json(run / "metadata.json")
    owner = metadata.get("studio_owner_id")
    if not owner:
        return None
    developer = development_user()
    if owner == developer["id"] and metadata.get("studio_development_mode"):
        user = developer
    else:
        user = next((entry for entry in list_users() if entry["id"] == owner and not entry["disabled"]), None)
    if user is None:
        return None
    database = ReadOnlyLibrary()
    if not database.path.is_file():
        return None
    project = str(metadata.get("studio_project_id") or metadata.get("project_id") or "")

    @lru_cache(maxsize=256)
    def lookup(digest):
        return saved_target_residue_numbering(database, user, digest, output_project_id=project if restrict_project else None)

    return lookup


def numbering_for_graph_target(owner_id, structure_id, path, chains):
    from mn_molecular_design_studio.auth import development_user, is_development_mode, list_users
    from mn_molecular_design_studio.data_browser import ReadOnlyLibrary

    user = next((entry for entry in list_users() if entry["id"] == owner_id and not entry["disabled"]), None)
    if user is None and is_development_mode() and owner_id == development_user()["id"]:
        user = development_user()
    if user is None:
        raise ValueError("The pipeline owner could not verify the selected Dataset structure.")
    try:
        return numbering_for_dataset_target(ReadOnlyLibrary(), user, structure_id, path, chains=chains)
    except PermissionError as exc:
        raise ValueError("The selected Dataset coordinates are unavailable to the pipeline owner.") from exc
