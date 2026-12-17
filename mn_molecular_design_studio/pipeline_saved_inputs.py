"""Pipeline source pickers over authorized Datasets memberships."""
from __future__ import annotations

import json
from pathlib import Path
import sqlite3

import streamlit as st

from mn_molecular_design_studio.dataset_picker import in_scope, library, pick_members


def _groups(database, user, project_id):
    # Older saved graphs can still display labels for authorized non-dataset files.
    return {g["id"]: g["name"] for g in database.groups(user, scope="all", collection="all")
            if in_scope(g, user, project_id)}


def structure_names(paths, project_id):
    """Show readable names for staged files without persisting labels in execution parameters."""
    user = st.session_state.get("_molecular_database_user")
    staged = {str(path): Path(path).stem for path in paths
              if isinstance(path, (str, Path)) and Path(path).parent.name == "database_structures"}
    if not staged or not user:
        return {}
    try:
        database = library()
        groups = _groups(database, user, project_id)
        with database.connection() as connection:
            rows = connection.execute("""
                SELECT mm.name, s.format, coalesce(json_extract(s.context,'$.portable_sha256'),
                    json_extract(s.context,'$.sha256'),json_extract(s.context,'$.content_sha256')) AS digest
                FROM molecule_structures s JOIN molecule_members mm
                    ON s.molecule_id=mm.molecule_id AND mm.group_id=s.group_id
                WHERE s.group_id IN (SELECT value FROM json_each(?))
                  AND digest IN (SELECT value FROM json_each(?))
                ORDER BY mm.added_at, s.id
            """, (json.dumps(list(groups)), json.dumps(list(staged.values())))).fetchall()
        names = {(r["digest"], r["format"].lower()): r["name"] for r in rows}
        return {path: names.get((digest, Path(path).suffix[1:].lower()), "Saved structure")
                for path, digest in staged.items()}
    except (OSError, sqlite3.Error, ValueError):
        return {}


def graph_structure_names(graph, project_id):
    paths = []
    for node in graph["nodes"]:
        params = node["data"]["params"]
        paths.extend(params.get("structure_paths") or [])
        paths.extend([params.get("target_pdb"), params.get("ligand_sdf")])
    return structure_names(paths, project_id)


def sequence_text(records):
    # One saved molecule is one FASTA record, even when it contains multiple chains.
    return "\n".join(">" + " ".join(row["name"].splitlines()) + "\n" + row["sequence"] for row in records)


def compound_choice(node, user, project_id, key):
    """Materialize an immutable compound set only when saving the edited step."""
    current = node["data"]["params"].get("compound_set_file") or ""
    if user and project_id:
        database = library()
        rows, group_id = pick_members("small_molecule", "Compounds", key=key+"-compounds",
                                 project_id=project_id, multiple=True, user=user, database=database, allow_whole=True)
        if group_id:
            st.caption("Save step captures this dataset as a snapshot for the pipeline.")
            return {node["id"]: {}}, lambda: database.compound_group_snapshot(
                user, group_id, project_id=project_id)["path"]
        if rows:
            members = [(row["group_id"], row["molecule_id"]) for row in rows]
            return {node["id"]: {}}, lambda: database.compound_member_snapshot(
                user, members, project_id=project_id)["path"]
    else:
        st.info("Choose a project to use saved compounds.")
    if current:
        st.caption("Keeping the current compound snapshot.")
    return ({node["id"]: {"compound_set_file": current}} if current else {}), None


def library_table(snapshot):
    """Adapt a verified, user-scoped compound snapshot to the library reader on Save step."""
    import csv
    import tempfile
    from mn_molecular_design_studio.ligand_compounds import load_compound_set

    source = Path(snapshot)
    compounds = load_compound_set(source)["compounds"]
    destination = source.with_suffix(".csv")
    with tempfile.TemporaryDirectory(dir=source.parent) as folder:
        temporary = Path(folder) / destination.name
        with temporary.open("w", encoding="utf-8", newline="") as out:
            writer = csv.writer(out)
            writer.writerow(("id", "name", "smiles"))
            for row in compounds:
                writer.writerow((row["compound_id"], row["compound_name"], row["smiles"]))
        temporary.replace(destination)
    return str(destination)
