"""Pipeline source pickers over authorized Datasets memberships."""
from __future__ import annotations

import json
from pathlib import Path
import sqlite3

import streamlit as st

from mn_molecular_design_studio.dataset_picker import compound_snapshot, in_scope, library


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


def protein_choice(user, project_id, key, *, require_structure=False):
    """Use exactly the chosen memberships when the user confirms this draft."""
    from mn_molecular_design_studio.database_selections import freeze_protein_selection, selected_members
    from mn_molecular_design_studio.dataset_picker import choose, pick_members

    if not user or not project_id:
        st.info("Choose a project to select dataset members.")
        return None
    database = library()
    # Choose the exact coordinate version in the shared structure picker.
    # Resolve its file only on Save, after checking membership again.
    picker = dict(key=key+"-proteins", user=user, project_id=project_id, multiple=True, database=database)
    if require_structure:
        try:
            rows, _ = pick_members("structure", "Protein structures for Foldseek", **picker)
        except (OSError, sqlite3.Error, ValueError) as exc:
            st.error(f"Could not open Datasets. {exc}")
            return None
    else:
        rows = choose("protein", "Proteins and complexes", **picker)
    if not rows:
        return None
    groups = {row["molecule_id"]: row["group_id"] for row in rows}
    if len(groups) != len(rows):
        st.warning("Choose only one structure version per protein." if require_structure else
                   "Choose each molecule from just one dataset for this selection.")
        return None
    if require_structure:
        if any(not any(c["type"] == "protein" for c in row["components"]) for row in rows):
            st.warning("Choose structures containing a protein for Foldseek.")
            return None
        structures = {row["molecule_id"]: row["structure_id"] for row in rows}
        return lambda: str(freeze_protein_selection(database, user, list(groups), project_id,
                                                    memberships=groups, structures=structures))
    try:
        records = selected_members(database, user, list(groups), project_id, groups)
    except (PermissionError, ValueError, OSError) as exc:
        st.warning(str(exc))
        return None
    structures = {}
    ready = True
    for record in records:
        versions = {s["id"]: s for s in record["structures"] if s["format"] in {"pdb", "ent", "cif", "mmcif"}}
        mid = record["id"]
        if len(versions) > 1:
            labels = {sid: f"{s['label']} · {sid[-8:]}" for sid, s in versions.items()}
            structures[mid] = st.selectbox("Structure for " + record["name"], list(versions), index=None,
                                          format_func=labels.get, key=f"{key}-version-{groups[mid]}-{mid}")
            ready &= bool(structures[mid])
        else:
            structures[mid] = next(iter(versions), None)
    if not ready:
        st.info("Choose the structure version to include for each molecule.")
        return None
    return lambda: str(freeze_protein_selection(database, user, list(groups), project_id,
                                                memberships=groups, structures=structures))


def compound_choice(node, user, project_id, key):
    """Materialize an immutable compound set only when saving the edited step."""
    current = node["data"]["params"].get("compound_set_file") or ""
    if user and project_id:
        snapshot = compound_snapshot(key=key+"-compounds", project_id=project_id, user=user)
        if snapshot:
            st.caption("Save step keeps a fixed copy of the selected compounds for this pipeline.")
            return {node["id"]: {}}, lambda: snapshot()["path"]
    else:
        st.info("Choose a project to use saved compounds.")
    if current:
        st.caption("Keeping the compounds saved with this step.")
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
