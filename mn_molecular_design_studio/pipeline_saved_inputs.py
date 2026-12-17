"""Pipeline source pickers over authorized Dataset and Data Browser memberships."""
from __future__ import annotations

import json
import os
from pathlib import Path
import sqlite3

import streamlit as st

from mn_molecular_design_studio.dataset_structure_input import COORDINATE_FORMATS, DatasetFile
from mn_molecular_design_studio.datasets import project_references


def library():
    root = os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip()
    if root:
        from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
        return ReadOnlyLibrary(Path(root))
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    return MolecularDatabase()


def in_scope(group, user, project_id):
    return (not group["project_id"] and group["owner_id"] == user["id"]) or (
        bool(project_id) and project_id in project_references(group))


def _groups(database, user, project_id):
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


def options(database, user, project_id, kind, query="", selected=(), *, formats=COORDINATE_FORMATS, limit=200):
    """Keep the selected membership's name, components and representation together."""
    groups = _groups(database, user, project_id)
    if not groups:
        return {}
    coordinates = kind == "structure"
    args = {"groups": json.dumps(list(groups)), "formats": json.dumps(list(formats)),
            "query": "%" + query.strip().lower() + "%", "selected": json.dumps(list(selected)),
            "limit": limit + len(selected), "kind": kind}
    if coordinates:
        identifier = "s.id"
        columns = "s.id AS structure_id, s.format, s.label, s.context"
        join = "JOIN molecule_structures s ON s.group_id=mm.group_id AND s.molecule_id=mm.molecule_id"
        condition = """
            lower(s.format) IN (SELECT value FROM json_each(:formats))
            AND json_extract(s.context, '$.structural_reference') IS NOT 0
            AND json_extract(mm.metadata, '$.target_identity_type') IS NOT 'sequence_only'
            AND instr(lower(s.path),'idr_sequence_carrier')=0"""
        search = "s.label || ' ' || coalesce(json_extract(s.context,'$.source_filename'),'')"
    else:
        identifier = "mm.group_id || '/' || mm.molecule_id"
        columns = "mm.components"
        join = ""
        if kind == "small_molecule":
            condition = """json_array_length(mm.components)=1
                AND json_extract(mm.components,'$[0].type')='small_molecule'
                AND coalesce(json_extract(mm.components,'$[0].smiles'),'')<>''"""
        else:
            condition = """EXISTS (SELECT 1 FROM json_each(mm.components) c
                WHERE json_extract(c.value,'$.type')=:kind
                AND coalesce(json_extract(c.value,'$.sequence'),'')<>'')"""
        search = "mm.components"
    with database.connection() as connection:
        rows = connection.execute(f"""
            SELECT {identifier} AS choice, mm.group_id, mm.molecule_id, mm.name, {columns},
                   {identifier} IN (SELECT value FROM json_each(:selected)) AS picked
            FROM molecule_members mm JOIN molecule_groups g ON g.id=mm.group_id {join}
            WHERE mm.group_id IN (SELECT value FROM json_each(:groups)) AND ({condition})
              AND (picked OR lower(mm.name || ' ' || g.name || ' ' || {search}) LIKE :query)
            ORDER BY picked DESC, mm.name COLLATE NOCASE, choice LIMIT :limit
        """, args).fetchall()
    result = {}
    for row in rows:
        item = {"name": row["name"], "molecule_id": row["molecule_id"], "group_id": row["group_id"]}
        if coordinates:
            context = json.loads(row["context"] or "{}")
            name = Path(context.get("source_filename") or row["name"]).stem
            item.update(filename=name+"."+row["format"], structure_id=row["structure_id"])
            detail = " · ".join(filter(None, [row["label"], row["format"].upper()]))
        elif kind == "small_molecule":
            detail = json.loads(row["components"])[0]["smiles"][:40]
        else:
            chains = [str(c.get("sequence") or "").strip().upper() for c in json.loads(row["components"])
                      if c["type"] == kind]
            if not all(chains):
                continue
            item["sequence"] = ":".join(chains)
            detail = " + ".join(str(len(chain)) for chain in chains) + (" aa" if kind == "protein" else " nt")
        item["label"] = " · ".join(dict.fromkeys([row["name"], detail, groups[row["group_id"]]]))
        result[row["choice"]] = item
    return result


def choose(kind, label, **kwargs):
    try:
        return _choose(kind, label, **kwargs)
    except (OSError, sqlite3.Error, ValueError) as exc:
        st.error(f"Could not open saved inputs. {exc}")
        return []


def _choose(kind, label, *, key, project_id, multiple=False, formats=COORDINATE_FORMATS,
            user=None, database=None, initial_id=""):
    """Only accept keys resolved in the signed-in user's current project scope."""
    user = user or st.session_state.get("_molecular_database_user")
    if not user:
        st.info("Sign in to choose saved inputs.")
        return []
    query = st.text_input("Find " + label.lower(), placeholder="Search Datasets and Data browser",
                          key=key+"-query")
    field = key+"-records"
    selected = st.session_state.get(field, [] if multiple else initial_id or None)
    remembered = selected if multiple else ([selected] if selected else [])
    database = database or library()
    records = options(database, user, project_id, kind, query, remembered, formats=formats)
    if not set(remembered).issubset(records):
        st.session_state.pop(field, None)
        st.warning("A selected record is no longer available. Choose the inputs again.")
    if not records:
        st.info("No matching records. Import inputs in Datasets or choose a saved Data browser record.")
        return []
    from collections import Counter

    counts = Counter(row["label"] for row in records.values())
    labels = {identifier: row["label"] + (f" · {identifier[-8:]}" if counts[row["label"]] > 1 else "")
              for identifier, row in records.items()}
    if multiple:
        ids = st.multiselect(label, list(records), format_func=labels.get, key=field)
    else:
        default = list(records).index(initial_id) if initial_id in records else None
        choice = st.selectbox(label, list(records), format_func=labels.get, index=default,
                              placeholder="Choose a saved record…", key=field)
        ids = [choice] if choice else []
    if len(records) >= 200:
        st.caption("Showing the first 200 matches. Narrow the search to find other records.")
    if kind == "structure":
        return [DatasetFile(records[i]["filename"], database.structure_file(user, i),
                            records[i]["molecule_id"], i) for i in ids]
    return [records[i] for i in ids]


def sequence_text(records):
    # One saved molecule is one FASTA record, even when it contains multiple chains.
    return "\n".join(">" + " ".join(row["name"].splitlines()) + "\n" + row["sequence"] for row in records)


def compound_choice(node, user, project_id, key):
    """Materialize an immutable compound set only when saving the edited step."""
    current = node["data"]["params"].get("compound_set_file") or ""
    if user and project_id:
        database = library()
        mode = st.radio("Select compounds", ["Whole dataset", "Individual compounds"], horizontal=True,
                        key=key+"-compound-mode")
        if mode == "Whole dataset":
            groups = [g for g in database.compound_groups(user, collection="all") if in_scope(g, user, project_id)]
            labels = {g["id"]: f"{g['name']} · {g['molecule_count']:,} compounds · {g['id'][:8]}" for g in groups}
            if groups:
                placeholder = "Keep current snapshot" if current else "Choose a dataset…"
                group_id = st.selectbox("Compound dataset", ["", *labels],
                                        format_func=lambda value: labels.get(value, placeholder),
                                        key=key + "-compound-group")
                if group_id:
                    st.caption("Save step captures this dataset as a snapshot for the pipeline.")
                    return {node["id"]: {}}, lambda: database.compound_group_snapshot(
                        user, group_id, project_id=project_id)["path"]
            else:
                st.info("No compound datasets found. Choose individual compounds or import a library in Datasets.")
        else:
            rows = choose("small_molecule", "Compounds", key=key+"-compounds", project_id=project_id,
                          multiple=True, user=user, database=database)
            if rows:
                members = [(row["group_id"], row["molecule_id"]) for row in rows]
                return {node["id"]: {}}, lambda: database.compound_member_snapshot(
                    user, members, project_id=project_id)["path"]
    else:
        st.info("Choose a project to use saved compounds.")
    if current:
        st.caption("Keeping the current compound snapshot.")
    return ({node["id"]: {"compound_set_file": current}} if current else {}), None
