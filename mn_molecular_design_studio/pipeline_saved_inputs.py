"""Pipeline source pickers over authorized Datasets memberships."""
from __future__ import annotations

import json
import os
from pathlib import Path
import sqlite3

import streamlit as st

from mn_molecular_design_studio.dataset_structure_input import COORDINATE_FORMATS, DatasetFile
from mn_molecular_design_studio import dataset_inventory as inventory, datasets


def library():
    root = os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip()
    if root:
        from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
        return ReadOnlyLibrary(Path(root))
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    return MolecularDatabase()


def in_scope(group, user, project_id):
    return (not group["project_id"] and group["owner_id"] == user["id"]) or (
        bool(project_id) and project_id in datasets.project_references(group))


def _datasets(database, user, project_id, *, cache=None):
    return {g["id"]: g for g in datasets.catalog(database, user, summary_cache=cache)
            if in_scope(g, user, project_id) and g["molecule_count"]}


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


def options(database, user, project_id, kind, query="", selected=(), *, formats=COORDINATE_FORMATS, limit=200,
            dataset_id="", only_selected=False, cache=None):
    """Keep the selected membership's name, components and representation together."""
    groups = _datasets(database, user, project_id, cache=cache)
    if not groups or (dataset_id and dataset_id not in groups):
        return {}
    coordinates = kind == "structure"
    captured = [k for k, g in groups.items() if inventory.filtered_project_inputs(g)]
    results = [k for k, g in groups.items() if g["source_kind"] == "results"]
    args = {"captured": json.dumps(captured), "results": json.dumps(results), "dataset": dataset_id,
            "only_selected": only_selected, "groups": json.dumps(list(groups)), "formats": json.dumps(list(formats)),
            "query": "%" + query.strip().lower() + "%", "selected": json.dumps(list(selected)),
            "limit": limit + len(selected), "kind": kind}
    if coordinates:
        identifier = "s.id"
        columns = "s.id AS structure_id, s.format, s.label, s.context, mm.metadata"
        join = "JOIN molecule_structures s ON s.group_id=mm.group_id AND s.molecule_id=mm.molecule_id"
        condition = f"""
            (mm.group_id IN (SELECT value FROM json_each(:results)) OR ({inventory.INPUT_COORDINATES}))
            AND (mm.group_id NOT IN (SELECT value FROM json_each(:captured)) OR ({inventory.PROJECT_REPRESENTATION}))
            AND lower(s.format) IN (SELECT value FROM json_each(:formats))
            AND json_extract(s.context, '$.structural_reference') IS NOT 0
            AND json_extract(mm.metadata, '$.target_identity_type') IS NOT 'sequence_only'
            AND instr(lower(s.path),'idr_sequence_carrier')=0"""
        search = "s.label || ' ' || coalesce(json_extract(s.context,'$.source_filename'),'') || ' ' || " + inventory.ACCESSION_SEARCH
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
        condition += f" AND (mm.group_id NOT IN (SELECT value FROM json_each(:captured)) OR ({inventory.PROJECT_MEMBER}))"
        search = "mm.components || ' ' || coalesce(json_extract(mm.metadata,'$.compound_id'), '')"
    with database.connection() as connection:
        rows = connection.execute(f"""
            SELECT {identifier} AS choice, mm.group_id, mm.molecule_id, mm.name, {columns},
                   {identifier} IN (SELECT value FROM json_each(:selected)) AS picked
            FROM molecule_members mm JOIN molecule_groups g ON g.id=mm.group_id
            JOIN molecules m ON m.id=mm.molecule_id {join}
            WHERE mm.group_id IN (SELECT value FROM json_each(:groups)) AND ({condition})
              AND (picked OR (NOT :only_selected AND (:dataset = '' OR mm.group_id=:dataset)
                   AND lower(mm.name || ' ' || g.name || ' ' || {search}) LIKE :query))
            ORDER BY picked DESC, mm.name COLLATE NOCASE, choice LIMIT :limit
        """, args).fetchall()
    result = {}
    for row in rows:
        item = {"name": row["name"], "molecule_id": row["molecule_id"], "group_id": row["group_id"]}
        if coordinates:
            context = json.loads(row["context"] or "{}")
            name = Path(context.get("source_filename") or row["name"]).stem
            item.update(filename=name+"."+row["format"], structure_id=row["structure_id"])
            metadata = json.loads(row["metadata"] or "{}")
            item["docking_box"] = metadata.get("docking_box")
            detail = " · ".join(filter(None, [inventory.structure_accession(context, metadata),
                                               row["label"], row["format"].upper()]))
        elif kind == "small_molecule":
            item["smiles"] = json.loads(row["components"])[0]["smiles"]
            detail = item["smiles"][:40]
        else:
            chains = [str(c.get("sequence") or "").strip().upper() for c in json.loads(row["components"])
                      if c["type"] == kind]
            if not all(chains):
                continue
            item["sequence"] = ":".join(chains)
            detail = " + ".join(str(len(chain)) for chain in chains) + (" aa" if kind == "protein" else " nt")
        item["label"] = " · ".join(dict.fromkeys([row["name"], detail, groups[row["group_id"]]["name"]]))
        result[row["choice"]] = item
    return result


def _finish(key, selection=None):
    if selection is not None:
        st.session_state[key+"-dataset-picked"] = selection
    st.session_state[key+"-datasets"] = False


def _browse(database, user, project_id, kind, label, key, formats, multiple, current, allow_whole, cache):
    from collections import Counter

    st.markdown("**Datasets**")
    groups = _datasets(database, user, project_id, cache=cache)
    if kind == "small_molecule":
        groups = {k: g for k, g in groups.items() if "small_molecule" in g["member_kinds"]}
    elif kind != "structure" or "sdf" not in formats:
        groups = {k: g for k, g in groups.items() if set(g["member_kinds"]) != {"small_molecule"}}
    if not groups:
        st.info("No matching datasets. Import the inputs in Datasets first.")
        st.button("Close", key=key+"-back", on_click=_finish, args=(key,))
        return
    from mn_molecular_design_studio.datasets_ui import dataset_picker_folder

    group_id = dataset_picker_folder(groups, initial=current.get("group", ""), key=key)
    whole = False
    if allow_whole and group_id and groups[group_id]["category"] == "Small-molecule libraries":
        whole = st.checkbox("Use whole dataset", value=bool(current.get("group")), key=key+"-whole")
    if whole:
        count = groups[group_id]["molecule_count"]
        if count > 100_000:
            st.warning("Choose up to 100,000 compounds at a time.")
        selection = {"group": group_id} if count <= 100_000 else {}
    else:
        query = st.text_input("Find a member", placeholder="Search by name, ID, sequence or SMILES",
                              key=key+"-query")
        field = key+"-records"
        previous = current.get("ids", [])
        selected = st.session_state.get(field, previous if multiple else next(iter(previous), None))
        remembered = selected if multiple else ([selected] if selected else [])
        records = options(database, user, project_id, kind, query, remembered, formats=formats,
                          dataset_id=group_id, cache=cache)
        counts = Counter(row["label"] for row in records.values())
        choices = {i: row["label"] + (f" · {i[-8:]}" if counts[row["label"]] > 1 else "")
                   for i, row in records.items()}
        if set(remembered).difference(records):
            st.session_state.pop(field, None)
            st.warning("Some entries are no longer available. Review your selection.")
        defaults = [i for i in previous if i in records]
        if multiple:
            ids = st.multiselect(label, list(choices), default=defaults, format_func=choices.get, key=field)
        else:
            index = list(choices).index(defaults[0]) if defaults else None
            picked = st.selectbox(label, list(choices), format_func=choices.get, index=index,
                                  placeholder="Choose a member…", key=field)
            ids = [picked] if picked else []
        if not records:
            st.caption("No compatible members found. Try another dataset or search.")
        elif len(records) >= 200:
            st.caption("Showing up to 200 matches plus your selection. Search to narrow the list.")
        count = len(ids)
        selection = {"ids": ids} if count else {}
    use, cancel = st.columns(2)
    use.button(f"Use selection ({count:,})" if multiple else "Use selection", type="primary",
               key=key+"-use", disabled=not selection, on_click=_finish, args=(key, selection))
    cancel.button("Cancel", key=key+"-back", on_click=_finish, args=(key,))


def _picker(kind, label, *, key, project_id, multiple=False, formats=COORDINATE_FORMATS,
            user=None, database=None, initial_id="", allow_whole=False, help=None):
    user = user or st.session_state.get("_molecular_database_user")
    st.markdown(f"**{label}**")
    popup = st.popover("Choose from datasets", icon=":material/folder_open:", key=key+"-datasets",
                       on_change="rerun", width="stretch", disabled=not user, help=help)
    if not user:
        st.caption("Sign in to choose from Datasets.")
        return [], None
    current = st.session_state.get(key+"-dataset-picked", {"ids": [initial_id]} if initial_id else {})
    if not current and not popup.open:
        return [], None
    database = database or library()
    cache = st.session_state.setdefault("datasets-summary-cache", {})
    if popup.open:
        with popup:
            _browse(database, user, project_id, kind, label, key, formats, multiple, current, allow_whole, cache)
    # Resolve again in the current user's scope, even after the popup closes.
    if group_id := current.get("group"):
        group = _datasets(database, user, project_id, cache=cache).get(group_id)
        if allow_whole and group and group["category"] == "Small-molecule libraries":
            st.caption(f"{group['name']} · {group['molecule_count']:,} compounds")
            return [], group_id
        st.warning("This dataset is no longer available. Choose another dataset.")
        return [], None
    ids = current.get("ids", [])
    if not ids:
        return [], None
    records = options(database, user, project_id, kind, selected=ids, formats=formats, only_selected=True, cache=cache)
    if set(ids).difference(records):
        st.warning("A selected member is no longer available. Choose the inputs again.")
        return [], None
    st.caption(" · ".join(records[i]["label"] for i in ids[:2]) + (f" · +{len(ids)-2:,} more" if len(ids) > 2 else ""))
    return [records[i] for i in ids], None


def choose(kind, label, *, user=None, database=None, include_metadata=False, **kwargs):
    try:
        user = user or st.session_state.get("_molecular_database_user")
        records, _ = _picker(kind, label, user=user, database=database, **kwargs)
        if kind == "structure" and records:
            database = database or library()
            files = [DatasetFile(row["filename"], database.structure_file(user, row["structure_id"]),
                                 row["molecule_id"], row["structure_id"]) for row in records]
            return list(zip(files, records)) if include_metadata else files
        return records
    except (OSError, sqlite3.Error, ValueError) as exc:
        st.error(f"Could not open Datasets. {exc}")
        return []


def sequence_text(records):
    # One saved molecule is one FASTA record, even when it contains multiple chains.
    return "\n".join(">" + " ".join(row["name"].splitlines()) + "\n" + row["sequence"] for row in records)


def compound_choice(node, user, project_id, key):
    """Materialize an immutable compound set only when saving the edited step."""
    current = node["data"]["params"].get("compound_set_file") or ""
    if user and project_id:
        database = library()
        rows, group_id = _picker("small_molecule", "Compounds", key=key+"-compounds",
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
