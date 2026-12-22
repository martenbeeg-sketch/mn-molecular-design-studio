"""Explicit library management alongside the scientific Database browser."""
from __future__ import annotations

import hashlib
import json
import os
import sqlite3

import streamlit as st

from mn_molecular_design_studio import workspace_controls as controls_ui

from mn_molecular_design_studio.molecular_database import MolecularDatabase


ERRORS = (ValueError, PermissionError, OSError, RuntimeError, sqlite3.Error)


def read_only_workspace():
    return (os.environ.get("MDS_READ_ONLY_PREVIEW") == "1"
            or os.environ.get("MDS_API_BASE_URL", "").rstrip("/") == "http://127.0.0.1:1")


def _dismiss_actions():
    st.session_state.pop("data-browser-management", None)


def _open_collection(group_id, *, historical=False):
    st.session_state.update({"molecular-preselect-group": group_id,
        "molecular-preselect-collection": "all" if historical else "library"})
    _dismiss_actions()
    st.rerun(scope="app")


@st.dialog("Manage collections", width="large", on_dismiss=_dismiss_actions)
def _collections_dialog(database, user, projects):
    historical = st.checkbox("Include historical indexed collections", key="data-browser-manage-history")
    groups = database.groups(user, collection="all" if historical else "library")
    groups.sort(key=lambda group: (group["name"].casefold(), group["id"]))
    if not groups:
        st.info("No accessible collections. Import molecules or create a collection from Manage.")
        return
    lookup = {group["id"]: group for group in groups}
    if st.session_state.get("data-browser-manage-group") not in lookup:
        st.session_state["data-browser-manage-group"] = next(iter(lookup))
    project_names = {project["id"]: project["name"] for project in projects}
    group_id = st.selectbox("Collection", list(lookup), key="data-browser-manage-group",
        format_func=lambda value: lookup[value]["name"] + " · " + project_names.get(lookup[value]["project_id"], "Personal")
            + " · " + value[:8])
    group = lookup[group_id]
    st.caption(f"{group['molecule_count']:,} molecules · membership and measurements remain attached to this source collection.")
    if st.button("Open collection", type="primary", key="data-browser-manage-open"):
        _open_collection(group_id, historical=historical)
    can_edit = user.get("role") == "admin" or group["owner_id"] == user["id"]
    if st.button("Add metadata column", disabled=not can_edit or read_only_workspace() or bool(group["origin"].get("_replica_node")),
            key="data-browser-manage-column", help="Metadata columns are edited on the collection’s source workstation."):
        st.session_state["data-browser-management"] = {"kind": "column", "group_id": group_id}
        st.rerun(scope="app")
    _remove_members(database, user, group, can_edit)


def _remove_members(database, user, group, can_edit, *, dataset=False):
    group_id = group["id"]
    page = int(st.number_input("Dataset page" if dataset else "Collection page", min_value=1, max_value=max(1, (group["molecule_count"] + 99) // 100),
        value=1, key="data-browser-manage-page-" + group_id))
    if dataset:
        from mn_molecular_design_studio.datasets import DatasetView
        records = DatasetView(database, group_id).list_molecules(user, limit=100, offset=(page - 1) * 100)["items"]
    else:
        records = database.list_molecules(user, group_id=group_id, collection="all", limit=100, offset=(page - 1) * 100)["items"]
    rows_key = "data-browser-manage-selection-" + group_id + "-" + str(page)
    selected_ids = st.session_state.get(rows_key, [])
    retained = [position for position, record in enumerate(records) if record["id"] in selected_ids]
    snapshot = hashlib.sha256(repr([record["id"] for record in records]).encode()).hexdigest()[:12]
    event = st.dataframe([{"Name": record["name"], "Type": record["type"], "ID": record["id"]} for record in records],
        hide_index=True, width="stretch", on_select="rerun", selection_mode="multi-row",
        selection_default={"selection": {"rows": retained}}, key=f"data-browser-manage-rows-{group_id}-{page}-{snapshot}")
    selected = [records[position]["id"] for position in event.selection.rows if 0 <= position < len(records)]
    st.session_state[rows_key] = selected
    if dataset:
        st.warning(f"Remove {len(selected):,} selected members and their attached data from “{group['name']}”. "
                   "Other datasets and original files stay unchanged.")
    else:
        st.caption("Removal affects only this collection and its attached structures, scores and provenance. "
            "Other collections and original run folders are not removed. Use Projects for whole-run or project cleanup.")
    selection_key = hashlib.sha256(repr((group_id, sorted(selected))).encode()).hexdigest()[:20]
    confirmed = st.checkbox("I understand this removal is permanent" if dataset else
                            "Remove the selected entries and their data from this collection",
                            key="data-browser-manage-confirm-" + selection_key, disabled=not selected)
    if st.button("Remove selected entries", disabled=not selected or not confirmed or not can_edit or read_only_workspace(),
            key="data-browser-manage-remove"):
        try:
            count = MolecularDatabase(database.root).remove_from_group(user, group_id, selected)
        except ERRORS as exc:
            st.error(str(exc))
        else:
            st.session_state["molecular-database-flash"] = f"Removed {count:,} entries from “{group['name']}”."
            _dismiss_actions()
            st.rerun(scope="app")


def render_library_notice():
    if message := st.session_state.pop("molecular-database-flash", None):
        st.success(message)


def _manage_datasets():
    st.session_state["data-browser-management"] = {"kind": "collections"}
    st.session_state["data-browser-manage-group"] = st.session_state.get("datasets-selected", "")
    st.session_state["datasets-manage"] = False


def render_library_actions(database, user, projects, *, dataset_mode=False, browser_only=False, reference_project="", compact=False):
    from mn_molecular_design_studio.database_ui import render_column_dialog, render_group_dialog, render_import_dialog

    read_only = read_only_workspace()
    layout = None
    with controls_ui.menu("Manage",
                    key="datasets-manage" if dataset_mode else None, on_change="rerun" if dataset_mode else "ignore"):
        if browser_only and st.button("Open Datasets", icon=":material/library_books:", key="data-browser-open-datasets"):
            from mn_molecular_design_studio.navigation import open_datasets
            open_datasets(st.session_state)
            st.rerun()
        if read_only:
            st.caption("Read-only preview: importing and collection changes are disabled.")
        if not browser_only and not dataset_mode and st.button("Import molecules", key="data-browser-import", disabled=read_only):
            st.session_state.update({"molecular-import-open": True, "molecular-import-step": 0})
        if not browser_only and not dataset_mode and st.button("New collection", key="data-browser-new-collection", disabled=read_only):
            st.session_state["data-browser-management"] = {"kind": "group", "ids": []}
        if dataset_mode and st.button("New dataset", icon=":material/add:", disabled=read_only, key="datasets-new",
                                      on_click=st.session_state.update, args=({"datasets-manage": False},)):
            st.session_state["data-browser-management"] = {"kind": "group", "ids": [], "project_id": reference_project}
        if dataset_mode:
            st.button("Organise datasets", icon=":material/folder_open:", key="data-browser-manage-collections",
                      disabled=not database.path.is_file(), on_click=_manage_datasets)
        elif st.button("Manage collections", key="data-browser-manage-collections", disabled=not database.path.is_file()):
            st.session_state["data-browser-management"] = {"kind": "collections"}
        if dataset_mode:
            layout = st.expander("Column widths", icon=":material/view_column:")
        elif not compact or st.session_state.get("data-browser-indexed-history"):
            st.checkbox("Include historical records", key="data-browser-indexed-history", persist_state="session",
                help="Show older records, including unreviewed results. This leaves acceptance decisions unchanged.")
    if st.session_state.get("molecular-import-open"):
        if browser_only:
            from mn_molecular_design_studio.navigation import open_datasets
            open_datasets(st.session_state)
            st.rerun()
        if not read_only:
            render_import_dialog(user, projects, database=MolecularDatabase(database.root), dataset_mode=dataset_mode,
                default_reference_project=reference_project)
        return layout
    request = st.session_state.get("data-browser-management") or {}
    if request.get("kind") == "collections":
        if dataset_mode:
            from mn_molecular_design_studio.datasets_ui import organise_dialog
            organise_dialog(database, user, projects)
        else:
            _collections_dialog(database, user, projects)
    elif not read_only and request.get("kind") in {"group", "column"}:
        if request["kind"] == "group":
            render_group_dialog(user, projects, request["ids"], request.get("project_id", ""),
                database=MolecularDatabase(database.root), dataset_mode=dataset_mode,
                from_results=request.get("from_results"), source_groups=request.get("source_groups"),
                source_structures=request.get("source_structures", ()), provenance=request.get("provenance"))
        else:
            render_column_dialog(user, request["group_id"], database=MolecularDatabase(database.root))
    return layout


def _dismiss_selection():
    st.session_state.pop("data-browser-selection-dialog", None)


def member_selection(row, group_id, *, focused_structure=None, results=False):
    """Use the current viewer choice for the focused row, otherwise its own scoped files."""
    return {"id": row["id"], "name": row["name"], "source_kind": "results" if results else "imported",
            "structure_id": focused_structure,
            "result": {"group_id": group_id, "molecule_id": row["id"],
                       "structure_ids": [item["id"] for item in row["structures"]]}}


def _chosen_files(database, user, entries, *, choose=True):
    options = {}
    for entry in entries:
        result = entry["result"]
        ids = [entry["structure_id"]] if entry.get("structure_id") else result.get("structure_ids") or []
        for sid in ids:
            options.setdefault(sid, set()).add(result["molecule_id"])
    if not options:
        return [], {}
    library = getattr(database, "database", database)
    with library.connection() as connection:
        rows = library.selection_structures(connection, user, options)
    files = []
    for sid, molecules in options.items():
        row = rows[sid]
        if (molecules != {row["molecule_id"]} or
                (getattr(database, "input_only", False) and row["group_id"] != database.group_id)):
            raise ValueError("A structure no longer matches the selected member. Refresh the selection.")
        files.append((row["group_id"], row["molecule_id"], sid))
    if choose and len(files) > 1:
        key = hashlib.sha256(repr(files).encode()).hexdigest()[:16]
        names = {e["result"]["molecule_id"]: e["name"] for e in entries if e.get("name")}

        def file_label(sid):
            row = rows[sid]
            context = json.loads(row["context"])
            label = (context.get("input_version") or {}).get("label") or row["label"]
            return " · ".join(filter(None, (names.get(row["molecule_id"]), label, sid[-8:])))

        keep = st.multiselect("Structures to retain", list(options), default=list(options),
            format_func=file_label,
            key="data-browser-keep-structures-" + key)
        files = [item for item in files if item[2] in keep]
    elif choose:
        from .dataset_inventory import version_label
        sid = files[0][2]
        row = rows[sid]
        st.caption("Selected structure · " + version_label(json.loads(row["context"]), row["label"]) + " · " + sid[-8:])
    by_molecule = {}
    for _, molecule, sid in files:
        row = rows[sid]
        by_molecule.setdefault(molecule, []).append({**row, "context": json.loads(row["context"])})
    return files, by_molecule


def selection_summary(ids, files):
    count = len(ids)
    summary = f"{count:,} molecule{'s' if count != 1 else ''} · {len(files):,} structure{'s' if len(files) != 1 else ''}"
    missing = count - len({mid for _, mid, _ in files})
    if missing and files:
        summary += f" · {missing:,} without coordinates"
    return summary


def _export_controls(database, user, ids, files, records):
    from mn_molecular_design_studio.molecule_exports import export_molecules

    selected = None
    if records is not None:
        selected = {sid for _, _, sid in files}
        formats = ["CSV"]
        if all(all(c.get("sequence") for c in r["components"]) for r in records):
            formats.append("FASTA")
        if all(len(r["components"]) == 1 and r["components"][0].get("smiles") for r in records):
            formats.append("SMILES")
            if all(sum(s["id"] in selected and s["format"] in {"sdf", "mol"} for s in r["structures"]) <= 1
                   for r in records):
                formats.append("SDF")
        if {mid for _, mid, _ in files} == set(ids):
            formats.append("Structures ZIP")
    else:
        formats = ["CSV", "FASTA", "SMILES", "SDF", "Structures ZIP"]
    key = "data-browser-molecule-export-format"
    if st.session_state.get(key) not in formats:
        st.session_state[key] = formats[0]
    export_format = st.selectbox("Molecule export format", formats, key=key)
    if export_format == "Structures ZIP" and selected:
        st.caption("Includes the selected coordinate file." if len(selected) == 1 else
                   f"Includes all {len(selected):,} selected coordinate files.")
    if export_format == "SDF" and records:
        st.caption("Compounds without a selected SDF or MOL file will use a 2D depiction.")
    if st.button("Prepare molecule download", key="data-browser-molecule-export-prepare"):
        try:
            content, suffix, mime = export_molecules(database, user, ids, export_format, structure_ids=selected)
        except ERRORS as exc:
            st.error(str(exc))
        else:
            st.download_button("Download " + export_format, content, file_name="selected-molecules." + suffix,
                mime=mime, key="data-browser-molecule-export-download")
    if records is None:
        st.caption("Molecule exports include accessible saved molecular data. For exact displayed results and their linked analyses, use Table columns & CSV export.")


@st.dialog("Use selected data", width="large", on_dismiss=_dismiss_selection)
def _selection_dialog(database, user, projects, entries, project_id):
    from mn_molecular_design_studio.database_ui import render_use_selection

    sources = {}
    for entry in entries:
        result = entry["result"]
        sources.setdefault(result["molecule_id"], result.get("group_id") or getattr(database, "group_id", ""))
    ids = list(sources)
    from_results = (not getattr(database, "input_only", False)
                    or any(entry.get("source_kind") == "results" for entry in entries))
    try:
        from .data_browser import SelectedResults

        inputs = getattr(database, "input_only", False)
        scoped = database
        if not inputs and any(sources.values()):
            scoped = SelectedResults(database.root, sources)
        records = scoped.molecules_by_ids(user, ids)
        members = records if inputs else None
        names = [m["name"] for m in records[:3]]
        if len(records) > 3:
            names.append(f"+{len(records) - 3:,} more")
        st.text(" · ".join(names))
        if len(records) > 3:
            with st.expander("Review all selected members"):
                st.dataframe([{"Name": m["name"], "Type": m["type"]} if inputs else
                              {"Name": m["name"], "Source": m.get("collection", "Data Browser")}
                              for m in records], hide_index=True, width="stretch")
        files, by_molecule = _chosen_files(database, user, entries)
    except ERRORS as exc:
        st.error(str(exc))
        return
    from . import selection_ui
    source = "Data Browser"
    if members:
        source = "Dataset · " + members[0]["groups"][0]["name"]
    elif scoped is not database:
        collections = {r["group_id"]: r["collection"] for r in records}
        source += " · " + (next(iter(collections.values())) if len(collections) == 1
                           else f"{len(collections):,} collections")
        source_projects = {r["project_id"] for r in records}
        if len(source_projects) == 1:
            pid = next(iter(source_projects))
            name = next((p["name"] for p in projects if p["id"] == pid), None)
            if name:
                source += " · " + name
                project_id = project_id or pid
    if all(len(r["components"]) == 1 and r["components"][0]["type"] == "small_molecule" for r in records):
        source += " · Compounds"
    selection_ui.summary(source, selection_summary(ids, files))
    if from_results:
        st.caption("Scores and analyses stay with their original results.")
    if len(ids) != len(entries):
        st.caption("Repeated molecules use the first selected row’s name and metadata. Selected files are kept separately.")
    read_only = read_only_workspace()
    try:
        save = not read_only and render_use_selection(
            scoped, user, projects, ids, project_id, selected_files=by_molecule,
            selected_records=records, allow_save=True)
    except ERRORS as exc:
        st.warning(str(exc))
        save = False
    if save and st.button("Save as dataset" if from_results else "Save as reusable dataset",
                          key="data-browser-collect-selection", icon=":material/create_new_folder:", type="primary"):
        from mn_molecular_design_studio.datasets import result_provenance

        st.session_state["data-browser-management"] = {"kind": "group", "ids": ids, "project_id": project_id,
                                                     "from_results": from_results, "source_groups": sources,
                                                     "provenance": result_provenance(entries) if from_results else {},
                                                     "source_structures": files}
        _dismiss_selection()
        if from_results:
            st.session_state["page"] = "Data Browser"
            st.session_state["data-browser-show-saved-selections"] = True
        else:
            st.session_state["page"] = "Datasets"
        st.rerun(scope="app")
    if members:
        with st.expander("Export selection", icon=":material/download:"):
            _export_controls(database, user, ids, files, members)
    else:
        _export_controls(database, user, ids, files, members)
    if not getattr(database, "input_only", False) and st.toggle("Compare these saved results", key="data-browser-compare-selection"):
        from mn_molecular_design_studio.comparison_ui import render_comparison
        from mn_molecular_design_studio.data_browser import load_saved_record

        records = [record for entry in entries if (record := load_saved_record(database, user, entry["result"])) is not None]
        render_comparison(records, key="data-browser-comparison", user=user, project_id=project_id,
            database=None if read_only else MolecularDatabase(database.root))


def render_selection_actions(database, user, projects, selected_entries, *, project_id=""):
    signature = (str(database.path.resolve()), user["id"], user.get("role"), tuple(
        (entry.get("id"), entry.get("structure_id"), tuple(entry["result"].get("structure_ids") or []),
         *(entry["result"].get(field) for field in
            ("group_id", "molecule_id", "evaluation_id", "observation_id"))) for entry in selected_entries))
    if st.session_state.get("data-browser-selection-dialog") != signature:
        _dismiss_selection()
    contextual = getattr(database, "input_only", False)
    if contextual and not selected_entries:
        return
    label = f"Use selection ({len(selected_entries):,})" if contextual else "Use selected data"
    if st.button(label, icon=":material/more_horiz:", disabled=not selected_entries,
            type="primary" if contextual else "secondary", key="data-browser-selection-actions",
            help="Save, export or open these molecules in a tool." if contextual else
                 "Select table rows to collect, export, compare or reuse their molecules."):
        st.session_state["data-browser-selection-dialog"] = signature
    if selected_entries and st.session_state.get("data-browser-selection-dialog") == signature:
        _selection_dialog(database, user, projects, selected_entries, project_id)
