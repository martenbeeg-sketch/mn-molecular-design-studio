"""Reusable input datasets: browse members, import, annotate and reference projects."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import streamlit as st

from mn_molecular_design_studio.result_details_ui import render_result_details
from mn_molecular_design_studio.resizable_panes_ui import resizable_columns
from mn_molecular_design_studio import dataset_inventory as inventory, datasets
from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
from mn_molecular_design_studio.database_actions_ui import ERRORS, read_only_workspace, render_library_actions, render_selection_actions
from mn_molecular_design_studio.folder_tree import render_tree
from mn_molecular_design_studio.navigation import open_dataset_results, request_dataset_import


def _dismiss_references():
    st.session_state.pop("datasets-project-editor", None)


def _reset_member_selection():
    st.session_state["datasets-member-query"] = ""
    st.session_state.pop("datasets-page-selection", None)


def _clear_dataset_filter(key, value):
    st.session_state[key] = value
    _reset_member_selection()


@st.dialog("Dataset project references", width="large", on_dismiss=_dismiss_references)
def _reference_dialog(database, user, projects, request):
    group = request["group"]
    known = {project["id"]: project["name"] for project in projects if not project.get("deleted_at")}
    existing = datasets.project_references(group)
    unavailable = set(existing) - set(known)
    st.caption("One dataset can be referenced by several projects. Molecules are not copied. "
        "References do not grant access or transfer ownership; existing private/project-sharing rules remain in force.")
    if unavailable:
        st.warning("Some existing project references are unavailable to this account. An authorized administrator must review those links.")
    discard_unavailable = st.checkbox("Remove the unavailable project references", key="datasets-remove-unavailable-references",
        help="Explicitly detach missing or inaccessible project references without removing the dataset or its members.") if unavailable else False
    selected = st.multiselect("Used by projects", list(known), default=[value for value in existing if value in known],
        format_func=known.get, key="datasets-project-links-" + request["revision"])
    if group["project_id"]:
        st.info("This older dataset still has its original project-based access. "
            "Additional references do not change that access. Cleanup of its source project is blocked while another project references it.")
    if st.button("Save project references", type="primary", disabled=(bool(unavailable) and not discard_unavailable) or read_only_workspace(), key="datasets-save-project-links"):
        try:
            datasets.save_project_references(database, user, group["id"], selected, expected_revision=request["revision"])
        except ERRORS as exc:
            st.error(str(exc))
        else:
            _dismiss_references()
            st.session_state["properties-saved-notice"] = "Saved project references. Ownership, access and scientific data are unchanged."
            st.session_state.pop("projects-inventory", None)
            st.rerun(scope="app")


def dataset_tree(groups, *, by_project=False, projects=()):
    names = {project["id"]: project["name"] for project in projects}
    buckets, choices = {}, {}
    for group in groups:
        categories = ([(project_id, names.get(project_id, "Unavailable project")) for project_id in group["project_references"]]
            or [("independent", "Independent libraries")]) if by_project else [(group["category"], group["category"])]
        for category_id, category in categories:
            root_id = "dataset-category:" + hashlib.sha256(category_id.encode()).hexdigest()[:16]
            identifier = root_id + ":" + group["id"]
            root = buckets.setdefault(root_id, {"id": root_id, "label": category, "children": []})
            label = group.get("display_label", group["name"])
            if count := group.get("surface_count"):
                label += f" · {count} surface prediction{'s' if count != 1 else ''}"
            root["children"].append({"id": identifier, "label": label, "count": group["molecule_count"]})
            choices[identifier] = group["id"]
    return sorted(buckets.values(), key=lambda node: node["label"].casefold()), choices


def render_datasets(user, projects, *, database=None, submit=None):
    if database is None:
        configured = os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip()
        database = ReadOnlyLibrary(Path(configured) if configured else None)
    read_only = read_only_workspace()
    st.title("Datasets")
    from mn_molecular_design_studio.entity_properties_ui import render_folder_properties, render_notice, render_record_properties
    render_notice()
    if return_to := st.session_state.get("dataset-import-return"):
        if st.button("Return to setup", key="datasets-return-to-setup"):
            st.session_state["page"] = return_to
            st.session_state.pop("dataset-import-return", None)
            st.session_state.pop("molecular-import-open", None)
            st.rerun()

    view_key = "datasets-view"
    if next_view := st.session_state.pop("datasets-next-view", ""):
        st.session_state[view_key] = next_view
    if st.session_state.get("molecular-import-open"):
        st.session_state[view_key] = "Imported data"
    elif requested := st.session_state.get("datasets-open-group"):
        st.session_state[view_key] = "Imported data"
        if database.path.is_file():
            try:
                saved = datasets.catalog(database, user, source="results")
            except ERRORS as exc:
                st.error("Datasets could not be loaded: " + str(exc))
                return
            if any(group["id"] == requested for group in saved):
                st.session_state[view_key] = "Data from results"
                st.session_state["saved-selection-open"] = requested
                st.session_state.pop("datasets-open-group", None)
                st.session_state.pop("datasets-focus-molecule", None)
    if not st.session_state.get(view_key):
        st.session_state[view_key] = "Imported data"
    view_mode = st.segmented_control(
        "Dataset source", ["Imported data", "Data from results"], key=view_key,
        selection_mode="single", label_visibility="collapsed",
    )
    if view_mode == "Data from results":
        from mn_molecular_design_studio.saved_selection_ui import render_saved_selections

        if database.path.is_file():
            render_saved_selections(database, user, projects)
        else:
            st.info("No result selections have been saved.")
        return

    st.caption("Import and inspect reusable molecular inputs and their preparation history.")
    columns = st.columns(5)
    for column, label, kind, icon in zip(
        columns, ("Import structures", "Import proteins", "Import compounds", "Import sequences", "Other formats"),
        ("structure", "protein", "compound", "sequence", ""),
        (":material/upload:", ":material/biotech:", ":material/science:", ":material/notes:", ":material/more_horiz:"),
    ):
        if column.button(label, icon=icon, disabled=read_only, width="stretch", key=f"datasets-import{('-' + kind) if kind else ''}"):
            request_dataset_import(st.session_state, kind, project_id=st.session_state.get("datasets-project", ""))
    if st.button("New dataset", icon=":material/add:", disabled=read_only, key="datasets-new"):
        st.session_state["data-browser-management"] = {"kind": "group", "ids": [],
            "project_id": st.session_state.get("datasets-project", "")}
    render_library_actions(database, user, projects, dataset_mode=True, reference_project=st.session_state.get("datasets-project", ""))
    if not database.path.is_file():
        st.info("No datasets yet. Import a molecule library, sequence collection or structure, without creating a project first.")
        return
    from mn_molecular_design_studio.dataset_surface_analysis import dataset_counts

    try:
        groups = datasets.catalog(database, user, source="imported")
        surface = dataset_counts(database, user, [group["id"] for group in groups])
    except ERRORS as exc:
        st.error("Datasets could not be loaded: " + str(exc))
        return
    canonical_ids = {
        ((group["origin"] or {}).get("_replica_node", ""), (group["origin"] or {}).get("_replica_group", group["id"]),
         group["owner_id"], group["project_id"]): group["id"] for group in groups
    }
    restored = {}
    for group in groups:
        canonical = datasets.registration(group).get("canonical_dataset_id")
        if canonical:
            key = ((group["origin"] or {}).get("_replica_node", ""), canonical, group["owner_id"], group["project_id"])
            if target := canonical_ids.get(key):
                if target != group["id"]:
                    restored[group["id"]] = target
    groups = [group for group in groups if group["id"] not in restored]
    if st.session_state.get("datasets-selected") in restored:
        st.session_state["datasets-selected"] = restored[st.session_state["datasets-selected"]]
    requested = st.session_state.pop("datasets-open-group", "")
    if requested:
        if requested in restored:
            requested = restored[requested]
            st.session_state.pop("datasets-focus-molecule", None)
        requested_group = next((group for group in groups if group["id"] == requested), None)
        if requested_group:
            st.session_state["datasets-selected"] = requested
            st.session_state["datasets-molecule-type"] = "All molecules"
            st.session_state["datasets-query"] = ""
            st.session_state["datasets-member-query"] = ""
            if st.session_state.get("datasets-project") not in requested_group["project_references"]:
                st.session_state["datasets-project"] = ""
        else:
            st.warning("The requested dataset is no longer accessible. No other dataset has been substituted.")
            st.session_state["datasets-selected"] = ""
    if not groups:
        st.info("Import a structure, sequence, or compound library to get started.")
        return
    project_names = {project["id"]: project["name"] for project in projects if not project.get("deleted_at")}
    labels = datasets.display_labels(groups, projects)
    groups = [{**group, "display_label": labels[group["id"]],
               "surface_count": sum(sum(representations.values()) for representations in surface.get(group["id"], {}).values())}
              for group in groups]
    left, middle, right = resizable_columns("datasets", (24, 48, 28), adjustable={
        0: ("folders", "Browse datasets", (12, 34)),
        2: ("details", "Member details", (16, 50)),
    })
    with left:
        st.markdown("### Browse datasets")
        type_options = {"All molecules": (), "My proteins": ("protein", "protein_protein"),
                        "My complexes": inventory.COMPLEX_KINDS}
        molecule_type = st.selectbox(
            "Show", [*type_options, "With surface predictions"], key="datasets-molecule-type",
            on_change=_reset_member_selection, persist_state="session",
            help="My proteins includes single proteins and protein-only assemblies. My complexes includes assemblies and complexes with ligands.",
        )
        member_kinds = type_options.get(molecule_type, ())
        query = st.text_input("Find a dataset", placeholder="Dataset, PDB ID or structure name…",
                              key="datasets-query", persist_state="session").strip()
        options = ["", *project_names]
        if st.session_state.get("datasets-project") not in options:
            st.session_state["datasets-project"] = ""
        project = st.selectbox("Project use", options, format_func=lambda value: project_names.get(value, "All datasets — no project required"),
            key="datasets-project", on_change=_reset_member_selection, persist_state="session")
        by_project = st.selectbox("Organise folders", ["Input type", "Project references"],
                                  key="datasets-tree-order", persist_state="session") == "Project references"
        project_groups = [group for group in groups if not project or project in group["project_references"]]
        matching_type = [group for group in project_groups
                         if (not member_kinds or set(member_kinds) & group["member_kinds"].keys())
                         and (molecule_type != "With surface predictions" or group["surface_count"])]
        visible = matching_type
        if query:
            with database.connection() as connection:
                visible = [group for group in visible if inventory.matches_group_search(connection, group, query)]
            visible.sort(key=lambda group: not group["surface_count"])
        lookup = {group["id"]: group for group in visible}
        selected = st.session_state.get("datasets-selected", "")
        if selected not in lookup:
            selected = next(iter(lookup), "") if not requested else ""
        st.session_state["datasets-selected"] = selected
        nodes, choices = dataset_tree(visible, by_project=by_project, projects=projects)
        selected_node = next((identifier for identifier, group_id in choices.items() if group_id == selected), "")
        event = render_tree(nodes, selected_id=selected_node, expanded_ids=[node["id"] for node in nodes], key="datasets-tree")
        if event and event.get("token") != st.session_state.get("datasets-tree-event"):
            st.session_state["datasets-tree-event"] = event.get("token")
            if event.get("selectedId") in choices:
                st.session_state["datasets-selected"] = choices[event["selectedId"]]
                _reset_member_selection()
                st.rerun()
        st.caption(f"{len(visible):,} datasets")
    if not selected:
        with middle:
            if project and not project_groups:
                st.info(f"No reusable inputs are registered for {project_names[project]}.")
            elif project_groups and not matching_type:
                st.info(f"No datasets in this view match **{molecule_type}**.")
                st.button("Show all molecule types", key="datasets-clear-empty-type", on_click=_clear_dataset_filter,
                          args=("datasets-molecule-type", "All molecules"))
            elif query:
                st.info("No datasets match this search.")
                st.button("Clear dataset search", key="datasets-clear-empty-query", on_click=_clear_dataset_filter,
                          args=("datasets-query", ""))
            if project:
                st.button("Browse all projects", key="datasets-clear-empty-project", on_click=_clear_dataset_filter,
                          args=("datasets-project", ""))
        return
    group = lookup[selected]
    view = datasets.DatasetView(database, selected)
    surface_members = surface.get(selected, {})
    managed_dataset = datasets.is_dataset(group)
    with middle:
        st.markdown("### " + group["name"])
        access = "Private to its owner" if not group["project_id"] else "Shared through its original project: " + project_names.get(group["project_id"], "Project")
        st.caption(f"{group['molecule_count']:,} members · {access}")
        if group["surface_count"]:
            st.caption(f"{group['surface_count']} attached surface predictions")
        if group.get("category") in {"Small-molecule libraries", "Empty datasets", "Mixed molecular datasets"}:
            from mn_molecular_design_studio.compound_import_history_ui import render_import_history

            render_import_history(database, user, group, prefix="datasets")
        scope = {"id": "dataset:" + selected, "label": group["name"], "entity": {"kind": "dataset", "group_id": selected}}
        render_folder_properties(database, user, {}, scope, projects, read_only=read_only or not managed_dataset,
                                 key_prefix="datasets-folder")
        labels = [project_names.get(project_id, "Unavailable project") for project_id in group["project_references"]]
        st.caption("Used by projects · " + (", ".join(labels) or "None recorded"))
        if managed_dataset and st.button("Edit project references", key="datasets-project-references", disabled=read_only or group["read_only"] or (
                user.get("role") != "admin" and group["owner_id"] != user["id"])):
            snapshot = database.group(selected, user)
            st.session_state["datasets-project-editor"] = {"group": snapshot, "revision": datasets.source_revision(snapshot)}
        request = st.session_state.get("datasets-project-editor")
        if request and request["group"]["id"] == selected:
            _reference_dialog(database, user, projects, request)
        member_query = st.text_input("Find a member", placeholder="Compound ID, name, sequence or SMILES…", key="datasets-member-query")
        signature = hashlib.sha256(json.dumps([selected, member_query, molecule_type]).encode()).hexdigest()[:20]
        page_key = "datasets-member-page-" + signature
        page = int(st.number_input("Member page", min_value=1, step=1, key=page_key))
        listing = view.list_molecules(
            user, query=member_query, limit=100, offset=(page - 1) * 100, member_kinds=member_kinds,
            molecule_ids=list(surface_members) if molecule_type == "With surface predictions" else None,
        )
        records = listing["items"]
        context = (selected, member_query, page, molecule_type)
        retained = st.session_state.get("datasets-page-selection") or {}
        selected_ids = retained.get("ids", []) if retained.get("context") == context else []
        table = st.dataframe([{"Name": record["name"], "Type": inventory.MEMBER_LABELS.get(record["member_kind"], record["member_kind"]),
            "Sequence / SMILES": " : ".join(component.get("sequence") or component.get("smiles") or component.get("ccd", "") for component in record["components"]),
            "Structures": len(record["structures"]),
            **({"Surface predictions": sum(surface_members.get(record["id"], {}).values())} if surface_members else {}),
            } for record in records], hide_index=True, width="stretch", height=530,
            on_select="rerun", selection_mode="multi-row", selection_default={"selection": {"rows": [position for position, record in enumerate(records) if record["id"] in selected_ids]}},
            key="datasets-members-" + signature + str(page))
        selected_ids = [records[position]["id"] for position in table.selection.rows if 0 <= position < len(records)]
        st.session_state["datasets-page-selection"] = {"context": context, "ids": selected_ids}
        st.caption(f"Page {page} · {len(records):,} input members shown. " + ("More members are available on the next page." if listing["next_offset"] is not None else "End of this member search."))
        focus = st.session_state.pop("datasets-focus-molecule", "")
        if not focus:
            ranked = sorted(records, key=lambda record: record["id"] not in surface_members)
            focus = selected_ids[-1] if selected_ids else ranked[0]["id"] if ranked else ""
        chosen = [{"id": identifier, "result": {"group_id": selected, "molecule_id": identifier}}
                  for identifier in selected_ids]
        render_selection_actions(view, user, projects, chosen)
        if st.button("Open connected results in Data browser", key="datasets-connected-results"):
            open_dataset_results(st.session_state, selected)
            st.rerun()
    with right:
        if not focus:
            st.caption("Select an input member to inspect its sequence, chemistry and saved coordinates.")
        else:
            record = next(iter(view.list_molecules(user, molecule_ids=[focus], limit=1)["items"]), None)
            if record:
                from mn_molecular_design_studio.dataset_versions_ui import select_input_version

                record, input_version = select_input_version(view, user, record, surface_members.get(record["id"], {}))
                st.markdown("### " + record["name"])
                st.caption(inventory.MEMBER_LABELS.get(record["member_kind"], record["member_kind"]))
                render_record_properties(database, user, record, read_only=read_only or not managed_dataset,
                                         key_prefix="datasets-member", label="Molecule properties")
                from mn_molecular_design_studio.compound_import_history_ui import render_member_reviews

                render_member_reviews(record)
                if record["structures"]:
                    from mn_molecular_design_studio.data_browser_ui import _render_structure
                    from mn_molecular_design_studio.dataset_preparation_ui import COORDINATE_FORMATS

                    from mn_molecular_design_studio.dataset_surface_ui import render_surface_overlay, render_surface_results_links
                    from mn_molecular_design_studio.dataset_surface_analysis import links_for_structure

                    links = []

                    def surface_overlay(structure_id, path, height):
                        if not managed_dataset or structure_id not in surface_members.get(record["id"], {}):
                            return False
                        links[:] = links_for_structure(database, user, selected, structure_id)
                        return render_surface_overlay(
                            user, record, structure_id, path, height, links, projects,
                        )

                    representation_counts = surface_members.get(record["id"], {})
                    structure_record = {**record, "structures": [
                        {**item, "label": f"{item['label']} · {representation_counts[item['id']]} surface predictions"}
                        if item["id"] in representation_counts else item for item in record["structures"]
                    ]}
                    preferred = input_version or next(iter(representation_counts), "")
                    chosen_structure = _render_structure(
                        view, user, structure_record, preferred, render_overlay=surface_overlay,
                        select_structure=not input_version, preparation_first=True,
                    )
                    render_surface_results_links(links)
                    can_prepare = (any(structure["format"] in COORDINATE_FORMATS for structure in record["structures"])
                                   and any(component.get("sequence") for component in record["components"]))
                    if can_prepare and st.button("Prepare structure", key="dataset-prepare-" + record["id"],
                                                disabled=read_only or group["read_only"] or not managed_dataset):
                        st.session_state["datasets-prepare-request"] = {"group_id": selected, "molecule_id": record["id"],
                                                                        "structure_id": chosen_structure}
                else:
                    st.caption("This dataset member has no saved coordinates.")
                with st.expander("Components & sequences", expanded=not record["structures"]):
                    for component in record["components"]:
                        st.caption(component["chain"] + " · " + component["type"].replace("small_molecule", "Small molecule"))
                        if component.get("smiles"):
                            from mn_molecular_design_studio.cofolding_input import _smiles_preview
                            preview = _smiles_preview(component["smiles"])
                            if preview:
                                st.image(preview)
                        st.code(component.get("sequence") or component.get("smiles") or component.get("ccd", ""), wrap_lines=True)
                if st.button("Open this member’s results in Data browser", key="datasets-member-results"):
                    open_dataset_results(st.session_state, selected, record["id"])
                    st.rerun()
                with st.expander("Input annotations & identifiers"):
                    render_result_details(st, record["metadata"])
    request = st.session_state.get("datasets-prepare-request")
    if (request and request["group_id"] == selected and managed_dataset and not read_only and not group["read_only"]
            and not any(st.session_state.get(key) for key in ("molecular-import-open", "data-browser-management", "datasets-project-editor"))):
        from mn_molecular_design_studio.dataset_preparation_ui import render_preparation_dialog

        target = next(iter(view.list_molecules(user, molecule_ids=[request["molecule_id"]], limit=1)["items"]), None)
        if target:
            structure_id = request.get("structure_id") or next((row["id"] for row in target["structures"]
                if (row.get("context") or {}).get("content_sha256") == request.get("digest")), "")
            if request.get("digest") and not structure_id:
                st.session_state.pop("datasets-prepare-request", None)
                st.warning("The exact imported coordinates are unavailable for preparation.")
                return
            render_preparation_dialog(view, user, target, preferred_structure=structure_id, projects=projects,
                preferred_projects=([project] if project else datasets.project_references(group)), submit=submit)
