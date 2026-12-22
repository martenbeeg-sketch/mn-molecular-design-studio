"""Reusable input datasets: browse members, import, annotate and reference projects."""
from __future__ import annotations

import hashlib
import json
import os
from collections import Counter, defaultdict
from pathlib import Path

import streamlit as st

from mn_molecular_design_studio.result_details_ui import render_result_details
from mn_molecular_design_studio.resizable_panes_ui import resizable_columns
from mn_molecular_design_studio import dataset_inventory as inventory, dataset_pins, datasets
from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
from mn_molecular_design_studio.dataset_sharing_ui import (
    audience_label, owner_label, reveal_dataset, sharing_control, visibility_filter, with_owners,
)
from mn_molecular_design_studio.database_actions_ui import (
    ERRORS, _dismiss_actions, _remove_members, member_selection, read_only_workspace, render_library_actions, render_library_notice, render_selection_actions,
)
from mn_molecular_design_studio.folder_tree import render_tree
from mn_molecular_design_studio.navigation import discard_import, open_dataset_results, request_dataset_import


def _dismiss_references():
    st.session_state.pop("datasets-project-editor", None)


def _refresh_member_table():
    # Remount the grid so its row indices are restored from checked molecular IDs.
    st.session_state["datasets-table-reset"] = st.session_state.get("datasets-table-reset", 0) + 1
    st.session_state.pop("datasets-project-model", None)
    st.session_state.pop("datasets-focus-molecule", None)


def _clear_selected_rows():
    st.session_state.pop("datasets-page-selection", None)
    _refresh_member_table()


def _clear_member_search():
    st.session_state["datasets-member-query"] = ""
    _refresh_member_table()


def _checked_group(database, user, groups, section):
    """Only carry checks through filters inside the same authorised library."""
    scope = (str(database.path), user["id"], user.get("role"), section)
    state = st.session_state.get("datasets-page-selection") or {}
    group_id = state["context"][0] if state.get("ids") else ""
    if (st.session_state.get("datasets-check-scope") != scope
            or (group_id and not any(g["id"] == group_id for g in groups))):
        st.session_state["datasets-check-scope"] = scope
        if state:
            _clear_selected_rows()
        return ""
    return group_id


def _hidden_checks():
    ids = (st.session_state.get("datasets-page-selection") or {}).get("ids")
    if ids:
        st.caption(f"{len(ids):,} selected outside this view. Clear the search or filters to see them again.")
        st.button("Clear selection", key="datasets-clear-selection", on_click=_clear_selected_rows)


def _set_filter(key, value):
    # A closed Streamlit popover can submit its old value on the next action.
    # Remount only the controls changed from outside the popover.
    if key in st.session_state and st.session_state[key] != value:
        st.session_state[key + "-revision"] = st.session_state.get(key + "-revision", 0) + 1
    st.session_state[key] = value


def _filter_select(label, choices, *, key, parent=st, **kwargs):
    revision = st.session_state.get(key + "-revision", 0)
    widget = f"{key}-{revision}" if revision else key

    def changed():
        if widget != key:
            st.session_state[key] = st.session_state[widget]
        _refresh_member_table()

    if widget != key:
        st.session_state[widget] = st.session_state[key]
    return parent.selectbox(label, choices, key=widget, on_change=changed, **kwargs)


def _clear_dataset_filter(key, value):
    _set_filter(key, value)
    _refresh_member_table()


_UNLINKED = ":no-project:"


def _reference_project():
    project = st.session_state.get("datasets-project", "")
    from .project_context import current
    return "" if project == _UNLINKED else project or current(st.session_state)


def _project_names(projects):
    names = {p["id"]: p["name"] for p in projects if not p.get("deleted_at")}
    counts = Counter(name.casefold() for name in names.values())
    return {pid: (name if counts[name.casefold()] == 1 else f"{name} · {pid[:8]}") for pid, name in names.items()}


def _sort_datasets(groups, order):
    if order == "Recently updated":
        return sorted(groups, key=lambda group: group.get("updated_at", ""), reverse=True)
    if order == "Most members":
        return sorted(groups, key=lambda group: group["molecule_count"], reverse=True)
    return groups


def _clear_filters(prefix="datasets-"):
    st.session_state[prefix + "visibility"] = "all"
    st.session_state[prefix + "mine"] = False
    _set_filter(prefix + "project", "")
    _set_filter(prefix + "molecule-type", "All molecules")
    _set_filter(prefix + "coordinates", "Any")
    _set_filter(prefix + "origin", "All origins")
    _set_filter(prefix + "review-status", "")
    _refresh_member_table()


def _library_filters(groups, user, project_names, *, compact, saved=False):
    prefix = "saved-selection-" if saved else "datasets-"
    type_options = {"All molecules": (), "Small molecules": ("small_molecule",),
                    "Single proteins": ("protein",), "All complexes": inventory.COMPLEX_KINDS,
                    "Protein–protein complexes": ("protein_protein",), "Protein–ligand complexes": ("protein_ligand",),
                    "Other complexes": ("complex",), "DNA": ("dna",), "RNA": ("rna",)}
    if st.session_state.get(prefix + "molecule-type", "All molecules") not in (*type_options, "With surface predictions"):
        _set_filter(prefix + "molecule-type", "All molecules")
    project_labels = {"": "All projects", _UNLINKED: "No project reference", **project_names}
    options = list(project_labels)
    if st.session_state.get(prefix + "project") not in options:
        _set_filter(prefix + "project", "")
    active = int(st.session_state.get(prefix + "molecule-type", "All molecules") != "All molecules")
    active += int(st.session_state.get(prefix + "coordinates", "Any") != "Any")
    active += int(st.session_state.get(prefix + "origin", "All origins") != "All origins")
    from mn_molecular_design_studio.dataset_preparations import STATES, release

    status = "" if saved else st.session_state.get(prefix + "review-status", "")
    active += int(bool(status))
    with st.container(horizontal=True, vertical_alignment="center", key=prefix + "search"):
        query = st.text_input("Search saved datasets and molecules" if saved else "Search datasets and molecules", type="search",
            placeholder="Dataset, owner, project, molecule, PDB ID, sequence or SMILES",
            key=("saved-selection-query" if saved else "datasets-member-query"), label_visibility="collapsed", icon=":material/search:",
            on_change=_refresh_member_table, persist_state="session").strip()
        with st.popover(f"Filters ({active})" if active else "Filters", icon=":material/tune:", key=prefix + "filters") as filter_menu:
            molecule_type = _filter_select("Molecule type", list(type_options) + ([] if saved else ["With surface predictions"]),
                key=prefix + "molecule-type", persist_state="session",
                help="Single proteins have one protein chain. Use All complexes for assemblies and bound partners.")
            origin = _filter_select("Origin", ["All origins", *inventory.ORIGINS], key=prefix + "origin",
                persist_state="session", help="How a member was obtained. A design can be a single protein or a complex.")
            structure_filter = _filter_select("Structure files", ["Any", "With coordinates", "Without coordinates"],
                key=prefix + "coordinates", persist_state="session")
            if not saved:
                status = _filter_select("Preparation review", ["", *STATES], key=prefix + "review-status",
                    persist_state="session", format_func=lambda value: STATES.get(value, "Any status"))
            if active:
                st.button("Reset filters", key=prefix + "reset-filters", on_click=_clear_filters, args=(prefix,))
            sort = st.selectbox("Sort saved datasets" if saved else "Sort datasets in each folder",
                                ["Name", "Recently updated", "Most members"],
                                key=prefix + "sort", persist_state="session",
                                help=None if saved else "PDB entries stay in accession order.")
        order = None if saved else _filter_select("Group folders by", ["Input type", "PDB ID", "Project references"],
            key="datasets-folder-order", parent=filter_menu if compact else st, persist_state="session",
            label_visibility="visible" if compact else "collapsed", width="stretch" if compact else 185,
            help="Group folders by input type, PDB ID or project reference.")
    with st.container(horizontal=True, vertical_alignment="center", key=prefix + "access"):
        accessible = visibility_filter(groups, user, prefix, on_change=_refresh_member_table)
        project = _filter_select("Project reference", options, format_func=project_labels.get,
            key=prefix + "project", persist_state="session", label_visibility="collapsed", width=220,
            help="Find datasets from, linked to or shared with a project. Links alone do not grant access.")
        if active or project or st.session_state.get(prefix + "mine") or st.session_state.get(prefix + "visibility") != "all":
            st.button("Clear filters", type="tertiary", key=prefix + "clear-filters", on_click=_clear_filters, args=(prefix,))
    if active:
        filters = [item for item in (molecule_type, structure_filter, origin) if item not in {"All molecules", "Any", "All origins"}]
        if status:
            filters.append(STATES[status])
            accessible = [g for g in accessible if release(g).get("state") == status]
        st.caption("Filtered by " + " · ".join(filters))
    coordinates = None if structure_filter == "Any" else structure_filter == "With coordinates"
    return accessible, query, molecule_type, type_options.get(molecule_type, ()), project, order, coordinates, sort, ("" if origin == "All origins" else origin)


def _project_groups(groups, project):
    return [group for group in groups if not project or project in datasets.associated_projects(group)
            or (project == _UNLINKED and not datasets.associated_projects(group))]


def _show_whole_dataset():
    _set_filter("datasets-folder-order", "Input type")
    _set_filter("datasets-molecule-type", "All molecules")
    _set_filter("datasets-origin", "All origins")
    _set_filter("datasets-coordinates", "Any")
    st.session_state.pop("datasets-coordinate-entry", None)
    _clear_member_search()


def _member_page(view, user, signature, *, dataset_size=None, show_full=_show_whole_dataset, **filters):
    """Keep the offset valid even if another session removed the last page."""
    key = "datasets-member-page-" + signature
    page = max(1, int(st.session_state.get(key, 1)))
    size = 100
    listing = view.list_molecules(user, limit=size, offset=(page - 1) * size, **filters)
    total = listing["total"]
    pages = max(1, (total + size - 1) // size)
    if page > pages:
        st.session_state[key] = pages
        st.rerun()
    if dataset_size is not None and total < dataset_size:
        with st.container(horizontal=True, vertical_alignment="center"):
            st.caption(f"Showing {total:,} of {dataset_size:,} members")
            st.button("Show full dataset", type="tertiary", on_click=show_full,
                      key="datasets-show-all-members")
    if pages > 1:
        controls = st.columns([1, 2, 1], vertical_alignment="center", gap="small")
        controls[0].button("←", key="datasets-member-prev", help="Previous page", disabled=page == 1, width="stretch",
                           on_click=st.session_state.update, kwargs={key: page - 1})
        controls[1].number_input("Member page", min_value=1, max_value=pages, step=1, key=key, label_visibility="collapsed", persist_state="session")
        controls[2].button("→", key="datasets-member-next", help="Next page", disabled=page == pages, width="stretch",
                           on_click=st.session_state.update, kwargs={key: page + 1})
        st.caption(f"{(page - 1) * size + 1:,}–{min(page * size, total):,} of {total:,} members · Page {page:,} of {pages:,}")
    return page, listing["items"]


def _can_organise(group, user, read_only):
    return (not read_only and datasets.is_dataset(group) and not group["read_only"]
            and (user.get("role") == "admin" or group["owner_id"] == user["id"]))


def _reference_action(group, *, key, label, disabled=False, style="secondary"):
    if st.button(label, key=key, icon=":material/folder_open:", disabled=disabled, type=style,
                 help="Edit which projects reference this dataset. Access stays the same."):
        st.session_state.pop("datasets-sharing-request", None)
        st.session_state["datasets-project-editor"] = {"group": group, "revision": group["reference_revision"]}


def _reference_labels(group, project_names):
    return [project_names.get(pid, "Unavailable project") for pid in group["project_references"]]


@st.dialog("Organise datasets", width="large", on_dismiss=_dismiss_actions)
def organise_dialog(database, user, projects):
    from mn_molecular_design_studio.entity_properties_ui import edit_dataset_properties
    from mn_molecular_design_studio.navigation import open_datasets

    groups = [g for g in datasets.catalog(database, user, source="imported",
              summary_cache=st.session_state.setdefault("datasets-summary-cache", {})) if datasets.is_dataset(g)]
    if not groups:
        st.info("There are no reusable datasets to organise. Import data or choose New dataset.")
        return
    lookup = {group["id"]: group for group in groups}
    labels = datasets.display_labels(groups, projects)
    key = "data-browser-manage-group"
    if st.session_state.get(key) not in lookup:
        st.session_state[key] = None
    selected = st.selectbox("Dataset", list(lookup), format_func=labels.get, key=key,
                            index=None, placeholder="Find a dataset by name")
    if not selected:
        return
    group = lookup[selected]
    can_edit = _can_organise(group, user, read_only_workspace())
    count = group["molecule_count"]
    links = _reference_labels(group, _project_names(projects))
    with st.container(border=True, gap="xxsmall"):
        st.text(f"{count:,} member{'s' if count != 1 else ''} · {group['category']} · Updated {group['updated_at'][:10]}")
        st.text("Owner · " + owner_label(group, user))
        st.text(audience_label(group, _project_names(projects)))
        st.text("Project links · " + (", ".join(links) or "No project reference"))
        properties = group.get("entity_properties", {})
        if tags := properties.get("tags"):
            st.text("Tags · " + tags)
        if description := properties.get("description"):
            st.text(description)
    with st.container(horizontal=True):
        if st.button("Open dataset", key="data-browser-manage-open", type="primary"):
            _dismiss_actions()
            open_datasets(st.session_state, group_id=selected)
            st.rerun(scope="app")
        if st.button("Edit name and tags", key="datasets-manage-name", disabled=not can_edit):
            _dismiss_actions()
            edit_dataset_properties(database, user, group)
        if st.button("Edit project references", key="datasets-manage-links", disabled=not can_edit):
            _dismiss_actions()
            open_datasets(st.session_state, group_id=selected)
            st.session_state["datasets-project-editor"] = {"group": group, "revision": group["reference_revision"]}
            st.rerun(scope="app")
        if st.button("Add metadata column", key="data-browser-manage-column", disabled=not can_edit):
            st.session_state["data-browser-management"] = {"kind": "column", "group_id": selected}
            st.rerun(scope="app")
    if not can_edit:
        st.caption("Read-only here. Only the owner or an administrator can edit this dataset on its source workstation.")
    elif count:
        removal = st.expander("Remove members", key="datasets-remove-" + selected, on_change="rerun")
        if removal.open:
            with removal:
                _remove_members(database, user, group, can_edit, dataset=True)


@st.dialog("Dataset project references", width="large", on_dismiss=_dismiss_references)
def _reference_dialog(database, user, projects, request):
    group = request["group"]
    known = _project_names(projects)
    existing = datasets.project_references(group)
    fixed = group["project_id"]
    unavailable = set(existing) - set(known) - {fixed}
    st.text(group["name"])
    st.caption("Link this dataset to one or more projects. The same molecules stay in place, "
               "with the same owner and access permissions.")
    if fixed:
        st.info("Original project · " + known.get(fixed, "Unavailable project") +
                ". This project controls access and stays linked.")
    if unavailable:
        st.warning("Some existing project references are unavailable to this account.")
    discard_unavailable = st.checkbox("Remove the unavailable project references", key="datasets-remove-unavailable-references",
        help="Detach missing or inaccessible references without removing the dataset or its members.") if unavailable else False
    editable = [pid for pid in known if pid != fixed]
    selected = st.multiselect("Additional projects" if fixed else "Used by projects", editable,
        default=[pid for pid in existing if pid in editable], format_func=known.get,
        key="datasets-project-links-" + request["revision"], placeholder="Choose projects")
    if not editable:
        st.caption("No other projects are available. You can create projects in Projects.")
    removed = (set(existing) & set(editable)) - set(selected)
    if removed:
        st.caption("Unlink on save · " + ", ".join(sorted(known[pid] for pid in removed)))
    changed = set(selected) != (set(existing) & set(editable)) or discard_unavailable
    actions = st.container(horizontal=True)
    if actions.button("Cancel", key="datasets-cancel-project-links"):
        _dismiss_references()
        st.rerun(scope="app")
    if actions.button("Save project references", type="primary", key="datasets-save-project-links",
                      disabled=not changed or (bool(unavailable) and not discard_unavailable)
                      or not _can_organise(group, user, read_only_workspace())):
        try:
            datasets.save_project_references(database, user, group["id"], selected, expected_revision=request["revision"])
        except ERRORS as exc:
            st.error(str(exc))
        else:
            _dismiss_references()
            st.session_state["properties-saved-notice"] = f"Updated project references for “{group['name']}”. Access is unchanged."
            saved = group.get("source_kind") == "results" and st.session_state.get("datasets-view") != "Imported data"
            project = st.session_state.get("saved-selection-project" if saved else "datasets-project")
            if project and ((project == _UNLINKED and selected) or (project != _UNLINKED and project not in [fixed, *selected])):
                if saved:
                    st.session_state["saved-selection-reset-project"] = True
                else:
                    st.session_state["datasets-open-group"] = group["id"]
            st.session_state.pop("projects-inventory", None)
            st.rerun(scope="app")


def _folder_access(group):
    visibility = group.get("visibility", "")
    if not visibility:
        return {}
    return {"access": visibility, "owner": group.get("owner_label", ""),
            "saved": group.get("source_kind") == "results",
            "review": (group.get("origin", {}).get("preparation_release") or {}).get("state", "")}


def dataset_tree(groups, *, by_project=False, projects=()):
    names = _project_names(projects)
    buckets, choices = {}, {}
    for group in groups:
        categories = ([(project_id, names.get(project_id, "Unavailable project")) for project_id in datasets.associated_projects(group)]
            or [("independent", "Independent libraries")]) if by_project else [(group["category"], group["category"])]
        if group.get("source_kind") == "results" and not by_project:
            categories = [("results", "Saved result selections")]
        if group.get("pinned") and not by_project:
            categories = [("pinned", "Pinned")]
        for category_id, category in categories:
            root_id = "dataset-category:" + hashlib.sha256(category_id.encode()).hexdigest()[:16]
            identifier = root_id + ":" + group["id"]
            root = buckets.setdefault(root_id, {"id": root_id, "label": category, "children": []})
            label = group.get("display_label", group["name"])
            if count := group.get("surface_count"):
                label += f" · {count} surface prediction{'s' if count != 1 else ''}"
            root["children"].append({"id": identifier, "label": label, **_folder_access(group), "count": group["molecule_count"],
                                     "countLabel": "member" if group["molecule_count"] == 1 else "members"})
            choices[identifier] = group["id"]
    return sorted(buckets.values(), key=lambda node: (
        not by_project and node["label"] != "Pinned", not by_project and node["label"] == "Saved result selections",
        node["label"].casefold())), choices


def coordinate_tree(groups, entries, surface):
    """List saved coordinate variants under their recorded PDB entry."""
    by_id = {group["id"]: group for group in groups}
    accessions = defaultdict(set)
    for entry in entries:
        if entry["accession"]:
            accessions[entry["digest"]].add(entry["accession"])
    unique = {}
    priority = sorted(entries, key=lambda entry: (
        entry["structure_id"] not in surface.get(entry["group_id"], {}).get(entry["molecule_id"], {}),
        by_id[entry["group_id"]]["source_kind"] == "project_inputs", entry["name"].casefold(),
    ))
    for entry in priority:
        same_file = accessions[entry["digest"]]
        if not entry["accession"] and len(same_file) == 1:
            accession = next(iter(same_file))
            entry = {**entry, "accession": accession, "name": inventory.structure_name(entry["name"], accession)}
        group = by_id[entry["group_id"]]
        unique.setdefault((entry["accession"], entry["digest"], group.get("visibility"),
                           group.get("owner_id"), group["source_kind"] == "results"), entry)
    buckets, choices = {}, {}
    counts = Counter((entry["accession"], entry["name"]) for entry in unique.values())
    duplicates = Counter()
    for entry in sorted(unique.values(), key=lambda entry: (not entry["accession"], entry["accession"], entry["name"].casefold())):
        accession = entry["accession"]
        root = buckets.setdefault(accession, {"id": "dataset-pdb:" + accession,
            "label": accession or "Structures without a recorded PDB ID", "children": []})
        identifier = "dataset-structure:" + entry["structure_id"]
        label = entry["name"]
        if counts[(accession, label)] > 1:
            duplicates[(accession, label)] += 1
            label += f" · version {duplicates[(accession, entry['name'])]}"
        root["children"].append({"id": identifier, "label": label, **_folder_access(by_id[entry["group_id"]])})
        choices[identifier] = entry
    represented = {entry["group_id"] for entry in entries}
    other_nodes, other_choices = dataset_tree([group for group in groups if group["id"] not in represented])
    choices.update({identifier: {"group_id": group_id} for identifier, group_id in other_choices.items()})
    return [*buckets.values(), *other_nodes], choices


def folder_choices(database, matching_type, query, folder_order, *, surface, member_kinds=(),
                   only_surface=False, projects=()):
    """Build the same searchable folder and PDB hierarchy for browsing and picking."""
    visible = matching_type
    if query:
        with database.connection() as connection:
            visible = [group for group in visible if inventory.matches_group_search(connection, group, query)]
        visible.sort(key=lambda group: not group.get("surface_count"))
    lookup = {group["id"]: group for group in visible}
    if folder_order == "PDB ID":
        entries = inventory.structure_entries(database, visible, member_kinds=member_kinds)
        if only_surface:
            entries = [entry for entry in entries if entry["structure_id"] in surface.get(entry["group_id"], {}).get(entry["molecule_id"], {})]
        if query:
            terms = query.casefold().split()
            exact = [entry for entry in entries if all(term in f"{entry['name']} {entry['version']}".casefold() for term in terms)]
            if exact:
                entries = exact
                matching_groups = {entry["group_id"] for entry in entries}
                visible = [group for group in visible if group["id"] in matching_groups]
                lookup = {group["id"]: group for group in visible}
        nodes, choices = coordinate_tree(visible, entries, surface)
    else:
        nodes, group_choices = dataset_tree(visible, by_project=folder_order == "Project references", projects=projects)
        choices = {identifier: {"group_id": group_id} for identifier, group_id in group_choices.items()}
    return visible, lookup, nodes, choices


def member_table(records, selected_ids, *, key, names=None, accessions=None, surface_members=None,
                 multiple=True, max_height=530, compact=False, compounds=False):
    """Render a selectable Datasets page, optionally one row per coordinate version."""
    show_accession = accessions and any(accessions.values())
    show_id = any(item["metadata"].get("compound_id") for item in records)
    rows = []
    for record in records:
        identifier = record["id"]
        rows.append({
            **({"PDB ID": accessions[identifier]} if show_accession else {}),
            **({"Compound ID": record["metadata"].get("compound_id", "")} if show_id else {}),
            "Name": names[identifier] if names else record["name"],
            **record.get("details", {}),
            **({"Origin": " · ".join(map(str, record["member_origins"]))} if record.get("member_origins") else {}),
            "Type": inventory.MEMBER_LABELS.get(record["member_kind"], record["member_kind"]),
            **({"Structures": len(record["structures"])} if "structures" in record else {}),
            **({"Surface predictions": sum(surface_members.get(identifier, {}).values())} if surface_members else {}),
        })
        if not compact:
            rows[-1]["Sequence / SMILES"] = " : ".join(
                component.get("sequence") or component.get("smiles") or component.get("ccd", "")
                for component in record["components"])
    selected = set(selected_ids)
    defaults = [pos for pos, record in enumerate(records) if record["id"] in selected]
    hidden = set()
    if rows and "Structures" in rows[0] and not any(row.get("Structures") for row in rows):
        hidden.add("Structures")
    if compounds and all(row.get("Origin") == "Imported" for row in rows):
        hidden.add("Origin")
    if compounds:
        hidden.add("Type")  # The toolbar already identifies the entire page as compounds.
    columns = [name for name in rows[0] if name not in hidden] if rows and hidden else None
    labels = {"Sequence / SMILES": "SMILES"} if compounds and not compact else {}
    table = st.dataframe(
        rows, hide_index=True, column_order=columns, column_config=labels,
        width="stretch", height=min(max_height, 40 + 36 * len(rows)),
        on_select="rerun", selection_mode="multi-row" if multiple else "single-row",
        selection_default={"selection": {"rows": defaults}}, key=key,
    )
    return [records[pos]["id"] for pos in table.selection.rows if 0 <= pos < len(records)]


def member_heading(record, title, *, version="", show_name=True):
    if show_name:
        st.subheader(title, anchor=False)
    label = inventory.MEMBER_LABELS.get(record["member_kind"], record["member_kind"])
    if not version and len(record["structures"]) == 1:
        label += " · " + record["structures"][0]["label"]
    st.caption(label)


def render_components(record, *, compact=False):
    single = compact and not record["structures"] and len(record["components"]) == 1
    panel = st.container() if single else st.expander("Components & sequences", expanded=not record["structures"])
    with panel:
        for component in record["components"]:
            if not single:
                st.caption(component["chain"] + " · " + component["type"].replace("small_molecule", "Small molecule"))
            if component.get("smiles"):
                from mn_molecular_design_studio.cofolding_input import _smiles_preview
                preview = _smiles_preview(component["smiles"])
                if preview:
                    st.image(preview)
            if single:
                if component.get("sequence"):
                    st.caption("Sequence · " + component["chain"])
                else:
                    st.caption("SMILES" if component.get("smiles") else "CCD code")
            st.code(component.get("sequence") or component.get("smiles") or component.get("ccd", ""), wrap_lines=True)


def _render_bound_ligand_actions(database, user, group_id, molecule_id, structure_id, *, read_only):
    from mn_molecular_design_studio.complex_analysis_ui import open_database_complex
    from mn_molecular_design_studio.saved_ligand_interactions_ui import render_saved_interactions

    render_saved_interactions(database, user, group_id, molecule_id, structure_id, key="dataset", read_only=read_only)
    if st.button("Analyze bound ligand", key="dataset-ligand-analysis-" + structure_id,
                 icon=":material/biotech:", disabled=read_only):
        open_database_complex(molecule_id, structure_id=structure_id, exact_model=True)


def _set_page_rows(context, ids, revision):
    previous = st.session_state.get("datasets-page-selection") or {}
    st.session_state["datasets-page-selection"] = {
        "context": context, "ids": ids, "revision": revision + 1,
        "entries": previous.get("entries", {}) if ids and previous.get("context") == context else {},
    }


def selectable_page(records, *, key, compact, view, user, scope_id="", filtered=False, **columns):
    """Search and filters control visible rows. Checks belong to the dataset and coordinate scope."""
    context = (view.group_id, scope_id)
    retained = st.session_state.get("datasets-page-selection") or {}
    if retained.get("context") != context:
        retained = {}
    previous = retained.get("ids", [])
    page_ids = [record["id"] for record in records]
    off_page = set(previous).difference(page_ids)
    if off_page:
        valid = view.matching_ids(user, off_page)
        valid.intersection_update(retained.get("entries", {}))
        if valid != off_page:
            st.warning("Some checked members are no longer available in this dataset. Review your selection.")
            previous = [mid for mid in previous if mid not in off_page or mid in valid]
            off_page = valid
    snapshot = hashlib.sha256(json.dumps(page_ids).encode()).hexdigest()[:16]
    revision = retained.get("revision", 0)
    summary = st.empty() if off_page else None
    toolbar = st.container(horizontal=True, vertical_alignment="center", gap="small")
    compounds = all(row["member_kind"] == "small_molecule" and len(row["components"]) == 1
                    and row["components"][0].get("smiles") for row in records)
    # Streamlit places the hover toolbar above the grid. Reserve its height
    # so it cannot cover Select page or Clear while the pointer is over a row.
    st.space("small")
    reset = st.session_state.get("datasets-table-reset", 0)
    selected = member_table(records, previous, key=f"{key}-{snapshot}-{revision}-{reset}", compact=compact,
                            compounds=compounds, **columns)
    keep = off_page.union(selected)
    ids = [mid for mid in previous if mid in keep]
    ids.extend(mid for mid in selected if mid not in previous)
    entries = {mid: entry for mid, entry in retained.get("entries", {}).items() if mid in keep}
    st.session_state["datasets-page-selection"] = {"context": context, "ids": ids, "revision": revision, "entries": entries}
    if off_page:
        location = "outside this view" if filtered else "on other pages"
        summary.caption(f"{len(ids):,} selected · {len(off_page):,} {location}")
    with toolbar:
        if ids:
            actions = st.container(horizontal=True, width="content")
            st.button("Clear", key="datasets-clear-selection", type="tertiary", help="Clear all checked members, even those hidden by search or filters",
                      on_click=_set_page_rows, args=(context, [], revision))
        else:
            actions = toolbar
            unit = "compound" if compounds else "member"
            st.caption(f"1 {unit}" if len(page_ids) == 1 else f"{len(page_ids):,} {unit}s on this page")
        if len(selected) < len(page_ids):
            st.button("Select page" if len(page_ids) > 1 else "Select", type="tertiary",
                      icon=":material/select_all:", key="datasets-select-page",
                      on_click=_set_page_rows, args=(context, list(dict.fromkeys([*ids, *page_ids])), revision))
    return selected, actions


def _preview_member(names, checked, preferred, *, key):
    """Follow new table checks. Browsing the preview must never check a row."""
    if len(names) < 2 or preferred not in names:
        return preferred
    label_counts = Counter(names.values())
    options = list(names)
    token = hashlib.sha256(repr((key, list(names.items()))).encode()).hexdigest()[:16]
    widget = "datasets-preview-" + token
    last = st.session_state.get("datasets-preview-checks")
    if last != (token, checked):
        st.session_state[widget] = options.index(preferred)
    st.session_state["datasets-preview-checks"] = (token, checked)

    def label(i):
        name = names[options[i]]
        return name if label_counts[name] == 1 else f"{name} · {options[i][-8:]}"

    index = st.selectbox("Preview member", range(len(options)), format_func=label, key=widget,
                         help="Preview a member on this page without changing which rows are checked.")
    return options[index]


def _remembered_structure(mid):
    entry = st.session_state["datasets-page-selection"]["entries"].get(mid, {})
    return entry.get("structure_id") or ""


def _selected_entries(records, selected, group_id, preview, focus, chosen_structure, *, results=False):
    """Retain the exact version used when a checked member was last inspected."""
    state = st.session_state["datasets-page-selection"]
    entries = state["entries"]
    by_id = {row["id"]: row for row in records}
    for mid in selected:
        if mid == focus and preview:
            if preview["id"] != mid:
                st.caption("Using the displayed input version · " + preview["name"])
            entries[mid] = member_selection(preview, group_id, results=results, focused_structure=chosen_structure)
        elif mid not in entries:
            entries[mid] = member_selection(by_id[mid], group_id, results=results)
    return [entries[mid] for mid in state["ids"]]


def _dataset_details(database, user, projects, group, project_names, *, read_only, scoped):
    from mn_molecular_design_studio.entity_properties_ui import render_folder_properties

    selected = group["id"]
    managed = datasets.is_dataset(group)
    with st.popover("Details", icon=":material/info:", key="datasets-details"):
        st.write(group["name"])
        st.text("Owner · " + owner_label(group, user))
        st.caption(audience_label(group, project_names))
        labels = _reference_labels(group, project_names)
        st.caption("Project references · " + (", ".join(labels) or "None"))
        if scoped:
            st.button("Browse the full dataset", on_click=_show_whole_dataset, key="datasets-whole-group",
                      help="Include other structures and members without coordinates.")
        scope = {"id": "dataset:" + selected, "label": group["name"], "entity": {"kind": "dataset", "group_id": selected}}
        render_folder_properties(database, user, {}, scope, projects, read_only=not _can_organise(group, user, read_only),
                                 key_prefix="datasets-folder")
        if managed:
            _reference_action(group, key="datasets-project-references", label="Edit project references",
                              disabled=not _can_organise(group, user, read_only))
        if st.button("View dataset results", key="datasets-connected-results"):
            open_dataset_results(st.session_state, selected)
            st.rerun()


def _organisation(database, user, projects, group, project_names, read_only):
    sources = [project_names[pid] for pid in group.get("source_projects", []) if pid in project_names]
    if sources:
        st.text("Source project" + ("s" if len(sources) > 1 else "") + " · " + ", ".join(sources))
    labels = _reference_labels(group, project_names)
    label = labels[0] + (f" +{len(labels)-1}" if len(labels) > 1 else "") if labels else "Link projects"
    with st.container(horizontal=True, vertical_alignment="center", gap="small"):
        pinned = group.get("pinned", False)
        if not read_only and st.button("Unpin" if pinned else "Pin", type="tertiary",
                key="datasets-pin-" + group["id"], icon=":material/push_pin:",
                help="Keep this dataset at the top for your account on this workstation. "
                     "In Library, choose Input type to see pinned datasets."):
            try:
                dataset_pins.set_pinned(database, user, group["id"], not pinned)
            except ERRORS:
                st.warning("Could not update your pins. Check dataset access and local storage.")
            else:
                st.rerun(scope="app")
        can_edit = _can_organise(group, user, read_only)
        sharing_control(database, user, group, project_names, can_edit=can_edit)
        if can_edit:
            _reference_action(group, key="datasets-quick-links", label=label, style="tertiary")
            if group.get("source_kind") == "results" and st.button("Edit name and tags", key="saved-selection-edit",
                                                                   type="tertiary", icon=":material/edit:"):
                from mn_molecular_design_studio.entity_properties_ui import edit_dataset_properties

                edit_dataset_properties(database, user, group)
        else:
            other_links = [project_names.get(pid, "Unavailable project") for pid in group["project_references"]
                           if pid not in group["shared_projects"]]
            st.caption(" · ".join([*other_links, "Read-only"]))
        if tags := group.get("entity_properties", {}).get("tags"):
            st.text(tags)
    request = st.session_state.get("datasets-project-editor")
    if request and request["group"]["id"] == group["id"]:
        _reference_dialog(database, user, projects, request)


def _dataset_history(database, user, group):
    if group["source_kind"] != "results" and group["category"] in {"Small-molecule libraries", "Empty datasets", "Mixed molecular datasets"}:
        from mn_molecular_design_studio.compound_import_history_ui import render_import_history
        render_import_history(database, user, group, prefix="datasets")


def _open_import(from_results):
    request_dataset_import(st.session_state, project_id=_reference_project())
    if from_results:
        st.session_state["molecular-import-source"] = "From Results"
        st.session_state["molecular-import-from-saved"] = True


def _results_link():
    st.session_state["page"] = "Data Browser"
    st.session_state["data-browser-view"] = "Results"
    st.session_state.pop("data-browser-show-saved-selections", None)


def _library_database():
    configured = os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip()
    return ReadOnlyLibrary(Path(configured) if configured else None)


def _library_groups(database, user):
    """Refresh access on every visit and resolve restored copies in the same owner scope."""
    groups = datasets.catalog(database, user, summary_cache=st.session_state.setdefault("datasets-summary-cache", {}))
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
    return groups, restored


def project_datasets(user, project_id, projects):
    database = _library_database()
    if not database.path.is_file():
        return []
    groups, _ = _library_groups(database, user)
    linked = _project_groups(groups, project_id)
    labels = datasets.display_labels(linked, projects)
    return [dict(group, display_label=labels[group["id"]]) for group in linked]


def render_datasets(user, projects, *, database=None, submit=None):
    if database is None:
        database = _library_database()
    read_only = read_only_workspace()
    from mn_molecular_design_studio.entity_properties_ui import render_notice, render_record_properties
    from mn_molecular_design_studio import tool_levels, tool_presets_ui

    st.html("""<style>
        .st-key-datasets-header h1 { font-size: 2rem; padding: 0.4rem 0; }
        .st-key-datasets-panes { container: library / inline-size; }
        @container library (max-width: 700px) {
            .studio-pane-split { flex-wrap: wrap !important; row-gap: 1rem !important; }
            .studio-pane-split > .studio-pane-divider { display: none; }
            .studio-pane-split > [data-testid="stColumn"]:first-child {
                flex: 0 0 100% !important; max-height: 200px; overflow-y: auto;
            }
            .studio-pane-split > [data-testid="stColumn"]:nth-child(2) { flex: 1.25 1 0% !important; }
            .studio-pane-split > [data-testid="stColumn"]:nth-child(3) { flex: 1 1 0% !important; }
        }
        @container library (max-width: 470px) {
            .studio-pane-split > [data-testid="stColumn"]:nth-child(n) { flex: 0 0 100% !important; }
        }
        .st-key-datasets-panes h3 { font-size: 1.14rem; padding: .35rem 0; overflow-wrap: anywhere; }
        .st-key-datasets-panes [data-testid="stColumn"] > div { gap: .65rem; }
    </style>""")
    header = st.container(horizontal=True, vertical_alignment="center", key="datasets-header")
    render_notice()
    render_library_notice()
    if return_to := st.session_state.get("dataset-import-return"):
        if st.button("Return to setup", key="datasets-return-to-setup"):
            st.session_state["page"] = return_to
            st.session_state["workspace-last-page"] = return_to
            st.session_state.pop("dataset-import-return", None)
            discard_import(st.session_state)
            st.rerun()

    if project_id := st.session_state.get("datasets-open-project"):
        if project_id not in _project_names(projects):
            st.warning("This project is no longer available.")
            if st.button("Browse all datasets"):
                st.session_state.pop("datasets-open-project")
                _clear_filters()
                st.rerun()
            return
        st.session_state.pop("datasets-open-project")
        for prefix in ("datasets-", "saved-selection-"):
            _clear_filters(prefix)
            _set_filter(prefix + "project", project_id)
        st.session_state["saved-selection-query"] = ""
        _set_filter("datasets-folder-order", "Input type")
        if version := st.session_state.pop("datasets-request-version", None):
            st.session_state["datasets-project-model"] = version
            st.session_state.pop("data-browser-model-choice", None)

    view_key = "datasets-view"
    if next_view := st.session_state.pop("datasets-next-view", ""):
        st.session_state[view_key] = next_view
    if st.session_state.get("molecular-import-open"):
        # The Library owns the shared import dialog. Return to the original
        # view when it closes, unless a newly saved group takes precedence.
        if st.session_state.get("molecular-import-from-saved"):
            st.session_state["datasets-next-view"] = "Data from results"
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
    with header:
        st.title("Datasets", anchor=False, width="content")
        view_mode = st.segmented_control(
            "Dataset source", ["Imported data", "Data from results"], key=view_key, persist_state="session",
            format_func={"Imported data": "Library", "Data from results": "From results"}.get,
            selection_mode="single", required=True, label_visibility="collapsed",
        )
        with st.container(horizontal=True, horizontal_alignment="right", vertical_alignment="center", width="content"):
            compact = tool_presets_ui.workspace_view(user) == tool_levels.BASIC
            if view_mode == "Imported data":
                layout = render_library_actions(database, user, projects, dataset_mode=True,
                    reference_project=_reference_project())
            else:
                st.button("Browse results", key="datasets-browse-results", icon=":material/folder_open:",
                          on_click=_results_link)
            from_results = view_mode == "Data from results"
            st.button("Import from Results" if from_results else "Import", icon=":material/upload:", type="primary",
                      key="datasets-import", disabled=read_only, on_click=_open_import, args=(from_results,))
    if view_mode == "Data from results":
        from mn_molecular_design_studio.saved_selection_ui import render_saved_selections

        if database.path.is_file():
            render_saved_selections(database, user, projects, compact=compact)
        else:
            st.info("No result selections have been saved.")
        return

    if not database.path.is_file():
        st.info("No datasets yet. Import a molecule library, sequence collection or structure, without creating a project first.")
        return
    from mn_molecular_design_studio.dataset_surface_analysis import dataset_counts

    try:
        groups, restored = _library_groups(database, user)
        surface = dataset_counts(database, user, [group["id"] for group in groups])
    except ERRORS as exc:
        st.error("Datasets could not be loaded: " + str(exc))
        return
    checked_group = _checked_group(database, user, groups, "library")
    if st.session_state.get("datasets-selected") in restored:
        st.session_state["datasets-selected"] = restored[st.session_state["datasets-selected"]]
    requested = st.session_state.pop("datasets-open-group", "")
    if requested:
        st.session_state.pop("datasets-coordinate-entry", None)
        if requested in restored:
            requested = restored[requested]
            st.session_state.pop("datasets-focus-molecule", None)
        requested_group = next((group for group in groups if group["id"] == requested), None)
        if requested_group:
            st.session_state["datasets-selected"] = requested
            reveal_dataset(requested_group, user, "datasets-")
            _set_filter("datasets-molecule-type", "All molecules")
            _set_filter("datasets-origin", "All origins")
            _set_filter("datasets-review-status", "")
            _set_filter("datasets-coordinates", "Any")
            st.session_state["datasets-member-query"] = ""
            if st.session_state.get("datasets-project") not in datasets.associated_projects(requested_group):
                _set_filter("datasets-project", "")
        else:
            st.warning("The requested dataset is no longer accessible. No other dataset has been substituted.")
            st.session_state["datasets-selected"] = ""
    if not groups:
        st.info("Import a structure, sequence, or compound library to get started.")
        return
    project_names = _project_names(projects)
    groups = with_owners(groups, user)
    labels = datasets.display_labels(groups, projects)
    groups = [{**group, "display_label": labels[group["id"]],
               "surface_count": sum(sum(representations.values()) for representations in surface.get(group["id"], {}).values())}
              for group in groups]
    groups, query, molecule_type, member_kinds, project, folder_order, coordinates, sort, origin_filter = _library_filters(
        groups, user, project_names, compact=compact)
    if not groups:
        st.info("No datasets match this combination. Clear the filters to see all accessible datasets.")
        _hidden_checks()
        st.session_state["datasets-selected"] = ""
        return
    groups = dataset_pins.with_pins(database, user, _sort_datasets(groups, sort))
    only_surface = molecule_type == "With surface predictions"
    project_groups = _project_groups(groups, project)
    matching_type = [group for group in project_groups
                     if (not member_kinds or set(member_kinds) & group["member_kinds"].keys())
                     and (not only_surface or group["surface_count"])]
    matches = datasets.search_folders(database, matching_type, query, member_kinds=member_kinds,
                                      surface=surface if only_surface else None, coordinates=coordinates,
                                      project_names=project_names, origin_filter=origin_filter)
    # PDB folders cover only coordinate entries. Search the entire dataset,
    # including sequences and compounds with no associated PDB entry.
    order = "Input type" if (query or origin_filter or coordinates is False) and folder_order == "PDB ID" else folder_order
    visible, lookup, nodes, choices = folder_choices(
        database, [group for group in matching_type if group["id"] in matches], "", order,
        surface=surface, member_kinds=member_kinds, only_surface=only_surface, projects=projects,
    )
    left, middle, right = resizable_columns("datasets", (23, 42, 35), settings=layout, adjustable={
        0: ("folders", "Browse datasets", (12, 34)),
        2: ("details", "Member details", (16, 50)),
    })
    with left:
        folder_label = order if compact and order != "Input type" else "Folders"
        st.subheader(f"{folder_label} · {len(visible):,}", anchor=False)
        if order != folder_order:
            st.caption("Showing datasets across input types. Clear search, origin and coordinate filters to return to PDB folders.")
        selected = st.session_state.get("datasets-selected", "")
        if not selected and not requested and checked_group in lookup:
            selected = checked_group
        selected_node = st.session_state.get("datasets-coordinate-entry", "")
        if choices.get(selected_node, {}).get("group_id") != selected:
            selected_node = ""
        if selected not in lookup:
            selected_node = nodes[0]["children"][0]["id"] if nodes and not requested else ""
            selected = choices.get(selected_node, {}).get("group_id", "")
        if not selected_node and (not requested or order != "PDB ID"):
            selected_node = next((identifier for identifier, entry in choices.items() if entry["group_id"] == selected), "")
        st.session_state["datasets-selected"] = selected
        coordinate_entry = choices.get(selected_node, {})
        st.session_state["datasets-coordinate-entry"] = selected_node
        event = render_tree(nodes, selected_id=selected_node, expanded_ids=[node["id"] for node in nodes],
                            key="datasets-tree", label="Dataset folders", dataset_folders=True) if nodes else None
        if event and event.get("token") != st.session_state.get("datasets-tree-event"):
            st.session_state["datasets-tree-event"] = event.get("token")
            if event.get("selectedId") in choices:
                st.session_state["datasets-selected"] = choices[event["selectedId"]]["group_id"]
                st.session_state["datasets-coordinate-entry"] = event["selectedId"]
                _refresh_member_table()
                st.rerun()
    if not selected:
        with middle:
            _hidden_checks()
            if project == _UNLINKED and not project_groups:
                st.info("Every dataset in this library has a project reference.")
            elif project and not project_groups:
                st.info(f"No reusable inputs are registered for {project_names[project]}.")
            elif project_groups and not matching_type:
                st.info(f"No datasets in this view match **{molecule_type}**.")
                st.button("Show all molecule types", key="datasets-clear-empty-type", on_click=_clear_dataset_filter,
                          args=("datasets-molecule-type", "All molecules"))
            elif query:
                st.info("No matching datasets or molecules. Try another name, ID, sequence or SMILES.")
                st.button("Clear search", key="datasets-clear-member-search", on_click=_clear_member_search)
            elif origin_filter:
                st.info(f"No members match the selected filters for {origin_filter}.")
            elif coordinates is not None:
                st.info("No members match these structure and molecule filters.")
            if project:
                st.button("Browse all projects", key="datasets-clear-empty-project", on_click=_clear_dataset_filter,
                          args=("datasets-project", ""))
        return
    group = lookup[selected]
    version = st.session_state.get("datasets-project-model")
    if version and version[0] != selected:
        st.session_state.pop("datasets-project-model")
        version = None
    surface_members = surface.get(selected, {})
    scoped_entries = inventory.accession_entries(database, group, coordinate_entry) if coordinate_entry.get("structure_id") else []
    by_structure = {entry["structure_id"]: entry for entry in scoped_entries}
    saved = group["source_kind"] == "results"
    view = datasets.DatasetView(database, selected, saved_results=saved,
                                structure_ids=list(by_structure) if scoped_entries else None)
    if scoped_entries:
        surface_members = {molecule_id: matches for molecule_id, counts in surface_members.items()
            if (matches := {identifier: count for identifier, count in counts.items() if identifier in by_structure})}
    managed_dataset = datasets.is_dataset(group)
    with middle:
        with st.container(horizontal=True, vertical_alignment="center"):
            st.subheader(group["name"], anchor=False)
            _dataset_details(database, user, projects, group, project_names, read_only=read_only, scoped=scoped_entries)
            if not read_only and not scoped_entries and group["molecule_count"]:
                from . import dataset_handoff_ui
                dataset_handoff_ui.buttons(database, user, projects, selected, whole_dataset=True)
        _organisation(database, user, projects, group, project_names, read_only)
        from .getting_started_ui import exercise_hint
        exercise_hint(user, projects, group)
        if st.session_state.get("practice-dataset") == selected:
            st.info("Your practice dataset is ready. Select the records, then use the selection to preview a tool "
                    "or pipeline. You can stop before submitting.")
            if st.button("Finish example", key="practice-end"):
                st.session_state.pop("practice-dataset", None)
                st.rerun()
        if saved:
            from mn_molecular_design_studio.saved_selection_ui import _source_results

            st.caption("Saved from Results")
            _source_results(database, user, projects, group)
        if surface_count := sum(sum(counts.values()) for counts in surface_members.values()):
            st.caption(f"{surface_count} attached surface predictions")
        member_query = matches[selected]
        scope_id = version[2] if version else coordinate_entry.get("structure_id", "")
        if version:
            st.caption("Showing the structure selected in Projects.")
            st.button("Show all members", key="datasets-all-after-version", type="tertiary", on_click=_show_whole_dataset)
        signature = hashlib.sha256(json.dumps([selected, scope_id, member_query, molecule_type, coordinates, origin_filter]).encode()).hexdigest()[:20]
        page, records = _member_page(
            view, user, signature, query=member_query, member_kinds=member_kinds,
            coordinates=coordinates, origin_filter=origin_filter, dataset_size=None if version else group["molecule_count"],
            molecule_ids=[version[1]] if version else list(surface_members) if molecule_type == "With surface predictions" else None,
        )
        if version and not any(s["id"] == version[2] for record in records for s in record["structures"]):
            st.warning("The selected structure version is no longer available. Choose another version in Projects.")
            return
        if not records:
            _hidden_checks()
            st.session_state.pop("datasets-focus-molecule", None)
            if member_query:
                st.info("No members match this search.")
                st.button("Clear member search", on_click=_clear_member_search, key="datasets-clear-member-search")
            else:
                st.info("There are no members in this view.")
            _dataset_history(database, user, group)
            return
        accessions, names = {}, {}
        if scoped_entries:
            accession = coordinate_entry["accession"]
            for record in records:
                entry = coordinate_entry if record["id"] == coordinate_entry["molecule_id"] else by_structure[record["structures"][0]["id"]]
                accessions[record["id"]] = accession
                names[record["id"]] = entry["name"].removeprefix(accession + " · ")
        else:
            for record in records:
                names[record["id"]] = record["name"]
                accessions[record["id"]] = ", ".join(sorted({accession for item in record["structures"]
                    if (accession := inventory.structure_accession(item["context"], record["metadata"]))}))
        selected_ids, actions = selectable_page(
            records, key=f"datasets-members-{signature}-{page}", compact=compact,
            view=view, user=user, scope_id=scope_id,
            filtered=bool(member_query or member_kinds or only_surface or coordinates is not None or origin_filter),
            names=names, accessions=accessions, surface_members=surface_members,
        )
        focus = st.session_state.pop("datasets-focus-molecule", "")
        if not focus:
            ranked = sorted(records, key=lambda record: record["id"] not in surface_members)
            preferred = coordinate_entry.get("molecule_id")
            focus = selected_ids[-1] if selected_ids else preferred if preferred in names else ranked[0]["id"]
        chosen_structure = None
        record = None
        _dataset_history(database, user, group)
    with right:
        focus = _preview_member(names, selected_ids, focus, key=(signature, page))
        if not focus:
            st.caption("Select an input member to inspect its sequence, chemistry and saved coordinates.")
        else:
            record = next((row for row in records if row["id"] == focus), None)
            if record is None:
                record = next(iter(view.list_molecules(user, molecule_ids=[focus], limit=1)["items"]), None)
            if record:
                from mn_molecular_design_studio.dataset_versions_ui import select_input_version

                heading = st.container()
                selected_structure = coordinate_entry.get("structure_id", "") if coordinate_entry.get("molecule_id") == focus else ""
                if version:
                    selected_structure = version[2]
                remembered = _remembered_structure(focus)
                record, input_version = select_input_version(view, user, record, surface_members.get(record["id"], {}),
                                                             preferred_id=selected_structure, initial_id=remembered)
                reference = next((item for item in record["structures"] if item["id"] == (input_version or selected_structure)), None)
                title = record["name"]
                if reference:
                    reference_accession = inventory.structure_accession(reference["context"], record["metadata"])
                    if reference["id"] == selected_structure:
                        reference_accession = reference_accession or coordinate_entry.get("accession", "")
                    title = inventory.structure_title(title, reference["label"], reference["context"], reference_accession)
                with heading:
                    member_heading(record, title, version=input_version, show_name=len(names) == 1 or title != names.get(focus))
                if record["structures"]:
                    from mn_molecular_design_studio.data_browser_ui import render_structure_preview
                    from mn_molecular_design_studio.dataset_preparation_ui import COORDINATE_FORMATS

                    from mn_molecular_design_studio.dataset_surface_ui import render_surface_overlay, render_surface_results_links
                    from mn_molecular_design_studio.dataset_surface_analysis import links_for_structure

                    links = []

                    def surface_overlay(structure_id, path, height):
                        if not managed_dataset or structure_id not in surface_members.get(record["id"], {}):
                            return False
                        links[:] = links_for_structure(database, user, selected, structure_id)
                        return render_surface_overlay(
                            user, record, structure_id, path, height, links, projects, database=database,
                        )

                    representation_counts = surface_members.get(record["id"], {})
                    structure_record = {**record, "structures": [
                        {**item, "label": f"{item['label']} · {representation_counts[item['id']]} surface predictions"}
                        if item["id"] in representation_counts else item for item in record["structures"]
                    ]}
                    preferred = input_version or selected_structure or next(iter(representation_counts), "")
                    chosen_structure, opened = render_structure_preview(
                        view, user, structure_record, preferred, render_overlay=surface_overlay, inspect_dataset=True,
                        select_structure=not input_version and len(record["structures"]) > 1, initial_structure=remembered,
                    )
                    render_surface_results_links(links)
                    selected_file = next((item for item in record["structures"] if item["id"] == chosen_structure), {})
                    component_types = {component["type"] for component in record["components"]}
                    if (opened and selected_file.get("format") in COORDINATE_FORMATS
                            and {"protein", "small_molecule"} <= component_types):
                        _render_bound_ligand_actions(
                            database, user, selected, record["id"], chosen_structure, read_only=read_only,
                        )
                    selected_context = selected_file.get("context") or {}
                    if opened and selected_context.get("preparation_run_id") and st.button(
                            "Compare repair in Mol*", key="compare-repair-" + chosen_structure):
                        from mn_molecular_design_studio.dataset_repair_comparison import show_saved_comparison

                        show_saved_comparison(view, user, selected_file)
                    provenance = selected_context.get("run_input") or {}
                    pdb_provenance = selected_context.get("pdb_provenance") or {}
                    if provenance or pdb_provenance:
                        with st.expander("Input provenance"):
                            if accession := inventory.structure_accession(selected_context, record["metadata"]):
                                st.caption("Source PDB · " + accession)
                            if provenance:
                                st.caption(provenance.get("role", "Saved run input") + " · " + provenance.get("verified_from", "Run archive"))
                                if run_id := provenance.get("source_run_id"):
                                    st.caption("Source run · " + run_id)
                    can_prepare = (any(structure["format"] in COORDINATE_FORMATS for structure in record["structures"])
                                   and any(component.get("sequence") for component in record["components"]))
                    if can_prepare and opened and selected_file.get("format") in COORDINATE_FORMATS:
                        from mn_molecular_design_studio.dataset_preparations_ui import version_controls

                        version_controls(database, user, group, record, selected_file, read_only=read_only)
                    if can_prepare and st.button("Prepare structure", key="dataset-prepare-" + record["id"],
                                                disabled=not opened or not _can_organise(group, user, read_only)):
                        st.session_state["datasets-prepare-request"] = {"group_id": selected, "molecule_id": record["id"],
                                                                        "structure_id": chosen_structure}
                render_components(record, compact=compact)
                from mn_molecular_design_studio.compound_import_history_ui import render_member_reviews

                render_member_reviews(record)
                with st.expander("Molecule details"):
                    render_record_properties(database, user, record, read_only=not _can_organise(group, user, read_only),
                                             key_prefix="datasets-member", label="Molecule properties")
                    if st.button("View molecule results", key="datasets-member-results"):
                        source = selected_context.get("source_structure_id") if saved and chosen_structure else ""
                        open_dataset_results(st.session_state, selected, record["id"], structure_id=source or "")
                        st.rerun()
                    render_result_details(st, record["metadata"])
    with actions:
        chosen = _selected_entries(records, selected_ids, selected, record, focus, chosen_structure, results=saved)
        render_selection_actions(view, user, projects, chosen, project_id=group["project_id"] if saved else "")
    request = st.session_state.get("datasets-prepare-request")
    if (request and request["group_id"] == selected and _can_organise(group, user, read_only)
            and not any(st.session_state.get(key) for key in ("molecular-import-open", "data-browser-management", "datasets-project-editor", "datasets-sharing-request"))):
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
