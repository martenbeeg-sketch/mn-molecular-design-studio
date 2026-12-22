"""Browse collections made from saved results."""

import hashlib

import streamlit as st

from mn_molecular_design_studio import dataset_pins, datasets
from mn_molecular_design_studio.database_actions_ui import render_selection_actions
from mn_molecular_design_studio.result_details_ui import render_result_details


def _live_sources(database, user, projects, keys):
    """Resolve labels only through the current user's eligible results."""
    from mn_molecular_design_studio.dataset_result_import_ui import _runs

    from mn_molecular_design_studio.database_browser_labels import tool_label

    outcomes, _ = _runs(database, user, projects)
    matched = {}
    for outcome in outcomes:
        for result in outcome["originals"]:
            candidates = {datasets.result_source_key(result["run_key"], result["group_id"])}
            if result.get("source_collection_id"):
                candidates.add(datasets.result_source_key(result["source_run_key"], result["source_collection_id"]))
            for key in candidates & keys:
                source = matched.setdefault(key, {**result, "tools": set()})
                if result.get("tool"):
                    source["tools"].add(tool_label(result["tool"]))
    return matched


def _open_source(group_id):
    st.session_state.pop("data-browser-show-saved-selections", None)
    st.session_state.update({"page": "Data Browser", "data-browser-view": "Results",
        "molecular-preselect-group": group_id, "molecular-preselect-molecule": "",
        "molecular-preselect-collection": "library"})


def _source_results(database, user, projects, group):
    from mn_molecular_design_studio.database_actions_ui import ERRORS

    registration = datasets.registration(group)
    if key := registration.get("source_job"):
        if st.button("Back to source result", key="dataset-source-job-" + group["id"], icon=":material/history:"):
            from .cluster.ui import _navigate_to_job_details
            from .result_links import source_reference

            try:
                reference = source_reference(database, user, key, st.session_state.get("studio-session-token"))
            except ERRORS:
                reference = None
            if reference:
                _navigate_to_job_details(reference)
            st.info("The original calculation is unavailable to this account here. You can still use the dataset.")
    references = registration.get("result_sources")
    if not isinstance(references, list) or not references:
        return
    panel = st.expander("Source results", key="saved-selection-sources-" + group["id"], on_change="rerun")
    if not panel.open:
        return
    with panel:
        keys = {key for key in references if isinstance(key, str)}
        try:
            matches = _live_sources(database, user, projects, keys)
        except ERRORS:
            st.caption("Could not check the original results. The saved molecules remain available here.")
            return
        if len(matches) != len(keys):
            st.caption("Some original results are no longer available to you here. The saved dataset is unchanged.")
        if not matches:
            return
        labels = {key: row["collection"] + " · " + row["run_id"] for key, row in matches.items()}
        if len(matches) > 1:
            selected = st.selectbox("Source collection and run ID", list(labels),
                format_func=lambda key: labels[key] + " · " + key[:6], key="saved-selection-source-" + group["id"])
        else:
            selected = next(iter(matches))
            st.text(labels[selected])
        if tools := matches[selected]["tools"]:
            st.text("Tools · " + ", ".join(sorted(tools)))
        st.caption("Open the original collection in Data Browser to inspect scores and analyses.")
        st.button("Open source collection", key="saved-selection-open-source", icon=":material/folder_open:",
                  on_click=_open_source, args=(matches[selected]["group_id"],))


def _show_full_saved():
    from mn_molecular_design_studio.datasets_ui import _clear_filters
    st.session_state["saved-selection-query"] = ""
    _clear_filters("saved-selection-")


def render_saved_selections(database, user, projects, *, compact=True):
    from mn_molecular_design_studio.data_browser_ui import render_structure_preview
    from mn_molecular_design_studio.database_actions_ui import ERRORS, read_only_workspace
    from mn_molecular_design_studio.datasets_ui import (
        _checked_group, _hidden_checks, _library_filters, _organisation, _project_groups, _project_names,
        _set_filter, _sort_datasets,
        _member_page, _preview_member, _remembered_structure, _selected_entries, member_heading,
        render_components, selectable_page,
    )

    try:
        groups = datasets.catalog(database, user, source="results",
                                  summary_cache=st.session_state.setdefault("saved-selection-summary-cache", {}))
    except ERRORS as exc:
        st.error(f"Could not load saved datasets. {exc}")
        return
    _checked_group(database, user, groups, "saved")
    if not groups:
        st.info("Choose Import from Results to reuse molecules and structures from a saved run or pipeline.")
        return
    from mn_molecular_design_studio.dataset_sharing_ui import with_owners
    groups = with_owners(dataset_pins.with_pins(database, user, groups), user)
    selection_key = "saved-selection-group"
    if choice := st.session_state.pop("saved-selection-open", None):
        requested = next((group for group in groups if group["id"] == choice), None)
        if not requested:
            st.warning("The requested saved dataset is unavailable.")
            return
        if choice != st.session_state.get(selection_key):
            project_id = st.session_state.get("saved-selection-project")
            _show_full_saved()
            if project_id in datasets.associated_projects(requested):
                _set_filter("saved-selection-project", project_id)
            st.session_state[selection_key] = choice
    if st.session_state.pop("saved-selection-reset-project", False):
        _set_filter("saved-selection-project", "")
    names = _project_names(projects)
    groups, query, _, kinds, project, _, coordinates, sort, origin_filter = _library_filters(
        groups, user, names, compact=compact, saved=True)
    visible = _sort_datasets([group for group in _project_groups(groups, project)
                              if not kinds or set(kinds) & group["member_kinds"].keys()], sort)
    try:
        matches = datasets.search_folders(database, visible, query, member_kinds=kinds, project_names=names,
                                           coordinates=coordinates, saved_results=True, origin_filter=origin_filter)
    except ERRORS as exc:
        st.error(f"Could not search saved datasets. {exc}")
        return
    visible = sorted(visible, key=lambda group: not group["pinned"])
    labels = datasets.display_labels(
        [{**group, "name": "★ " + group["name"]} if group["pinned"] else group for group in groups], projects)
    # Keep an explicit way out of an empty search, without showing unrelated members.
    lookup = {group["id"]: group for group in visible if group["id"] in matches or not matches}
    if not matches:
        _hidden_checks()
        st.caption("No molecules match your search." if query else "No saved datasets match these filters.")
        st.button("Show all saved datasets", on_click=_show_full_saved, key="saved-selection-reset")
        if not lookup or not query:
            return
    if st.session_state.get(selection_key) not in lookup:
        st.session_state[selection_key] = next(iter(lookup))
    # The browser can retain the label at the previous numeric index after
    # a pin, rename or search. Keep the ID and remount on changed choices.
    token = hashlib.sha256(repr([(gid, labels[gid]) for gid in lookup]).encode()).hexdigest()[:16]
    widget = "saved-selection-choice-" + token

    def choose_group():
        st.session_state[selection_key] = st.session_state[widget]
        if not matches:
            _show_full_saved()

    st.session_state[widget] = st.session_state[selection_key]
    group_id = st.selectbox("Saved dataset", list(lookup), format_func=labels.get, key=widget,
                            on_change=choose_group)
    if not matches:
        return
    group = lookup[group_id]
    from .getting_started_ui import exercise_hint
    exercise_hint(user, projects, group)
    from . import dataset_handoff_ui
    with st.container(horizontal=True, vertical_alignment="center"):
        dataset_handoff_ui.buttons(database, user, projects, group_id, whole_dataset=True)
    _organisation(database, user, projects, group, names, read_only_workspace())
    _source_results(database, user, projects, group)
    view = datasets.DatasetView(database, group_id, saved_results=True)
    left, right = st.columns([3, 2])
    with left:
        filters = dict(query=matches[group_id], member_kinds=kinds, coordinates=coordinates, origin_filter=origin_filter)
        scope = hashlib.sha256(repr((group_id, filters)).encode()).hexdigest()[:16]
        try:
            page, members = _member_page(view, user, "saved-" + scope, dataset_size=group["molecule_count"],
                                         show_full=_show_full_saved, **filters)
        except ERRORS as exc:
            st.error(f"Could not load dataset members. {exc}")
            return
        if not members:
            _hidden_checks()
            st.caption("No molecules match your search." if query else "This dataset is empty.")
            return
        selected_ids, actions = selectable_page(
            members, compact=compact, key=f"saved-selection-table-{scope}-{page}",
            view=view, user=user, filtered=bool(matches[group_id] or kinds or coordinates is not None or origin_filter),
        )
        by_id = {row["id"]: row for row in members}
    with right:
        focus = _preview_member({mid: row["name"] for mid, row in by_id.items()}, selected_ids,
                                selected_ids[-1] if selected_ids else members[0]["id"], key=(scope, page))
        row = by_id[focus]
        member_heading(row, row["name"], show_name=len(members) == 1)
        chosen = None
        if row["structures"]:
            chosen, _ = render_structure_preview(
                view, user, row, "", initial_structure=_remembered_structure(focus),
                select_structure=len(row["structures"]) > 1,
            )
        render_components(row, compact=compact)
        with st.expander("Saved identifiers and measurements"):
            render_result_details(st, row["metadata"])
    with actions:
        entries = _selected_entries(members, selected_ids, group_id, row, row["id"], chosen, results=True)
        render_selection_actions(view, user, projects, entries, project_id=group["project_id"])
