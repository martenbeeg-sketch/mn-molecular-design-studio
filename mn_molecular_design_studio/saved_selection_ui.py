"""Browse collections made from saved results."""

import hashlib

import streamlit as st

from mn_molecular_design_studio import datasets
from mn_molecular_design_studio.database_actions_ui import render_selection_actions
from mn_molecular_design_studio.result_details_ui import render_result_details


def _live_sources(database, user, projects, keys):
    """Resolve labels only through the current user's eligible results."""
    from mn_molecular_design_studio.dataset_result_import_ui import _runs

    outcomes, _ = _runs(database, user, projects)
    matched = {}
    for outcome in outcomes:
        for result in outcome["originals"]:
            key = datasets.result_source_key(result["run_key"], result["group_id"])
            if key in keys:
                matched[key] = result
    return matched


def _open_source(group_id):
    st.session_state.pop("data-browser-show-saved-selections", None)
    st.session_state.update({"page": "Data Browser", "data-browser-view": "Results",
        "molecular-preselect-group": group_id, "molecular-preselect-molecule": "",
        "molecular-preselect-collection": "library"})


def _source_results(database, user, projects, group):
    from mn_molecular_design_studio.database_actions_ui import ERRORS

    references = datasets.registration(group).get("result_sources")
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
        st.caption("Open the original collection in Data browser to inspect scores and analyses.")
        st.button("Open source collection", key="saved-selection-open-source", icon=":material/folder_open:",
                  on_click=_open_source, args=(matches[selected]["group_id"],))


def render_saved_selections(database, user, projects, *, compact=True):
    from mn_molecular_design_studio.data_browser_ui import _render_structure
    from mn_molecular_design_studio.database_actions_ui import ERRORS
    from mn_molecular_design_studio.datasets_ui import (
        _member_page, _preview_member, _remembered_structure, _selected_entries, member_heading,
        render_components, selectable_page,
    )

    try:
        groups = datasets.catalog(database, user, source="results",
                                  summary_cache=st.session_state.setdefault("saved-selection-summary-cache", {}))
    except ERRORS as exc:
        st.error(f"Could not load saved selections. {exc}")
        return
    if not groups:
        st.info("Choose Import from Results to reuse molecules and structures from a saved run or pipeline.")
        return
    labels = datasets.display_labels(groups, projects)
    selection_key = "saved-selection-group"
    lookup = {group["id"]: group for group in groups}
    if choice := st.session_state.pop("saved-selection-open", None):
        if choice in lookup:
            st.session_state[selection_key] = choice
    group_id = st.selectbox("Saved selection", list(lookup), format_func=labels.get, key=selection_key)
    group = lookup[group_id]
    _source_results(database, user, projects, group)
    if st.session_state.get("saved-selection-current") != group_id:
        st.session_state["saved-selection-current"] = group_id
        st.session_state.pop("saved-selection-query", None)
    view = datasets.DatasetView(database, group_id, saved_results=True)
    left, right = st.columns([3, 2])
    with left:
        query = st.text_input("Find a molecule", key="saved-selection-query")
        scope = hashlib.sha256(f"{group_id}\0{query}".encode()).hexdigest()[:16]
        try:
            page, members = _member_page(view, user, "saved-" + scope, query=query)
        except ERRORS as exc:
            st.error(f"Could not load selection members. {exc}")
            return
        if not members:
            st.session_state.pop("datasets-page-selection", None)
            st.caption("No molecules match your search." if query else "This selection is empty.")
            return
        selected_ids, actions = selectable_page(
            members, ("saved", scope), compact=compact, key=f"saved-selection-table-{scope}-{page}",
            view=view, user=user, filters=dict(query=query),
        )
        by_id = {row["id"]: row for row in members}
    with right:
        focus = _preview_member({mid: row["name"] for mid, row in by_id.items()}, selected_ids,
                                selected_ids[-1] if selected_ids else members[0]["id"], key=(scope, page))
        row = by_id[focus]
        member_heading(row, row["name"], show_name=len(members) == 1)
        chosen = None
        if row["structures"]:
            chosen = _render_structure(view, user, row, "", initial_structure=_remembered_structure(focus),
                                       select_structure=len(row["structures"]) > 1)
        render_components(row, compact=compact)
        with st.expander("Saved identifiers and measurements"):
            render_result_details(st, row["metadata"])
    with actions:
        entries = _selected_entries(members, selected_ids, group_id, row, row["id"], chosen, results=True)
        render_selection_actions(view, user, projects, entries, project_id=group["project_id"])
