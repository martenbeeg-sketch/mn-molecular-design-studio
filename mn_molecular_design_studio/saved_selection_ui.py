"""Browse collections made from saved results."""

import hashlib

import streamlit as st

from mn_molecular_design_studio import datasets
from mn_molecular_design_studio.database_actions_ui import member_selection, render_selection_actions
from mn_molecular_design_studio.dataset_inventory import MEMBER_LABELS
from mn_molecular_design_studio.result_details_ui import render_result_details


def render_saved_selections(database, user, projects):
    from mn_molecular_design_studio.data_browser_ui import _render_structure
    from mn_molecular_design_studio.database_actions_ui import ERRORS
    from mn_molecular_design_studio.datasets_ui import _member_page

    try:
        groups = datasets.catalog(database, user, source="results",
                                  summary_cache=st.session_state.setdefault("saved-selection-summary-cache", {}))
    except ERRORS as exc:
        st.error(f"Could not load saved selections. {exc}")
        return
    if not groups:
        st.info("Save a selection from the Results table to reuse those molecules later.")
        return
    labels = datasets.display_labels(groups, projects)
    selection_key = "saved-selection-group"
    lookup = {group["id"]: group for group in groups}
    if choice := st.session_state.pop("saved-selection-open", None):
        if choice in lookup:
            st.session_state[selection_key] = choice
    group_id = st.selectbox("Saved selection", list(lookup), format_func=labels.get, key=selection_key)
    group = lookup[group_id]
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
            st.caption("No molecules match your search." if query else "This selection is empty.")
            return
        snapshot = hashlib.sha256(repr([row["id"] for row in members]).encode()).hexdigest()[:16]
        table = st.dataframe(
            [{"Name": row["name"], "Type": MEMBER_LABELS.get(row["member_kind"], row["member_kind"]),
              "Structures": len(row["structures"])} for row in members],
            hide_index=True, width="stretch", on_select="rerun", selection_mode="multi-row",
            key=f"saved-selection-table-{scope}-{page}-{snapshot}",
        )
        selected = [members[i] for i in table.selection.rows if 0 <= i < len(members)]
        actions = st.container()
    with right:
        row = selected[-1] if selected else members[0]
        st.markdown("#### " + row["name"])
        chosen = _render_structure(view, user, row, "") if row["structures"] else None
        with st.expander("Saved identifiers and measurements"):
            render_result_details(st, row["metadata"])
    with actions:
        render_selection_actions(view, user, projects, [
            member_selection(member, group_id, results=True, focused_structure=chosen if member == row else None)
            for member in selected
        ], project_id=group["project_id"])
