"""Browse collections made from saved results."""

import hashlib

import streamlit as st

from mn_molecular_design_studio import datasets
from mn_molecular_design_studio.database_actions_ui import render_selection_actions
from mn_molecular_design_studio.dataset_inventory import MEMBER_LABELS
from mn_molecular_design_studio.result_details_ui import render_result_details


def render_saved_selections(database, user, projects):
    from mn_molecular_design_studio.data_browser_ui import _render_structure

    groups = datasets.catalog(database, user, source="results")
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
    view = datasets.DatasetView(database, group_id, saved_results=True)
    left, right = st.columns([3, 2])
    with left:
        query = st.text_input("Find a molecule", key="saved-selection-query")
        scope = hashlib.sha256(f"{group_id}\0{query}".encode()).hexdigest()[:16]
        page = st.number_input("Page", min_value=1, max_value=max(1, (group["molecule_count"] + 99) // 100),
                               step=1, key="saved-selection-page-" + scope)
        members = view.list_molecules(user, query=query, limit=100, offset=(page - 1) * 100)["items"]
        if not members:
            st.caption("No molecules match on this page.")
            return
        table = st.dataframe(
            [{"Name": row["name"], "Type": MEMBER_LABELS.get(row["member_kind"], row["member_kind"]),
              "Structures": len(row["structures"])} for row in members],
            hide_index=True, width="stretch", on_select="rerun", selection_mode="multi-row",
            key=f"saved-selection-table-{scope}-{page}",
        )
        selected = [members[i] for i in table.selection.rows if 0 <= i < len(members)]
        render_selection_actions(view, user, projects, [
            {"id": row["id"], "source_kind": "results",
             "result": {"group_id": group_id, "molecule_id": row["id"]}}
            for row in selected
        ], project_id=group["project_id"])
    with right:
        row = selected[-1] if selected else members[0]
        st.markdown("#### " + row["name"])
        if row["structures"]:
            _render_structure(view, user, row, "")
        with st.expander("Saved identifiers and measurements"):
            render_result_details(st, row["metadata"])
