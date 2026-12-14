"""Small, identity-aware controls shared by local and distributed run listings."""
from __future__ import annotations

import hashlib

import streamlit as st


def clear_filters(*, cluster=False):
    if cluster:
        st.session_state.update({"cluster-results-query": "", "cluster-results-machine": "",
                                 "cluster-results-project": "", "cluster-results-status-filter": [],
                                 "cluster-results-reset-selection": True, "cluster-results-page": 1})
    else:
        st.session_state.update({"results-search": "", "results-project-filter": "",
                                 "results-status-filter": [], "results-tool-filter": [], "results-page": 0})
    clear_selection(cluster=cluster)


def clear_selection(*, cluster=False):
    if cluster:
        st.session_state["cluster-results-selected"] = {}
        st.session_state.pop("cluster-results-pending-remove-and-purge", None)
        st.session_state["cluster-results-reset-selection"] = True
    else:
        st.session_state["results-selected-jobs"] = {}
        st.session_state.pop("results-pending-remove-and-purge", None)
        st.session_state.pop("results-pending-stop", None)
        st.session_state["results-table-revision"] = st.session_state.get("results-table-revision", 0) + 1


def status_summary(counts):
    if not counts:
        return
    with st.container(horizontal=True, gap="small"):
        for status, count in sorted(counts.items(), key=lambda item: (-item[1], item[0])):
            label = str(status or "unknown").replace("_", " ").capitalize()
            color = {"Completed": "green", "Succeeded": "green", "Failed": "red", "Lost": "red",
                     "Partial": "orange", "Running": "blue", "Queued": "violet"}.get(label, "gray")
            st.badge(f"{count:,} {label}", color=color)


def _open_row(key, references, navigate):
    position = (st.session_state.get(key) or {}).get("row")
    if type(position) is int and 0 <= position < len(references):
        navigate(references[position])


def review_selection(rows):
    """Include off-page runs in the confirmation, even when names repeat."""
    st.dataframe([{
        "Job name": row.get("campaign_name") or row.get("tool") or row.get("job_type") or "Job",
        "Status": str(row.get("status") or "unknown").replace("_", " ").capitalize(),
        "Reference": f"{row['task_group']}/{row['run_id']}",
    } for row in rows], hide_index=True, width="stretch", height=min(300, 36 * len(rows) + 42))


def local_job_table(rows, display, columns, navigate):
    """Use one render per page and retain selections by exact job reference."""
    references = [f"{row['task_group']}/{row['run_id']}" for row in rows]
    selected = st.session_state.setdefault("results-selected-jobs", {})
    previous = set(selected)
    context = (references, columns, st.session_state.get("results-table-revision", 0))
    key = "results-local-table-" + hashlib.sha256(repr(context).encode()).hexdigest()[:16]
    event = st.dataframe(
        [{"View": "Open", **{column: record[column] for column in columns}} for record in display],
        hide_index=True, width="stretch", height=min(675, len(rows) * 36 + 42), row_height=36,
        column_config={
            "View": st.column_config.ButtonColumn("View", key=key + "-view", type="tertiary", width=68,
                pinned=True, on_click=_open_row, args=(key + "-view", references, navigate)),
            "Job name": st.column_config.TextColumn("Job name", width="medium"),
            "Status": st.column_config.TextColumn("Status", width=108),
            "#": st.column_config.TextColumn("#", width=76),
        },
        on_select="rerun", selection_mode="multi-row", key=key,
        selection_default={"selection": {"rows": [i for i, ref in enumerate(references) if ref in selected]}},
    )
    positions = set(event.selection.rows)
    for position, (reference, row) in enumerate(zip(references, rows)):
        if position in positions:
            selected[reference] = row
        else:
            selected.pop(reference, None)
    if previous != set(selected):
        st.session_state.pop("results-pending-remove-and-purge", None)
        st.session_state.pop("results-pending-stop", None)
    return list(selected.values())
