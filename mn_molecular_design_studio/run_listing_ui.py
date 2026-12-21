"""Small, identity-aware controls shared by local and distributed run listings."""
from __future__ import annotations

import hashlib

import streamlit as st


def clear_filters(*, cluster=False):
    st.session_state["cluster-results-group" if cluster else "results-group"] = "All"
    if cluster:
        st.session_state.update({"cluster-results-query": "", "cluster-results-machine": "",
                                 "cluster-results-tool-filter": [],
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


ACTIVE = frozenset({
    "queued", "pending", "starting", "preparing", "running", "cancelling", "cancel_requested",
    "submitted", "scheduled", "staging", "waiting", "waiting_for_workstation", "paused", "holding",
})
QUICK_FILTERS = {
    "Active": ACTIVE,
    "Completed": {"completed", "succeeded"},
    "Needs attention": {"failed", "partial", "lost", "mixed", "error", "interrupted", "timed_out"},
    "Cancelled": {"cancelled", "canceled"},
}


def results_view(container, prefix):
    return container.segmented_control(
        "Results view", ["Overview", "Table", "Calendar"], default="Overview", required=True,
        key=prefix + "-view", label_visibility="collapsed", persist_state="session",
        help="Open a run in Overview. Use Table for bulk actions and exports, or Calendar for submission dates.",
    )


def _move_page(key, target):
    st.session_state[key] = target


def overview_pager(prefix, start, size, total):
    if total <= size:
        return
    key = prefix + "-page"
    current = start // size + int(prefix == "cluster-results")
    with st.container(horizontal=True, vertical_alignment="center", horizontal_alignment="center"):
        st.button("Previous", key=prefix + "-back", icon=":material/chevron_left:", disabled=not start,
                  on_click=_move_page, args=(key, current - 1))
        st.caption(f"{start + 1:,}–{min(start + size, total):,} of {total:,}")
        st.button("Next", key=prefix + "-forward", icon=":material/chevron_right:", disabled=start + size >= total,
                  on_click=_move_page, args=(key, current + 1))


def status_group(status):
    key = str(status or "").casefold().replace(" ", "_")
    return next((name for name, states in QUICK_FILTERS.items() if key in states), "Other")


def _choose_group(prefix, group):
    st.session_state[prefix + "-group"] = group
    st.session_state[prefix + "-status-filter"] = []


def status_filters(prefix, counts):
    """Counts describe runs before quick filtering, never just the current page."""
    totals = {"All": sum(counts.values()), **dict.fromkeys(QUICK_FILTERS, 0), "Other": 0}
    for status, count in counts.items():
        totals[status_group(status)] += count
    selected = st.session_state.get(prefix + "-group", "All")
    with st.container(horizontal=True, gap="small"):
        for group, total in totals.items():
            if not total and group not in ("All", selected):
                continue
            st.button(f"{group} · {total:,}", key=prefix + "-quick-" + group.replace(" ", "-"),
                      on_click=_choose_group, args=(prefix, group),
                      type="primary" if group == selected else "secondary")


def group_statuses(group, options):
    if group == "All":
        return []
    # An empty list means no SQL restriction. Never broaden a now-empty filter.
    return [s for s in options if status_group(s) == group] or ["__no_matching_status__"]


def listing_controls(prefix, status_options, tools, *, machines=None):
    """Keep the same search and project controls in every view."""
    from .cluster.ui import display_tool_label

    cluster = machines is not None
    status_key, tool_key = prefix + "-status-filter", prefix + "-tool-filter"
    for key, options in ((status_key, status_options), (tool_key, tools)):
        if not set(st.session_state.get(key, [])).issubset(options):
            st.session_state[key] = []
    machine_key = prefix + "-machine"
    if cluster and st.session_state.get(machine_key, "") not in machines:
        st.session_state[machine_key] = ""
    search, project, more = st.columns([0.48, 0.30, 0.22], vertical_alignment="center")
    query = search.text_input(
        "Search runs" if cluster else "Search jobs", placeholder="Search by name, tool or run ID",
        key=prefix + ("-query" if cluster else "-search"), label_visibility="collapsed",
        persist_state="session", icon=":material/search:",
    ).strip().casefold()
    number = sum(bool(st.session_state.get(k)) for k in (status_key, tool_key, machine_key))
    label = f"Filters ({number})" if number else "Filters"
    filters = more.popover(label, icon=":material/tune:", width="stretch")
    labels = {key: display_tool_label({"tool": key}) for key in tools}
    selected_tools = filters.multiselect("Tool", sorted(tools, key=lambda t: labels[t].casefold()),
                                         format_func=labels.get, key=tool_key, placeholder="All tools",
                                         persist_state="session")
    statuses = filters.multiselect(
        "Job status" if cluster else "Status", status_options, key=status_key, placeholder="All statuses",
        format_func=lambda value: value.replace("_", " "), persist_state="session",
        help="Matches individual jobs, including steps in a run." if cluster else None,
    )
    if statuses:
        st.session_state[prefix + "-group"] = "All"
    machine = ""
    if cluster:
        machine = filters.selectbox("Workstation", ["", *machines],
                                    format_func=lambda v: machines.get(v, "All workstations"),
                                    key=machine_key, persist_state="session")
    labels_sort = {"active_desc": "Active first, then newest", "finished_desc": "Finished (newest first)",
                   "name_asc": "Name (A–Z)", "status_asc": "Status (A–Z)"}
    sort_by = filters.selectbox("Sort runs", list(labels_sort), format_func=labels_sort.get,
                                key=prefix + "-sort-by-v2", persist_state="session")
    return query, project, filters, selected_tools, statuses, machine, sort_by


def active_filters(prefix, query, project, tools, statuses, workstation=""):
    from .cluster.ui import display_tool_label

    details = [display_tool_label({"tool": key}) for key in tools]
    details.extend(value.replace("_", " ") for value in statuses)
    if workstation:
        details.append(workstation)
    if query or project or details:
        with st.container(horizontal=True, vertical_alignment="center"):
            if details:
                st.text(" · ".join(details))
            st.button("Clear filters", key=prefix + "-clear-filters", on_click=clear_filters,
                      kwargs={"cluster": prefix == "cluster-results"}, type="tertiary",
                      icon=":material/close:")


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
