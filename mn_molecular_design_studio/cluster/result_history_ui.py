"""Browse catalog history separately from runnable or removable Results."""
from __future__ import annotations

from collections import Counter

import streamlit as st

from mn_molecular_design_studio.database_actions_ui import read_only_workspace
from . import config, result_history as history, transport


def choose_records(rows, show_removed):
    groups = [(row, history.category(row)) for row in rows]
    counts = Counter(kind for row, kind in groups if show_removed or not row.get("hidden"))
    selected = "Current"
    if any(kind != "Current" for kind in counts):
        kinds = ["Current", "Migrated", "Retired", "Test", "Unavailable"]
        if counts["Unconfirmed"]:
            kinds.append("Unconfirmed")
        elif st.session_state.get("cluster-results-records") == "Unconfirmed":
            st.session_state["cluster-results-records"] = "Current"
        selected = st.segmented_control(
            "Job records", kinds,
            format_func=lambda kind: f"{kind} · {counts[kind]}",
            default="Current", required=True, key="cluster-results-records", persist_state="session",
            help="Counts are individual jobs before filters. Current runs may group multiple jobs.",
        )
    return selected, [row for row, kind in groups if kind == selected]


def _edit_label(row, kind, key, save_label):
    with st.popover("Change label", key="classify-" + key):
        st.caption("This change syncs across workstations for everyone with access to this job. "
                   "Files and job status stay unchanged.")
        for label in ("Retired", "Test", "Unavailable"):
            if label == kind:
                continue
            title = "Clear label" if label == "Unavailable" else "Mark as " + label.lower()
            if st.button(title, key=f"history-{label}-{key}"):
                try:
                    save_label(row, label, kind)
                except (OSError, ValueError, transport.ClusterUnavailable):
                    st.error("Could not confirm the change. Refresh Results to check the latest label.")
                    return
                st.session_state["cluster-results-force-refresh"] = True
                st.session_state["cluster-results-flash"] = (
                    "Cleared the shared label." if label == "Unavailable" else f"Shared label saved as {label}."
                )
                st.rerun(scope="app")


def render_records(kind, rows, project_names, lookup, user, stale, open_job, save_label):
    explanations = {
        "Migrated": "Studio keeps these files in its own workdir. Each replacement job can contain multiple original runs.",
        "Retired": "An administrator marked these missing runs as intentionally retired.",
        "Test": "These records are verified test runs or were labelled as tests by an administrator.",
        "Unavailable": "The owning workstation could not find the original job folder. The reason is unconfirmed.",
        "Unconfirmed": "The last status is at least a day old and the workstation reported an empty scheduler. "
                       "No final outcome was recorded. Refresh to check again.",
    }
    st.caption(explanations[kind])
    if not rows:
        st.info("No jobs match this category and the current filters.")
        return
    if kind == "Migrated":
        prerequisites = sum(row.get("migration_target") == "prerequisite" for row in rows)
        available = {row["migration_target"] for row in rows if history.replacement(row, lookup)}
        st.caption(f"Replicates **{len(rows) - prerequisites}** · Available replacement jobs **{len(available)}** · "
                   f"Retained prerequisites **{prerequisites}**")
    page_size = 10
    pages = (len(rows) + page_size - 1) // page_size
    page_key = "cluster-results-history-page"
    if st.session_state.get(page_key, 1) > pages:
        st.session_state[page_key] = 1
    page = 1
    if pages > 1:
        page = st.number_input("History page", min_value=1, max_value=pages, step=1, key=page_key, width=160)
    start = (page - 1) * page_size
    st.caption(f"{start + 1}–{min(start + page_size, len(rows))} of {len(rows)} jobs")
    can_label = user.get("role") == "admin" and not stale and not read_only_workspace()
    for row in rows[start:start + page_size]:
        key = history.identity(row)
        name = row.get("campaign_name") or row.get("pipeline_name") or row.get("tool") or "Job"
        project = project_names.get(row.get("project_id"), "No project")
        workstation = config.display_name(row.get("node_name"))
        date = str(row.get("created_at") or "")[:10]
        with st.container(border=True):
            info, action = st.columns([3, 1], vertical_alignment="center")
            info.text(config.display_text(name))
            info.caption(f"{project} · {workstation} · {date} · {str(row.get('status')).title()}")
            info.text(f"{row.get('task_group')}/{row.get('run_id')}")
            if kind == "Unconfirmed":
                if row.get("data_state") == "not_found":
                    info.caption("Original folder unavailable")
                elif not stale and row.get("availability") == "online" and row.get("data_state") == "present":
                    if action.button("Open record", key="unconfirmed-" + key):
                        open_job(row)
                else:
                    info.caption("Refresh when the owning workstation is online.")
            elif kind == "Migrated":
                if row.get("migration_target") == "prerequisite":
                    info.caption("Retained prerequisite in Studio’s workdir. No standalone replacement.")
                elif not stale and (target := history.replacement(row, lookup)):
                    name = config.display_text(target.get("campaign_name"))
                    destination = f"{name} ({target['run_id']})" if name else target["run_id"]
                    info.caption("Stored as a replicate in " + destination)
                    if action.button("Open replacement", key="replacement-" + key):
                        open_job(row, target)
                else:
                    info.caption("The replacement is unavailable in this view. Refresh when the workstation is online.")
            elif kind == "Test" and history.category(row, {}) == "Test":
                info.caption("Verified temporary test run")
            elif can_label and row.get("cluster_job_id"):
                with action:
                    _edit_label(row, kind, key, save_label)
