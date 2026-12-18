"""Browse catalog history separately from runnable or removable Results."""
from __future__ import annotations

from collections import Counter

import streamlit as st

from mn_molecular_design_studio.database_actions_ui import read_only_workspace
from . import config, result_history as history


def choose_records(rows, show_removed):
    try:
        labels = history.load_labels()
    except (OSError, ValueError):
        labels = {}
        st.warning("Could not read the local Results labels. Unresolved jobs are shown as unavailable.")
    groups = [(row, history.category(row, labels)) for row in rows]
    counts = Counter(kind for row, kind in groups if show_removed or not row.get("hidden"))
    selected = "Current"
    if any(kind != "Current" for kind in counts):
        selected = st.segmented_control(
            "Job records", ["Current", "Migrated", "Retired", "Test", "Unavailable"],
            format_func=lambda kind: f"{kind} · {counts[kind]}",
            default="Current", required=True, key="cluster-results-records", persist_state="session",
            help="Counts are individual jobs before filters. Current runs may group multiple jobs.",
        )
    return selected, [row for row, kind in groups if kind == selected]


def _edit_label(user, row, kind, key):
    with st.popover("Change label", key="classify-" + key):
        st.caption("This label applies to everyone using this Studio installation. Files and job status stay unchanged.")
        for label in ("Retired", "Test", "Unavailable"):
            if label == kind:
                continue
            title = "Clear label" if label == "Unavailable" else "Mark as " + label.lower()
            if st.button(title, key=f"history-{label}-{key}"):
                try:
                    history.set_label(user, row, label)
                except (OSError, ValueError):
                    st.error("Could not save this label. Check the local Results settings.")
                    return
                st.session_state["cluster-results-flash"] = f"Updated the Results label to {label}."
                st.rerun(scope="app")


def render_records(kind, rows, project_names, lookup, user, stale, open_replacement):
    explanations = {
        "Migrated": "Studio keeps these files in its own workdir. Each replacement job can contain multiple original runs.",
        "Retired": "An administrator marked these missing runs as intentionally retired.",
        "Test": "These records are verified test runs or were labelled as tests by an administrator.",
        "Unavailable": "The owning workstation could not find the original job folder. The reason is unconfirmed.",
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
            if kind == "Migrated":
                if row.get("migration_target") == "prerequisite":
                    info.caption("Retained prerequisite in Studio’s workdir. No standalone replacement.")
                elif not stale and (target := history.replacement(row, lookup)):
                    name = config.display_text(target.get("campaign_name"))
                    destination = f"{name} ({target['run_id']})" if name else target["run_id"]
                    info.caption("Stored as a replicate in " + destination)
                    if action.button("Open replacement", key="replacement-" + key):
                        open_replacement(row, target)
                else:
                    info.caption("The replacement is unavailable in this view. Refresh when the workstation is online.")
            elif kind == "Test" and history.category(row, {}) == "Test":
                info.caption("Verified temporary test run")
            elif can_label:
                with action:
                    _edit_label(user, row, kind, key)
