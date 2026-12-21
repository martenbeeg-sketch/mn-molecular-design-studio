"""Project-first research browsing and explicit cleanup review."""

from collections import Counter
import json
import math
import sqlite3
import time

import streamlit as st

from mn_molecular_design_studio.cluster.ui import display_tool_label
from mn_molecular_design_studio.projects import cleanup_plan, project_inventory
from mn_molecular_design_studio.run_listing_ui import status_group


def _job_state(job):
    state = str(job.get("status") or "").casefold().replace(" ", "_")
    group = status_group(state)
    if group != "Active":
        return group
    if state in {"paused", "holding"}:
        return "Paused"
    if state in {"cancelling", "cancel_requested"}:
        return "Cancelling"
    if state in {"submitted", "queued", "pending", "scheduled", "waiting", "waiting_for_workstation"}:
        return "Waiting"
    return "Running"


def _run_state(run):
    # The shared run grouping calls every non-terminal state "running".
    if run["status"] != "running":
        return run["status"].capitalize()
    states = {_job_state(job) for job in run["jobs"]}
    return next((state for state in ("Running", "Cancelling", "Waiting", "Paused", "Other", "Needs attention")
                 if state in states), "Other")


def _activity_summary(activity):
    counts = Counter(map(_job_state, activity["jobs"]))
    metrics = (("Runs", len(activity["logical_runs"])), ("Jobs", len(activity["jobs"])),
               ("Completed", counts["Completed"]), ("Needs attention", counts["Needs attention"]))
    for column, (label, value) in zip(st.columns(len(metrics)), metrics):
        column.metric(label, value)
    extra = [f"{counts[state]:,} {state.lower()}" for state in
             ("Running", "Waiting", "Paused", "Cancelling", "Cancelled", "Other") if counts[state]]
    if extra:
        st.caption(" · ".join(extra))
    if history := activity["history"]:
        details = " · ".join(f"{count:,} {kind.lower()}" for kind, count in sorted(history.items()))
        st.caption(f"Excluded from current jobs — {details}. Included in cleanup review.")
    st.caption("A run can contain several jobs. Completion and attention counts refer to individual jobs.")


def _dataset_link(group, project_id):
    if group["project_id"] == project_id:
        return "Project dataset"
    reasons = []
    if project_id in group["project_references"]:
        reasons.append("Reference")
    if project_id in group["shared_projects"]:
        reasons.append("Shared with project")
    if project_id in group["source_projects"]:
        reasons.append("Source of results")
    return " · ".join(reasons)


def _linked_datasets(groups, project_id):
    if not groups:
        return
    with st.expander(f"Linked datasets · {len(groups):,}"):
        st.caption("A project reference helps you find a dataset. It leaves sharing and ownership unchanged.")
        st.dataframe([{"Dataset": group["display_label"], "Members": group["molecule_count"],
                       "Access": group["visibility"].title(), "Connection": _dataset_link(group, project_id)}
                      for group in groups], hide_index=True, use_container_width=True)


def render_projects(user, projects, *, load_inventory, on_create, on_results, on_database,
                    read_only=False, physical_purge=True, on_archive=None, coordinator=None, on_cancel=None, on_rename=None,
                    on_datasets=None, preset_selector=None):
    title, create, refresh = st.columns([0.50, 0.28, 0.22], vertical_alignment="center")
    title.title("Projects")
    from mn_molecular_design_studio.entity_properties_ui import render_notice
    render_notice()
    if create.button("New project", icon=":material/add:", key="projects-new", disabled=read_only):
        on_create()
    reload_requested = refresh.button("Refresh", icon=":material/refresh:", key="projects-refresh")
    st.caption("Choose a project to continue work, check runs, or open linked data.")
    from mn_molecular_design_studio.project_lifecycle_ui import render_pending
    render_pending(user, coordinator, read_only=read_only)
    viewer = str(user.get("id") or "")
    if st.session_state.get("projects-viewer") != viewer:
        for key in ("projects-search", "projects-selected", "projects-show-archived", "projects-order"):
            st.session_state.pop(key, None)
        st.session_state["projects-viewer"] = viewer
    if focus := st.session_state.pop("projects-focus", None):
        st.session_state["projects-search"] = ""
        st.session_state["projects-selected"] = focus
    if name := st.session_state.pop("projects-last-created", None):
        st.success("Project created: " + name)
    if notice := st.session_state.pop("projects-cancel-notice", None):
        st.success(notice)
    if preset_selector:
        archive_col, picker, level_col = st.columns([1.15, 1.35, 1.05], vertical_alignment="bottom")
        with picker:
            preset_selector(level_column=level_col)
    else:
        archive_col = st
    show_archived = archive_col.toggle("Show archived projects", key="projects-show-archived", persist_state="session")
    projects = [project for project in projects if not project.get("deleted_at")]
    if not projects:
        st.info("No accessible projects. Create a project to group your research.")
        return
    scope = (str(user.get("id") or ""), user.get("role"), tuple(sorted(str(row["id"]) for row in projects)))
    snapshot = st.session_state.get("projects-inventory")
    if reload_requested or not snapshot or snapshot["scope"] != scope or time.monotonic() - snapshot["loaded_at"] > 60:
        try:
            data = load_inventory()
        except (OSError, ValueError, RuntimeError, sqlite3.Error) as exc:
            st.error(f"Could not load project data: {exc}. No cleanup is available until the inventory can be checked.")
            return
        snapshot = {"scope": scope, "loaded_at": time.monotonic(), "data": data}
        st.session_state["projects-inventory"] = snapshot
    data = snapshot["data"]
    if data.get("stale"):
        st.warning("Workstation catalog is offline or incomplete. Counts are a last-known snapshot, not a complete deletion scope.")
    try:
        items = project_inventory(projects, data.get("jobs", []), data.get("collections", []))
    except ValueError as exc:
        st.error(f"Project run relationships need review: {exc}. No cleanup scope has been inferred.")
        return
    search, order_column = st.columns([0.68, 0.32])
    with search:
        query = st.text_input("Find a project", placeholder="Name or research question…", key="projects-search", persist_state="session").strip().casefold()
    order = order_column.selectbox("Order", ["Recent activity", "Name", "Most runs"], key="projects-order", persist_state="session")
    visible = [item for item in items.values() if (show_archived or not item["project"].get("archived_at")) and (not query or query in (
        str(item["project"].get("name") or "") + " " + str(item["project"].get("description") or "")
        + " " + " ".join(item["project"].get("name_aliases") or [])
    ).casefold())]
    visible.sort(key=lambda item: (str(item["project"]["name"]).casefold(), str(item["project"]["id"])))
    if order == "Recent activity":
        visible.sort(key=lambda item: item["activity"]["updated_at"], reverse=True)
    elif order == "Most runs":
        visible.sort(key=lambda item: len(item["activity"]["logical_runs"]), reverse=True)
    if not visible:
        st.info("No matching projects.")
        return
    options = [str(item["project"]["id"]) for item in visible]
    if st.session_state.get("projects-selected") not in options:
        st.session_state["projects-selected"] = options[0]

    def project_label(value):
        count = len(items[value]["activity"]["logical_runs"])
        return f"{items[value]['project']['name']} · {count:,} {'run' if count == 1 else 'runs'}"

    selected = st.selectbox("Choose a project", options, key="projects-selected", persist_state="session",
                            format_func=project_label)
    item = items[selected]
    project = item["project"]
    with st.container(border=True):
        st.subheader(project["name"])
        from mn_molecular_design_studio.entity_names_ui import render_project_rename
        with st.container(horizontal=True):
            render_project_rename(user, project, on_rename, read_only=read_only)
            if preset_selector:
                from .navigation import open_project_pipelines, open_tools
                from .project_lifecycle import project_writable

                if st.button("Browse tools", icon=":material/apps:", key="projects-browse-tools",
                             disabled=not project_writable(project)):
                    open_tools(st.session_state)
                    st.session_state["tools-project"] = (viewer, selected)
                    st.rerun()
                if st.button("Pipelines", icon=":material/account_tree:", key="projects-pipelines"):
                    open_project_pipelines(st.session_state, selected, st.query_params)
                    st.rerun()
        st.write(project.get("description") or "No research description yet.")
        if (project.get("library_admission_review") or {}).get("status") == "pending":
            st.info("Legacy results stay in My results pending admission review. Completion and computed analyses do not mean a design passed. Input targets and reference molecules are separate from admitted results.")
        activity = item["activity"]
        _activity_summary(activity)
        linked = None
        if on_datasets:
            from .datasets_ui import project_datasets
            try:
                linked = project_datasets(user, selected, projects)
            except (OSError, ValueError, RuntimeError, sqlite3.Error):
                st.warning("Linked datasets could not be counted. Open Datasets to check the library.")
        results, database, datasets = st.columns(3)
        if results.button("My Results", icon=":material/query_stats:", key="projects-results", use_container_width=True):
            on_results(selected)
        if database.button("Data Browser", icon=":material/storage:", key="projects-database", use_container_width=True):
            on_database(selected)
        dataset_label = "Datasets" if linked is None else f"Datasets · {len(linked):,}"
        if datasets.button(dataset_label, icon=":material/library_books:", key="projects-datasets",
                           disabled=on_datasets is None, use_container_width=True):
            on_datasets(selected)
        overview, cleanup = st.tabs(["Runs & data", "Cleanup review"])
        with overview:
            _linked_datasets(linked, selected)
            if activity["jobs"]:
                tools = sorted({display_tool_label(row) for row in activity["jobs"]})
                st.caption("Tools: " + ", ".join(tools))
            if runs := activity["logical_runs"]:
                page_count = math.ceil(len(runs) / 25)
                page_key = "projects-runs-page-" + selected
                if st.session_state.get(page_key, 1) > page_count:
                    st.session_state[page_key] = page_count
                run_page = int(st.number_input("Runs page", min_value=1, max_value=page_count, step=1,
                                              key=page_key, persist_state="session")) if page_count > 1 else 1
                st.caption(f"{len(runs):,} runs · page {run_page} of {page_count}. Open project results for files and individual tool executions.")
                st.dataframe([{"Run": row["name"], "Status": _run_state(row), "Jobs": row["job_count"],
                               "Workstations": ", ".join(sorted({str(job.get("node_name") or job.get("node_id") or "Not recorded") for job in row["jobs"]})),
                               "Updated": row["updated_at"]} for row in runs[(run_page - 1) * 25:run_page * 25]],
                             hide_index=True, height=330, use_container_width=True)
                with st.expander("Linked executions & cancellation"):
                    render_execution_dependencies(runs, selected, on_cancel=on_cancel, read_only=read_only)
            else:
                st.info("No current runs are visible for this project.")
            st.caption("Use Datasets for reusable inputs and Data Browser for saved results and analyses.")
        with cleanup:
            st.markdown("#### Review first — nothing is deleted without confirmation")
            st.write(f"Includes hidden and historical jobs. {len(item['finished']):,} finished jobs to review · "
                     f"{len(item['blocked']):,} active or unresolved jobs blocked.")
            with st.expander("Technical inventory & existing Results controls"):
                st.caption("This inventory may be cached. Confirmed project actions always obtain a fresh, authoritative review. Counts include hidden executions.")
                if item["protected"]:
                    st.caption("Protected project collections")
                    st.dataframe([{"Collection": row["name"], "Records": row.get("molecule_count", 0)}
                                  for row in item["protected"]], hide_index=True, use_container_width=True)
                st.download_button("Download cleanup review", json.dumps(cleanup_plan(item, catalog_stale=bool(data.get('stale'))), indent=2),
                                   file_name="project-cleanup-review.json", mime="application/json", key="projects-cleanup-download")
                if st.button("Review and select runs in My results", key="projects-cleanup-results"):
                    on_results(selected)
            if read_only:
                st.info("Development review copy: cleanup execution, project deletion and job submission are disabled. Your real data is unchanged.")
            from mn_molecular_design_studio.project_lifecycle_ui import render_actions
            render_actions(user, item, coordinator=coordinator, on_archive=on_archive, read_only=read_only)


def render_execution_dependencies(runs, project_id, *, on_cancel=None, read_only=False):
    from mn_molecular_design_studio.job_dependencies import TERMINAL, identity, parents
    by_id = {run["id"]: run for run in runs}
    key = "projects-inspect-run-" + project_id
    if st.session_state.get(key) not in by_id:
        st.session_state[key] = runs[0]["id"]
    selected = st.selectbox("Inspect a connected run", list(by_id), key=key,
                            format_func=lambda value: by_id[value]["name"] + f" · {by_id[value]['job_count']} jobs")
    run = by_id[selected]
    edges = parents(run["jobs"])
    labels = {identity(row): str(row.get("campaign_name") or row.get("run_id")) for row in run["jobs"]}
    st.caption("Recorded source/parent links connect these executions. Cancelling a job stops its downstream branch, not its upstream source or unrelated branches. Completed results are kept.")
    st.dataframe([{"Job": labels[identity(row)], "Tool": display_tool_label(row), "Status": row.get("status"),
                   "Depends on": ", ".join(labels.get(source, source) for source in sorted(edges[identity(row)])) or "—",
                   "Workstation": row.get("node_name") or row.get("node_id") or "Not recorded"} for row in run["jobs"]],
                 hide_index=True, use_container_width=True)
    active = {identity(row): row for row in run["jobs"] if str(row.get("status") or "").lower() not in TERMINAL}
    if not active:
        st.caption("All recorded executions are finished. Cancellation does not remove saved results or SQL data.")
        return
    target_key = "projects-cancel-execution-" + selected
    if st.session_state.get(target_key) not in active:
        st.session_state[target_key] = next(iter(active))
    target = st.selectbox("Job to cancel", list(active), key=target_key,
                          format_func=lambda value: labels[value] + " · " + str(active[value].get("status")))
    st.caption("Remote cancellations remain requested until the owning workstation confirms. Offline machines cannot be stopped immediately.")
    if st.button("Cancel selected job + downstream", key="projects-cancel-" + selected, disabled=read_only or on_cancel is None):
        try:
            result = on_cancel(active[target])
            st.session_state["projects-cancel-notice"] = f"Cancellation requested, including {result.get('downstream_count', 0)} recorded downstream jobs. Completed results are preserved."
            st.session_state.pop("projects-inventory", None)
            st.rerun()
        except (OSError, ValueError, RuntimeError, sqlite3.Error, LookupError) as exc:
            st.error(str(exc))
