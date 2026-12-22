"""Project-first research browsing and explicit cleanup review."""

from collections import Counter
import json
import math
import sqlite3
import time

import streamlit as st

from mn_molecular_design_studio.cluster.ui import display_tool_label
from mn_molecular_design_studio.projects import cleanup_plan, project_inventory
from mn_molecular_design_studio import project_browser


def _activity_summary(activity):
    counts = Counter(map(project_browser.job_state, activity["jobs"]))
    metrics = (("Runs", len(activity["logical_runs"])), ("Jobs", len(activity["jobs"])),
               ("Completed", counts["Completed"]), ("Needs attention", counts["Needs attention"]))
    with st.container(horizontal=True, key="project-metrics"):
        for label, value in metrics:
            st.metric(label, value, width="stretch",
                      help="Each run can contain several jobs." if label == "Runs" else None)
    extra = [f"{counts[state]:,} {state.lower()}" for state in
             ("Running", "Waiting", "Paused", "Cancelling", "Cancelled", "Other") if counts[state]]
    if extra:
        st.caption(" · ".join(extra))
    if history := activity["history"]:
        details = " · ".join(f"{count:,} {kind.lower()}" for kind, count in sorted(history.items()))
        st.caption(f"Excluded from current jobs — {details}. Included in cleanup review.")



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
    from mn_molecular_design_studio.entity_properties_ui import render_notice
    from mn_molecular_design_studio.project_lifecycle_ui import render_pending

    projects = [project for project in projects if not project.get("deleted_at")]
    viewer = str(user.get("id") or "")
    if st.session_state.get("projects-viewer") != viewer:
        for key in list(st.session_state):
            if str(key).startswith("project-section-"):
                st.session_state.pop(key, None)
        for key in ("projects-selected", "projects-detail", "projects-browser-view", "projects-inventory"):
            st.session_state.pop(key, None)
        st.session_state["projects-viewer"] = viewer
    if focus := st.session_state.pop("projects-focus", None):
        st.session_state.pop("projects-browser-view", None)
        st.session_state["projects-detail"] = focus
        st.session_state["project-section-" + focus] = "Overview"
    selected = st.session_state.get("projects-detail")
    if selected and not any(str(p["id"]) == selected for p in projects):
        st.session_state.pop("projects-detail")
        st.session_state.pop("projects-inventory", None)
        st.warning("This project is no longer available. Choose another project.")
        selected = None

    with st.container(horizontal=True, vertical_alignment="center", key="projects-header"):
        if selected:
            st.button("All projects", icon=":material/arrow_back:", key="projects-back",
                      on_click=st.session_state.pop, args=("projects-detail", None), type="tertiary")
        else:
            st.title("Projects", anchor=False)
        with st.container(horizontal=True, horizontal_alignment="right", vertical_alignment="center", width="content"):
            reload_requested = st.button("Refresh", icon=":material/refresh:", key="projects-refresh", type="tertiary")
            if st.button("New project", icon=":material/add:", key="projects-new", disabled=read_only,
                         type="secondary" if selected else "primary"):
                on_create()
    render_notice()
    render_pending(user, coordinator, read_only=read_only)
    if name := st.session_state.pop("projects-last-created", None):
        st.success("Project created: " + name)
    if notice := st.session_state.pop("projects-cancel-notice", None):
        st.success(notice)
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

    def leave(callback):
        st.session_state["project-origin"] = (viewer, selected)
        callback(selected)

    def launch_workspace(kind, pid):
        from .navigation import open_project_pipelines, open_tools

        if selected:
            st.session_state["project-origin"] = (viewer, pid)
        if kind == "tools":
            open_tools(st.session_state)
            st.session_state["tools-project"] = (viewer, pid)
        elif kind == "pipelines":
            open_project_pipelines(st.session_state, pid, st.query_params)
        st.rerun()

    launch = bool(preset_selector) and not read_only
    if not selected:
        if choice := project_browser.render(items, viewer, datasets=on_datasets is not None, launch=launch):
            kind, pid, job = choice
            if kind == "recent":
                from .navigation import open_project_job
                open_project_job(st.session_state, pid, job)
                st.rerun()
            elif kind == "open":
                st.session_state["project-section-" + pid] = "Overview"
                st.session_state["projects-detail"] = pid
                st.rerun()
            elif kind in ("tools", "pipelines"):
                launch_workspace(kind, pid)
            else:
                {"results": on_results, "database": on_database, "datasets": on_datasets}[kind](pid)
        return

    def project_label(value):
        item = items[value]
        count = len(item["activity"]["logical_runs"])
        suffix = " · Archived" if item["project"].get("archived_at") else ""
        return f"{item['project']['name']} · {count:,} {'run' if count == 1 else 'runs'}{suffix}"

    def switch_project():
        pid = st.session_state["projects-selected"]
        st.session_state["projects-detail"] = pid
        st.session_state["project-section-" + pid] = "Overview"

    from .project_lifecycle import project_writable
    from .entity_names_ui import render_project_rename

    item = items[selected]
    project = item["project"]
    writable = not read_only and project_writable(project)
    activity = item["activity"]
    options = sorted((key for key, entry in items.items() if key == selected or not entry["project"].get("archived_at")),
                     key=lambda key: items[key]["project"]["name"].casefold())
    st.session_state["projects-selected"] = selected
    with st.container(horizontal=True, vertical_alignment="center", key="project-title"):
        st.title(project["name"], anchor=False)
        with st.popover("Switch project", icon=":material/swap_horiz:"):
            st.selectbox("Choose a project", options, key="projects-selected", format_func=project_label, on_change=switch_project)
        render_project_rename(user, project, on_rename, read_only=read_only)
    if project.get("description"):
        st.caption(project["description"])
    if project.get("archived_at"):
        st.info("Archived project. You can review existing work. Restore it in Manage to start new work.")
    elif not project_writable(project):
        st.warning("New work is paused during project cleanup.")
    if (project.get("library_admission_review") or {}).get("status") == "pending":
        st.info("Legacy results stay in My results pending admission review. Completion and computed analyses do not mean a design passed.")

    section = st.segmented_control("Project section", ["Overview", "Runs", "Manage"], default="Overview",
                                   required=True, key="project-section-" + selected, persist_state="session",
                                   label_visibility="collapsed")
    if section == "Manage":
        _management(user, item, data, coordinator, on_archive, read_only, on_results)
        return
    if section == "Runs":
        _runs(activity, selected, on_cancel, read_only)
        return

    linked = None
    if on_datasets:
        from .datasets_ui import project_datasets
        try:
            linked = project_datasets(user, selected, projects)
        except (OSError, ValueError, RuntimeError, sqlite3.Error):
            st.warning("Linked datasets could not be counted. Open Datasets to check the library.")
    with st.container(border=True, key="project-summary"):
        _activity_summary(activity)
        with st.container(horizontal=True, vertical_alignment="center", key="project-workspaces"):
            if st.button("My Results", icon=":material/query_stats:", key="projects-results"):
                leave(on_results)
            if st.button("Data Browser", icon=":material/storage:", key="projects-database"):
                leave(on_database)
            dataset_label = "Datasets" if linked is None else f"Datasets · {len(linked):,}"
            if st.button(dataset_label, icon=":material/library_books:", key="projects-datasets", disabled=on_datasets is None):
                leave(on_datasets)
            if preset_selector:
                if st.button("Browse tools", icon=":material/apps:", key="projects-browse-tools", disabled=not writable):
                    launch_workspace("tools", selected)
                if st.button("Pipelines", icon=":material/account_tree:", key="projects-pipelines", disabled=not writable):
                    launch_workspace("pipelines", selected)
                with st.popover("Tool settings", icon=":material/tune:"):
                    preset_selector()

    if activity["logical_runs"]:
        choice = project_browser.render({selected: item}, viewer, recent_only=True)
        if choice:
            from .navigation import open_project_job
            st.session_state["project-origin"] = (viewer, selected)
            open_project_job(st.session_state, selected, choice[2])
            st.rerun()
    else:
        st.info("No current runs. Open Datasets to review inputs or start work in Tools or Pipelines."
                if writable else "No current runs are visible for this project.")
    _linked_datasets(linked, selected)


def _runs(activity, selected, on_cancel, read_only):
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
        st.dataframe([{"Run": row["name"], "Status": project_browser.run_state(row), "Jobs": row["job_count"],
                       "Workstations": ", ".join(sorted({str(job.get("node_name") or job.get("node_id") or "Not recorded") for job in row["jobs"]})),
                       "Updated": row["updated_at"]} for row in runs[(run_page - 1) * 25:run_page * 25]],
                     hide_index=True, height=330, use_container_width=True)
        with st.expander("Linked executions & cancellation"):
            render_execution_dependencies(runs, selected, on_cancel=on_cancel, read_only=read_only)
    else:
        st.info("No current runs are visible for this project.")


def _management(user, item, data, coordinator, on_archive, read_only, on_results):
    selected = item["project"]["id"]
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
