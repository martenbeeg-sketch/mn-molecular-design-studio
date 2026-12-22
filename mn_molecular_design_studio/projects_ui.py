"""Project-first research browsing and explicit cleanup review."""

from collections import Counter
import json
import math
import sqlite3
import time

import streamlit as st

from mn_molecular_design_studio import workspace_controls as controls_ui

from mn_molecular_design_studio.cluster.ui import display_tool_label
from mn_molecular_design_studio.projects import cleanup_plan, collection_inventory, project_inventory
from mn_molecular_design_studio import project_browser


def _review_attention(pid):
    st.session_state.update({
        "project-section-" + pid: "Runs",
        "projects-run-query-" + pid: "",
        "projects-job-status-" + pid: "Needs attention",
        "projects-workstation-" + pid: "",
        "projects-runs-page-" + pid: 1,
    })


def _activity_summary(activity, pid):
    counts = Counter(map(project_browser.job_state, activity["jobs"]))
    metrics = (("Runs", len(activity["logical_runs"])), ("Jobs", len(activity["jobs"])),
               ("Completed", counts["Completed"]), ("Needs attention", counts["Needs attention"]))
    with st.container(horizontal=True, key="project-metrics"):
        for label, value in metrics:
            st.metric(label, value, width="stretch",
                      help="Each run can contain several jobs." if label == "Runs" else None)
    extra = [f"{counts[state]:,} {state.lower()}" for state in
             ("Running", "Waiting", "Paused", "Cancelling", "Cancelled", "Other") if counts[state]]
    if extra or counts["Needs attention"]:
        with st.container(horizontal=True, vertical_alignment="center"):
            if counts["Needs attention"]:
                st.button("Review jobs needing attention", key="project-review-attention", type="tertiary",
                          on_click=_review_attention, args=(pid,), icon=":material/arrow_forward:")
            if extra:
                st.caption(" · ".join(extra))
    if history := activity["history"]:
        details = " · ".join(f"{count:,} {kind.lower()}" for kind, count in sorted(history.items()))
        st.caption(f"Excluded from current jobs — {details}. Included in cleanup review.")


def _linked_datasets(groups, project_id):
    if not groups:
        return
    from .project_datasets_ui import dataset_link
    with st.expander(f"Linked datasets · {len(groups):,}"):
        st.caption("A project reference helps you find a dataset. It leaves sharing and ownership unchanged.")
        st.dataframe([{"Dataset": group["display_label"], "Members": group["molecule_count"],
                       "Access": group["visibility"].title(), "Connection": dataset_link(group, project_id)}
                      for group in groups], hide_index=True, use_container_width=True)


def _catalog_status(data):
    node = data.get("local_node_name") or "This workstation"
    synced = project_browser.time_key(data.get("synchronized_at"))
    report = f"Last complete job list · {synced[:16].replace('T', ' ')} UTC" if synced else ""
    if data.get("remote_incomplete"):
        st.warning("Workstation refresh incomplete. " + (report or "No complete remote job list is available.")
                   + " Remote statuses may be outdated. Use Refresh to retry.")
    elif report:
        st.caption(f"{node} · {report}")
    elif data.get("local_node_name") and not data.get("cluster_enabled"):
        st.caption(f"{node} · Local jobs only")
    if data.get("conflict"):
        st.warning("Some workstation records disagree about job identity. Refresh before reviewing cleanup.")
    if data.get("local_incomplete") or (data.get("stale") and not (data.get("remote_incomplete") or data.get("conflict"))):
        st.warning("The job list is incomplete. Use Refresh to check the counts again.")
    if data.get("cache_write_failed"):
        st.warning("The current job list could not be saved for offline use.")


def _snapshot_items(projects, snapshot):
    """Reuse grouped executions only within one access-scoped inventory snapshot."""
    if "items" not in snapshot:
        data = snapshot["data"]
        snapshot["items"] = project_inventory(projects, data.get("jobs", []), data.get("collections", []))
        for item in snapshot["items"].values():
            project_browser.order_runs(item["activity"])
        # The grouped inventory now owns the rows. Avoid retaining the raw catalog as well.
        snapshot["data"] = {key: value for key, value in data.items() if key != "jobs"}
    # A rename, archive or change of permissions must take effect on this render.
    return {str(p["id"]): dict(snapshot["items"][str(p["id"])], project=p) for p in projects}


def render_projects(user, projects, *, load_inventory, on_create, on_results, on_database,
                    read_only=False, physical_purge=True, on_archive=None, coordinator=None, on_cancel=None, on_rename=None,
                    on_datasets=None, preset_selector=None, load_collections=None):
    from mn_molecular_design_studio.entity_properties_ui import render_notice
    from mn_molecular_design_studio.project_lifecycle_ui import render_pending

    projects = [project for project in projects if not project.get("deleted_at")]
    viewer = str(user.get("id") or "")
    if st.session_state.get("projects-viewer") != viewer:
        for key in list(st.session_state):
            if str(key).startswith(("project-section-", "project-data-", "project-version-", "project-history-",
                                    "project-manage-", "project-pipeline-query-", "projects-workstation-",
                                    "projects-run-query-", "projects-job-status-", "projects-runs-page-",
                                    "projects-inspect-run-", "project-run-job-")):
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

    with controls_ui.header("projects-header"):
        if selected:
            st.button("All projects", icon=":material/arrow_back:", key="projects-back",
                      on_click=st.session_state.pop, args=("projects-detail", None), type="tertiary")
        else:
            controls_ui.title(st, "Projects")
        with controls_ui.actions():
            compact = controls_ui.compact(user)
            reload_requested = controls_ui.refresh("projects-refresh", "project activity")
            if st.button("New project", icon=":material/add:", key="projects-new", disabled=read_only,
                         type="secondary" if selected else "primary"):
                on_create()
    render_notice()
    render_pending(user, coordinator, read_only=read_only)
    if not selected and not compact:
        from .project_storage_ui import directory
        directory(user, coordinator, read_only)
    if name := st.session_state.pop("projects-last-created", None):
        st.success("Project created: " + name)
    if notice := st.session_state.pop("projects-cancel-notice", None):
        st.success(notice)
    from . import getting_started_ui, getting_started
    if not selected:
        getting_started_ui.exercise_card(user, projects, directory=True)
        getting_started_ui.welcome(user, projects, read_only=read_only)
    if not projects:
        st.session_state.pop("projects-inventory", None)
        if read_only or getting_started.hidden(user):
            st.info("No accessible projects. Create a project or ask your instructor for access.")
        return
    scope = (str(user.get("id") or ""), user.get("role"), tuple(sorted(str(row["id"]) for row in projects)))
    snapshot = st.session_state.get("projects-inventory")
    if reload_requested:
        st.session_state.pop("project-local-storage", None)
    if reload_requested or not snapshot or snapshot["scope"] != scope or time.monotonic() - snapshot["loaded_at"] > 60:
        try:
            with st.spinner("Loading project activity…"):
                data = load_inventory()
        except (OSError, ValueError, RuntimeError, sqlite3.Error) as exc:
            st.error(f"Could not load project data: {exc}. No cleanup is available until the inventory can be checked.")
            return
        snapshot = {"scope": scope, "loaded_at": time.monotonic(), "data": data}
        st.session_state["projects-inventory"] = snapshot
    data = snapshot["data"]
    _catalog_status(data)
    try:
        items = _snapshot_items(projects, snapshot)
    except ValueError as exc:
        st.error(f"Project run relationships need review: {exc}. No cleanup scope has been inferred.")
        return

    def leave(callback):
        st.session_state["project-origin"] = (viewer, selected)
        callback(selected)

    def launch_workspace(kind, pid, *, rows=None, tile=None):
        from .navigation import open_project_pipelines, open_tools

        if selected:
            st.session_state["project-origin"] = (viewer, pid)
        if kind == "tools":
            open_tools(st.session_state)
            st.session_state["tools-project"] = (viewer, pid)
            if tile is not None:
                from .tool_browser_ui import open_tile
                open_tile(st.session_state, rows, tile)
        elif kind == "pipelines":
            open_project_pipelines(st.session_state, pid, st.query_params)
        st.rerun()

    launch = bool(preset_selector) and not read_only
    if not selected:
        if choice := project_browser.render(items, viewer, datasets=on_datasets is not None, launch=launch):
            kind, pid, job = choice
            from . import project_context
            project_context.request(st.session_state, pid)
            if kind not in ("open", "attention"):
                st.session_state["project-origin"] = (viewer, pid, "directory")
            if kind == "recent":
                from .navigation import open_project_job
                open_project_job(st.session_state, pid, job)
                st.rerun()
            elif kind in ("open", "attention"):
                if kind == "attention":
                    _review_attention(pid)
                else:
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
        from . import project_context
        pid = st.session_state["projects-selected"]
        project_context.request(st.session_state, pid)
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
        st.info("Legacy results stay in My Results pending admission review. Completion and computed analyses do not mean a design passed.")

    st.html("""<style>
        @media (max-width: 640px) {
            [data-testid="stLayoutWrapper"]:has(> .st-key-project-run-grid) {display:none}
            :is([class*="st-key-projects-inspect-run-"], [class*="st-key-project-run-job-"]) {min-width:100%}
            :is([class*="st-key-project-section-"], [class*="st-key-project-manage-"]) button {padding-inline: .33rem}
            :is([class*="st-key-project-section-"], [class*="st-key-project-manage-"]) button p {font-size: .81rem}
        }
        @media (max-width: 440px) {
            :is([class*="st-key-project-section-"], [class*="st-key-project-manage-"]),
            [role="radiogroup"]:is([aria-label="Project section"], [aria-label="Manage project"]) {
                width:100%; max-width:100%
            }
            [aria-label="Project section"][role="radiogroup"] {
                display:grid; grid-template-columns:repeat(3, 1fr); gap:4px
            }
            [role="radiogroup"]:is([aria-label="Project section"], [aria-label="Manage project"]) button {
                border-radius:6px; min-height:36px; width:100%}
            [aria-label="Manage project"][role="radiogroup"], .st-key-project-metrics {
                display:grid; grid-template-columns:repeat(2, minmax(0, 1fr))
            }
        }
    </style>""")
    section = st.segmented_control("Project section", ["Overview", "Datasets", "Pipelines", "Runs", "History", "Manage"], default="Overview",
                                   required=True, key="project-section-" + selected, persist_state="session",
                                   label_visibility="collapsed")
    if section == "Datasets":
        from . import project_datasets_ui
        project_datasets_ui.render(user, project, projects, writable=writable)
        return
    if section == "History":
        from . import project_history_ui
        project_history_ui.render(user, project, projects, activity)
        return
    if section == "Manage":
        from . import project_storage_ui, project_team_ui
        sections = ["Settings & access", "Storage & archive"]
        if user.get("role") == "admin" and not user.get("disabled"):
            sections.extend(["Recovery", "Cleanup"])
        tab = st.segmented_control("Manage project", sections, required=True, key="project-manage-" + selected,
                                   default="Storage & archive" if project.get("archived_at") else "Settings & access",
                                   label_visibility="collapsed", persist_state="session")
        if tab in ("Storage & archive", "Cleanup") and tab in sections and load_collections:
            try:
                item.update(collection_inventory([selected], load_collections())[selected])
            except (OSError, ValueError, RuntimeError, sqlite3.Error):
                st.error("Could not verify project collections. Refresh before reviewing storage or cleanup.")
                return
        if tab == "Settings & access":
            if notice := st.session_state.pop("exercise-notice", None):
                st.success(notice)
            if writable:
                getting_started_ui.editor(user, project)
            project_team_ui.render(user, project, on_rename=on_rename, read_only=read_only)
        elif tab == "Storage & archive":
            project_storage_ui.storage(user, item, coordinator, on_archive=on_archive,
                                       on_results=on_results, read_only=read_only)
        elif tab == "Recovery" and tab in sections:
            if read_only or coordinator is None:
                st.info("Recovery records are unavailable in this view.")
            else:
                project_storage_ui.recovery(user, coordinator, pid=selected)
        elif tab == "Cleanup" and tab in sections:
            _cleanup(user, item, data, coordinator, read_only)
        return
    if section == "Pipelines":
        from . import project_work_ui
        project_work_ui.pipelines(viewer, selected, writable=writable, read_only=read_only)
        return
    if section == "Runs":
        _runs(activity, viewer, selected, on_cancel, read_only)
        return

    linked = None
    if on_datasets:
        from .datasets_ui import project_datasets
        try:
            linked = project_datasets(user, selected, projects)
        except (OSError, ValueError, RuntimeError, sqlite3.Error):
            st.warning("Linked datasets could not be counted. Open Datasets to check the library.")
    getting_started_ui.exercise_card(user, [project], directory=False)
    with st.container(border=True, key="project-summary"):
        _activity_summary(activity, selected)
        with st.container(horizontal=True, vertical_alignment="center", key="project-workspaces"):
            if st.button("My Results", icon=":material/query_stats:", key="projects-results"):
                leave(on_results)
            if st.button("Data Browser", icon=":material/storage:", key="projects-database"):
                leave(on_database)
            dataset_label = "Datasets" if linked is None else f"Datasets · {len(linked):,}"
            if st.button(dataset_label, icon=":material/library_books:", key="projects-datasets", disabled=on_datasets is None):
                leave(on_datasets)
            if preset_selector:
                if writable:
                    from . import project_work_ui
                    project_work_ui.tool_picker(preset_selector, lambda rows, tile: launch_workspace(
                        "tools", selected, rows=rows, tile=tile))
                if st.button("Browse tools", icon=":material/apps:", key="projects-browse-tools", disabled=not writable):
                    launch_workspace("tools", selected)
                if st.button("Pipeline library", icon=":material/account_tree:", key="projects-pipelines", disabled=not writable):
                    launch_workspace("pipelines", selected)

    if notes := (project.get("entity_properties") or {}).get("notes"):
        with st.expander("Shared project notes"):
            st.text(notes)
    if activity["logical_runs"]:
        choice = project_browser.render({selected: item}, viewer, recent_only=True)
        if choice:
            from .navigation import open_project_job
            st.session_state["project-origin"] = (viewer, selected)
            open_project_job(st.session_state, selected, choice[2])
            st.rerun()
    elif writable and linked == []:
        st.caption("Start with a structure, a sequence or a compound collection. Your first run will appear here.")
        if st.button("Import data for this project", key="project-first-import", icon=":material/upload:"):
            from .navigation import request_dataset_import
            request_dataset_import(st.session_state, project_id=selected)
            st.session_state["project-origin"] = (viewer, selected)
            st.rerun()
    else:
        st.info("No current runs. Open Datasets to review inputs or start work in Tools or Pipelines."
                if writable else "No current runs are visible for this project.")
    _linked_datasets(linked, selected)


def _run_label(run):
    root = run["root"]
    code = root.get("job_code") or str(root.get("run_id") or run["id"])[-8:]
    return f"#{code} · {run['name']}"


def _matching_jobs(run, words, status, node):
    for job in run["jobs"]:
        if node and job.get("node_id") != node:
            continue
        if status != "All" and project_browser.job_state(job) != status:
            continue
        if words:
            fields = [_run_label(run), display_tool_label(job), *(job.get(key) for key in
                      ("campaign_name", "job_code", "run_id", "tool", "node_id", "node_name"))]
            text = " ".join(str(value) for value in fields if value).casefold()
            if not all(word in text for word in words):
                continue
        yield job


def _runs(activity, viewer, selected, on_cancel, read_only):
    from datetime import timezone
    from . import logical_runs, navigation
    from .job_dependencies import identity
    from .results_calendar_ui import _submission_time

    if not activity["logical_runs"]:
        st.info("No current runs are visible for this project.")
        return
    page_key = "projects-runs-page-" + selected
    machines = {job["node_id"]: str(job.get("node_name") or job["node_id"])
                for job in activity["jobs"] if job.get("node_id")}
    query, filters, *machine_filter = st.columns([2, 1, 1] if len(machines) > 1 else [2, 1])
    words = query.text_input("Find runs", placeholder="Run, tool, job code or workstation",
                            key="projects-run-query-" + selected, persist_state="session",
                            on_change=st.session_state.update, args=({page_key: 1},)).casefold().split()
    states = sorted({project_browser.job_state(job) for job in activity["jobs"]})
    status = filters.selectbox("Job status", ["All", *states], key="projects-job-status-" + selected,
                               persist_state="session", on_change=st.session_state.update, args=({page_key: 1},))
    node = ""
    if machine_filter:
        machine_key = "projects-workstation-" + selected
        if st.session_state.get(machine_key, "") not in ("", *machines):
            st.session_state[machine_key] = ""
        names = Counter(machines.values())

        def machine_name(key):
            if not key:
                return "All workstations"
            name = machines[key]
            return f"{name} · {key[:8]}" if names[name] > 1 else name

        node = machine_filter[0].selectbox("Workstation", ["", *sorted(machines, key=machine_name)],
                                           key=machine_key, format_func=machine_name, persist_state="session",
                                           on_change=st.session_state.update, args=({page_key: 1},))
    matches = [(run, jobs) for run in activity["logical_runs"]
               if (jobs := list(_matching_jobs(run, words, status, node)))]
    if not matches:
        st.info("No matching runs. Clear the search or change the filters.")
        return
    page_count = math.ceil(len(matches) / 25)
    if st.session_state.get(page_key, 1) > page_count:
        st.session_state[page_key] = page_count
    page = int(st.number_input("Runs page", min_value=1, max_value=page_count, step=1,
                               key=page_key, persist_state="session")) if page_count > 1 else 1
    visible = matches[(page - 1) * 25:page * 25]
    # Explicit run IDs can be reused by different owners. Resolve only within this page.
    counts = Counter(run["id"] for run, _ in visible)
    choices = {run["id"] if counts[run["id"]] == 1 else logical_runs.stable_id(run["id"], identity(run["root"])):
               (run, jobs) for run, jobs in visible}
    key = "projects-inspect-run-" + selected
    if st.session_state.get(key) not in choices:
        st.session_state[key] = next(iter(choices))
    ids = list(choices)
    table = "projects-table-" + logical_runs.stable_id(viewer, selected, ids, st.session_state[key])

    def pick():
        rows = st.session_state[table]["selection"]["rows"]
        if rows and 0 <= rows[0] < len(ids):
            st.session_state[key] = ids[rows[0]]

    filtered = bool(words or node or status != "All")
    total = sum(len(jobs) for _, jobs in matches)
    st.caption(f"{len(matches):,} {'run' if len(matches) == 1 else 'runs'} · "
               f"{total:,} {'matching ' if filtered else ''}{'job' if total == 1 else 'jobs'}")

    def updated(run):
        date = _submission_time(run["updated_at"])
        return date.astimezone(timezone.utc).strftime("%Y-%m-%d %H:%M") if date else "—"

    with st.container(key="project-run-grid"):
        st.caption("Select a row to inspect the run. Status describes the whole run.")
        st.dataframe([{"Run": _run_label(run), "Status": project_browser.run_state(run), "Jobs": run["job_count"],
                       "Workstations": project_browser.run_workstations(run),
                       "Updated (UTC)": updated(run)} for run, _ in visible],
                     hide_index=True, height=min(330, 40 + len(visible) * 36), width="stretch", on_select=pick,
                     key=table, selection_mode="single-row", selection_default={"selection": {"rows": [ids.index(st.session_state[key])]}})

    def action_key(action, job):
        return action + "-" + logical_runs.stable_id(viewer, selected, job.get("owner_id"), identity(job))

    def open_job(job):
        navigation.open_project_job(st.session_state, selected, job)
        st.session_state["project-origin"] = (viewer, selected)
        st.rerun()

    with st.container(border=True):
        with st.container(horizontal=True, vertical_alignment="bottom"):
            rid = st.selectbox("Selected run", ids, key=key, persist_state="session",
                               format_func=lambda value: _run_label(choices[value][0]))
            run, jobs = choices[rid]
            if logical_runs.is_visual_pipeline(run["root"]) or run["job_count"] == 1:
                if st.button("Open run", type="primary", key=action_key("project-open-run", run["root"]),
                             icon=":material/open_in_new:"):
                    open_job(run["root"])
        timestamp = updated(run)
        st.text(f"{_run_label(run)} · {project_browser.run_state(run)} · {project_browser.run_workstations(run)}"
                + (f" · {timestamp} UTC" if timestamp != "—" else ""))
        if run["job_count"] > 1:
            def job_label(job):
                parts = (job.get("job_code") or job.get("run_id"), display_tool_label(job),
                         project_browser.job_state(job), project_browser.workstation(job))
                return " · ".join(str(part) for part in parts if part)

            options = {identity(job): job for job in reversed(jobs)}
            job_key = "project-run-job-" + rid
            if st.session_state.get(job_key) not in options:
                st.session_state[job_key] = next(iter(options))
            with st.container(horizontal=True, vertical_alignment="bottom"):
                job_id = st.selectbox("Matching jobs" if filtered else "Jobs in this run", list(options),
                                      key=job_key, format_func=lambda value: job_label(options[value]), persist_state="session")
                if st.button("Open job", key=action_key("project-open-job", options[job_id]),
                             icon=":material/open_in_new:"):
                    open_job(options[job_id])
        with st.expander("Linked executions & cancellation"):
            render_execution_dependencies(run, on_cancel=on_cancel, read_only=read_only)


def _cleanup(user, item, data, coordinator, read_only):
    st.subheader("Review before removal", anchor=False)
    st.caption("Use Storage & archive to hide this project while keeping its work. "
               "Cleanup moves files into recovery storage and removes selected data from the active database.")
    st.write(f"Includes hidden and historical jobs. {len(item['finished']):,} finished jobs to review · "
             f"{len(item['blocked']):,} active or unresolved jobs blocked.")
    with st.expander("Inventory and protected collections"):
        st.caption("This inventory may be cached. Confirmed project actions always obtain a fresh, authoritative review. Counts include hidden executions.")
        if item["protected"]:
            st.caption("Protected project collections")
            st.dataframe([{"Collection": row["name"], "Records": row.get("molecule_count", 0)}
                          for row in item["protected"]], hide_index=True, use_container_width=True)
        st.download_button("Download cleanup review", json.dumps(cleanup_plan(item, catalog_stale=bool(data.get('stale'))), indent=2),
                           file_name="project-cleanup-review.json", mime="application/json", key="projects-cleanup-download")
    if data.get("stale"):
        st.warning("Refresh the workstation catalog before preparing a cleanup.")
        return
    from .project_lifecycle_ui import render_cleanup
    render_cleanup(user, item, coordinator=coordinator, read_only=read_only)


def render_execution_dependencies(run, *, on_cancel=None, read_only=False):
    from mn_molecular_design_studio.job_dependencies import TERMINAL, identity, parents

    selected = run["id"]
    edges = parents(run["jobs"])
    labels = {identity(row): str(row.get("campaign_name") or row.get("run_id")) for row in run["jobs"]}
    st.caption("Recorded source/parent links connect these executions. Cancelling a job stops its downstream branch, not its upstream source or unrelated branches. Completed results are kept.")
    st.dataframe([{"Job": labels[identity(row)], "Tool": display_tool_label(row), "Status": row.get("status"),
                   "Depends on": ", ".join(labels.get(source, source) for source in sorted(edges[identity(row)])) or "—",
                   "Workstation": project_browser.workstation(row)} for row in run["jobs"]],
                 hide_index=True, use_container_width=True)
    active = {identity(row): row for row in run["jobs"] if str(row.get("status") or "").lower() not in TERMINAL}
    if not active:
        st.caption("All recorded executions are finished. Cancellation does not remove saved results or data in Data Browser.")
        return
    target_key = "projects-cancel-execution-" + selected
    if st.session_state.get(target_key) not in active:
        st.session_state[target_key] = next(iter(active))
    target = st.selectbox("Job to cancel", list(active), key=target_key,
                          format_func=lambda value: labels[value] + " · " + str(active[value].get("status")))
    st.caption("Remote cancellations remain requested until the owning workstation confirms. Offline machines cannot be stopped immediately.")
    if st.button("Cancel selected job + downstream", key="projects-cancel-" + selected + "-" + target,
                 disabled=read_only or on_cancel is None):
        try:
            result = on_cancel(active[target])
            st.session_state["projects-cancel-notice"] = f"Cancellation requested, including {result.get('downstream_count', 0)} recorded downstream jobs. Completed results are preserved."
            st.session_state.pop("projects-inventory", None)
            st.rerun()
        except (OSError, ValueError, RuntimeError, sqlite3.Error, LookupError) as exc:
            st.error(str(exc))
