"""Explicit project lifecycle actions; no mutation occurs on ordinary rendering."""

import json
import sqlite3

import streamlit as st

from mn_molecular_design_studio.projects import TERMINAL_STATUSES


def render_pending(user, coordinator, *, read_only=False):
    if coordinator is None or read_only or user.get("role") != "admin" or user.get("disabled"):
        return
    try:
        pending = coordinator.pending(user)
    except (OSError, ValueError, KeyError, TypeError, sqlite3.Error):
        st.warning("The cleanup log could not be read. Check the coordinator before continuing cleanup.")
        return
    if not pending:
        return
    with st.expander("Cleanup operations needing attention", expanded=True):
        for operation in pending:
            st.write(operation["project_name"] + " · " + operation["status"])
            if operation.get("error"):
                st.caption(operation["error"])
            mode = "Whole project deletion" if operation["mode"] == "delete" else "Selected data cleanup"
            st.caption(f"{mode} · {len(operation['plans'])} workstations · previously reviewed scope")
            for node_id in operation["plans"]:
                stage = operation["nodes"].get(node_id, {})
                status = next((label for key, label in (("finish", "Complete"), ("execute", "Data removed"),
                                                       ("begin", "Prepared")) if key in stage), "Waiting")
                st.text(f"{node_id} · {status}")
            confirm = st.checkbox("Resume the previously confirmed operation for " + operation["project_name"],
                                  key="projects-resume-review-" + operation["id"])
            if st.button("Continue confirmed cleanup · " + operation["project_name"],
                         key="projects-resume-" + operation["id"], disabled=not confirm or not operation.get("confirmed_at")):
                try:
                    with st.spinner("Resuming the recorded scope; completed workstation steps are not repeated…"):
                        coordinator.resume(user, operation["id"], confirmation=operation["project_name"], backup_acknowledged=True)
                    st.session_state.pop("project-local-storage", None)
                    st.session_state.pop("projects-cleanup-operation-" + operation["project_id"], None)
                    st.session_state.pop("projects-inventory", None)
                    st.rerun()
                except (OSError, ValueError, RuntimeError, sqlite3.Error) as exc:
                    st.error(str(exc))


def render_actions(user, item, *, coordinator=None, on_archive=None, read_only=False):
    render_archive(user, item["project"], on_archive=on_archive, read_only=read_only)
    render_cleanup(user, item, coordinator=coordinator, read_only=read_only)


def render_archive(user, project, *, on_archive=None, read_only=False):
    from .project_lifecycle import BUSY

    project_id = str(project["id"])
    busy = (project.get("lifecycle") or {}).get("status") in BUSY
    archived = bool(project.get("archived_at"))
    permitted = user.get("role") == "admin" or project.get("created_by") == user.get("id")
    st.subheader("Archived project" if archived else "Archive project", anchor=False)
    st.caption("Restore to use this project for new work. Existing results and datasets are preserved."
               if archived else "Hide this project from active projects and new-job menus. Results and datasets stay available. "
               "Find it again using the Archived filter in All projects.")
    if st.button("Restore archived project" if archived else "Archive project", key="projects-archive-" + project_id,
                 disabled=read_only or busy or not permitted or on_archive is None):
        try:
            on_archive(project_id, not archived)
            st.rerun()
        except (OSError, ValueError, RuntimeError, sqlite3.Error) as exc:
            st.error(str(exc))


def render_cleanup(user, item, *, coordinator=None, read_only=False):
    from .project_lifecycle import BUSY
    from .result_workspace_ui import format_bytes

    project = item["project"]
    project_id = str(project["id"])
    busy = (project.get("lifecycle") or {}).get("status") in BUSY
    if user.get("role") != "admin" or user.get("disabled"):
        st.info("An administrator must prepare and confirm data cleanup.")
        return
    st.caption("Nothing is removed during review. Before removal, each workstation verifies its own recovery copy. "
               "Moving files into recovery storage does not free their disk space.")
    include_key = "projects-cleanup-collections-" + project_id
    action = st.radio("Cleanup action", ["Clean selected runs", "Delete whole project"],
                      horizontal=True, key="projects-cleanup-action-" + project_id, disabled=busy,
                      on_change=st.session_state.update, args=({include_key: False},))
    mode = "delete" if action == "Delete whole project" else "clean"
    from .logical_runs import reference, stable_id
    runs = {stable_id(row["id"], *(reference(job) for job in row["jobs"])): row for row in item["logical_runs"]}
    selection_key = "projects-cleanup-runs-" + project_id
    if any(value not in runs for value in st.session_state.get(selection_key, [])):
        st.session_state[selection_key] = [value for value in st.session_state[selection_key] if value in runs]
    chosen = st.multiselect("Runs to remove", list(runs),
        format_func=lambda value: " · ".join([runs[value]["name"], runs[value]["root"].get("job_code") or value[-8:],
                                             runs[value]["updated_at"] or "date not recorded", f"{runs[value]['job_count']} jobs"]),
        key=selection_key, disabled=mode == "delete" or busy)
    references = sorted({str(row.get("node_id") or "") + ":" + str(row.get("task_group") or "") + "/" + str(row.get("run_id") or "")
                         for value in chosen for row in runs[value]["jobs"]})
    include = st.checkbox("Also remove this project's imported and explicitly saved collections",
                          key=include_key, disabled=busy)
    if include:
        st.warning("This includes imported and saved collections across the whole project, even for a partial run selection.")
    if mode == "delete":
        st.warning("Whole-project deletion includes every execution and downstream analysis assigned to this project. Shared dependencies, active jobs and excluded saved/imported collections block deletion. The project is hidden only after every workstation confirms completion.")
    elif chosen and any(str(row.get("status") or "").casefold() not in TERMINAL_STATUSES for value in chosen for row in runs[value]["jobs"]):
        st.warning("The selection includes active or unresolved jobs. They will block cleanup.")
    if read_only:
        st.info("This view is read-only. Cleanup is disabled.")
    operation_key = "projects-cleanup-operation-" + project_id
    request_key = (mode, tuple(references), include)
    operation = st.session_state.get(operation_key)
    if operation and (operation.get("actor_id") != str(user["id"]) or operation.get("project_id") != project_id
                      or (operation.get("status") == "review" and operation.get("request_key") != request_key)):
        st.session_state.pop(operation_key, None)
        operation = None
    disabled = read_only or coordinator is None or busy or (mode == "clean" and not references and not include)
    if st.button("Prepare cleanup review", key="projects-prepare-cleanup-" + project_id, disabled=disabled):
        try:
            with st.spinner("Checking live SQL, run folders, dependencies and every trusted workstation…"):
                operation = coordinator.prepare(user, project_id, mode=mode, selected_runs=references, include_collections=include)
            operation["request_key"] = request_key
            st.session_state[operation_key] = operation
        except (OSError, ValueError, RuntimeError, sqlite3.Error) as exc:
            st.session_state.pop(operation_key, None)
            st.error("Cleanup review could not establish a safe scope. " + str(exc))
            return
    if busy:
        st.info("An operation is already in progress. Review its workstation status above.")
        return
    if not operation:
        return
    plans = list(operation["plans"].values())
    st.markdown("#### Review before confirmation")
    size = sum(entry[2] for plan in plans for run in plan["runs"] for entry in run["tree"] if entry[1] == "file")
    st.write(f"{format_bytes(size)} in run folders · {sum(len(plan['runs']) for plan in plans)} executions · "
             f"{sum(len(group['members']) for plan in plans for group in plan['groups'])} SQL memberships · "
             f"{sum(len(plan['structures']) for plan in plans)} structures · {len(plans)} workstations")
    st.caption("These totals count recorded files, memberships and structures. Shared files can appear more than once.")
    for node_id, plan in operation["plans"].items():
        with st.expander("Workstation " + node_id):
            st.write(f"{len(plan['runs'])} run folders · {len(plan['retained'])} saved/imported collections kept.")
            if plan["runs"]:
                st.dataframe([{"Run reference": row["reference"], "Run size": format_bytes(sum(value[2] for value in row["tree"] if value[1] == "file"))}
                              for row in plan["runs"]], hide_index=True, use_container_width=True)
    st.download_button("Download reviewed deletion plan", json.dumps(operation, indent=2, default=list),
                       file_name="project-cleanup-plan.json", mime="application/json", key="projects-cleanup-plan-" + operation["id"])
    if operation["blocked"]:
        for problem in operation["blocked"]:
            st.error(problem)
        return
    if operation.get("error"):
        st.error("Cleanup needs attention. " + operation["error"])
    if operation["status"] == "completed":
        st.success("Cleanup completed on every workstation. Open Recovery to verify local files.")
        return
    if operation["status"] == "aborted":
        st.info("No data was removed. Prepare a fresh review; the previous scope changed.")
        return
    if operation["status"] != "review":
        return
    confirmation = st.text_input("Type the exact project name to confirm", key="projects-cleanup-name-" + operation["id"])
    acknowledged = st.checkbox("Create and verify a recovery backup before removal. I understand recovery files still use disk space.",
                               key="projects-cleanup-backup-" + operation["id"])
    label = "Confirm project deletion" if mode == "delete" else "Confirm data cleanup"
    if st.button(label, type="primary", key="projects-confirm-cleanup-" + operation["id"],
                 disabled=read_only or coordinator is None or confirmation != operation["project_name"] or not acknowledged):
        try:
            with st.spinner("Verifying recovery files and coordinating cleanup. Do not close the app until status returns…"):
                result = coordinator.resume(user, operation["id"], confirmation=confirmation, backup_acknowledged=acknowledged)
            st.session_state[operation_key] = result
            st.session_state.pop("project-local-storage", None)
            st.session_state.pop("projects-inventory", None)
            st.rerun()
        except (OSError, ValueError, RuntimeError, sqlite3.Error) as exc:
            st.error(str(exc))
