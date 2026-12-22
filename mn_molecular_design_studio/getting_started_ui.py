"""Guidance embedded in Projects and the sections it opens."""
from __future__ import annotations

import sqlite3

import streamlit as st

from . import getting_started as guide, navigation, project_context

_ERRORS = (ValueError, PermissionError, OSError, sqlite3.Error, RuntimeError)
_TASKS = (
    ("Import my data", "Structures, sequences or compounds", "upload", "Datasets"),
    ("Run a calculation", "Find a tool for your inputs", "apps", "All tools"),
    ("Build a pipeline", "Connect steps or start from a template", "account_tree", "Pipelines"),
    ("Explore results", "Inspect runs and choose what to keep", "query_stats", "My runs"),
)


def _start(page, user, pid, *, example=False):
    state = st.session_state
    state["project-origin"] = (user["id"], pid, "directory")
    if page == "Datasets":
        navigation.request_dataset_import(state, project_id=pid)
        if example:
            state.update({"molecular-import-source": "Paste data",
                          "molecular-import-paste": "CCO ethanol\nCO methanol",
                          "molecular-import-group-name": "Practice compounds",
                          "molecular-import-example": True})
    elif page == "All tools":
        navigation.open_tools(state)
        if pid:
            state["tools-project"] = (user["id"], pid)
    elif page == "Pipelines":
        navigation.open_project_pipelines(state, pid, st.query_params)
    else:
        navigation.open_project_results(state, pid)
    st.rerun()


def _toggle(user, hide):
    try:
        guide.set_hidden(user, hide)
    except OSError:
        st.warning("Could not save your welcome preference on this workstation.")
    else:
        st.rerun()


def welcome(user, projects, *, read_only):
    if read_only:
        return
    pid = project_context.current(st.session_state)
    if guide.hidden(user):
        if st.button("Getting started", icon=":material/explore:", type="tertiary", key="welcome-restore"):
            _toggle(user, False)
        return
    st.html("""<style>
    .st-key-welcome {background:linear-gradient(112deg,rgba(52,137,104,.09),rgba(78,141,174,.035))}
    .st-key-welcome [class*="st-key-start-"] button {justify-content:flex-start;text-align:left;
      padding:.65rem .85rem;height:100%;border-radius:.7rem}
    .st-key-welcome [class*="st-key-start-"] button p {text-align:left;font-size:.90rem;line-height:1.55}
    .st-key-welcome [class*="st-key-start-"] button strong {font-size:1rem}
    </style>""")
    with st.container(border=True, key="welcome"):
        with st.container(horizontal=True, vertical_alignment="center"):
            st.subheader("Welcome to Molecular Design Studio", anchor=False)
            if st.button("Hide welcome", key="welcome-hide", icon=":material/close:", type="tertiary",
                         help="Keep this hidden for your account on this workstation. Reopen with Getting started."):
                _toggle(user, True)
        if not projects:
            st.write("Explore the tools or import personal data now. Create a project or ask your instructor "
                     "to add you to one before submitting a run.")
        elif pid:
            st.caption("Start in your current project. You can switch projects in the sidebar.")
        else:
            st.caption("Pick a project in the sidebar or choose one when you set up a calculation.")
        for index, (label, hint, icon, page) in enumerate(_TASKS):
            if index % 2 == 0:
                columns = st.columns(2, gap="small")
            if columns[index % 2].button(f"**{label}**  \n{hint}", icon=f":material/{icon}:",
                                         key="start-" + str(index), width="stretch"):
                _start(page, user, pid)
        with st.expander("Try a guided example", icon=":material/school:"):
            st.write("Practice importing two sample compounds. Review the names and structures, then choose "
                     "whether to save them as a personal dataset. No calculation starts.")
            if st.button("Preview example data", key="welcome-example"):
                _start("Datasets", user, pid, example=True)
            st.caption("After saving, select the two compounds in Datasets to see compatible tools and pipeline inputs.")
        st.caption("My Results keeps your runs. Save selected outputs to Data Browser to compare experiments "
                   "or make a shortlist for later.")


def _library(user):
    from . import datasets_ui

    database = datasets_ui._library_database()
    groups, restored = datasets_ui._library_groups(database, user) if database.path.is_file() else ([], {})
    return database, groups, restored


def exercise_card(user, projects, *, directory):
    choices = {p["id"]: p for p in projects if guide.exercise(p)}
    if not choices:
        return
    with st.container(border=True, key="starting-exercise"):
        st.badge("Starting exercise", icon=":material/school:", color="blue")
        pid = project_context.current(st.session_state)
        if len(choices) > 1:
            pid = st.selectbox("Choose an exercise", list(choices), key="course-choice",
                index=list(choices).index(pid) if pid in choices else 0,
                format_func=lambda key: choices[key]["name"] + " · " + guide.exercise(choices[key])["title"])
        else:
            pid = next(iter(choices))
        item = guide.exercise(choices[pid])
        st.text(item["title"])
        if directory:
            st.caption(choices[pid]["name"])
        if item.get("instructions"):
            st.text(item["instructions"])
        gid = item.get("dataset_id")
        if gid:
            try:
                _, groups, restored = _library(user)
                gid = restored.get(gid, gid)
                group = guide.teaching_groups(groups, pid).get(gid)
            except _ERRORS:
                group = None
            if group:
                st.caption(f"{group['name']} · {group['molecule_count']:,} records · Shared dataset")
                if st.button("Open exercise dataset", key="course-data", type="primary"):
                    project_context.request(st.session_state, pid)
                    navigation.open_project_datasets(st.session_state, pid, group_id=gid)
                    st.session_state["project-origin"] = (user["id"], pid, "directory") if directory else (user["id"], pid)
                    st.session_state["exercise-open"] = (user["id"], pid, gid, item)
                    st.rerun()
            else:
                st.info("The exercise dataset is unavailable here. Ask your instructor to check sharing.")
        if directory and st.button("Open starting project", key="course-project", icon=":material/folder_open:"):
            st.session_state["projects-focus"] = pid
            st.rerun()


def exercise_hint(user, projects, group):
    if not group:
        return
    opened = st.session_state.get("exercise-open")
    if not opened or opened[0] != user["id"] or group["id"] != opened[2]:
        return
    project = next((p for p in projects if p["id"] == opened[1]), None)
    item = guide.exercise(project) if project else None
    if not item or item != opened[3] or not guide.teaching_groups([group], opened[1]):
        return
    with st.expander("Exercise · " + item["title"], expanded=True):
        if item.get("instructions"):
            st.text(item["instructions"])
        st.caption("Select the records you need, then open the selection to choose a destination. The shared dataset stays unchanged.")
        if st.button("Close guide", key="course-end", type="tertiary"):
            st.session_state.pop("exercise-open", None)
            st.rerun()


def editor(user, project):
    if not guide.can_teach(user):
        return
    with st.expander("Starting exercise", icon=":material/school:", on_change="rerun",
                     key="exercise-editor") as panel:
        if not panel.open:
            return
        try:
            database, groups, restored = _library(user)
        except _ERRORS:
            st.warning("Dataset access could not be checked. Try again after refreshing.")
            return
        pid = project["id"]
        previous = guide.exercise(project)
        before = previous or {}
        datasets = guide.teaching_groups(groups, pid)
        options = {"": "Project only", **{gid: f"{g['name']} · {g['molecule_count']:,} records · {gid[:6]}"
                                            for gid, g in datasets.items()}}
        saved = before.get("dataset_id", "")
        selected = restored.get(saved, saved)
        if selected and selected not in options:
            options[selected] = "Unavailable dataset · choose another"
        st.caption("Members see this starting point in Projects. Publish a project alone or attach a dataset "
                   "already shared with this project or the lab. Access rights stay unchanged.")
        with st.form("exercise-" + pid + "-" + str(project.get("updated_at", ""))):
            title = st.text_input("Exercise title", value=before.get("title", ""), max_chars=90)
            instructions = st.text_area("Instructions", value=before.get("instructions", ""), max_chars=750)
            gid = st.selectbox("Teaching dataset", list(options), index=list(options).index(selected),
                               format_func=options.get)
            save = st.form_submit_button("Publish exercise" if not previous else "Update exercise", type="primary")
            remove = previous and st.form_submit_button("Remove exercise")
        if save or remove:
            try:
                guide.publish(user, pid, None if remove else title, instructions, gid, previous=previous, database=database)
            except _ERRORS as exc:
                st.error(str(exc))
            else:
                st.session_state["exercise-notice"] = "Exercise removed." if remove else "Exercise published to project members."
                st.rerun()


def empty_results():
    st.info("No jobs yet. Choose a tool for one calculation or a pipeline for several connected steps.")
    if st.button("Browse tools", icon=":material/apps:", key="empty-results-tools"):
        navigation.open_tools(st.session_state)
        st.rerun(scope="app")


def empty_browser():
    st.info("No saved data here yet. Open a run in My Results and save selected outputs to compare them here.")
    if st.button("Open My Results", key="empty-browser-results", icon=":material/query_stats:"):
        st.session_state["page"] = "My runs"
        st.rerun()
