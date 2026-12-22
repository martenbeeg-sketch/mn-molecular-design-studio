"""Project references and navigation into the existing, permission-filtered library."""

from __future__ import annotations

import streamlit as st

from . import dataset_inventory as inventory, datasets, datasets_ui, navigation
from .database_actions_ui import ERRORS, read_only_workspace
from .dataset_preparations import STATES, release


def _change_link(database, user, pid, group, *, add):
    # An assignment is independent of sharing, ownership and result provenance.
    refs = set(datasets.project_references(group))
    refs.discard(group.get("project_id"))
    if add:
        refs.add(pid)
    else:
        refs.discard(pid)
    datasets.save_project_references(database, user, group["id"], sorted(refs),
                                     expected_revision=group["reference_revision"])


def _edit_link(database, user, pid, group, *, add):
    verb = "Link dataset" if add else "Remove reference"
    st.caption("The dataset keeps its owner, members and sharing settings. Personal data stays private.")
    if not add and (pid in group["shared_projects"] or pid in group["source_projects"]):
        st.caption("This dataset will still appear here through its sharing or source results.")
    key = f"project-reference-{pid}-{group['id']}-{group['reference_revision']}-{add}"
    if st.button(verb, key=key, type="primary" if add else "secondary"):
        try:
            _change_link(database, user, pid, group, add=add)
        except ERRORS as exc:
            st.error(str(exc))
            return
        st.session_state["project-link-notice"] = (user["id"], pid, group["name"], add)
        if add:
            st.session_state["project-linked-focus"] = group["id"]
        st.rerun()


def _open(user, pid, group, structure=None):
    navigation.open_project_datasets(st.session_state, pid, group_id=group["id"], structure=structure)
    st.session_state["project-origin"] = (user["id"], pid)
    st.rerun()


def _versions(database, user, pid, group):
    if group["source_kind"] == "results" or group["member_kinds"].keys() <= {"small_molecule"}:
        return
    entries = inventory.structure_entries(database, [group])
    if not entries:
        return
    prepared = sum(entry["prepared"] for entry in entries)
    with st.container(horizontal=True, vertical_alignment="center"):
        st.markdown("**Structure versions**")
        st.caption(f"{len(entries):,} coordinate {'file' if len(entries) == 1 else 'files'} · "
                   f"{prepared:,} with preparation history")
    if len(entries) > 1 and prepared:
        if st.checkbox("Only prepared versions", key="project-only-prepared-" + group["id"]):
            entries = [entry for entry in entries if entry["prepared"]]
    options = {entry["structure_id"]: entry for entry in entries}

    def label(sid):
        entry = options[sid]
        parts = [entry["name"], entry["version"], str(entry["digest"])[:8]]
        return " · ".join(dict.fromkeys(str(part) for part in parts if part))

    with st.container(horizontal=True, vertical_alignment="center"):
        sid = st.selectbox("Choose a structure version", list(options), key="project-version-" + group["id"],
                           format_func=label, label_visibility="collapsed", persist_state="session")
        if st.button("View structure in Datasets", icon=":material/view_in_ar:", key="project-view-version"):
            _open(user, pid, group, options[sid])


def render(user, project, projects, *, writable):
    pid = project["id"]
    writable = writable and not read_only_workspace()
    try:
        database = datasets_ui._library_database()
        groups = datasets_ui._library_groups(database, user)[0] if database.path.is_file() else []
    except ERRORS as exc:
        st.error(f"Could not load the dataset library. {exc}")
        return
    labels = datasets.display_labels(groups, projects)
    linked = datasets_ui._project_groups(groups, pid)
    available = {g["id"]: g for g in groups if pid not in g["project_references"]
                 and datasets_ui._can_organise(g, user, not writable)}
    if notice := st.session_state.pop("project-link-notice", None):
        if notice[:2] == (user["id"], pid):
            st.success(("Linked " if notice[3] else "Removed reference to ") + notice[2] + ". Sharing is unchanged.")
    with st.container(horizontal=True, vertical_alignment="center"):
        st.subheader(f"Linked datasets · {len(linked):,}", anchor=False)
        if writable:
            with st.popover("Link existing", icon=":material/add_link:"):
                if available:
                    gid = st.selectbox("Choose an existing dataset", list(available), index=None,
                        format_func=lambda k: f"{labels[k]} · {available[k]['visibility'].title()} · "
                                              f"{available[k]['molecule_count']:,} "
                                              f"{'member' if available[k]['molecule_count'] == 1 else 'members'}",
                        key="project-link-choice-" + pid)
                    if gid in available:
                        _edit_link(database, user, pid, available[gid], add=True)
                else:
                    st.caption("There are no more editable datasets on this workstation to link.")
            if st.button("Import", icon=":material/upload:", key="project-import"):
                navigation.open_project_datasets(st.session_state, pid)
                navigation.request_dataset_import(st.session_state, project_id=pid)
                st.session_state["project-origin"] = (user["id"], pid)
                st.rerun()
        if st.button("Open Datasets", key="project-library", icon=":material/library_books:"):
            navigation.open_project_datasets(st.session_state, pid)
            st.session_state["project-origin"] = (user["id"], pid)
            st.rerun()
    if not linked:
        st.info("No linked datasets are visible here." + (" Link a collection or import new inputs." if writable else ""))
        return

    kind_key = "project-data-source-" + pid
    choice_key = "project-data-choice-" + pid
    if focus := st.session_state.pop("project-linked-focus", None):
        st.session_state[kind_key] = "all"
        st.session_state[choice_key] = focus
    choices = {"all": "All sources", **inventory.SOURCE_LABELS}
    source, picker = st.columns([1, 2])
    kind = source.selectbox("Source", list(choices), format_func=choices.get, key=kind_key, persist_state="session")
    visible = {g["id"]: g for g in linked if kind == "all" or g["source_kind"] == kind}
    if not visible:
        st.info("No linked datasets from this source.")
        return
    if st.session_state.get(choice_key) not in visible:
        st.session_state[choice_key] = next(iter(visible))
    selected = picker.selectbox("Find a dataset", list(visible), format_func=labels.get, key=choice_key,
                                persist_state="session")
    group = visible[selected]
    with st.container(border=True):
        with st.container(horizontal=True, vertical_alignment="center"):
            st.subheader(labels[selected], anchor=False)
            st.badge(group["visibility"].title(), color="gray")
            if status := release(group).get("state"):
                st.badge(STATES.get(status, status), color="blue")
        st.caption(" · ".join([choices[group["source_kind"]], dataset_link(group, pid)]))
        st.write(" · ".join(f"{inventory.MEMBER_LABELS.get(kind, kind)} × {count:,}"
                             for kind, count in group["member_kinds"].items()) or "No members yet")
        with st.container(horizontal=True):
            if st.button("Open dataset", icon=":material/folder_open:", type="primary", key="project-open-dataset"):
                _open(user, pid, group)
            if (pid in group["project_references"] and group["project_id"] != pid
                    and datasets_ui._can_organise(group, user, not writable)):
                with st.popover("Unlink", icon=":material/link_off:"):
                    _edit_link(database, user, pid, group, add=False)
        try:
            _versions(database, user, pid, group)
        except ERRORS as exc:
            st.warning(f"Structure versions could not be loaded. {exc}")


def dataset_link(group, project_id):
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
