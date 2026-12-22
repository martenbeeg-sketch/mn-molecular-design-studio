"""Project notes and access use the existing metadata and account services."""

import sqlite3

import streamlit as st

from . import auth, entity_properties_ui, project_lifecycle
from .cluster import config


def _change_access(user, project, accounts, grants):
    pid = project["id"]
    choices = {uid: a for uid, a in accounts.items()
               if a["role"] != "admin" and (not a["disabled"] or uid in grants)}
    if not choices:
        st.caption("Create a student account in Users & access to add a member.")
        return

    def label(uid):
        account = choices[uid]
        status = "Member" if uid in grants else "No project access"
        return f"{account['display_name']} · {account['username']} · {status}"

    uid = st.selectbox("Change member access", list(choices), format_func=label, index=None,
                       placeholder="Search accounts by name or username", key="project-member-" + pid)
    if uid not in choices:
        return
    remove = uid in grants
    account = choices[uid]
    key = f"project-membership-{pid}-{uid}-{remove}"
    if remove:
        st.warning("Removing access hides this project's jobs and project-only datasets from this account. "
                   "Saved work and all other memberships stay in place.")
        if uid == project.get("created_by"):
            st.caption("This account created the project. Removing access leaves the recorded owner unchanged.")
        if not st.checkbox("Remove this member from " + project["name"], key=key + "-confirm"):
            return
    else:
        st.caption("This member will see existing and future project results, shared notes and project datasets.")
    if st.button("Remove access" if remove else "Add member", key=key, type="secondary" if remove else "primary"):
        auth.save_project_memberships(uid, actor=user, visible=[pid], expected=[pid] if remove else [],
                                      requested=[] if remove else [pid])
        st.session_state["project-team-notice"] = (user["id"], pid, account["display_name"], remove)
        st.session_state.pop("projects-inventory", None)
        st.rerun()


def _members(user, project, read_only):
    pid = project["id"]
    admin = user.get("role") == "admin"
    st.subheader("Project access", anchor=False)
    st.caption("Members can see project results and shared datasets. Personal datasets and private shortlists "
               "stay private when linked. Administrators have access across projects.")
    if auth.is_development_mode():
        st.info("This preview uses a local developer account. Member management requires signed-in accounts.")
        return
    if config.is_worker():
        st.info("Review and manage memberships on the coordinator.")
        return
    active = auth.project_team(user, pid)
    accounts = {row["id"]: row for row in auth.list_users()} if admin else {}
    grants = set(auth.project_member_ids(pid)) if admin else set(active)
    owner = project.get("created_by")
    owner_name = "You" if owner == user["id"] else accounts.get(owner, {}).get("display_name") or active.get(owner)
    if owner_name:
        st.text("Project owner · " + owner_name)
    roster = []
    for uid in sorted(grants, key=lambda uid: active.get(uid, "").casefold()):
        account = accounts.get(uid, {})
        if account.get("role") == "admin":
            continue
        name = active.get(uid) or account.get("display_name") or "Account unavailable"
        status = "Account disabled" if account.get("disabled") else "Member" if uid in active else "Unavailable"
        roster.append({"Name": name, **({"Username": account.get("username", "")} if admin else {}),
                       "Access": status, "Owner": "Yes" if uid == owner else ""})
    if roster:
        st.dataframe(roster, hide_index=True, width="stretch", height=min(300, len(roster) * 36 + 40))
    else:
        st.caption("No individual member grants are listed.")
    if not admin:
        st.caption("An administrator can add or remove members.")
    elif read_only or not project_lifecycle.project_writable(project):
        st.caption("Memberships are read-only here.")
    else:
        if notice := st.session_state.pop("project-team-notice", None):
            if notice[:2] == (user["id"], pid):
                st.success(("Removed access for " if notice[3] else "Added ") + notice[2] + ".")
                st.session_state.pop("project-member-" + pid, None)
        _change_access(user, project, accounts, grants)


def render(user, project, *, on_rename, read_only):
    properties = project.get("entity_properties") or {}
    owner = user.get("id") and user["id"] == project.get("created_by")
    admin = user.get("role") == "admin"
    with st.container(border=True):
        with st.container(horizontal=True, vertical_alignment="center"):
            st.subheader("Shared notes", anchor=False)
            if (owner or admin) and on_rename and not read_only and project_lifecycle.project_writable(project):
                if st.button("Edit details and notes", key="project-edit-notes", icon=":material/edit:"):
                    try:
                        entity_properties_ui.edit_project_properties(user, project, on_rename)
                    except entity_properties_ui.ERRORS as exc:
                        st.error(str(exc))
        if tags := properties.get("tags"):
            st.text("Tags · " + tags)
        if notes := properties.get("notes"):
            st.text(notes)
        else:
            st.caption("No notes yet. The owner or an administrator can record the research question and decisions here.")
        st.caption("Project members can read these notes and tags.")
    with st.container(border=True):
        try:
            _members(user, project, read_only)
        except (OSError, sqlite3.Error, ValueError, RuntimeError) as exc:
            st.warning(f"Could not verify or update project access. {exc}")
