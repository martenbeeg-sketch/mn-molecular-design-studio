"""One Studio account at a time. Project, menu and compute edits save independently."""

import hashlib
import json
import sqlite3

import streamlit as st

from . import auth, tool_levels, tool_presets_ui
from .cluster import config, tool_presets, transport, workstation_access
from .settings_ui import open_workstations


def _saved(message):
    st.session_state["people-notice"] = message
    st.rerun()


def _projects(actor, person, projects, current, prefix):
    st.subheader("Project access")
    if person["role"] == "admin":
        st.caption("Administrators can access all projects.")
        return False
    st.caption("Members can see project results, shared notes and project datasets. "
               "Personal datasets and private shortlists stay private.")
    options = {str(p["id"]): p["name"] for p in projects}
    if not options:
        st.info("Create an active project in Projects before adding members.")
        return False

    # Expire the widget and the save action if projects or saved memberships change.
    revision = hashlib.sha256(json.dumps([sorted(options), sorted(current)]).encode()).hexdigest()[:16]
    key = prefix + "-" + revision
    selected = st.multiselect("Projects this user can access", list(options), default=current,
                              format_func=options.get, key="admin-project-access-" + key,
                              placeholder="Search active projects")
    added, removed = set(selected) - set(current), set(current) - set(selected)
    for label, change in [("Grant access", added), ("Remove access", removed)]:
        if change:
            st.text(label + " · " + ", ".join(sorted(options[x] for x in change)))
    if removed:
        st.caption("Removing access keeps the work and its recorded owner. Archived memberships are unchanged.")
    elif not selected:
        st.caption("This person has no access to active projects.")
    changed = bool(added or removed)
    if st.button("Save project access", key="admin-save-access-" + key, type="primary", disabled=not changed):
        try:
            auth.save_project_memberships(person["id"], actor=actor, visible=options,
                                          expected=current, requested=selected)
        except (OSError, sqlite3.Error, ValueError) as exc:
            st.error(f"Could not update project access. {exc}")
        else:
            st.session_state.pop("projects-inventory", None)
            _saved(f"Project access updated for {person['username']}.")
    return changed


def _menu_summary(person):
    if person["role"] == "admin":
        return "All tools"
    try:
        doc = tool_presets.read()
        assignment = tool_presets.assignment_for(doc, person)
        choices = tool_presets.choices_for(doc, person)
        start = assignment["start"] or doc["default"]
        if start not in choices:
            start = "all"
        level = assignment["overrides"].get(start, assignment["level"])
        count = len(choices) - 1
        menu = "Personal menu" if "tools" in assignment else f"{count} preset" + ("" if count == 1 else "s")
        return tool_levels.view_name(tool_levels.starting_view(level)) + " · " + menu
    except (OSError, ValueError, RecursionError):
        return "Presets unavailable"


def membership_edit(saved, uid, selected, excluded):
    """Preserve every other account, including disabled members, and all machine rules."""
    if not any(row["id"] == uid and not row["disabled"] for row in saved["accounts"]):
        raise ValueError("This account is unavailable. Reload the people list.")
    if not set(selected) <= saved["groups"].keys():
        raise ValueError("The group list changed. Reload compute access.")
    members = {}
    for name, ids in saved["groups"].items():
        members[name] = list(ids)
        if name in selected and uid not in ids:
            members[name].append(uid)
        elif name not in selected and uid in ids:
            members[name].remove(uid)
    if not set(excluded) <= {pc["id"] for pc in saved["computers"]}:
        raise ValueError("The computer list changed. Reload compute access.")
    rules = {}
    for pc in saved["computers"]:
        rule = {key: pc[key] for key in ("enabled", "groups", "paused_gpu_ids") if key in pc}
        blocked = list(pc.get("excluded_users", []))
        if pc["id"] in excluded and uid not in blocked:
            blocked.append(uid)
        elif pc["id"] not in excluded and uid in blocked:
            blocked.remove(uid)
        if blocked or pc.get("excluded_users"):
            rule["excluded_users"] = blocked
        rules[pc["id"]] = rule
    return {"revision": saved["revision"], "groups": members, "rules": rules}


def compute_preview(saved, uid, edit):
    rows = []
    policy = dict(edit, version=int(saved["revision"].partition("@")[0]))
    for pc in saved["computers"]:
        allowed = not pc.get("disabled") and workstation_access.permits(policy, pc["id"], uid)
        reason = "All users" if pc["groups"] is None else ", ".join(pc["groups"])
        if pc.get("disabled") or not pc["enabled"]:
            reason = "Computer paused"
        elif uid in policy["rules"][pc["id"]].get("excluded_users", []):
            reason = "Individual restriction"
        paused = set(pc.get("paused_gpu_ids", ()))
        devices = sorted(d["id"] for d in pc.get("devices", []) if d["id"] not in paused)
        gpu = ", ".join(str(slot) for slot in devices) or ("All paused" if pc.get("devices") else "No report")
        rows.append({"Computer": config.display_name(pc["name"]), "Permission": "Allowed" if allowed else "Blocked",
                     "Access rule": reason, "GPU IDs": gpu if allowed else "—",
                     "Rule sync": "Current" if pc["synced"] else "Pending"})
    return rows


def _compute(actor, person, token, prefix):
    from .cluster.ui import _request

    st.subheader("Compute access")
    if not config.enabled():
        st.caption("Standalone mode uses this computer. Group permissions require connected workstations.")
        return False, "Standalone"
    key = "people-compute-report"
    reload_report = st.button("Reload compute access", icon=":material/refresh:", key=prefix + "-reload",
                              help="Discard unsaved group changes and check the latest computer rules.")
    if reload_report:
        st.session_state.pop(key, None)
        st.session_state["compute-edit"] = st.session_state.get("compute-edit", 0) + 1
    try:
        if key not in st.session_state:
            st.session_state[key] = _request("/workstation-access", token, timeout=3)
        saved = st.session_state[key]
        uid = person["id"]
        current = [name for name, ids in saved["groups"].items() if uid in ids]
        selected = current
        form = f"{prefix}-{saved['revision']}-{st.session_state.get('compute-edit', 0)}"
        if saved["groups"]:
            selected = st.multiselect("Workstation groups", list(saved["groups"]), default=current,
                                      key="people-groups-" + form, placeholder="No groups assigned")
        else:
            st.caption("No groups defined. Set up group restrictions in Workstations.")
        labels = {pc["id"]: config.display_name(pc["name"]) for pc in saved["computers"]}
        if not labels:
            st.info("No enrolled computers. Configure the pool in Workstations.")
            return False, "No computers"
        blocked = [pc["id"] for pc in saved["computers"] if uid in pc.get("excluded_users", [])]
        excluded = st.multiselect("Exclude computers for this person", list(labels), default=blocked,
                                  key="people-exclude-" + form, format_func=labels.get,
                                  placeholder="Use the normal group rules",
                                  help="Exclusions can only restrict access. Removing one restores the normal computer rules.")
        original = membership_edit(saved, uid, current, blocked)
        proposed = membership_edit(saved, uid, selected, excluded)
        rows = compute_preview(saved, uid, proposed)
        count = sum(row["Permission"] == "Allowed" for row in compute_preview(saved, uid, original))
        changed = original != proposed
        if changed:
            st.markdown("**Preview after saving**")
            if saved["revision"] == "0@":
                st.caption("After the first save, newly enrolled computers stay paused until enabled in Workstations.")
        if rows:
            st.dataframe(rows, hide_index=True, width="stretch")
            st.caption("GPU IDs exclude paused devices. Permission is separate from availability. "
                       "Individual restrictions also apply to computers open to all users.")
            if not any(row["Permission"] == "Allowed" for row in rows):
                st.warning("No connected computer permits new jobs for this account under these rules.")
        if changed and st.button("Save compute access", type="primary", key="people-compute-" + form):
            try:
                _request("/workstation-access", token, proposed, method="PUT")
            except (ValueError, transport.ClusterUnavailable) as exc:
                st.error(f"Could not confirm the change. Reload compute access to check the saved rules. {exc}")
            else:
                st.session_state.pop(key, None)
                st.session_state.pop("access-editor:" + str(actor["id"]), None)
                _saved("Compute access saved. Connected computers update at their next heartbeat.")
    except (ValueError, KeyError, TypeError, transport.ClusterUnavailable) as exc:
        st.warning(f"Compute access could not be verified. Reload before editing. {exc}")
        return False, "Access unverified"
    st.button("Manage groups and GPU pauses", key=prefix + "-rules", icon=":material/devices:",
              on_click=open_workstations, args=("Access & GPUs",), disabled=changed)
    return changed, f"{count} of {len(rows)} computer" + ("" if len(rows) == 1 else "s")


def _local_account(person, actor):
    if person["role"] == "admin":
        st.caption("Use Account for your own password.")
        return
    uid = person["id"]
    st.caption("Changing a password or disabling an account ends its active sessions. "
               "Project memberships and ownership are preserved.")
    with st.popover("Reset password"):
        with st.form("admin-reset-password-form-" + uid, clear_on_submit=True):
            password = st.text_input("New temporary password", type="password", key="admin-reset-password-" + uid)
            confirm = st.text_input("Confirm temporary password", type="password", key="admin-reset-confirm-" + uid)
            reset = st.form_submit_button("Reset and sign out")
        if reset:
            if password != confirm:
                st.error("The temporary passwords do not match.")
            else:
                try:
                    auth.reset_user_password(uid, password, actor=actor)
                except (OSError, sqlite3.Error, ValueError) as exc:
                    st.error(str(exc))
                else:
                    _saved("Password reset. This person must choose a new password at sign-in.")
    label = "Restore account" if person["disabled"] else "Disable account"
    with st.popover(label):
        st.text(label + " · " + person["username"])
        if st.button("Confirm " + label.lower(), key=f"admin-toggle-account-{uid}-{person['disabled']}"):
            try:
                auth.set_user_disabled(uid, not person["disabled"], actor=actor)
            except (OSError, sqlite3.Error, ValueError) as exc:
                st.error(str(exc))
            else:
                st.session_state.pop("people-compute-report", None)
                st.rerun()


def _reset_editor():
    st.session_state["people-edit"] = st.session_state.get("people-edit", 0) + 1
    for key in ("assignment-revision", "people-compute-report", "assignment-notice"):
        st.session_state.pop(key, None)


def render(actor, projects, *, token, workshop, create_account):
    if actor.get("role") != "admin" or actor.get("disabled") or actor.get("mcp_session"):
        return
    st.subheader("People & permissions")
    if config.is_worker():
        st.info("Manage Studio permissions on the coordinator.")
        return
    if auth.is_development_mode():
        st.info("Sign in as an administrator to manage accounts. This preview uses a temporary identity.")
        return
    if workshop:
        st.caption("Add students and manage sign-in in Workshop → Lab access. Assign their Studio projects, tools and compute access here.")
    accounts = {row["id"]: row for row in auth.list_users()}
    if not accounts:
        st.info("No Studio accounts available.")
        return
    if "assignment-user" not in st.session_state:
        st.session_state.pop("people-last", None)
    selected = st.session_state.pop("people-focus", None) or st.session_state.pop("people-created", None)
    if selected in accounts:
        st.session_state["assignment-user"] = selected
    order = sorted(accounts, key=lambda uid: (accounts[uid]["disabled"], accounts[uid]["role"] == "admin",
                                              accounts[uid]["display_name"].casefold()))
    if st.session_state.get("assignment-user") not in accounts:
        st.session_state["assignment-user"] = order[0]
    uid = st.session_state["assignment-user"]
    person = accounts[uid]
    if st.session_state.get("people-last") != uid:
        st.session_state["people-last"] = uid
        _reset_editor()
    prefix = f"{uid}-{st.session_state.get('people-edit', 0)}"
    picker = st.empty()
    if message := st.session_state.pop("people-notice", None):
        st.success(message)
    summary = st.empty()
    dirty = []
    granted = set(auth.accessible_project_ids(person))
    current = [p["id"] for p in projects if p["id"] in granted]
    if not person["disabled"] and person.get("studio_launch") is False:
        st.info("Studio launch is unavailable for this account. Enable Studio and choose Launch in Workshop → Lab access. "
                "You can prepare project permissions here before the student signs in.")
    if person["disabled"]:
        st.warning("Disabled account. Sign-in is blocked. Existing permissions are retained.")
        with st.expander("Retained access"):
            st.text("Active projects · " + (", ".join(p["name"] for p in projects if p["id"] in granted) or "None"))
            st.text("Tools · " + _menu_summary(person))
        if not workshop:
            _local_account(person, actor)
    else:
        labels = ["Projects", "Tools", "Compute"] + ([] if workshop else ["Account"])
        tabs = st.tabs(labels, key="people-tabs-" + uid, on_change="rerun")
        with tabs[0]:
            if _projects(actor, person, projects, current, prefix):
                dirty.append("Projects")
        with tabs[1]:
            if person["role"] == "admin":
                st.caption("Administrators can browse every preset.")
            elif tool_presets_ui.account_settings(actor, accounts.values(), person_id=uid, edit_key=prefix):
                dirty.append("Tools")
        with tabs[2]:
            changed, compute = _compute(actor, person, token, prefix)
            if changed:
                dirty.append("Compute")
        if not workshop:
            with tabs[3]:
                _local_account(person, actor)
        with summary.container(horizontal=True, gap="small"):
            count = len(current)
            scope = "All projects" if person["role"] == "admin" else (
                f"{count} active project" + ("" if count == 1 else "s"))
            st.badge(scope, icon=":material/folder_open:", color="blue")
            st.badge(_menu_summary(person), icon=":material/apps:", color="green")
            st.badge(compute, icon=":material/devices:", color="gray")
            if person.get("must_change_password"):
                st.badge("Password change required", color="orange")

    def label(key):
        user = accounts[key]
        role = "Admin" if user["role"] == "admin" else "Student"
        return f"{user['display_name']} · {user['username']} · {role}" + (" · Disabled" if user["disabled"] else "")

    with picker.container():
        left, right = st.columns([3, 1], vertical_alignment="bottom") if not workshop else (st, None)
        left.selectbox("Find a person", order, format_func=label, key="assignment-user", disabled=bool(dirty))
        if not workshop:
            with right.popover("Add student", icon=":material/person_add:", width="stretch", disabled=bool(dirty)):
                create_account()
        if dirty:
            with st.container(horizontal=True, vertical_alignment="center"):
                st.badge("Unsaved changes · " + ", ".join(dirty), color="orange")
                st.button("Discard edits", key="people-discard", on_click=_reset_editor)
                st.caption("Save each tab or discard edits before switching people.")
