"""Show who can reuse a dataset separately from its organisational links."""
from __future__ import annotations

import streamlit as st

from mn_molecular_design_studio import auth, dataset_access
from mn_molecular_design_studio.database_actions_ui import ERRORS, read_only_workspace


def with_owners(groups, user):
    """Resolve labels once, only for owners of the caller's visible datasets."""
    ids = {g["owner_id"] for g in groups} - {user["id"]}
    names = {user["id"]: "You"}
    if ids:
        try:
            names.update({u["id"]: u["display_name"] for u in auth.list_users()
                          if u["id"] in ids and u.get("display_name")})
        except ERRORS:
            pass
    # Placeholder text such as "Account" would spuriously match a SMILES search for CCO.
    return [{**g, "owner_label": names.get(g["owner_id"], "Account " + g["owner_id"][:8]),
             "owner_name": names.get(g["owner_id"], "") if g["owner_id"] in ids else ""} for g in groups]


def owner_label(group, user):
    return group.get("owner_label") or with_owners([group], user)[0]["owner_label"]


def visibility_filter(groups, user, prefix, *, on_change=None):
    """Select a view of already authorised datasets. Ownership is independent of access."""
    from collections import Counter

    mine = prefix + "mine"
    counts = Counter(g["visibility"] for g in groups if not st.session_state.get(mine) or g["owner_id"] == user["id"])
    counts["all"] = sum(counts.values())
    visibility = st.segmented_control("Dataset visibility", ["all", "personal", "project", "lab"],
        format_func=lambda value: f"{value.title()} · {counts[value]:,}", key=prefix + "visibility",
        default="all", required=True, label_visibility="collapsed", on_change=on_change, persist_state="session")
    owned = st.toggle("Owned by me", key=mine, on_change=on_change, persist_state="session",
                      help="Include datasets you own at the selected sharing level, even after sharing them.")
    return [g for g in groups if (not owned or g["owner_id"] == user["id"])
            and (visibility == "all" or g["visibility"] == visibility)]


def reveal_dataset(group, user, prefix):
    """Opening a specific dataset should only clear conflicting filters."""
    if st.session_state.get(prefix + "visibility", "all") not in ("all", group["visibility"]):
        st.session_state[prefix + "visibility"] = "all"
    if group["owner_id"] != user["id"]:
        st.session_state[prefix + "mine"] = False


def audience_label(group, names):
    if group["visibility"] == "personal":
        return "Personal · Owner and administrators"
    if group["visibility"] == "lab":
        return "Lab · All active Studio accounts"
    return "Project · " + ", ".join(names.get(pid, "Unavailable project") for pid in group["shared_projects"])


def _dismiss():
    st.session_state.pop("datasets-sharing-request", None)


@st.dialog("Dataset sharing", on_dismiss=_dismiss)
def _dialog(database, user, group, names):
    visibility = group["visibility"]
    revision = group["reference_revision"]
    current = set(group["shared_projects"])
    st.text(group["name"])
    st.caption("Owner · " + owner_label(group, user))
    st.text("Current access · " + audience_label(group, names))
    admin = user.get("role") == "admin"
    choices = ["personal", "project"]
    if admin or visibility == "lab":
        choices.append("lab")
    selected = st.radio("Who can use this dataset?", choices, index=choices.index(visibility),
                        format_func=str.title, horizontal=True, key="datasets-audience-" + revision)
    grants = []
    if selected == "project":
        grants = st.multiselect("Share with projects", list(names), default=[p for p in names if p in current],
                                format_func=names.get, placeholder="Choose one or more projects",
                                key="datasets-grants-" + revision)
        if not names:
            st.info("Create or join a project before sharing with a team.")
        elif current - set(names):
            st.warning("Some existing projects are unavailable. Saving a new list will remove their access.")
        st.caption("Current and future members of these projects can read and use the dataset.")
    elif selected == "lab":
        st.info("All active Studio accounts can use this dataset, including students who join later.")
    else:
        st.caption("Only the owner and administrators can open this dataset.")
    if not admin:
        st.caption("Only an administrator can publish to the lab.")
    if selected != "personal":
        count = group["molecule_count"]
        st.caption(f"Sharing covers {count:,} current member{'s' if count != 1 else ''}, saved structures, "
                   "annotations and future additions. Readers can use, copy and export them. "
                   "Only the owner and administrators can edit. Source jobs keep their own access rules.")
    if visibility != "personal" and (selected != visibility or current - set(grants)):
        st.caption("Removing access leaves earlier exports, saved copies and job inputs in place.")
    changed = selected != visibility or set(grants) != current
    allowed = (selected != "lab" or admin) and (selected != "project" or bool(grants))
    with st.container(horizontal=True):
        if st.button("Save sharing", type="primary", key="datasets-share-save",
                     disabled=not changed or not allowed or read_only_workspace()):
            try:
                updated = dataset_access.save_sharing(database, user, group["id"], selected, grants,
                                                      expected_revision=revision)
            except ERRORS as exc:
                st.error(str(exc))
            else:
                _dismiss()
                st.session_state["molecular-database-flash"] = "Access updated · " + audience_label(updated, names)
                st.rerun(scope="app")
        if st.button("Cancel", key="datasets-share-cancel"):
            _dismiss()
            st.rerun(scope="app")


def sharing_control(database, user, group, names, *, can_edit):
    visibility = group["visibility"]
    if not can_edit or not dataset_access.shareable(group):
        st.caption(audience_label(group, names) + " · Owner · " + owner_label(group, user))
        return
    icons = {"personal": "lock", "project": "group", "lab": "groups"}
    if st.button("Sharing · " + visibility.title(), icon=f":material/{icons[visibility]}:",
                 key="datasets-share-" + group["id"], type="tertiary",
                 help="Change who can read and reuse this dataset. Project links are managed separately."):
        st.session_state["datasets-sharing-request"] = group
    request = st.session_state.get("datasets-sharing-request")
    if request and request["id"] == group["id"]:
        _dialog(database, user, request, names)
