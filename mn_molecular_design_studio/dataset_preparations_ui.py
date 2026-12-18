"""Review and compare individual preparation versions from Datasets."""
import streamlit as st

from mn_molecular_design_studio import dataset_preparations as versions
from mn_molecular_design_studio.database_actions_ui import ERRORS
from mn_molecular_design_studio.preparation_history import sha256


@st.dialog("Compare versions in Mol*", width="large")
def _compare(database, user, selected, other):
    from mn_molecular_design_studio.dataset_preparation_ui import MAX_INLINE_COORDINATE_BYTES, render_coordinate_preview
    from mn_molecular_design_studio.dataset_repair_comparison import render_comparison

    try:
        paths = [database.structure_file(user, sid) for sid in (other, selected)]
        if any(path.stat().st_size > MAX_INLINE_COORDINATE_BYTES for path in paths):
            st.warning("One version is too large for the inline viewer.")
            return
        data = [path.read_bytes() for path in paths]
        digests = list(map(sha256, data))
        titles = ["Reference · " + digests[0][:10], "Selected · " + digests[1][:10]]
        key = "compare-versions-" + other + selected
        if all(path.suffix.lower() in {".pdb", ".ent"} for path in paths):
            payload = {"source_sha256": digests[0], "output_sha256": {paths[1].name: digests[1]}}
            render_comparison(*paths, payload, key, version_labels=titles)
        else:
            for index, col in enumerate(st.columns(2)):
                with col:
                    st.text(titles[index])
                    render_coordinate_preview(data[index], key=key+str(index))
    except ERRORS as exc:
        st.warning(f"Could not compare these versions. {exc}")


def _open(group, notice):
    st.session_state["molecular-database-flash"] = notice
    st.session_state["datasets-open-group"] = group["id"]
    st.rerun()


def _review(database, user, group, info):
    st.text("Submitted " + info["submitted_at"][:10] + " · " + info["sha256"][:10])
    for event in info.get("decisions", []):
        st.text(" · ".join(filter(None, (versions.STATES[event["state"]], event["at"][:10], event["note"]))))
    if group["origin"].get("_replica_node"):
        st.caption("Review and withdraw versions on their source workstation.")
        return
    pending = info["state"] == "pending"
    admin = user.get("role") == "admin"
    if not (pending or info["state"] == "approved") or not (admin or group["owner_id"] == user["id"]):
        return
    key = "review-" + group["reference_revision"]
    note = st.text_input("Review note (optional)", key=key+"-note", max_chars=500,
                         help="Approval notes are visible to the lab.")
    decision = ""
    if pending and admin:
        st.caption("Approval shares this exact version, its member annotations, history and note with all Studio accounts.")
        if st.button("Approve for lab", key=key+"-approve", type="primary"):
            decision = "approved"
        if st.button("Decline", key=key+"-decline"):
            decision = "declined"
    if pending and user["id"] == group["owner_id"] or not pending:
        if not pending:
            st.caption("Withdrawal makes this snapshot personal. Prior exports and captured jobs keep their files.")
        if st.button("Withdraw submission" if pending else "Withdraw from lab", key=key+"-withdraw"):
            decision = "withdrawn"
    if decision:
        saved = versions.review(database, user, group["id"], decision,
                                expected_revision=group["reference_revision"], note=note)
        _open(saved, "Preparation · " + versions.STATES[decision])


def version_controls(database, user, group, record, selected, *, read_only):
    info = versions.release(group)
    sid = selected["id"]
    key = "preparation-version-" + sid
    history = selected["context"].get("preparation_history") or {}
    if info:
        st.text("Preparation · " + versions.STATES[info["state"]])
    panel = st.expander("Preparation versions", expanded=bool(info and info["state"] == "pending"),
                        key=key, on_change="rerun")
    if not panel.open:
        return
    with panel:
        try:
            if history:
                for step in history.get("steps", []):
                    st.text("• " + step["label"])
            if info and not read_only:
                _review(database, user, group, info)
            options = versions.related_versions(database, user, group["id"], record["id"], sid)
            if options:
                other = st.selectbox("Compare with", list(options), key=key+"-other", format_func=options.get)
                if st.button("Compare versions in Mol*", key=key+"-compare"):
                    _compare(database, user, sid, other)
            if read_only:
                return
            name = st.text_input("Version name", key=key+"-name", max_chars=220, value=record["name"][:220])
            st.caption("Save just this structure and its annotations in a personal dataset to prepare or share separately.")
            if st.button("Save personal version", key=key+"-copy", disabled=not name.strip()):
                saved = versions.save_version(database, user, group["id"], record["id"], sid, name)
                _open(saved, "Personal version saved.")
            if history and not info and group["owner_id"] == user["id"]:
                st.caption("Submit a fixed copy for admin review. It stays personal until approved. "
                           "Other members of the source dataset stay where they are.")
                if st.button("Submit for lab review", key=key+"-submit", disabled=not name.strip()):
                    saved = versions.save_version(database, user, group["id"], record["id"], sid, name, submit=True)
                    _open(saved, "Preparation submitted for review.")
            elif not history:
                st.caption("A recorded preparation history is required for lab review.")
        except ERRORS as exc:
            st.error(str(exc))
