"""Navigate evidence-linked versions of an imported molecular input."""

import streamlit as st


def select_input_version(view, user, record, attached, *, preferred_id=""):
    """Keep the saved structure ID intact when changing the version in the viewer."""
    versions = [item["context"].get("input_version") for item in record["structures"]]
    family = next((version["family"] for version in versions if version and version.get("family")), None)
    if not family:
        return record, ""
    options = {row["id"]: row for row in view.input_versions(user, family)}
    if not options:
        return record, ""

    own = [item["id"] for item in record["structures"] if item["id"] in options]
    if not own:
        return record, ""
    preferred = preferred_id if preferred_id in own else next((identifier for identifier in own if identifier in attached), own[0])
    key = f"dataset-input-version-{view.group_id}-{family}"
    previous_key = key + "-member"
    member = (record["id"], preferred_id)
    if st.session_state.get(previous_key) != member or st.session_state.get(key) not in options:
        st.session_state[key] = preferred
        st.session_state[previous_key] = member

    selected = st.selectbox(
        "Input version", list(options), key=key,
        format_func=lambda value: options[value]["label"],
    )
    version = options[selected]
    if version["molecule_id"] != record["id"]:
        candidates = view.list_molecules(user, molecule_ids=[version["molecule_id"]], limit=1)["items"]
        if not candidates or not any(item["id"] == selected for item in candidates[0]["structures"]):
            st.warning("The selected input version is unavailable.")
            return record, ""
        record = candidates[0]
    if note := version.get("summary"):
        st.caption(note)
    if run_id := version.get("source_run_id") or version.get("validated_run_id"):
        st.caption("Source run · " + run_id)
    return record, selected
