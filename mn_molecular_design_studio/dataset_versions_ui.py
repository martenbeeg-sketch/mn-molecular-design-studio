"""Navigate evidence-linked versions of an imported molecular input."""

import streamlit as st


def select_input_version(view, user, record, attached, *, preferred_id="", initial_id=""):
    """Keep the saved structure ID intact when changing the version in the viewer."""
    versions = [item["context"].get("input_version") for item in record["structures"]]
    family = next((version["family"] for version in versions if version and version.get("family")), None)
    if family:
        linked = view.input_versions(user, family)
    else:
        identifiers = [item["id"] for item in record["structures"]]
        linked = view.preparation_versions(user, identifiers)
        if not linked:
            return record, ""
        # Preserve access to independent coordinates attached to the same member.
        seen = {row["id"] for row in linked}
        linked.extend({"id": item["id"], "label": item["label"], "molecule_id": record["id"]}
                      for item in record["structures"] if item["id"] not in seen)
    options = {row["id"]: row for row in linked}

    own = [item["id"] for item in record["structures"] if item["id"] in options]
    if not own:
        return record, ""
    preferred = preferred_id if preferred_id in own else next((identifier for identifier in own if identifier in attached), own[0])
    key = f"dataset-input-version-{view.group_id}-{family or record['id']}"
    previous_key = key + "-member"
    member = (record["id"], preferred_id)
    if st.session_state.get(previous_key) != member or st.session_state.get(key) not in options:
        st.session_state[key] = initial_id if initial_id in options else preferred
        st.session_state[previous_key] = member

    selected = st.selectbox(
        "Input version" if family else "Structure version", list(options), key=key,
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
