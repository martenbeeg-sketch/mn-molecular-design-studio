"""Edit saved docking sources and score rules in the Pipeline Builder."""

import streamlit as st


def render(values, *, owner_id, project_id, key):
    from mn_molecular_design_studio.auth import accessible_project_ids, development_user, list_users
    from mn_molecular_design_studio.docked_pose_shortlist import dataset_targets, source_info
    from mn_molecular_design_studio.job_catalog import search_jobs

    user = next((row for row in list_users() if row["id"] == owner_id and not row["disabled"]), None)
    if user is None and owner_id == development_user()["id"]:
        user = development_user()
    if not user or not project_id:
        st.info("Select the project that contains the docking results.")
        return values
    info, labels = {}, {}
    for task in ("campaign", "ligand-docking"):
        jobs = search_jobs(project_id=project_id, access_owner_id=user["id"],
                           accessible_project_ids=accessible_project_ids(user), access_admin=user.get("role") == "admin",
                           statuses=["completed", "succeeded"], task_group=task, limit=200, include_hidden=True)
        for job in jobs["items"]:
            reference = f'{task}/{job["run_id"]}'
            try:
                profile = source_info(reference, user, project_id)
            except (OSError, ValueError, PermissionError):
                continue
            info[reference] = profile
            title = job.get("campaign_name") or job.get("job_name") or job.get("tool") or "Docking"
            labels[reference] = " · ".join(dict.fromkeys([title, profile["mode"] or profile["engine"], job["run_id"]]))
    old = {entry["source_job"]: entry for entry in values["docking_sources"]}
    selected = st.multiselect("Completed docking runs", list(info), default=[ref for ref in old if ref in info],
                              format_func=labels.get, key=key + "-sources")
    picked = []
    for reference in selected:
        profile = info[reference]
        rule = old.get(reference, {})
        score_fields = profile["score_fields"]
        st.markdown(f"**{labels[reference]}**")
        field, direction, threshold = st.columns(3)
        score_field = field.selectbox("Score field", score_fields, index=score_fields.index(rule["field"])
                                      if rule.get("field") in score_fields else 0, key=f"{key}-{reference}-field")
        directions = [profile["direction"]] if profile["archival"] else ["lower", "higher"]
        mode = rule.get("direction", profile["direction"])
        comparison = direction.selectbox("Keep scores", directions, index=directions.index(mode) if mode in directions else 0,
                                         format_func=lambda value: "At or below" if value == "lower" else "At or above",
                                         key=f"{key}-{reference}-direction")
        cutoff = threshold.number_input("Cutoff" + (f' ({profile["units"]})' if profile["units"] else ""),
                                        value=float(rule["threshold"]) if rule.get("threshold") is not None else None,
                                        placeholder="Set before running", step=0.1, key=f"{key}-{reference}-cutoff")
        picked.append({"source_job": reference, "field": score_field, "direction": comparison, "threshold": cutoff})
    values["docking_sources"] = picked
    _, targets = dataset_targets(user, project_id)
    digests = {info[reference]["receptor_sha256"] for reference in selected}
    eligible = {target_id: entry for target_id, entry in targets.items()
                if not digests or len(digests) == 1 and entry["digest"] in digests}
    current = values["target_source_structure_id"]
    choices = [""]
    if digests and eligible:
        ordered = sorted(eligible, key=lambda identifier: ("pose coordinate frame" not in eligible[identifier]["name"],
                                                          identifier.startswith("peer-"), eligible[identifier]["name"], identifier))
        suggestion = ordered[0]
        choices.append(suggestion)
        if current in eligible and current != suggestion:
            choices.append(current)
    else:
        suggestion = ""
        choices.extend(eligible)
    target = st.selectbox("Target", choices,
                          index=choices.index(current) if current in eligible else choices.index(suggestion),
                          format_func=lambda value: eligible[value]["name"] if value else "Use the saved docking receptor",
                          key=key + "-target-" + str(sorted(digests)))
    values["target_source_structure_id"] = target
    if len(digests) > 1:
        st.warning("These runs used different prepared receptors. Select a group with one receptor for this shortlist.")
    elif suggestion:
        st.caption("Matched the saved docking receptor to Datasets by coordinate checksum.")
    if selected and any(entry["threshold"] is None for entry in picked):
        st.caption("You can save the pipeline now and enter each score cutoff before running it.")

    with st.expander("Target contact rules and batch limit"):
        import pandas as pd

        starting = pd.DataFrame(values["target_contacts"], columns=["residue", "atom", "interaction"])
        contacts = st.data_editor(starting, num_rows="dynamic", key=key + "-contacts",
                                  column_config={"residue": st.column_config.TextColumn("Author residue", required=True),
                                                 "atom": st.column_config.TextColumn("Protein atom", required=True),
                                                 "interaction": st.column_config.SelectboxColumn("Contact type",
                                                     options=["hydrogen_bond", "water_bridge", "contact"], required=True)},
                                  column_order=["residue", "atom", "interaction"])
        values["target_contacts"] = [dict(row) for row in contacts.dropna().to_dict("records") if row.get("residue") and row.get("atom") and row.get("interaction")]
        values["pose_limit_per_run"] = st.number_input("Maximum poses per input run", 1, 100000,
                                                      int(values["pose_limit_per_run"]), key=key + "-limit")
    return values
