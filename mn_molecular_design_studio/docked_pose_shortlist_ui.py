"""Edit saved docking sources and score rules in the Pipeline Builder."""

import streamlit as st


def render_assessment_settings(initial, *, key):
    from mn_molecular_design_studio.docked_pose_shortlist import CONTACT_METHODS, assessment_tools

    repeats, radius = st.columns(2)
    plip, pandamap = st.columns(2)
    method = initial.get("contact_rule_method", "native_ligand_interactions")
    settings = {
        "relax_repeats": repeats.number_input(
            "Relax repeats", min_value=1, max_value=5, value=int(initial.get("relax_repeats", 1)), step=1,
            key=key + "-relax_repeats",
        ),
        "pocket_radius": radius.number_input(
            "Flexible side-chain radius (Å)", min_value=0., max_value=12.,
            value=float(initial.get("pocket_radius", 6.)), step=.1, key=key + "-pocket_radius",
        ),
        "run_plip": plip.checkbox("Run PLIP", value=initial.get("run_plip", True), key=key + "-run_plip"),
        "run_pandamap": pandamap.checkbox("Run PandaMap", value=initial.get("run_pandamap", True), key=key + "-run_pandamap"),
        "contact_rule_method": st.selectbox(
            "Evaluate contact rules with", list(CONTACT_METHODS), index=list(CONTACT_METHODS).index(method),
            format_func=CONTACT_METHODS.get, key=key + "-contact_rule_method",
        ),
    }
    error = ""
    if settings["contact_rule_method"] not in assessment_tools(settings):
        error = "Enable the interaction method selected for contact filtering."
    return settings, error


def _score_preview(profile, field, direction, threshold, *, chart=True):
    from .screening_workload import distribution

    try:
        summary = distribution(profile, field, direction, threshold)
    except (OSError, ValueError, KeyError) as exc:
        st.warning(f"Could not read the full score distribution. {exc}")
        return
    if not summary.numeric:
        st.caption("No numeric scores in this run.")
        return
    if chart:
        st.bar_chart({"Score": list(summary.bins), "Scores": list(summary.counts)},
                     x="Score", y="Scores", height=160)
    if threshold is None:
        detail = f"{summary.numeric:,} numeric scores. Set a cutoff to count passing scores."
    else:
        detail = f"{summary.passing:,} of {summary.numeric:,} scores pass"
        if profile["archival"]:
            detail += f" · {summary.with_pose:,} with pose references"
        detail += ". Counts precede the pose limit and file checks."
    if summary.invalid:
        detail += f" {summary.invalid:,} invalid scores excluded."
    st.caption(detail)


def _preset(mode, field, direction, key):
    from .screening_workload import CUTOFF_PRESETS

    if mode in CUTOFF_PRESETS and field == "vina_score" and direction == "lower":
        label, value = CUTOFF_PRESETS[mode]
        st.button(f"Use {label} ≤ {value:.3f}", key=key + "-preset", type="tertiary",
                  help="Apply this optional screening cutoff. Check suitability for your library.",
                  on_click=st.session_state.update, args=({key: value},))


def _saved_input(values, user, project_id, key):
    from . import screening_stages
    from .auth import accessible_project_ids
    from .job_catalog import search_jobs

    st.caption("Use an existing output from this project on this workstation. Earlier steps will not run again.")
    if values["pose_input"] == screening_stages.SHORTLIST:
        st.caption("Choose a filter step. Only its selected compounds continue. Rejected and unresolved rows stay in the original run.")
    query = st.text_input("Find a completed pipeline", key=key + "-pipeline-search")
    jobs = search_jobs(project_id=project_id, access_owner_id=user["id"], query=query,
                       accessible_project_ids=accessible_project_ids(user), access_admin=user.get("role") == "admin",
                       statuses=["completed", "succeeded"], task_group="campaign", tools=["visual_pipeline"], limit=100)
    options = {f'campaign/{job["run_id"]}': f'{job.get("campaign_name") or job.get("job_name") or "Pipeline"} · {job["run_id"]}'
               for job in jobs["items"]}
    old = values.get("source_job", "")
    if old and old not in options and not query:
        options[old] = old
    job = st.selectbox("Completed pipeline", list(options), index=list(options).index(old) if old in options else None,
                       format_func=options.get, key=key + "-saved-job")
    if not job:
        if not options:
            st.info("No matching completed pipeline. Choose a project with saved screening results.")
        values.update(source_job="", source_step="")
        return
    try:
        outputs = screening_stages.stages(job, user, project_id, values["pose_input"])
    except (OSError, PermissionError, ValueError, KeyError) as exc:
        st.warning(str(exc))
        outputs = {}
    if not outputs:
        st.info("This run has no compatible saved step. Choose another pipeline or input type.")
    previous = values.get("source_step") if old == job else None
    step = st.selectbox("Saved output", list(outputs),
                        index=list(outputs).index(previous) if previous in outputs else None,
                        format_func=lambda value: f"{outputs[value][0]} · {value}",
                        key=key + "-saved-output-" + job + values["pose_input"])
    values.update(source_job=job, source_step=step or "", docking_sources=[], target_source_structure_id="")
    if values["pose_input"] == screening_stages.POSES:
        with st.expander("Interaction tools and contact rules", expanded=True):
            st.caption("Choose which sites to measure for this assessment.")
            _render_contact_rules(values, key)


def render(values, *, owner_id, project_id, key, pharmacophore_query="", worker_local=False, screen_connected=False, screen_mode=""):
    from . import screening_stages
    from mn_molecular_design_studio.auth import accessible_project_ids, development_user, list_users
    from mn_molecular_design_studio.docked_pose_shortlist import dataset_targets, source_info
    from mn_molecular_design_studio.job_catalog import search_jobs

    user = next((row for row in list_users() if row["id"] == owner_id and not row["disabled"]), None)
    if user is None and owner_id == development_user()["id"]:
        user = development_user()
    if not user or not project_id:
        st.info("Select the project that contains the docking results.")
        return values
    if not screen_connected:
        mode = values.get("pose_input", screening_stages.SCORES)
        values["pose_input"] = st.selectbox("Resume from", screening_stages.MODES,
            index=screening_stages.MODES.index(mode), key=key + "-input-mode")
        if values["pose_input"] != screening_stages.SCORES:
            _saved_input(values, user, project_id, key)
            return values
    values.update(pose_input=screening_stages.SCORES, source_job="", source_step="")
    info, labels = {}, {}
    for task in (() if screen_connected else ("campaign", "ligand-docking")):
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
    if screen_connected:
        st.caption("Use the completed run from the connected active-learning screen.")
        field, direction, threshold = st.columns(3)
        values["connected_score_field"] = field.text_input("Score field", values["connected_score_field"], key=key + "-screen-score")
        values["connected_score_direction"] = direction.selectbox("Keep scores", ["lower", "higher"],
            index=int(values["connected_score_direction"] == "higher"), key=key + "-screen-direction",
            format_func=lambda value: "At or below" if value == "lower" else "At or above")
        values["connected_score_threshold"] = threshold.number_input(
            "Cutoff", value=values["connected_score_threshold"], placeholder="Set before running",
            step=.001, format="%.3f", key=key + "-screen-cutoff")
        _preset(screen_mode, values["connected_score_field"], values["connected_score_direction"], key + "-screen-cutoff")
        selected = []
    else:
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
                                        placeholder="Set before running", step=.001, format="%.3f", key=f"{key}-{reference}-cutoff")
        _preset(profile["mode"], score_field, comparison, f"{key}-{reference}-cutoff")
        picked.append({"source_job": reference, "field": score_field, "direction": comparison, "threshold": cutoff})
        chart = st.checkbox("Show full score distribution", key=f"{key}-{reference}-preview")
        if cutoff is not None or chart:
            _score_preview(profile, score_field, comparison, cutoff, chart=chart)
    values["docking_sources"] = picked
    library, targets = dataset_targets(user, project_id)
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

    with st.expander("Interaction tools and contact rules", expanded=bool(values["target_contacts"])):
        if worker_local:
            st.caption("Choose the interaction methods in the connected pose assessment step.")
        else:
            st.caption("Native runs by default. Choose which method applies the contact rules in Rank MD shortlist.")
            plip, pandamap = st.columns(2)
            values["run_plip"] = plip.checkbox("Also run PLIP", value=values.get("run_plip", True), key=key + "-plip")
            values["run_pandamap"] = pandamap.checkbox("Also run PandaMap", value=values.get("run_pandamap", True),
                                                      key=key + "-pandamap")
        st.caption("Use Either for a contact to either region. Add two required rules to require both regions.")
        _render_contact_rules(values, key)
        if st.checkbox("Choose a rule from a saved interaction view", key=key + "-contact-view"):
            receptor = next((info[reference]["receptor"] for reference in selected), None) if len(digests) == 1 else None
            if receptor is None and target and len(digests) <= 1:
                try:
                    receptor = library.structure_file(user, target)
                except (OSError, ValueError, PermissionError):
                    pass
            _reference_contact_picker(values, user, receptor, pharmacophore_query, key)
    values["pose_limit_per_run"] = st.number_input(
        "Maximum poses per input run", 0, 100000, int(values["pose_limit_per_run"]),
        help="Enter 0 to use every pose that passes its cutoff.", key=key + "-limit",
    )
    return values


def _render_contact_rules(values, key):
    import pandas as pd
    from mn_molecular_design_studio.docked_pose_shortlist import (
        CONTACT_MODES, CONTACT_REGIONS, CONTACT_TYPES, normalize_contact_rules,
    )

    columns = ["residue", "region", "mode", "atom", "interaction"]
    state = st.session_state.get(key + "-contact-base")
    if state is None:
        state = (0, normalize_contact_rules(values["target_contacts"]))
    revision, base = state
    # The editor's change record is relative to this stable base until a rule
    # has been added from Mol*. Then seed the next revision with the edited rows.
    base = [{**rule, "region": CONTACT_REGIONS[rule["region"]], "mode": CONTACT_MODES[rule["mode"]],
             "interaction": CONTACT_TYPES[rule["interaction"]]} for rule in base]
    starting = pd.DataFrame(base, columns=columns, dtype=str)
    contacts = st.data_editor(
        starting, num_rows="dynamic", key=f"{key}-contacts-{revision}",
        column_config={
            "residue": st.column_config.TextColumn("Author residue", required=True, help="For example A:277:SER."),
            "region": st.column_config.SelectboxColumn("Protein region", options=list(CONTACT_REGIONS.values()), default="Either"),
            "mode": st.column_config.SelectboxColumn(
                "Rule", options=list(CONTACT_MODES.values()), default="Prefer",
                help="Prefer affects rank. Require needs positive evidence. Avoid needs measured absence."),
            "atom": st.column_config.TextColumn("Exact atom (optional)"),
            "interaction": st.column_config.SelectboxColumn(
                "Evidence type", options=list(CONTACT_TYPES.values()), default=CONTACT_TYPES[""],
                help="Proximity measures distance to any heavy atom. Reported hydrogen bonds use the selected tool's rules."),
        },
    )
    regions = {label: code for code, label in CONTACT_REGIONS.items()}
    modes = {label: code for code, label in CONTACT_MODES.items()}
    interactions = {label: code for code, label in CONTACT_TYPES.items()}
    values["target_contacts"] = [
        {"residue": row["residue"], "region": regions.get(row["region"], "either"), "mode": modes.get(row["mode"], "prefer"),
         "atom": row["atom"], "interaction": interactions.get(row["interaction"], "")}
        for row in contacts.fillna("").to_dict("records") if row["residue"].strip()
    ]


def _reference_contact_picker(values, user, receptor, pharmacophore_query, key):
    import json
    from mn_molecular_design_studio.auth import accessible_project_ids
    from mn_molecular_design_studio.docked_pose_shortlist import normalize_contact_rules
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
    from mn_molecular_design_studio.engine.workflow_engine.workflows.pharmit_pose import load_reference
    from mn_molecular_design_studio.evaluations import file_digest
    from mn_molecular_design_studio.job_catalog import search_jobs
    from mn_molecular_design_studio.md_artifacts import safe_artifact_path
    from mn_molecular_design_studio.molecular_database_results import _authorized_run
    from mn_molecular_design_studio.quality_ui import render_ligand_pose_results
    from mn_molecular_design_studio.runtime import runs_root

    if receptor is None:
        st.info("Select docking results for one receptor or select its Dataset structure to open the contact viewer.")
        return
    receptor_digest = file_digest(receptor)
    digests = {receptor_digest}
    query = None
    if pharmacophore_query:
        try:
            path = resolve_stored_path(pharmacophore_query, must_exist=True)
            query = load_reference(path) if path else None
            if query and query["frame"]["receptor_sha256"] == receptor_digest:
                if original := query["frame"].get("reference_receptor_sha256"):
                    digests.add(original)
            elif query:
                st.caption("Choose a Pharmit query in the saved docking receptor frame to preview its features.")
                query = None
        except (OSError, ValueError) as exc:
            st.caption(str(exc))
    jobs = search_jobs(task_group="analysis", tools=["native_ligand_interactions", "plip", "pandamap"],
                       statuses=["completed", "succeeded"], limit=200, include_hidden=True,
                       access_owner_id=user["id"], accessible_project_ids=accessible_project_ids(user),
                       access_admin=user.get("role") == "admin")
    options = {}
    for job in jobs["items"]:
        run_id = job["run_id"]
        try:
            path, _, _, _, _ = _authorized_run(runs_root() / "analysis" / run_id, user)
            manifest_path = safe_artifact_path(path, "artifacts/analysis/batch_manifest.json")
            if manifest_path.stat().st_size > 16 * 1024 * 1024:
                continue
            manifest = json.loads(manifest_path.read_text())
            if any(item.get("receptor_digest") in digests for item in manifest.get("items", [])):
                options[run_id] = (path, job["tool"], job.get("campaign_name") or job.get("name") or job["tool"])
        except (OSError, ValueError, PermissionError):
            continue
    if not options:
        st.info("This receptor has no saved interaction analysis in the docking or reference pharmacophore frame.")
        return
    current = values.get("contact_reference_job_id")
    known_ids = list(options)
    run_id = st.selectbox("Reference interaction result", known_ids,
                          index=known_ids.index(current) if current in options else 0,
                          format_func=lambda value: f"{options[value][2]} · {value}", key=key + "-contact-reference")
    values["contact_reference_job_id"] = run_id
    path, method, _ = options[run_id]

    def add(rule):
        rules = normalize_contact_rules([*values["target_contacts"], rule])
        revision, _ = st.session_state.get(key + "-contact-base", (0, []))
        st.session_state[key + "-contact-base"] = (revision + 1, rules)
        values["target_contacts"] = rules
        st.success(f"Added {rule['residue']} as a preferred contact. Apply to save the rule.")

    available = render_ligand_pose_results(path, method, key + "-reference-contacts", user=user,
        receptor_digests=digests, reference_query=query, query_receptor=receptor.read_text() if query else None,
        add_contact_rule=add)
    if not available:
        st.info("The selected reference analysis has no saved atom-pair geometry to preview.")
