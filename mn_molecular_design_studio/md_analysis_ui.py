"""Reusable setup tile for streamed analysis of an existing MD trajectory."""
from __future__ import annotations

from pathlib import Path
from typing import Any, Callable

import streamlit as st

from mn_molecular_design_studio.md_sources import source_options_for_job
from mn_molecular_design_studio.result_details_ui import render_result_details


def _list_accessible_md_jobs(user: dict[str, Any], project_id: str) -> list[dict[str, Any]]:
    from mn_molecular_design_studio.auth import accessible_project_ids, require_job_access
    from mn_molecular_design_studio.job_catalog import get_job_access_record, search_jobs
    from mn_molecular_design_studio.engine.workflow_engine.runtime import runs_root

    managed_runs_root = runs_root().expanduser().resolve(strict=True)

    rows = search_jobs(
        task_group="ligand-md",
        statuses=["completed", "succeeded"],
        project_id=project_id,
        access_owner_id=str(user.get("id") or ""),
        accessible_project_ids=accessible_project_ids(user),
        access_admin=user.get("role") == "admin",
        limit=1000,
    ).get("items", [])
    available: list[dict[str, Any]] = []
    for row in rows:
        group, run_id = str(row.get("task_group") or ""), str(row.get("run_id") or "")
        record = get_job_access_record(group, run_id)
        try:
            require_job_access(user, record)
        except PermissionError:
            continue
        if not record or str(record.get("project_id") or "") != str(project_id or ""):
            continue
        source_root = Path(str(row.get("run_dir") or ""))
        try:
            source_root = source_root.resolve(strict=True)
            source_root.relative_to(managed_runs_root)
        except (OSError, RuntimeError, ValueError):
            # Catalog summaries for another workstation intentionally carry no
            # local run_dir. Also reject a catalog path outside managed Results.
            continue
        if not source_root.is_dir():
            # Catalog summaries for another workstation intentionally carry no
            # local run_dir. The UI never pulls a large trajectory across peers.
            continue
        available.append(row)
    return available


def _list_remote_md_jobs(user: dict[str, Any], project_id: str, token: str) -> list[dict[str, Any]]:
    from mn_molecular_design_studio.cluster import config as cluster_config
    from mn_molecular_design_studio.cluster.service import shared_jobs

    if not cluster_config.enabled():
        return []
    payload = shared_jobs(
        user, token=token, project_id=project_id,
        statuses=["completed", "succeeded"], limit=1000,
    )
    local_node = cluster_config.identity()
    output = []
    for row in payload.get("items", []):
        if str(row.get("task_group") or "") != "ligand-md":
            continue
        node_id = str(row.get("node_id") or "")
        if not node_id or node_id == local_node or str(row.get("project_id") or "") != project_id:
            continue
        local_reference = str(row.get("local_reference") or f"{row['task_group']}/{row['run_id']}")
        row["_md_remote"] = True
        row["_md_cluster_job_id"] = str(row.get("cluster_job_id") or cluster_config.job_id(node_id, local_reference))
        row["_md_source_node"] = node_id
        row["_md_source_reference"] = local_reference
        output.append(row)
    return output


def _remote_source_options_fragment(row: dict[str, Any], token: str, operation_key: str, options_key: str) -> None:
    from mn_molecular_design_studio.cluster import ui as cluster_ui

    command_id = st.session_state.get(operation_key)
    if not command_id:
        return

    @st.fragment(run_every=2)
    def poll_source_metadata() -> None:
        try:
            operation = cluster_ui._request("/commands/" + str(command_id), token)
        except Exception as exc:
            st.warning(f"Could not reach the source workstation: {exc}")
            return
        if operation.get("status") == "failed":
            st.error(operation.get("error") or "The source workstation could not list this MD source.")
            if st.button("Retry source lookup", key=operation_key + "-retry"):
                st.session_state.pop(operation_key, None)
                st.rerun(scope="app")
            return
        if operation.get("status") != "completed":
            st.info("Waiting for the owning workstation to inspect the recorded MD source paths…")
            return
        response = operation.get("response") or {}
        options = response.get("source_options") if isinstance(response, dict) else None
        if not isinstance(options, list):
            st.error("The owner returned an unsupported MD source-options response.")
            return
        st.session_state[options_key] = options
        st.session_state.pop(operation_key, None)
        st.rerun(scope="app")

    poll_source_metadata()


def _portable_source_path(path: Path, source_run_dir: Path, row: dict[str, Any]) -> str:
    from mn_molecular_design_studio.engine.workflow_engine.runtime import runs_root

    resolved = path.resolve(strict=True)
    root = runs_root().expanduser().resolve(strict=True)
    try:
        relative = resolved.relative_to(root)
    except ValueError as exc:
        raise ValueError("The selected MD file is outside this workstation's managed Results.") from exc
    source_root = source_run_dir.expanduser().resolve(strict=True)
    if len(relative.parts) < 3 and resolved != source_root:
        raise ValueError("Select a file inside a managed Results job.")
    try:
        from mn_molecular_design_studio.cluster import config as cluster_config
        if cluster_config.enabled():
            return cluster_config.artifact_uri(cluster_config.identity(), relative.parts[0], relative.parts[1], "/".join(relative.parts[2:]))
    except (ImportError, OSError, ValueError):
        pass
    return str(resolved)


def result_source_options(options, selection):
    """Keep source options for the single production item chosen in Results."""
    if selection is None:
        return options
    if not selection.get("segment_id"):
        return [option for option in options if not option.get("lineage_known")]
    fields = ("study_id", "result_path", "trajectory_path")
    matched = []
    for option in options:
        if str((option.get("segment") or {}).get("run_id") or "") != str(selection["segment_id"]):
            continue
        receipt = {
            "study_id": (option.get("study") or {}).get("study_id"),
            "result_path": option.get("source_result_path"),
            "trajectory_path": option.get("trajectory_relative_path"),
        }
        if all(not selection.get(field) or str(selection[field]) == str(receipt[field]) for field in fields):
            matched.append(option)
    return matched


def _source_parameters(selected, row, source_run_dir, topology_path, trajectory_path,
                       relative_topology, relative_trajectory, *, is_remote):
    paths = (source_run_dir, topology_path, trajectory_path)
    if is_remote:
        source, topology, trajectory = map(str, paths)
    else:
        root = Path(source_run_dir).resolve(strict=True)
        source, topology, trajectory = (_portable_source_path(Path(path), root, row) for path in paths)
    return {
        "source_run_dir": source, "topology_path": topology, "trajectory_path": trajectory,
        "source_segments": [{**selected["segment"], "study_id": selected["study"].get("study_id"),
                             "trajectory_ref": relative_trajectory, "topology_ref": relative_topology,
                             "result_ref": selected.get("source_result_path") or ""}],
    }


def _opengbsa_options(key):
    from mn_molecular_design_studio.engine.workflow_engine.workflows.opengbsa import (
        GB_MODELS, LCPO_TYPES, SA_MODELS, solvation_options,
    )

    defaults = solvation_options({})
    columns = st.columns(3)
    model = columns[0].selectbox("Generalized Born model", GB_MODELS, index=GB_MODELS.index(defaults["gb_model"]),
                                 key=key + "-gb")
    surface = columns[1].selectbox("Surface area model", SA_MODELS, index=SA_MODELS.index(defaults["sa_model"]),
                                   key=key + "-sa")
    platform = columns[2].selectbox("Compute platform", ("CUDA", "CPU"), key=key + "-platform")
    columns = st.columns(3)
    start = int(columns[0].number_input("First frame (zero-based)", min_value=0, step=1, key=key + "-first"))
    stride = int(columns[1].number_input("Frame stride", min_value=1, step=1, key=key + "-stride"))
    frames = int(columns[2].number_input("Maximum frames", min_value=1, value=50, step=1, key=key + "-frames"))
    decompose = st.checkbox("Per-residue decomposition", key=key + "-decompose")
    with st.expander("Solvent settings and frame selection"):
        amber = st.checkbox("Amber-compatible solvent settings", value=defaults["amber_compatible"],
                            key=key + "-amber", help="Use AmberTools conventions for Born radii and salt screening.")
        typing = st.selectbox("LCPO atom typing", LCPO_TYPES, index=LCPO_TYPES.index(defaults["lcpo_typing"]),
                              format_func={"amber": "Amber", "element": "Element and bonding"}.get,
                              disabled=surface != "LCPO", key=key + "-lcpo-typing")
        salt = st.number_input("Salt concentration (M)", min_value=0.0, max_value=2.0,
                               value=defaults["salt_concentration"], step=0.01, key=key + "-salt")
        order = st.selectbox("Frame selection", ("equidistant", "sequential"), key=key + "-order")
    with st.expander("Component selections"):
        ligand = st.text_input("Ligand selection (MDTraj)", key=key + "-ligand",
                               help="Leave blank to use the saved topology's ligand identity, or enter a selection such as resname LIG.")
        receptor = st.text_input("Receptor selection (MDTraj)", key=key + "-receptor",
                                 help="Leave blank to use the rest of the dry complex.")
    return {"gb_model": model, "sa_model": surface, "frame_start": start, "frame_stride": stride,
            "max_frames": frames, "frame_selection": order, "salt_concentration": salt,
            "amber_compatible": amber, "lcpo_typing": typing,
            "ligand_selection": ligand, "receptor_selection": receptor,
            "per_residue_decomposition": decompose, "use_gpu": platform == "CUDA",
            "gpu_device": "auto" if platform == "CUDA" else "none"}


def render_md_analysis_setup(
    schema: dict[str, Any],
    *,
    user: dict[str, Any],
    owner_id: str | None = None,
    project_selector: Callable[..., str | None],
    submit: Callable[..., None],
    title: str = "MD Analysis",
    source: dict[str, Any] | None = None,
    workflow_id: str = "ligand.md.analysis",
) -> None:
    """Render the setup form and submit through the Studio workflow callback."""
    from mn_molecular_design_studio.auth import accessible_project_ids, is_development_mode
    owner_id = str(owner_id or user.get("id") or "")
    opengbsa = workflow_id == "ligand.md.opengbsa"
    source_job = source["job"] if source else {}
    source_selection = source["selection"] if source else None
    project_id = str(source_job.get("project_id") or "") if source else project_selector("md-analysis")
    if opengbsa:
        st.caption("Select a saved production segment for MM/GBSA binding enthalpy, or connect an MD node to OpenGBSA in Pipeline Builder.")
    elif not source:
        st.caption("This executable MD Analysis tool is also available as a visual pipeline step: Saved MD run → MD Analysis → Results.")
    pipeline_button = "opengbsa-create-pipeline" if opengbsa else "md-analysis-create-pipeline"
    if not source and project_id and st.button(f"Use {title} in a pipeline", key=pipeline_button):
        from mn_molecular_design_studio.pipeline_graph import new_graph
        starter = "opengbsa_analysis" if opengbsa else "md_analysis"
        st.session_state["pipeline-pending-draft"] = {"project_id": project_id, "graph": new_graph(starter)}
        st.session_state["page"] = "Pipelines"
        st.rerun()
    st.write("Analyze one selected MD production segment at a time. The source trajectory stays on its owning workstation and is mounted read-only; it is never downloaded into the analysis job.")
    st.caption("Each input file is treated as its own recorded segment. Previous and target durations are shown as lineage metadata and are not added together or presented as one continuous trajectory.")
    if not project_id:
        st.info("Select a project before choosing a source MD job.")
        return
    if project_id not in set(accessible_project_ids(user)) and user.get("role") != "admin":
        st.error("You do not have access to the selected project.")
        return
    try:
        jobs = [] if source_job.get("cluster_job_id") else _list_accessible_md_jobs(user, str(project_id))
        if source:
            jobs = [row for row in jobs if str(row.get("run_id")) == str(source_job.get("run_id"))]
    except Exception as exc:
        st.error(f"Could not load accessible MD Results jobs: {exc}")
        return
    token = str(st.session_state.get("studio-session-token") or ("development-mode" if is_development_mode() else ""))
    try:
        remote_jobs = [] if source and not source_job.get("cluster_job_id") else _list_remote_md_jobs(user, str(project_id), token)
        if source:
            remote_jobs = [row for row in remote_jobs if row["_md_cluster_job_id"] == source_job.get("cluster_job_id")]
    except Exception as exc:
        st.warning(f"Could not list MD jobs on other workstations: {exc}")
        remote_jobs = []
    if not jobs and not remote_jobs:
        st.info("The selected MD source job is unavailable." if source else "No completed MD source jobs are available in this project.")
        return
    modes = (["This workstation"] if jobs else []) + (["Other workstation"] if remote_jobs else [])
    mode = st.radio("MD source location", modes, horizontal=True, key="md-analysis-source-location") if len(modes) > 1 else modes[0]
    is_remote = mode == "Other workstation"
    if not is_remote:
        job_labels = [
            f"{row.get('campaign_name') or row.get('display_tool') or row.get('tool') or 'MD run'} · {row.get('job_code') or row.get('run_id')}"
            for row in jobs
        ]
        selected_job_label = job_labels[0] if source else st.selectbox("Source MD job", job_labels, key="md-analysis-source-job")
        row = jobs[job_labels.index(selected_job_label)]
        try:
            job_options = result_source_options(source_options_for_job(row), source_selection)
        except (OSError, ValueError, RuntimeError) as exc:
            st.error(f"Could not inspect source Results metadata: {exc}")
            return
        if not job_options:
            st.info("The selected production segment has no verified trajectory and matching topology." if source else
                    "This completed MD job has no exact, usable trajectory and topology pair in its recorded outputs.")
            return
        option_labels = [option["label"] for option in job_options]
        selected_option_label = st.selectbox("Production segment and trajectory", option_labels, key=f"md-analysis-source-segment-{row.get('run_id')}")
        selected = job_options[option_labels.index(selected_option_label)]
        if len(selected["topology_paths"]) > 1:
            topology_labels = [path.relative_to(Path(row["run_dir"]).resolve()).as_posix() for path in selected["topology_paths"]]
            default_index = next((i for i, label in enumerate(topology_labels) if Path(label).name.startswith("production")), 0)
            topology_label = st.selectbox("Topology for this trajectory", topology_labels, index=default_index,
                                          key=f"md-analysis-topology-{selected['option_id']}")
            topology_path = selected["topology_paths"][topology_labels.index(topology_label)]
        else:
            topology_path = selected["topology_paths"][0]
        trajectory_path = selected["trajectory_path"]
        relative_trajectory = trajectory_path.relative_to(Path(row["run_dir"]).resolve()).as_posix()
        relative_topology = topology_path.relative_to(Path(row["run_dir"]).resolve()).as_posix()
        source_run_dir = Path(str(row["run_dir"])).resolve(strict=True)
    else:
        from mn_molecular_design_studio.cluster import config as cluster_config
        from mn_molecular_design_studio.cluster import ui as cluster_ui

        remote_labels = [
            f"{row.get('campaign_name') or row.get('tool') or 'MD run'} · {row.get('job_code') or row.get('run_id')} · {row.get('node_name') or row.get('_md_source_node')}"
            for row in remote_jobs
        ]
        selected_remote_label = remote_labels[0] if source else st.selectbox("Source MD job", remote_labels, key="md-analysis-remote-source-job")
        row = remote_jobs[remote_labels.index(selected_remote_label)]
        operation_key = f"md-analysis-source-options-op-{row['_md_cluster_job_id']}"
        options_key = f"md-analysis-source-options-{row['_md_cluster_job_id']}"
        remote_options = st.session_state.get(options_key)
        if remote_options is None and not st.session_state.get(operation_key):
            if source or st.button("Load recorded segments from owning workstation", key=f"md-analysis-request-source-{row['_md_cluster_job_id']}"):
                try:
                    operation = cluster_ui._request(
                        "/jobs/" + row["_md_cluster_job_id"] + "/actions",
                        token,
                        {"action": "md_source_options"},
                        method="POST",
                    )
                    st.session_state[operation_key] = operation["command_id"]
                except Exception as exc:
                    st.error(f"Could not request source metadata: {exc}")
        if st.session_state.get(operation_key):
            _remote_source_options_fragment(row, token, operation_key, options_key)
        remote_options = st.session_state.get(options_key)
        if remote_options is None:
            st.caption("Only small source metadata is requested. Trajectory and topology files stay on the owning workstation.")
            return
        remote_options = result_source_options(remote_options, source_selection)
        if not remote_options:
            st.info("The source workstation found no usable trajectory and matching topology for this selection.")
            return
        option_labels = [str(option.get("label") or option.get("option_id")) for option in remote_options]
        selected_option_label = st.selectbox("Production segment and trajectory", option_labels, key=f"md-analysis-remote-segment-{row['_md_cluster_job_id']}")
        selected = dict(remote_options[option_labels.index(selected_option_label)])
        study = selected.get("study") if isinstance(selected.get("study"), dict) else {}
        selected["study"] = study
        selected["topology_paths"] = [selected["topology_relative_path"]]
        selected["trajectory_path"] = selected["trajectory_relative_path"]
        segment = selected.get("segment") if isinstance(selected.get("segment"), dict) else {}
        selected["segment"] = segment
        relative_trajectory = str(selected["trajectory_relative_path"])
        relative_topology = str(selected["topology_relative_path"])
        owner_node = str(row["_md_source_node"])
        source_run_dir = cluster_config.artifact_uri(owner_node, str(row["task_group"]), str(row["run_id"]))
        trajectory_path = cluster_config.artifact_uri(owner_node, str(row["task_group"]), str(row["run_id"]), relative_trajectory)
        topology_path = cluster_config.artifact_uri(owner_node, str(row["task_group"]), str(row["run_id"]), relative_topology)
        st.caption("Source metadata was resolved by the owner. No trajectory bytes were transferred.")
    study = selected["study"]
    segment = selected["segment"]
    st.markdown("**Source identity and ownership**")
    render_result_details(st, {
        "Compound": study.get("compound_name") or study.get("compound_id") or row.get("campaign_name") or "not recorded",
        "Target": study.get("target_pdb_id") or row.get("pdb_id") or "not recorded",
        "Pose": study.get("source_pose_id") or study.get("selected_ligand_key") or "not recorded",
        "Data owner": str(row.get("owner_id") or owner_id or "unknown"),
        "Project": str(row.get("project_id") or project_id),
        "Source workstation": row.get("node_name") or ("This workstation" if not is_remote else row.get("_md_source_node")),
    })
    duration = segment.get("segment_duration_ns")
    if duration is None:
        st.warning("The segment duration is unknown in the source records. The analysis window will use trajectory frame times and will not infer a duration from target duration or checkpoint lineage.")
    else:
        st.caption(f"Selected file segment: {duration:g} ns (recorded).")
    lineage = {
        "Original production run": segment.get("run_id"),
        "Continues from": segment.get("continuation_of_run_id") or "not recorded",
        "Previous total duration (ns)": segment.get("previous_duration_ns") if segment.get("previous_duration_ns") is not None else "not recorded",
        "Target total duration (ns)": segment.get("target_duration_ns") if segment.get("target_duration_ns") is not None else "not recorded",
        "Current file segment duration (ns)": duration if duration is not None else "unknown",
        "Trajectory appended in source": segment.get("trajectory_appended") if segment.get("trajectory_appended") is not None else "not recorded",
    }
    st.dataframe([{"Lineage field": key, "Recorded value": str(value)} for key, value in lineage.items()],
                 hide_index=True, width="stretch")
    if not selected.get("lineage_known"):
        st.info("This native MD job has no study manifest. The selected output is kept as one segment; unrecorded duration and continuation history remain unknown.")
    st.caption(f"Trajectory: {relative_trajectory}")
    st.caption(f"Topology: {relative_topology}")

    if opengbsa:
        key = f"opengbsa-{selected['option_id']}"
        settings = _opengbsa_options(key)
        if st.button("Run OpenGBSA", type="primary", key=key + "-run"):
            try:
                parameters = _source_parameters(selected, row, source_run_dir, topology_path, trajectory_path,
                                                relative_topology, relative_trajectory, is_remote=is_remote)
                submit(schema, workflow_id, {**parameters, **settings}, str(project_id),
                       {"_execution": {"placement": "auto"}}, title)
            except (OSError, ValueError, RuntimeError) as exc:
                st.error(f"Could not start OpenGBSA: {exc}")
        return

    selected_ligand = str(study.get("ligand_resname") or study.get("selected_ligand_resname") or "LIG")
    ligand_selection = st.text_input(
        "Ligand atom selection (MDTraj syntax)", value=f"resname {selected_ligand}",
        key=f"md-analysis-ligand-selection-{selected['option_id']}",
        help="Use the residue name or an MDTraj selection such as `resname LIG and not element H`.",
    ).strip()
    protein_selection = st.text_input(
        "Protein atom selection (MDTraj syntax)", value="protein",
        key=f"md-analysis-protein-selection-{selected['option_id']}",
    ).strip()
    control_cols = st.columns(4)
    with control_cols[0]:
        stride = int(st.number_input("Frame stride", min_value=1, max_value=100_000, value=1, step=1, key=f"md-analysis-stride-{selected['option_id']}"))
    with control_cols[1]:
        start_ns = float(st.number_input("Window start (ns)", min_value=0.0, value=0.0, step=0.1, key=f"md-analysis-start-{selected['option_id']}"))
    with control_cols[2]:
        cutoff = float(st.number_input("Contact cutoff (Å)", min_value=0.1, max_value=20.0, value=4.5, step=0.1, key=f"md-analysis-cutoff-{selected['option_id']}"))
    with control_cols[3]:
        chunk_size = int(st.number_input("Frames per chunk", min_value=1, max_value=10000, value=100, step=10, key=f"md-analysis-chunk-{selected['option_id']}"))
    full_window = st.checkbox("Analyze through the last recorded frame", value=True, key=f"md-analysis-full-window-{selected['option_id']}")
    if full_window:
        end_ns = None
    else:
        # Segment duration is elapsed length, while the analysis time axis can
        # be absolute (for example, OpenMM DCD firstStep includes equilibration).
        # Never use elapsed duration as an absolute end-time default.
        default_end = start_ns + 1.0
        end_ns = float(st.number_input("Window end (ns)", min_value=start_ns + 0.001, value=max(start_ns + 0.001, default_end), step=0.1, key=f"md-analysis-end-{selected['option_id']}"))
    st.caption("The analysis window uses the trajectory’s absolute time axis. For OpenMM DCD files this comes from the CHARMM header first step and interval, so it can include equilibration time before the production segment. The workflow does not reset timestamps to zero or join separate segment files.")
    pbc_mode = st.selectbox(
        "Periodic-boundary handling",
        ["auto", "require", "none"],
        format_func=lambda value: {
            "auto": "Use unit cell and bonded topology when available; otherwise keep stored coordinates",
            "require": "Require unit-cell vectors and bonded connectivity",
            "none": "Use stored coordinates without periodic correction",
        }[value],
        key=f"md-analysis-pbc-{selected['option_id']}",
    )
    cpu_cores = int(st.number_input("CPU worker limit (0 uses Studio settings)", min_value=0, max_value=256,
                                    value=0, step=1, key="md-analysis-cpu-cores",
                                    help="Applies to frame analysis on the workstation running the job."))
    with st.expander("Additional trajectory interaction methods"):
        st.caption("PLIP and PandaMap score the same selected frames using the dry protein–ligand complex. Native analysis includes its water bridges when available.")
        run_plip = st.checkbox("Run PLIP", key=f"md-analysis-plip-{selected['option_id']}")
        run_pandamap = st.checkbox("Run PandaMap", key=f"md-analysis-pandamap-{selected['option_id']}")
    if pbc_mode == "auto":
        st.caption("If the source has a periodic cell but its topology cannot safely unwrap protein/ligand molecules, the workflow fails instead of silently analyzing broken coordinates.")

    from mn_molecular_design_studio.md_pipeline import parse_ligand_formal_charges

    charge_input_valid = True
    with st.expander("Ligand interaction chemistry"):
        charge_input = st.text_input(
            "Formal charges by topology atom name (optional JSON)",
            key=f"md-analysis-charges-{selected['option_id']}",
            help='For known topology atom identities, enter e.g. {"N1": 1, "O2": -1}. Leave blank to use explicit topology charges.',
        )
        try:
            charges = parse_ligand_formal_charges(charge_input)
        except ValueError as exc:
            st.error(str(exc))
            charge_input_valid = False
    settings: dict[str, Any] = {}
    try:
        from mn_molecular_design_studio.cluster import config as cluster_config
        if cluster_config.enabled():
            settings["_execution"] = {"placement": "auto"}
    except (ImportError, OSError, ValueError):
        pass

    disabled = not ligand_selection or not protein_selection or not project_id or not charge_input_valid
    if st.button("Run MD analysis", type="primary", disabled=disabled, key=f"md-analysis-run-{selected['option_id']}"):
        try:
            parameters = {
                **_source_parameters(selected, row, source_run_dir, topology_path, trajectory_path,
                                     relative_topology, relative_trajectory, is_remote=is_remote),
                **({"ligand_formal_charges": charges} if charges is not None else {}),
                "ligand_selection": ligand_selection,
                "protein_selection": protein_selection,
                "stride": stride,
                "start_ns": start_ns,
                "end_ns": end_ns,
                "contact_cutoff_angstrom": cutoff,
                "pbc_mode": pbc_mode,
                "chunk_size": chunk_size,
                **({"cpu_cores": cpu_cores} if cpu_cores else {}),
                "run_plip": run_plip,
                "run_pandamap": run_pandamap,
            }
            submit(schema, workflow_id, parameters, str(project_id), settings, title)
        except (OSError, ValueError, RuntimeError) as exc:
            st.error(f"Could not start MD analysis: {exc}")
