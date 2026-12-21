"""Reusable setup tile for streamed analysis of an existing MD trajectory."""
from __future__ import annotations

from pathlib import Path
from typing import Any, Callable

import streamlit as st

from mn_molecular_design_studio.studio_layout import render_submission_checks, render_tool_header

from mn_molecular_design_studio.md_sources import source_options_for_job
from mn_molecular_design_studio.result_details_ui import render_result_details


def _list_accessible_md_jobs(user: dict[str, Any], project_id: str) -> list[dict[str, Any]]:
    from mn_molecular_design_studio.auth import accessible_project_ids, require_job_access
    from mn_molecular_design_studio.job_catalog import get_job_access_record, search_jobs
    from mn_molecular_design_studio.engine.workflow_engine.runtime import runs_root

    managed_runs_root = runs_root().expanduser().resolve(strict=True)

    filters = dict(
        task_group="ligand-md",
        statuses=["completed", "succeeded"],
        project_id=project_id,
        access_owner_id=str(user.get("id") or ""),
        accessible_project_ids=accessible_project_ids(user),
        access_admin=user.get("role") == "admin",
        limit=1000,
    )
    rows = []
    cursor = None
    while True:
        page = search_jobs(**filters, cursor=cursor)
        rows.extend(page["items"])
        cursor = page.get("next_cursor")
        if not cursor:
            break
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
    local_node = cluster_config.identity()
    output = []
    rows = []
    offset = 0
    while True:
        payload = shared_jobs(user, token=token, project_id=project_id, task_group="ligand-md",
                              statuses=["completed", "succeeded"], limit=1000, offset=offset)
        items = payload.get("items", [])
        rows.extend(items)
        offset += len(items)
        if not items or offset >= payload["total"]:
            break
    for row in rows:
        if str(row.get("task_group") or "") != "ligand-md":
            continue
        node_id = str(row.get("node_id") or "")
        if (not node_id or node_id == local_node or str(row.get("project_id") or "") != project_id
                or row.get("data_state", "present") != "present"):
            continue
        local_reference = str(row.get("local_reference") or f"{row['task_group']}/{row['run_id']}")
        row["_md_remote"] = True
        row["_md_cluster_job_id"] = str(row.get("cluster_job_id") or cluster_config.job_id(node_id, local_reference))
        row["_md_source_node"] = node_id
        row["_md_source_reference"] = local_reference
        output.append(row)
    return output


def remote_source_options(row, user, token, *, key, autoload=False):
    from mn_molecular_design_studio.cluster import ui as cluster_ui

    job_id = row["_md_cluster_job_id"]
    options_key = f"md-source-options-{user['id']}-{job_id}"
    operation_key = options_key + "-operation"
    if options_key not in st.session_state and operation_key not in st.session_state:
        if autoload or st.button("Load recorded segments from owning workstation", key=key + "-load"):
            try:
                operation = cluster_ui._request("/jobs/" + job_id + "/actions", token,
                                                {"action": "md_source_options"}, method="POST")
                st.session_state[operation_key] = operation["command_id"]
            except Exception as exc:
                st.error(f"Could not request source metadata: {exc}")
    if st.session_state.get(operation_key):
        _remote_source_options_fragment(token, operation_key, options_key)
    return st.session_state.get(options_key)


def _remote_source_options_fragment(token: str, operation_key: str, options_key: str) -> None:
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


def render_opengbsa_options(initial, *, key):
    """Render the OpenGBSA options shared by the tile and canvas step."""
    from mn_molecular_design_studio.engine.workflow_engine.workflows.opengbsa import (
        GB_MODELS, LCPO_TYPES, SA_MODELS, solvation_options, validate_options,
    )

    defaults = solvation_options(initial)
    columns = st.columns(3)
    model = columns[0].selectbox("Generalized Born model", GB_MODELS, index=GB_MODELS.index(defaults["gb_model"]),
                                 key=key + "-gb")
    surface = columns[1].selectbox("Surface area model", SA_MODELS, index=SA_MODELS.index(defaults["sa_model"]),
                                   key=key + "-sa")
    saved_device = initial.get("gpu_device", "auto") or "auto"
    use_gpu = initial.get("use_gpu", True) and saved_device.casefold() not in {"cpu", "none"}
    platform = columns[2].selectbox("Compute platform", ("CUDA", "CPU"), index=0 if use_gpu else 1,
                                    key=key + "-platform")
    columns = st.columns(3)
    start = columns[0].number_input("First frame (zero-based)", min_value=0,
                                    value=initial.get("frame_start", 0), step=1, key=key + "-first")
    stride = columns[1].number_input("Frame stride", min_value=1,
                                     value=initial.get("frame_stride", 1), step=1, key=key + "-stride")
    frames = columns[2].number_input("Maximum frames", min_value=1,
                                     value=initial.get("max_frames", 50), step=1, key=key + "-frames")
    decompose = st.checkbox("Per-residue decomposition", value=initial.get("per_residue_decomposition", False),
                            key=key + "-decompose")
    with st.expander("Solvent settings and frame selection"):
        amber = st.checkbox("Amber-compatible solvent settings", value=defaults["amber_compatible"],
                            key=key + "-amber", help="Use AmberTools conventions for Born radii and salt screening.")
        typing = st.selectbox("LCPO atom typing", LCPO_TYPES, index=LCPO_TYPES.index(defaults["lcpo_typing"]),
                              format_func={"amber": "Amber", "element": "Element and bonding"}.get,
                              disabled=surface != "LCPO", key=key + "-lcpo-typing")
        salt = st.number_input("Salt concentration (M)", min_value=0.0, max_value=2.0,
                               value=float(defaults["salt_concentration"]), step=0.01, key=key + "-salt")
        orders = ("equidistant", "sequential")
        order = st.selectbox("Frame selection", orders, index=orders.index(initial.get("frame_selection", "equidistant")),
                             key=key + "-order")
        end = st.number_input("Exclusive end frame", min_value=1, value=initial.get("frame_end"), step=1,
                              placeholder="Use the last recorded frame", key=key + "-end")
    with st.expander("Component selections"):
        ligand = st.text_input("Ligand selection (MDTraj)", value=initial.get("ligand_selection", ""), key=key + "-ligand",
                               help="Leave blank to use the saved topology's ligand identity, or enter a selection such as resname LIG.")
        receptor = st.text_input("Receptor selection (MDTraj)", value=initial.get("receptor_selection", ""),
                                 key=key + "-receptor", help="Leave blank to use the rest of the dry complex.")
    with st.expander("Compute settings"):
        cores = st.number_input("CPU worker limit", min_value=1, value=initial.get("cpu_cores"), step=1,
                                placeholder="Use Studio settings", key=key + "-cpu-cores")
        device = st.text_input("CUDA device", value=saved_device if saved_device.casefold() not in {"cpu", "none"} else "auto",
                               disabled=platform == "CPU", key=key + "-gpu-device")
    values = {"gb_model": model, "sa_model": surface, "frame_start": start, "frame_end": end,
              "frame_stride": stride, "max_frames": frames, "frame_selection": order, "salt_concentration": salt,
              "amber_compatible": amber, "lcpo_typing": typing, "ligand_selection": ligand, "receptor_selection": receptor,
              "per_residue_decomposition": decompose, "use_gpu": platform == "CUDA", "cpu_cores": cores,
              "gpu_device": (device.strip() or "auto") if platform == "CUDA" else "none"}
    try:
        validate_options(values)
    except ValueError as exc:
        st.error(str(exc))
        return values, False
    return values, True


@st.cache_data(max_entries=16, show_spinner=False)
def _topology_residue_names(path, modified_ns, size):
    from Bio.PDB.Polypeptide import is_aa
    from openmm.app import AmberPrmtopFile, CharmmPsfFile, PDBFile, PDBxFile

    suffix = Path(path).suffix.lower()
    parsers = {".pdb": PDBFile, ".ent": PDBFile, ".cif": PDBxFile, ".mmcif": PDBxFile,
               ".prmtop": AmberPrmtopFile, ".parm7": AmberPrmtopFile, ".psf": CharmmPsfFile}
    if suffix == ".gro":
        # GRO has no standalone bond topology in OpenMM. Use the fixed-width residue fields.
        from itertools import groupby

        with Path(path).open(encoding="utf-8") as handle:
            next(handle)
            atom_count = int(next(handle))
            entries = [(key[5:].strip(), sum(1 for _ in atoms)) for key, atoms in
                       groupby((next(handle) for _ in range(atom_count)), key=lambda row: row[:10])]
    elif suffix in parsers:
        topology = parsers[suffix](path).topology
        entries = [(residue.name, sum(1 for _ in residue.atoms())) for residue in topology.residues()]
    else:
        return None
    water = {"HOH", "WAT", "SOL", "H2O", "TIP3", "TIP3P", "SPC", "SPCE", "TIP4", "TIP4P", "TIP5P"}
    all_names = {name for name, _ in entries if name}
    candidates = {name for name, count in entries if count > 1 and name not in water
                  and name not in {"ACE", "NME", "NHE"} and not is_aa(name)}
    return all_names, sorted(candidates)


def render_md_analysis_options(initial, *, key, ligand_hint="", topology_path=None, pipeline_batch=False):
    """Return editable MD settings and the validated workflow parameters."""
    from mn_molecular_design_studio.md_pipeline import validate_analysis_parameters

    import re

    topology_names, ligand_names = None, []
    if topology_path is not None:
        try:
            info = Path(topology_path).stat()
            names = _topology_residue_names(str(topology_path), info.st_mtime_ns, info.st_size)
            if names is not None:
                topology_names, ligand_names = names
        except (ImportError, OSError, ValueError, RuntimeError, KeyError, StopIteration, IndexError):
            pass  # The worker validates the exact selected topology and MDTraj query.
    recorded = ligand_hint if topology_names is None or ligand_hint in topology_names else ""
    choices = list(dict.fromkeys([recorded, *ligand_names])) if recorded else ligand_names
    suggested = recorded or (choices[0] if len(choices) == 1 else "")
    selections = st.columns(2)
    ligand = selections[0].text_input(
        "Ligand atom selection (MDTraj syntax)", value=initial.get("ligand_selection", ""),
        key=key + "-ligand_selection",
        placeholder=f"Auto · resname {suggested}" if suggested else "Auto · detect from the topology",
        help="Leave blank for automatic selection, enter an MDTraj selection to override it, or enter `none` for protein-only analysis.",
    ).strip()
    if topology_names is not None and choices:
        selections[0].caption("Ligand candidates in this topology · " + ", ".join(choices))
    elif topology_names is not None:
        selections[0].caption("The topology contains protein and no apparent ligand. Auto uses protein-only analysis when the worker confirms this.")
    elif ligand_hint:
        selections[0].caption(f"Recorded ligand residue · {ligand_hint}")
    protein = selections[1].text_input("Protein atom selection (MDTraj syntax)",
                                   value=initial.get("protein_selection", "protein"), key=key + "-protein_selection").strip()
    columns = st.columns(3)
    stride = columns[0].number_input("Frame stride", min_value=1, max_value=100_000,
                                      value=initial.get("stride", 1), step=1, key=key + "-stride")
    start = columns[1].number_input("Window start (ns)", min_value=0.0, value=float(initial.get("start_ns", 0.0)),
                                    step=0.1, key=key + "-start_ns")
    end = columns[2].text_input("Window end (ns)", value=initial.get("end_ns", ""),
                                placeholder="Last recorded frame", key=key + "-end_ns").strip()
    st.caption("Window times follow the trajectory’s recorded time axis and can include equilibration time.")
    labels = {"auto": "Use the unit cell and bonded topology when available",
              "require": "Require unit-cell vectors and bonded connectivity",
              "none": "Use stored coordinates without periodic correction"}
    pbc = st.selectbox("Periodic-boundary handling", list(labels), format_func=labels.get,
                       index=list(labels).index(initial.get("pbc_mode", "auto")), key=key + "-pbc_mode")
    cutoff = st.number_input("Contact cutoff (Å)", min_value=0.1, max_value=20.0,
                             value=float(initial.get("contact_cutoff_angstrom", 4.5)), step=0.1, key=key + "-contact_cutoff_angstrom")
    with st.expander("Additional trajectory interaction methods"):
        st.caption("PLIP and PandaMap score the same selected frames using the dry protein–ligand complex.")
        protein_only = ligand.casefold() == "none"
        plip = st.checkbox("Run PLIP", value=initial.get("run_plip", False), key=key + "-run_plip", disabled=protein_only)
        pandamap = st.checkbox("Run PandaMap", value=initial.get("run_pandamap", False), key=key + "-run_pandamap", disabled=protein_only)
        charges = st.text_input(
            "Formal charges by topology atom name (optional JSON)",
            value=initial.get("ligand_formal_charges_json", ""), key=key + "-ligand_formal_charges_json",
            help='For known topology atom identities, enter e.g. {"N1": 1, "O2": -1}. Leave blank to use explicit topology charges.',
            disabled=protein_only,
        )
    with st.expander("Optional settings"):
        columns = st.columns(2)
        chunk = columns[0].number_input("Frames per chunk", min_value=1, max_value=10000,
                                        value=initial.get("chunk_size", 100), step=10, key=key + "-chunk_size")
        cores = 0 if pipeline_batch else columns[1].number_input(
            "CPU worker limit (0 uses Studio settings)", min_value=0, max_value=256,
            value=initial.get("cpu_cores", 0), step=1, key=key + "-cpu_cores",
        )
        interval = columns[0].text_input("DCD frame interval (ps)", value=initial.get("dcd_frame_interval_ps", ""),
                                         key=key + "-dcd_frame_interval_ps")
        first = columns[1].text_input("DCD first frame time (ps)", value=initial.get("dcd_first_time_ps", ""),
                                      key=key + "-dcd_first_time_ps")
    settings = {"ligand_selection": ligand, "protein_selection": protein, "stride": stride,
                "start_ns": start, "end_ns": end, "contact_cutoff_angstrom": cutoff, "pbc_mode": pbc,
                "run_plip": bool(plip and not protein_only), "run_pandamap": bool(pandamap and not protein_only),
                "ligand_formal_charges_json": "" if protein_only else charges,
                "chunk_size": chunk, "cpu_cores": cores, "dcd_frame_interval_ps": interval, "dcd_first_time_ps": first}
    try:
        if topology_names is not None and (query := re.fullmatch(r"resname\s+([A-Za-z0-9_]+)", ligand)):
            if query[1] not in topology_names:
                raise ValueError(f"Residue {query[1]} is absent from the selected topology.")
        return settings, validate_analysis_parameters(settings)
    except ValueError as exc:
        st.error(str(exc))
        return settings, None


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
    if not source:
        guide = render_tool_header(title, "Select a saved production segment for analysis.")
    project_id = str(source_job.get("project_id") or "") if source else project_selector("md-analysis")
    if opengbsa and source:
        st.caption("Select a saved production segment for MM/GBSA binding enthalpy, or connect an MD node to OpenGBSA in Pipeline Builder.")
    pipeline_button = "opengbsa-create-pipeline" if opengbsa else "md-analysis-create-pipeline"
    if not source and project_id and st.button(f"Use {title} in a pipeline", key=pipeline_button):
        from mn_molecular_design_studio.pipeline_graph import new_graph
        starter = "opengbsa_analysis" if opengbsa else "md_analysis"
        st.session_state["pipeline-pending-draft"] = {"project_id": project_id, "graph": new_graph(starter)}
        st.session_state["page"] = "Pipelines"
        st.rerun()
    if source:
        st.write("Analyze one selected MD production segment at a time. The source trajectory stays on its owning workstation and is mounted read-only; it is never downloaded into the analysis job.")
        st.caption("Each input file is treated as its own recorded segment. Previous and target durations are shown as lineage metadata and are not added together or presented as one continuous trajectory.")
    else:
        st.caption("Choose one production segment. The trajectory stays read-only on its owning workstation.")
        guide.write("Each file is a separate segment. Previous and target durations describe its history and are not added together.")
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

        remote_labels = [
            f"{row.get('campaign_name') or row.get('tool') or 'MD run'} · {row.get('job_code') or row.get('run_id')} · {row.get('node_name') or row.get('_md_source_node')}"
            for row in remote_jobs
        ]
        selected_remote_label = remote_labels[0] if source else st.selectbox("Source MD job", remote_labels, key="md-analysis-remote-source-job")
        row = remote_jobs[remote_labels.index(selected_remote_label)]
        remote_options = remote_source_options(row, user, token, key="md-analysis-remote", autoload=bool(source))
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
        settings, ready = render_opengbsa_options({}, key=key)
        ready = render_submission_checks(project_id, ("valid settings", ready), parameters=settings)
        if st.button("Run OpenGBSA", type="primary", disabled=not ready, key=key + "-run"):
            try:
                parameters = _source_parameters(selected, row, source_run_dir, topology_path, trajectory_path,
                                                relative_topology, relative_trajectory, is_remote=is_remote)
                parameters.update({name: value for name, value in settings.items() if value is not None})
                submit(schema, workflow_id, parameters, str(project_id), {"_execution": {"placement": "auto"}}, title)
            except (OSError, ValueError, RuntimeError) as exc:
                st.error(f"Could not start OpenGBSA: {exc}")
        return

    from mn_molecular_design_studio.md_pipeline import recorded_ligand_resname

    selected_ligand = recorded_ligand_resname(study)
    key = f"md-analysis-{selected['option_id']}"
    _, analysis = render_md_analysis_options({}, key=key, ligand_hint=selected_ligand,
                                            topology_path=topology_path if not is_remote else None)
    if analysis is not None and not analysis["ligand_selection"] and selected_ligand:
        analysis["ligand_resname_hint"] = selected_ligand
    settings: dict[str, Any] = {}
    try:
        from mn_molecular_design_studio.cluster import config as cluster_config
        if cluster_config.enabled():
            settings["_execution"] = {"placement": "auto"}
    except (ImportError, OSError, ValueError):
        pass

    ready = render_submission_checks(project_id, ("valid analysis settings", analysis is not None), parameters=analysis)
    if st.button("Run MD analysis", type="primary", disabled=not ready, key=key + "-run"):
        try:
            parameters = _source_parameters(selected, row, source_run_dir, topology_path, trajectory_path,
                                            relative_topology, relative_trajectory, is_remote=is_remote)
            submit(schema, workflow_id, {**parameters, **analysis}, str(project_id), settings, title)
        except (OSError, ValueError, RuntimeError) as exc:
            st.error(f"Could not start MD analysis: {exc}")
