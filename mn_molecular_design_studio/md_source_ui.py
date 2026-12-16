"""Choose an exact saved trajectory and topology from indexed MD production or completed jobs."""
from pathlib import Path
from urllib.parse import urlsplit

import streamlit as st

from mn_molecular_design_studio.cluster import config
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
from mn_molecular_design_studio.md_analysis_ui import (
    _list_accessible_md_jobs, _list_remote_md_jobs, remote_source_options, result_source_options,
)
from mn_molecular_design_studio.md_sources import indexed_production_segments, source_options_for_job
from mn_molecular_design_studio.molecular_database import MolecularDatabase


def _remote_job_ref(row):
    return config.artifact_uri(row["_md_source_node"], row["task_group"], row["run_id"])


def _matches_indexed_source(record, reference, row):
    if row["run_id"] != record["run_id"]:
        return False
    node = record["node_id"]
    return (not node and not row.get("_md_remote")
            or bool(node) and node == (urlsplit(reference).netloc or config.identity()))


def _remote_pairs(options):
    for option in options:
        topology = option["topology_relative_path"]
        identifier = option["option_id"].removesuffix("|topology:" + topology)
        label = option["label"].removesuffix(" · topology " + topology)
        yield {**option, "option_id": identifier, "label": label, "topologies": [topology]}


def select_md_result(params, *, user, project_id, key, indexed_record=None):
    if not project_id or not user:
        st.info("Choose the project that owns the MD Results.")
        return None
    from mn_molecular_design_studio.auth import is_development_mode

    database = MolecularDatabase()
    records = indexed_production_segments(database, user, project_id) if database.path.is_file() else []
    indexed = {record["id"]: record for record in records}
    token = st.session_state.get("studio-session-token") or ("development-mode" if is_development_mode() else "")
    local = _list_accessible_md_jobs(user, project_id)
    try:
        remote = _list_remote_md_jobs(user, project_id, token)
    except (OSError, RuntimeError, ValueError) as exc:
        st.warning(f"Could not list MD Results on other workstations: {exc}")
        remote = []
    jobs = {str(Path(row["run_dir"]).resolve()): row for row in local}
    jobs.update((_remote_job_ref(row), row) for row in remote)
    saved_ref = params.get("source_run_dir") or ""
    if saved_ref and not saved_ref.startswith("cluster://"):
        saved_ref = str(resolve_stored_path(saved_ref, must_exist=True) or "")
    saved_job = jobs.get(saved_ref)
    saved_option = params.get("option_id") or ""
    saved_segment = saved_option.split(":", 3)
    saved_record = next((rec["id"] for rec in records if saved_job and len(saved_segment) == 4
                         and saved_segment[0] == "study" and saved_segment[2] == rec["segment_id"]
                         and _matches_indexed_source(rec, saved_ref, saved_job)), None)

    modes = ["Indexed production segments", "Completed MD jobs"]
    if indexed_record and indexed_record not in indexed:
        st.info("The selected production record is unavailable in this project.")
    mode = st.radio("Browse MD Results", modes, index=int(not indexed_record and (bool(saved_job and not saved_record) or not indexed)),
                    horizontal=True, key=key + "-mode")
    st.caption("Showing completed MD Results in this pipeline’s project.")
    selected_record = None
    if mode == "Indexed production segments":
        if not indexed:
            st.info("This project has no indexed MD production segments. Check Completed MD jobs for standalone runs.")
            return None
        record_ids = list(indexed)
        initial = indexed_record or saved_record
        chosen = st.selectbox("Indexed production segment", record_ids,
                              index=record_ids.index(initial) if initial in indexed else None,
                              format_func=lambda value: indexed[value]["label"], key=key + "-record",
                              placeholder="Search by receptor, ligand, engine or replica")
        if chosen is None:
            return None
        selected_record = indexed[chosen]
        source = next((ref for ref, row in jobs.items() if _matches_indexed_source(selected_record, ref, row)), None)
        if source is None:
            st.info("The production record is indexed, but its Results job is unavailable. The trajectory can be selected once the owning Results job is accessible.")
            return None
    else:
        if not jobs:
            st.info("No completed MD Results are accessible in this project.")
            return None
        refs = list(jobs)

        def label(ref):
            row = jobs[ref]
            title = row.get("campaign_name") or row.get("display_tool") or row.get("tool") or "MD run"
            workstation = config.display_name(row.get("node_name") or row.get("_md_source_node") or "This workstation")
            return f"{title} · {row.get('job_code') or row['run_id']} · {workstation}"

        source = st.selectbox("Completed MD job", refs, index=refs.index(saved_ref) if saved_ref in jobs else None,
                              format_func=label, key=key + "-job", placeholder="Search completed MD jobs")
        if source is None:
            return None

    job = jobs[source]
    remote_source = job.get("_md_remote")
    if remote_source:
        options = remote_source_options(job, user, token, key=key, autoload=selected_record is not None)
        if options is None:
            return None
        options = list(_remote_pairs(options))
    else:
        root = Path(source)
        try:
            options = [{**option, "topologies": [path.relative_to(root).as_posix()
                        for path in option["topology_paths"]]} for option in source_options_for_job(job)]
        except (OSError, RuntimeError, ValueError) as exc:
            st.warning(f"The MD Results could not be opened: {exc}")
            return None
    options = result_source_options(options, selected_record)
    if not options:
        st.info("The selected production has no verified trajectory and matching topology available in Results.")
        return None

    segments = {option["option_id"]: option for option in options}
    identifiers = list(segments)
    choice_key = f"{key}-{job.get('_md_cluster_job_id') or job['run_id']}-{(selected_record or {}).get('id', 'job')}"
    chosen = st.selectbox("Recorded production segment", identifiers,
                          index=identifiers.index(saved_option) if saved_option in segments else 0,
                          format_func=lambda value: segments[value]["label"], key=choice_key + "-segment")
    topologies = list(dict.fromkeys(path for option in options if option["option_id"] == chosen
                                  for path in option["topologies"]))
    previous_topology = params.get("topology_relative_path")
    topology = st.selectbox("Matching topology", topologies,
                            index=topologies.index(previous_topology) if previous_topology in topologies else 0,
                            key=choice_key + "-topology-" + chosen)
    workstation = config.display_name(job.get("node_name") or job.get("_md_source_node") or "This workstation")
    st.caption(f"Source workstation · {workstation}. Studio reads this trajectory and topology in place.")
    return {
        "source_run_dir": source, "option_id": chosen, "topology_relative_path": topology,
    }, segments[chosen]["label"]


def md_source_summary(params, label=None):
    """Show the source imported into this step, using the saved reference on reopening."""
    fields = ("source_run_dir", "option_id", "topology_relative_path")
    if not all(params.get(field) for field in fields):
        st.caption("No MD result selected.")
        return None
    run = Path(urlsplit(params["source_run_dir"]).path).name
    trajectory = Path(params["option_id"].rsplit(":", 1)[-1]).name
    st.markdown("**Selected MD result**")
    st.text(label or f"{run} · {trajectory}")
    st.caption(f"Matching topology · {Path(params['topology_relative_path']).name}")
    return {field: params[field] for field in fields}


def remote_ligand_hint(source, owner_id):
    """Reuse authorized metadata from a remote segment selected in this session."""
    from mn_molecular_design_studio.md_pipeline import recorded_ligand_resname

    parsed = urlsplit(source["source_run_dir"])
    if parsed.scheme != "cluster":
        return ""
    job_id = config.job_id(parsed.netloc, parsed.path.lstrip("/"))
    rows = st.session_state.get(f"md-source-options-{owner_id}-{job_id}", [])
    expected = source["option_id"] + "|topology:" + source["topology_relative_path"]
    selected = next((option for option in rows if option["option_id"] == expected), {})
    return recorded_ligand_resname(selected.get("study"))
