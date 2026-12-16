"""Choose an exact saved trajectory and topology from indexed MD production or completed jobs."""
import hashlib
from pathlib import Path
from urllib.parse import urlsplit

import streamlit as st

from mn_molecular_design_studio.cluster import config
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
from mn_molecular_design_studio.md_analysis_ui import (
    _list_accessible_md_jobs, _list_remote_md_jobs, remote_source_options, result_source_options,
)
from mn_molecular_design_studio.md_results_catalog import browse_records, indexed_production_segments, matching_studies
from mn_molecular_design_studio.md_sources import source_options_for_job
from mn_molecular_design_studio.molecular_database import MolecularDatabase


def _remote_job_ref(row):
    return config.artifact_uri(row["_md_source_node"], row["task_group"], row["run_id"])


def _remote_pairs(options):
    for option in options:
        topology = option["topology_relative_path"]
        identifier = option["option_id"].removesuffix("|topology:" + topology)
        label = option["label"].removesuffix(" · topology " + topology)
        yield {**option, "option_id": identifier, "label": label, "topologies": [topology]}


def _select_study(rows, *, key, initial):
    st.caption("Completed MD Results in this pipeline’s project.")
    query = st.text_input("Search MD Results", placeholder="Receptor, ligand, PDB ID, study or job",
                          key=key + "-search")
    filters = st.columns(4)
    engines = filters[0].multiselect("Engine", sorted({row["engine"] for row in rows}), key=key + "-engines")
    workstation = filters[1].selectbox("Workstation", ["", *sorted({row["workstation"] for row in rows if row["workstation"]})],
                                      format_func=lambda value: value or "All workstations", key=key + "-workstation")
    availability = filters[2].selectbox("Trajectory source", ["", "Available Results jobs", "Report or offline only"],
                                       format_func=lambda value: value or "Any status", key=key + "-availability")
    analysis = filters[3].selectbox("Analysis", ["", "Has linked analysis", "No linked analysis"],
                                   format_func=lambda value: value or "Any status", key=key + "-analysis")
    studies = matching_studies(rows, query=query, engines=engines, workstation=workstation,
                               availability=availability, analysis=analysis)
    if not studies:
        st.info("No MD Results match these filters.")
        return None
    active_key = key + "-active-production"
    previous = st.session_state.get(active_key)
    if any(row["id"] == previous for group in studies for row in group):
        initial = previous
    size = 20
    initial_page = next((index // size + 1 for index, group in enumerate(studies)
                         if any(row["id"] == initial for row in group)), 1)
    view = hashlib.sha256(repr((query, engines, workstation, availability, analysis)).encode()).hexdigest()[:10]
    browse, preview = st.columns([.43, .57], gap="medium")
    with browse:
        st.markdown("**Studies and replicas**")
        st.caption(f"{len(studies):,} studies or runs · {sum(map(len, studies)):,} matching entries")
        pages = (len(studies) - 1) // size + 1
        page = st.number_input("Study page", 1, pages, initial_page, key=f"{key}-page-{view}") if pages > 1 else 1
        groups = {records[0]["study_key"]: records for records in studies[(page - 1) * size:page * size]}
        default = next((i for i, records in enumerate(groups.values()) if any(row["id"] == initial for row in records)), None)

        def study_label(value):
            first = groups[value][0]
            count = len({entry["replica"] for entry in groups[value] if entry["replica"]})
            replicas_label = f"{count} matching {'replica' if count == 1 else 'replicas'}" if count else ""
            engine_labels = " / ".join(sorted({entry["engine"] for entry in groups[value]}))
            return " · ".join(filter(None, (first["title"], engine_labels, first["collection"], replicas_label)))

        choice = st.selectbox("Study or run", list(groups), index=default, format_func=study_label,
                              placeholder="Choose a study or run", key=f"{key}-study-{view}-{page}")
        if choice is None:
            preview.info("Select a study or run to preview its production files and saved analyses.")
            return None
        records = groups[choice]
        replicas = sorted({row["replica"] for row in records}, key=lambda value: (not bool(value), len(value), value))
        saved = next((row for row in records if row["id"] == initial), None)
        if replicas != [""]:
            replica = st.selectbox("Replica", replicas, index=replicas.index(saved["replica"]) if saved else 0,
                                  format_func=lambda value: f"Replica {value}" if value else "Replica unrecorded",
                                  key=f"{key}-replica-{choice}-{view}")
            records = [row for row in records if row["replica"] == replica]
        if records[0].get("segment_id"):
            segments = {row["id"]: row for row in records}

            def segment_label(value):
                row = segments[value]
                duration = row.get("duration")
                stage = "Continuation" if row.get("continuation_of") else "Production"
                if timeline := row.get("timeline"):
                    order = [part["segment_id"] for part in timeline["segments"]]
                    stage = f"Segment {order.index(row['segment_id']) + 1} of {len(order)}"
                return " · ".join(filter(None, (stage,
                    row["date"][:10], f"{duration:g} ns" if isinstance(duration, (int, float)) else "",
                    row["engine"], row["segment_id"][-8:])))

            chosen = st.selectbox("Production segment", list(segments),
                                  index=list(segments).index(initial) if initial in segments else 0,
                                  format_func=segment_label, key=f"{key}-record-{choice}-{records[0]['replica']}-{view}")
            row = segments[chosen]
        else:
            row = records[0]
    st.session_state[active_key] = row["id"]
    return row, preview


def select_md_result(params, *, user, project_id, key, indexed_record=None):
    if not project_id or not user:
        st.info("Choose the project that owns the MD Results.")
        return None
    from mn_molecular_design_studio.auth import is_development_mode
    from mn_molecular_design_studio.md_results_preview_ui import render_saved_analysis

    database = MolecularDatabase()
    records = indexed_production_segments(database, user, project_id) if database.path.is_file() else []
    token = st.session_state.get("studio-session-token") or ("development-mode" if is_development_mode() else "")
    local = _list_accessible_md_jobs(user, project_id)
    try:
        remote = _list_remote_md_jobs(user, project_id, token)
    except (OSError, RuntimeError, ValueError) as exc:
        st.warning(f"Could not list MD Results on other workstations: {exc}")
        remote = []
    jobs = {str(Path(row["run_dir"]).resolve()): row for row in local}
    jobs.update((_remote_job_ref(row), row) for row in remote)
    rows = browse_records(records, jobs)
    if not rows:
        st.info("No completed MD Results are accessible in this project.")
        return None
    saved_ref = params.get("source_run_dir") or ""
    if saved_ref and not saved_ref.startswith("cluster://"):
        saved_ref = str(resolve_stored_path(saved_ref, must_exist=True) or "")
    saved_option = params.get("option_id") or ""
    saved_segment = saved_option.split(":", 3)
    saved_record = next((row["id"] for row in rows if row["source"] == saved_ref
                        and (not row.get("segment_id") or len(saved_segment) == 4 and saved_segment[2] == row["segment_id"])), None)
    if indexed_record and all(row["id"] != indexed_record for row in rows):
        st.info("The selected production record is unavailable in this project.")
    chosen = _select_study(rows, key=key, initial=indexed_record or saved_record)
    if chosen is None:
        return None
    row, preview = chosen
    with preview:
        st.markdown("**Segment preview**")
        st.text(row["title"])
        duration = row.get("duration")
        st.caption(" · ".join(filter(None, (row["engine"], f"Replica {row['replica']}" if row["replica"] else "",
            f"{duration:g} ns" if isinstance(duration, (int, float)) else "", row["date"][:10], row["workstation"]))))
        if timeline := row.get("timeline"):
            chain = timeline["segments"]
            duration_total = timeline["duration"]
            st.markdown(f"**Replica total · {duration_total:g} ns**" if duration_total is not None
                        else "**Replica total · duration unverified**")
            scope = ("The selected trajectory is recorded as appended."
                     if timeline["appended_segment"] == row["segment_id"]
                     else "The file pair below is for the selected segment.")
            st.caption(f"{len(chain)} linked production segments. {scope}")
            with st.expander("Recorded replica timeline"):
                for index, part in enumerate(chain, 1):
                    length = f"{part['duration']:g} ns" if isinstance(part["duration"], (int, float)) else "Duration unrecorded"
                    st.text(f"Segment {index} · {length} · {part['engine']} · {part['date'][:10]}")
        source = row["source"]
        if not row["available"]:
            st.info("The owning Results job is unavailable. Any linked reports are listed below.")
            render_saved_analysis(database, user, row, token, key=key)
            return None

        job = jobs[source]
        selected_record = row if row.get("segment_id") else None
        if job.get("_md_remote"):
            serialized = remote_source_options(job, user, token, key=key, autoload=True)
            options = list(_remote_pairs(serialized)) if serialized is not None else None
        else:
            root = Path(source)
            try:
                options = [{**option, "topologies": [path.relative_to(root).as_posix()
                            for path in option["topology_paths"]],
                            "trajectory_relative_path": option["trajectory_path"].relative_to(root).as_posix()}
                           for option in source_options_for_job(job)]
            except (OSError, RuntimeError, ValueError) as exc:
                st.warning(f"The MD Results could not be opened: {exc}")
                options = None
        if options is None:
            render_saved_analysis(database, user, row, token, key=key)
            return None
        options = result_source_options(options, selected_record)
        if not options:
            st.info("The selected production has no verified trajectory and matching topology available in Results.")
            render_saved_analysis(database, user, row, token, key=key)
            return None

        segments = {option["option_id"]: option for option in options}
        identifiers = list(segments)
        choice_key = f"{key}-{row['id']}"
        if len(identifiers) == 1:
            identifier = identifiers[0]
        else:
            identifier = st.selectbox("Recorded trajectory", identifiers,
                                      index=identifiers.index(saved_option) if saved_option in segments else 0,
                                      format_func=lambda value: segments[value]["label"], key=choice_key + "-trajectory")
        selected = segments[identifier]
        trajectory = selected["trajectory_relative_path"]
        st.caption("Verified trajectory")
        st.text(Path(trajectory).name)
        topologies = list(dict.fromkeys(path for option in options if option["option_id"] == identifier
                                      for path in option["topologies"]))
        previous_topology = params.get("topology_relative_path")
        topology_names = [Path(path).name for path in topologies]
        topology = st.selectbox("Matching topology", topologies,
                                index=topologies.index(previous_topology) if previous_topology in topologies else 0,
                                format_func=lambda value: Path(value).name if topology_names.count(Path(value).name) == 1 else value,
                                key=choice_key + "-topology-" + identifier)
        with st.expander("File locations"):
            st.caption("Trajectory")
            st.text(trajectory)
            st.caption("Matching topology")
            st.text(topology)
        render_saved_analysis(database, user, row, token, key=key)
        label = f"{row['title']} · {Path(trajectory).name}"
        return {"source_run_dir": source, "option_id": identifier, "topology_relative_path": topology}, label


def trajectory_label(source):
    run = Path(urlsplit(source["source_run_dir"]).path).name
    trajectory = Path(source["option_id"].rsplit(":", 1)[-1]).name
    return f"{run} · {trajectory}"


def md_source_summary(params, label=None):
    """Show the sources imported into this step, using saved references on reopening."""
    from mn_molecular_design_studio.md_pipeline import source_selections

    try:
        selected = source_selections(params)
    except ValueError as exc:
        st.warning(str(exc))
        return None
    if not selected:
        st.caption("No MD result selected.")
        return None
    st.markdown(f"**{len(selected)} selected trajectories**" if len(selected) > 1 else "**Selected MD result**")
    for selection in selected:
        st.text(label if label and len(selected) == 1 else trajectory_label(selection))
        st.caption(f"Matching topology · {Path(selection['topology_relative_path']).name}")
    return {**selected[0], "md_selections": selected if len(selected) > 1 else []}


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
