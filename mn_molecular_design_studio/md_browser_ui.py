"""MD study exploration without transferring trajectories into the SQL browser."""
from __future__ import annotations

import hashlib
import json
from collections import Counter
from html import escape
from pathlib import Path

import streamlit as st

from mn_molecular_design_studio.result_details_ui import render_result_details
from mn_molecular_design_studio.md_browser import (
    MDArtifactReader, endpoint_segments, experiment_overview, ligand_atom_block, matching_study,
    refresh_requests, report_choices, report_label, segment_observations, snapshot_references, study_observations,
)
from mn_molecular_design_studio.md_results_ui import (
    _endpoint_rows, _finite, _render_analysis_report, _render_endpoint_details, _render_structural_dynamics,
)


def _study_choice(label, options, *, key, index=0, format_func=str, **display):
    """Streamlit discards widgets when another row or a filter hides this study."""
    recent = st.session_state.setdefault("md-browser-controls", {})
    previous = recent.pop(key, None)
    if previous in options:
        index = options.index(previous)
    if key in st.session_state and st.session_state[key] not in options:
        st.session_state.pop(key)
    chosen = st.selectbox(label, options, key=key, index=index, format_func=format_func, **display)
    recent[key] = chosen
    if len(recent) > 80:
        recent.pop(next(iter(recent)))
    return chosen


def _remember(key, value):
    st.session_state.setdefault("md-browser-controls", {})[key] = value
    st.session_state.pop(key, None)


def _open_report(prefix, identifier, replica, contacts_key=None):
    _remember(prefix + "-overview-report", identifier)
    _remember(prefix + "-report-replica", int(replica))
    st.session_state[prefix + "-section"] = "Overview · all replicas"
    if contacts_key:
        chart_key = prefix + "-matrix-" + identifier
        st.session_state[prefix + "-report-view-" + identifier] = "Interactions"
        origin = st.session_state.pop("ensemble-contact-origin", {})
        if origin.get("chart") == chart_key and origin.get("segment") == contacts_key:
            for suffix, value in origin["filters"].items():
                st.session_state[chart_key + suffix] = value
        kind = st.session_state.get(contacts_key + "-type")
        if kind and kind != "all":
            st.session_state[chart_key + "-type"] = kind
        st.session_state[chart_key + "-pick"] = st.session_state.get(contacts_key + "-residue")


def _open_segment(prefix, replica, identifier, contacts_key=None, chart_key=None):
    _remember(prefix + "-replica-None", str(replica))
    _remember(prefix + "-production-" + str(replica), identifier)
    st.session_state[prefix + "-section"] = "Contacts" if contacts_key else "Dynamics"
    if contacts_key:
        filters = {suffix: st.session_state[chart_key + suffix] for suffix in ("-region", "-cutoff", "-band")
                   if chart_key + suffix in st.session_state}
        st.session_state["ensemble-contact-origin"] = {"segment": contacts_key, "chart": chart_key, "filters": filters}
        st.session_state[contacts_key + "-pick"] = st.session_state.get(chart_key + "-residue")
        st.session_state[contacts_key + "-type"] = st.session_state.get(chart_key + "-type", "all")


def _reader(database, user, index, outcome, observation):
    original = next(row for row in outcome["originals"] if row["observation_id"] == observation["id"])
    run = index["runs"][original["run_key"]]

    def fetch(source, relative, description):
        from mn_molecular_design_studio.cluster import config
        from mn_molecular_design_studio.cluster.ui import _fetch_remote_artifact_text

        token = st.session_state.get("studio-session-token") or ""
        if not token:
            return None
        identifier = config.job_id(source[0], source[1] + "/" + source[2])
        key = hashlib.sha256(json.dumps([user["id"], *source, relative,
            observation["context"].get("source_summary_sha256")]).encode()).hexdigest()
        return _fetch_remote_artifact_text(identifier, relative, token, "md-browser-fetch-" + outcome["id"] + "-" + key, description)

    return MDArtifactReader(database, user, observation, run, fetch_text=fetch)


def _summary_table(observations):
    return [{"Analysis": row["namespace"], "Replica": str(row["context"].get("replica_index") or "—"),
        "Source segment": row["context"].get("source_production_run_id") or "Not recorded",
        "Measurement": key.replace("_", " "), "Value": value}
        for row in observations for key, value in row["metrics"].items()]


def _section(payload, field):
    value = payload.get(field)
    if value is None:
        return {}
    if not isinstance(value, dict):
        raise ValueError("Stored MD " + field + " must be a JSON object.")
    return value


def _thermodynamics(analytics):
    thermo = _section(analytics, "thermodynamics")
    for field, label in (("temperature_k", "Temperature (K)"), ("density_gcm3", "Density (g/cm³)"),
                         ("potential_energy_kjmol", "Potential energy (kJ/mol)"), ("volume_nm3", "Volume (nm³)")):
        times, values = thermo.get("time_ps"), thermo.get(field)
        if not isinstance(times, list) or not isinstance(values, list):
            continue
        stride = max(1, (min(len(times), len(values)) + 1999) // 2000)
        points = [{"Time (ns)": _finite(time) / 1000, label: _finite(value)}
            for time, value in list(zip(times, values))[::stride] if _finite(time) is not None and _finite(value) is not None]
        if points:
            st.markdown("**" + label + "**")
            st.line_chart(points, x="Time (ns)", y=label)
    st.caption("Long thermodynamic series are sampled for display only; the saved report is unchanged.")


def _contact_plot(structural, prefix, *, visible_sites=None):
    from .md_atom_interactions import INTERACTIONS, interaction_residues
    from .residue_charts import trajectory_chart

    measured = [row for row in interaction_residues(structural) if row["occupancies"]]
    picked = trajectory_chart(measured, prefix, visible_sites=visible_sites) if measured else None
    # Keep access to legacy fields outside the classified interaction vocabulary.
    rows = _section(structural, "contacts").get("residues") or []
    if not isinstance(rows, list):
        raise ValueError("Stored contact residues must be a list.")
    fields = sorted({field for row in rows if isinstance(row, dict) for field, value in row.items()
        if "occupancy" in field and _finite(value) is not None})
    if measured:
        classified = {field for _, field, _ in INTERACTIONS.values()}
        fields = [field for field in fields if field not in classified]
    if fields:
        field = st.selectbox("Contact occupancy plot", fields,
            index=fields.index("contact_occupancy") if "contact_occupancy" in fields else 0,
            format_func=lambda value: value.replace("_", " "), key=prefix + "-contact-plot")
        points = [{"Residue": str(row["residue"]), "Occupancy": _finite(row[field])}
            for row in rows if isinstance(row, dict) and row.get("residue") and _finite(row.get(field)) is not None]
        if points:
            st.bar_chart(points, x="Residue", y="Occupancy")
    return picked


def _render_study_overview(database, user, index, outcome, observations, prefix, *, ensemble=False):
    from .ensemble_reports import linked_productions, replica_series, report_labels, window_label
    from .ensemble_plots_ui import report_curves, render_report_curve

    choices = report_choices(observations, category="analysis")
    if not choices:
        st.info("No saved multi-replica analysis is attached to this study. Individual production reports remain available under Dynamics and Contacts.")
        return
    lookup = {row["id"]: row for row in choices}
    labels = report_labels(choices)
    controls = st.container(horizontal=True, vertical_alignment="bottom", gap="xsmall",
                            key="ensemble-report-picker" if ensemble else None)
    with controls:
        chosen = _study_choice("Saved analysis" if ensemble else "Stored overview report", list(lookup),
                               format_func=labels.get, key=prefix + "-overview-report")
    observation = lookup[chosen]
    reader = _reader(database, user, index, outcome, observation)
    report = reader.report()
    if report is None:
        st.info("The overview report is loading or unavailable. You can still inspect the individual reports and saved measurements.")
        return
    if ensemble and report.get("schema_version") == 1 and "source" in report and "units" in report:
        st.caption("This is an individual trajectory analysis. Open Dynamics for the source segment.")
        _render_analysis_report(st, report, text_loader=reader.text, key_prefix=prefix + "-overview-" + chosen)
        return
    linked = linked_productions(report, observations)
    production = None
    view = None
    interaction = None
    if ensemble:
        if not linked:
            st.warning("No successful replicas are verified for this analysis. Check Measurements or Provenance.")
            return
        series = replica_series(report, linked)
        # Apply the same source checks when switching back to the original plot matrix.
        report = {**report, "replica_series": list(series.values())}
        options = report_curves(series)
        with controls:
            focus = _study_choice("Follow replica", sorted(linked), key=prefix + "-report-replica", width=110)
        production = linked[focus]
        can_open = production in report_choices(observations, replica=str(focus))
        count = "1 replica" if len(linked) == 1 else f"{len(linked)} replicas"
        segment = str(production["context"]["source_production_run_id"])[-8:]
        st.caption(f"{window_label(report)} · {count}  |  Following replica {focus} · segment {segment}")
        if can_open:
            # Keep the ordinary Dynamics, Contacts and structure controls on this report's exact source.
            _remember(prefix + "-replica-None", str(focus))
            _remember(prefix + "-production-" + str(focus), production["id"])
        from .ensemble_dynamics_ui import fluctuation_view, rmsf_values
        from .ensemble_energy_ui import report_link

        views = (["Curves"] if options else []) + (["Interactions"] if report.get("contact_consensus") else [])
        if any(any(v is not None for v in rmsf_values(row)) for row in series.values()):
            views.append("Fluctuations")
        views += ["Plot matrix"]
        with st.container(horizontal=True, vertical_alignment="center"):
            view_key = prefix + "-report-view-" + chosen
            if st.session_state.get(view_key) not in views:
                st.session_state[view_key] = views[0]
            view = st.segmented_control("Report view", views, required=True, key=view_key, label_visibility="collapsed")
            if view == "Curves":
                field = _study_choice("Measurement", list(options), key=prefix + "-metric",
                                      format_func=lambda f: options[f][0], label_visibility="collapsed")
        if view == "Curves":
            render_report_curve(series, field, options[field][1], linked, focus)
        chart_key = prefix + "-matrix-" + chosen
        contacts_key = None
        if view == "Fluctuations":
            interaction = fluctuation_view(series, focus, chart_key, "Interactions" in views)
        if view == "Interactions":
            from .ensemble_interactions_ui import overview

            interaction = overview(report, series, linked, focus, prefix, chart_key)
            contacts_key = prefix + "-contacts-" + str(production["context"]["source_production_run_id"]) + "-" + str(focus)
        report_link(observations, production, prefix, chosen, view, interaction)
        controls.button("Open contacts" if contacts_key else "Open segment",
                        icon=":material/arrow_forward:", key=prefix + "-open-segment",
                        on_click=_open_segment, args=(prefix, focus, production["id"], contacts_key, chart_key),
                        disabled=not can_open, help="Inspect the saved production report for this replica.")
    if not ensemble:
        _overview_interactions(report, prefix + "-matrix-" + chosen)
    if not ensemble or view == "Plot matrix":
        _render_analysis_report(st, report, text_loader=reader.text, key_prefix=prefix + "-overview-" + chosen)
    with st.expander("Overview source and production IDs"):
        render_result_details(st, {"Source report": observation["context"], "Replicas": report.get("replicas"),
                                   "Analysis window": report.get("analysis_window")})
    return production, interaction


def _overview_interactions(report, key):
    from .md_plot_matrix import contact_rows, replica_ids
    from .residue_charts import trajectory_chart

    entries = report.get("contact_consensus")
    limit = len(entries) if isinstance(entries, list) else 0
    consensus = contact_rows(report, limit=limit)
    if any(row["occupancies"] for row in consensus):
        with st.expander("Interaction explorer · compare replicas"):
            replicas = {i: contact_rows(report, i, limit=limit) for i in replica_ids(report)}
            trajectory_chart(consensus, key, replicas)


def duration_bars(chains, maximum):
    if not chains:
        st.caption("No recorded production chains to plot.")
        return
    lines = []
    counts = Counter(row["replica"] for row in chains)
    seen = Counter()
    for row in chains:
        value = row["duration_ns"]
        text = f"{value:g} ns" if value is not None else "Unknown"
        width = 100 * value / maximum if value is not None and maximum else 0
        replica = row["replica"]
        seen[replica] += 1
        suffix = f" · chain {seen[replica]}" if counts[replica] > 1 else ""
        lines.append(f'<div class="es-track"><span>Replica {escape(replica)}{suffix}</span>'
                     f'<div class="es-rail"><i style="width:{width:.3f}%"></i></div>'
                     f'<span>{text}</span></div>')
    st.html("".join(lines))


def _render_experiment(overview):
    if overview["preparations"]:
        with st.expander("Preparation"):
            for preparation in overview["preparations"]:
                st.markdown("**Preparation " + preparation["run_id"] + "**")
                render_result_details(st, preparation.get("compatibility_contract") or preparation)
    if overview["production"]:
        st.markdown("**Production**")
        st.dataframe([{"Replica": row["replica"], "Production segments": len(row["segments"]),
            "Completed duration (ns)": row["duration_ns"],
            "Production jobs in order": " → ".join(row["segments"])} for row in overview["production"]],
            hide_index=True, use_container_width=True)

    if overview["analyses"]:
        st.markdown("**Trajectory analysis**")
        st.dataframe([{"Analysis job": row["run_id"], "Recorded": str(row["recorded_at"])[:10]}
            for row in overview["analyses"]], hide_index=True, use_container_width=True)

    if overview["endpoint_energies"]:
        st.markdown("**Endpoint energy**")
        st.dataframe([{"Replica": row["replica"], "Method": row["method"],
            "ΔG (kcal/mol)": row["delta_g_bind_kcal_mol"],
            "Scope": "Linked production segments" if len(row["source_segment_ids"]) > 1 else "Production job",
            "Calculation": row["run_id"]} for row in overview["endpoint_energies"]],
            hide_index=True, use_container_width=True)


def _sections(observations, production, *, allow_overview=True):
    sections = ["Experiment"]
    if allow_overview and report_choices(observations, category="analysis"):
        sections.append("Overview · all replicas")
    if production:
        sections.extend(["Dynamics", "Contacts", "Thermodynamics"])
    if any(row["namespace"].startswith("md.mmgbsa") for row in observations):
        sections.append("Endpoint energy")
    return [*sections, "SQL summary", "Provenance"]


def render_md_study(database, user, index, entry, selection, *, show_structure=True, ensemble_name=""):
    outcome = entry["outcome"]
    from mn_molecular_design_studio.data_browser import concise_result_label

    if ensemble_name:
        from .browser_home_ui import _plain

        st.subheader(_plain(ensemble_name))
    else:
        st.markdown("### Molecular dynamics")
        st.markdown("**" + concise_result_label(outcome) + "**")
    observations = study_observations(database, user, outcome)
    if not observations:
        st.info("No MD observations remain accessible. Refresh saved results.")
        return None
    prefix = "md-browser-" + outcome["id"]
    source = outcome["primary"].get("md") or {}
    pose = source.get("source_pose_id")
    if pose:
        st.caption("Recorded starting pose · " + " · ".join(str(item) for item in
            (source.get("source_tool"), pose) if item))
    else:
        st.caption("Starting pose ID not recorded.")
    has_production = any(row["namespace"] == "md.production" or
                         row["context"].get("workflow_role") == "molecular_dynamics" for row in observations)
    measurements = "Measurements"
    if not has_production:
        st.info("This study has saved analyses but no production record. "
                f"Open {measurements} to see the saved values.")
    whole_study = False
    if ensemble_name:
        sections = _sections(observations, report_choices(observations), allow_overview=has_production)
        names = {"Experiment": "Summary", "Overview · all replicas": "All replicas", "SQL summary": measurements,
                 "Dynamics": "Segment plots", "Contacts": "Segment contacts"}
        section_key = prefix + "-section"
        if st.session_state.get(section_key) not in sections:
            st.session_state[section_key] = "Experiment"
        with st.container(horizontal=True, vertical_alignment="center", gap="xsmall", key="ensemble-navigation"):
            category = st.pills("Explore study", sections, required=True, wrap=True, width="stretch",
                                format_func=lambda key: names.get(key, key), key=section_key, label_visibility="collapsed")
            whole_study = category in {"Experiment", "Overview · all replicas", "Endpoint energy", "SQL summary", "Provenance"}
            refresh = False
            if show_structure or category not in {"Experiment", "SQL summary", "Provenance"}:
                refresh = st.button("Refresh", icon=":material/refresh:", key=prefix + "-refresh",
                                    help="Refresh reports and retry failed transfers.")
        if show_structure and whole_study and has_production and category not in {"Overview · all replicas", "Endpoint energy"}:
            st.caption("Replica and segment control the structure. This section covers the whole study.")
    linked_view = bool(ensemble_name) and category == "Overview · all replicas"
    energy_view = bool(ensemble_name) and category == "Endpoint energy"
    show_controls = not (linked_view or energy_view) and (show_structure or not whole_study)
    replicas = sorted({str(row["context"]["replica_index"]) for row in observations
        if row["context"].get("replica_index") is not None}, key=lambda value: (len(value), value))
    if not show_controls:
        replicas = []
    chosen_replica = selection.get("md_replica")
    replica = None
    if show_controls:
        replica_column, segment_column = st.columns([.24, .76])
        with replica_column:
            replica = _study_choice("Replica", replicas, index=replicas.index(chosen_replica) if chosen_replica in replicas else 0,
                key=prefix + "-replica-" + str(chosen_replica)) if replicas else None
    if show_controls and not replicas:
        st.caption("Replica identity was not recorded for this run.")
    productions = report_choices(observations, replica=replica) if show_controls else []
    production = None
    if productions:
        production_by_id = {row["id"]: row for row in productions}
        with segment_column:
            chosen = _study_choice("Production segment", list(production_by_id),
                                   format_func=lambda value: report_label(production_by_id[value]),
                                   key=prefix + "-production-" + str(replica))
        production = production_by_id[chosen]
        context = production["context"]
        original = next(row for row in outcome["originals"] if row["observation_id"] == chosen)
        project = index["runs"][original["run_key"]].get("project_id")
        status = str(context.get("production_status") or "").lower()
        if project and production["namespace"] == "md.production" and status in {"completed", "success", "succeeded"}:
            from mn_molecular_design_studio.project_lifecycle import ProjectUnavailableError
            from mn_molecular_design_studio.workspace import validate_project_id

            try:
                validate_project_id(project)
            except (ProjectUnavailableError, ValueError):
                pass
            else:
                if st.button("Use this MD segment in a pipeline", key=prefix + "-use-segment"):
                    from mn_molecular_design_studio.pipeline_graph import new_graph

                    st.session_state["pipeline-pending-draft"] = {
                        "project_id": project, "graph": new_graph("md_analysis"), "md_record": chosen,
                    }
                    st.session_state.setdefault("project-pending-selection", {})["visual-pipeline-project-id"] = project
                    st.session_state["pipeline-workspace-view"] = "Node canvas"
                    st.session_state["page"] = "Pipelines"
                    st.rerun()
    if not ensemble_name:
        analysis_column, refresh_column = st.columns([.72, .28], vertical_alignment="bottom")
        with analysis_column:
            category = _study_choice("Analysis", _sections(observations, production), key=prefix + "-view",
                                     format_func=lambda label: measurements if label == "SQL summary" else label)
        with refresh_column:
            refresh = st.button("Refresh", key=prefix + "-refresh", help="Check pending artifact transfers and retry failed transfers.")
    production_id = production["context"].get("source_production_run_id") if production else None
    current = observations if whole_study else segment_observations(observations, replica, production_id)
    if refresh:
        from mn_molecular_design_studio.cluster.ui import _request
        from mn_molecular_design_studio.cluster.transport import ClusterUnavailable

        try:
            refresh_requests(st.session_state, "md-browser-fetch-" + outcome["id"] + "-",
                lambda command: _request("/commands/" + command, st.session_state.get("studio-session-token") or ""))
        except (ValueError, ClusterUnavailable) as exc:
            st.caption("The owning workstation could not be checked: " + str(exc))
    interaction = None
    if energy_view:
        from .ensemble_energy_ui import detail

        production = detail(database, user, index, outcome, observations, prefix)
    if linked_view:
        try:
            selected_report = _render_study_overview(database, user, index, outcome, observations, prefix, ensemble=True)
        except (OSError, ValueError, PermissionError, UnicodeError) as exc:
            st.warning("The saved analysis could not be verified. " + str(exc))
            st.caption("Open Measurements to see the saved values.")
            return None
        if not selected_report:
            return None
        production, interaction = selected_report
    structure_context = {"outcome": outcome, "observation": production, "study": None, "reader": None,
                         "ensemble": bool(ensemble_name), "interaction": interaction}
    try:
        if production and (show_structure or category in {"Dynamics", "Contacts", "Thermodynamics"}):
            reader = _reader(database, user, index, outcome, production)
            structure_context["reader"] = reader
            if show_structure or category == "Contacts":
                try:
                    structure_context["study"] = matching_study(reader, outcome)
                except (OSError, ValueError, PermissionError, UnicodeError) as exc:
                    st.caption("Structure-link manifest unavailable: " + str(exc))
        if linked_view or energy_view:
            return structure_context
        if category in {"Dynamics", "Contacts"}:
            analyses = report_choices(observations, replica=replica, category="analysis", production_id=production_id)
            if ensemble_name and analyses and str(replica).isdecimal():
                analyses = _report_links(observations, analyses, replica, production_id, prefix,
                                         contacts=category == "Contacts")
        if category == "Experiment" and ensemble_name:
            from .ensemble_energy_ui import energy_rows

            overview = experiment_overview(observations)
            chains = overview["production"]
            if chains:
                st.markdown("**Recorded duration by replica**")
                duration_bars(chains, max(row["duration_ns"] or 0 for row in chains))
                st.caption("Independent production chains are shown separately.")
            energies = energy_rows(observations)
            current_count = sum(r["Status"] == "Current" for r in energies)
            st.caption(f"{len(overview['analyses'])} saved trajectory reports · {current_count} current endpoint "
                       f"measurements · {len(energies)-current_count} historical or flagged")
            if "Overview · all replicas" in sections:
                st.caption("Open All replicas for curves, interactions and fluctuations. "
                           "Segment plots and contacts cover one production segment at a time.")
            with st.expander("Production, analyses and source jobs"):
                _render_experiment(overview)
        elif category == "Experiment":
            _render_experiment(experiment_overview(observations))
        elif category == "Overview · all replicas":
            _render_study_overview(database, user, index, outcome, observations, prefix)
        elif category == "SQL summary":
            if production_id and not whole_study:
                st.caption("Measurements linked to the selected segment, including endpoint calculations spanning it.")
            st.dataframe(_summary_table(current), hide_index=True, use_container_width=True)
        elif category == "Provenance":
            for row in current:
                with st.expander(row["namespace"] + " · " + report_label(row)):
                    render_result_details(st, row["context"])
        elif category == "Endpoint energy":
            choices = report_choices(observations, replica=replica, category="endpoint", production_id=production_id)
            if not choices:
                st.info("No endpoint-energy report is attached to this production segment / replica.")
            else:
                lookup = {row["id"]: row for row in choices}
                chosen = _study_choice("Endpoint calculation", list(lookup), format_func=lambda value: report_label(lookup[value]), key=prefix + "-endpoint-" + str(replica) + "-" + str(production_id))
                endpoint = lookup[chosen]
                report = _reader(database, user, index, outcome, endpoint).report()
                if report is not None:
                    context = endpoint["context"]
                    st.dataframe(_endpoint_rows(report, context), hide_index=True, use_container_width=True)
                    segments = endpoint_segments(context)
                    if len(segments) > 1:
                        st.caption(f"This calculation uses {len(segments)} linked production segments from the same replica.")
                    with st.expander("Method, sampling and source provenance"):
                        _render_endpoint_details(st, report, context)
                    if context.get("endpoint_superseded_by_run_id"):
                        st.warning("This historical endpoint calculation is marked superseded.")
                else:
                    st.info(f"The endpoint report is loading or unavailable. Saved values are under {measurements}.")
        elif production:
            report = reader.report()
            if report is None:
                st.info(f"The report is loading or unavailable. Refresh to try again, or open {measurements}.")
            elif report.get("success") is not True or production["context"].get("production_status") in {"failed", "cancelled", "error"}:
                st.warning("The production report does not record success. Its values are not presented as successful analysis.")
            else:
                payload = _section(report, "md_result") or _section(report, "production")
                if payload.get("status") in {"failed", "cancelled", "error"}:
                    st.warning("The production payload records failure; successful analysis is not asserted.")
                else:
                    analytics = _section(payload, "analytics")
                    from mn_molecular_design_studio.md_target_numbering import display_md_labels

                    structural = display_md_labels(_section(analytics, "structural_dynamics"),
                        production["context"].get("target_provenance"), user=user, database=database)
                    rmsd = _section(analytics, "rmsd")
                    local = _section(rmsd, "per_phase_local").get("production")
                    if isinstance(local, dict) and category == "Dynamics":
                        reference = st.selectbox("RMSD timeline", ["Production-local", "Original recorded timeline"], key=prefix + "-rmsd-reference")
                        if reference == "Production-local":
                            rmsd = local
                    if not ensemble_name:
                        st.caption("Each curve uses its own recorded time axis. Continuation segments are not concatenated. The displayed structure is not automatically the RMSD reference.")
                    if category == "Thermodynamics":
                        _thermodynamics(analytics)
                    elif structural or rmsd:
                        contacts = {"contacts", "water_bridges", "salt_bridges", "interaction_network", "interface_rin", "pocket"}
                        selected = {key: value for key, value in structural.items() if key in ({"time_ps", *contacts} if category == "Contacts" else set(structural) - contacts)}
                        contact_selection = None
                        if category == "Contacts":
                            from mn_molecular_design_studio.md_atom_interactions import render_interaction_diagram

                            context = production["context"]
                            try:
                                atom_block, atom_note = ligand_atom_block(reader, structure_context.get("study"), report, production_id)
                            except (OSError, ValueError, PermissionError, UnicodeError) as exc:
                                atom_block, atom_note = "", "Ligand atom source could not be verified: " + str(exc)
                            contacts_key = prefix + "-contacts-" + str(production_id) + "-" + str(replica)
                            if ensemble_name:
                                st.caption("Whole-residue measurements from this production segment. "
                                           "Use All replicas for the saved analysis window and regional filters.")
                            sites = []
                            contact_selection = _contact_plot(structural, contacts_key, visible_sites=sites)
                            if ensemble_name and contact_selection:
                                from .ensemble_interactions import InteractionSelection

                                structure_context["interaction"] = InteractionSelection(
                                    contacts_key, tuple(sites), contact_selection[1], _section(structural, "rmsf").get("residues"))
                            render_interaction_diagram(st, structural, selection=contact_selection,
                                ligand_smiles=context.get("ligand_smiles") or context.get("identity_smiles") or "",
                                ligand_pdb=atom_block, atom_source_note=atom_note,
                                ligand_label=context.get("compound_id") or "Ligand", key_prefix=prefix,
                                scope="Replica " + str(replica or "not recorded") + " · production " + str(production_id or "not recorded"))
                        from .ensemble_plots_ui import render_segment_curve

                        if not (ensemble_name and category == "Dynamics" and
                                render_segment_curve(rmsd, selected, prefix + "-" + production["id"])):
                            _render_structural_dynamics(st, selected, {} if category == "Contacts" else rmsd,
                                label="replica " + str(replica or "not recorded"), key_prefix=prefix,
                                focus_residue=contact_selection[1] if contact_selection else "")
                    else:
                        st.info(f"No production curves were saved in this report. Check the attached analysis or {measurements}.")
                    with st.expander("Recorded analysis window and reference metadata"):
                        render_result_details(st, {"Analysis window": structural.get("analysis_window"),
                            "Residue numbering": structural.get("residue_numbering"),
                            "Reference": {key: value for key, value in rmsd.items() if not isinstance(value, (list, dict))},
                            "Source": production["context"]})
                    if analytics.get("error"):
                        st.warning(str(analytics["error"]))
        else:
            st.info(f"No production report is attached to this replica. Saved values are under {measurements}.")
        if category in {"Dynamics", "Contacts"} and analyses:
            with st.expander("Attached trajectory-analysis reports"):
                lookup = {row["id"]: row for row in analyses}
                chosen = _study_choice("Trajectory analysis", list(lookup), format_func=lambda value: report_label(lookup[value]),
                                       key=prefix + "-analysis-" + str(replica) + "-" + str(production_id))
                if st.button("Open stored trajectory analysis", key=prefix + "-open-analysis-" + str(replica)):
                    st.session_state[prefix + "-active-analysis"] = chosen
                if st.session_state.get(prefix + "-active-analysis") == chosen:
                    analysis_reader = _reader(database, user, index, outcome, lookup[chosen])
                    report = analysis_reader.report()
                    if report is not None:
                        _render_analysis_report(st, report, text_loader=analysis_reader.text, key_prefix=prefix + "-aggregate")
    except (OSError, ValueError, PermissionError, UnicodeError) as exc:
        st.warning("The stored MD artifact could not be verified: " + str(exc))
        st.caption(f"Open {measurements} to see the saved values.")
    return structure_context


def _report_links(observations, analyses, replica, production_id, prefix, *, contacts):
    """Offer one link per shared analysis. Keep individual reports in the segment reader."""
    from .ensemble_reports import segment_reports, report_labels
    from .md_browser import report_key

    linked = segment_reports(observations, replica, production_id)
    if not linked:
        return analyses
    labels = report_labels(report_choices(observations, category="analysis"))
    contacts_key = prefix + "-contacts-" + str(production_id) + "-" + str(replica) if contacts else None
    with st.container(horizontal=True, vertical_alignment="center"):
        st.caption("Compare interactions across replicas" if contacts else "Analyses linked to this segment")
        for observation in linked:
            identifier = observation["id"]
            st.button(labels[identifier], key=prefix + "-jump-" + identifier,
                      icon=":material/arrow_forward:", on_click=_open_report,
                      args=(prefix, identifier, replica, contacts_key))
    shared = {report_key(row) for row in linked}
    return [row for row in analyses if report_key(row) not in shared]


def render_md_structure(database, user, entry, context):
    observation = context.get("observation") or {}
    source_context = observation.get("context", {})
    run = source_context.get("source_production_run_id", "")
    replica = source_context.get("replica_index")
    st.markdown("#### Study structure")
    if run:
        st.caption("Replica " + str(replica if replica is not None else "unknown") + " · segment " + str(run)[-8:])
    snapshots = snapshot_references(context.get("study"), run, replica=replica) if run else []
    if snapshots and context.get("reader"):
        lookup = {row["path"]: row for row in snapshots}
        remembered = st.session_state.get("md-browser-snapshot-choice") or {}
        identity = (entry["outcome"]["id"], observation["id"])
        default = remembered.get("chosen") if remembered.get("identity") == identity else None
        if default not in lookup:
            default = snapshots[-1 if context.get("ensemble") else 0]["path"]
        index = list(lookup).index(default)
        chosen = st.selectbox("Structure snapshot", list(lookup), index=index,
            format_func=lambda value: lookup[value]["label"], key="md-browser-snapshot-" + observation["id"])
        st.session_state["md-browser-snapshot-choice"] = {"identity": identity, "chosen": chosen}
        snapshot = lookup[chosen]
        st.caption(snapshot["note"])
        try:
            text = context["reader"].text(chosen, snapshot["label"], expected=snapshot["sha256"])
            if text is not None:
                from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component
                from mn_molecular_design_studio.docking_results import pose_visualizations

                name = Path(chosen).name
                structures = pose_visualizations(text, name, include_pocket_sidechains=False)
                viewer_key = "md-browser-snapshot-viewer-" + snapshot["sha256"]
                height = 720 if st.session_state.get("data-browser-layout") == "Structure" else 430
                if interaction := context.get("interaction"):
                    from .ensemble_interactions_ui import snapshot_viewer

                    snapshot_viewer(structures, name, viewer_key + interaction.key, height, interaction)
                else:
                    molstar_custom_component(structures, key=viewer_key, height=height,
                                             show_controls=False, show_structure_tools=False)
                st.download_button("Download verified snapshot", text, file_name=snapshot["label"].replace(" ", "_") + Path(chosen).suffix)
            else:
                st.info("The selected snapshot is loading or unavailable. No substitute pose is shown.")
        except (OSError, ValueError, PermissionError, UnicodeError) as exc:
            st.warning("Structure snapshot unavailable: " + str(exc))
        return
    source = entry["result"].get("source_structure_id")
    if source:
        from mn_molecular_design_studio.data_browser import load_saved_record
        from mn_molecular_design_studio.data_browser_ui import _render_structure

        record = load_saved_record(database, user, {**entry["result"], "structure_ids": [source]})
        if record and record["structures"]:
            try:
                path = database.structure_file(user, source)
                expected = entry["result"].get("source_structure_digest")
                if expected and hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                    raise ValueError("The saved source pose no longer matches this MD input.")
                st.caption("Original saved pose. The first production frame and the RMSD reference may differ.")
                _render_structure(database, user, record, source)
            except (OSError, ValueError, PermissionError) as exc:
                st.warning("Original source pose unavailable: " + str(exc))
            return
    st.info("No verified structure link is available for this MD study. An unrelated pose is not substituted.")
