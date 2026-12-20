"""Side-by-side access to existing, verified MD interaction reports in EnsembleScope."""
from __future__ import annotations

import streamlit as st

from . import md_browser_ui, residue_charts
from .browser_home_ui import _plain
from .ensemble_comparison import ComparisonUnavailable, comparison_rows, saved_analysis, saved_means, validate_comparison
from .ensemble_interactions import REGIONS
from .ensemble_reports import report_labels
from .md_atom_interactions import INTERACTIONS
from .md_browser import report_choices, study_observations

_LETTERS = "ABCD"


def _inspect(state, study_id):
    """Keep the exact chosen report accessible even when its numbering conflicts."""
    identifier = st.session_state.get("ensemble-analysis-" + study_id)
    if identifier:
        prefix = "md-browser-" + study_id
        md_browser_ui._remember(prefix + "-overview-report", identifier)
        st.session_state[prefix + "-section"] = "Overview · all replicas"
        dynamics = state.get("comparison_mode") == "Dynamics"
        view = "Curves" if dynamics else "Interactions"
        if dynamics:
            replica = st.session_state.get("ensemble-trace-" + study_id)
            metric = st.session_state.get("ensemble-dynamics-metric")
            if replica:
                md_browser_ui._remember(prefix + "-report-replica", replica)
            if metric == "protein_rmsf_angstrom":
                view = "Fluctuations"
            elif metric:
                md_browser_ui._remember(prefix + "-metric", metric)
        st.session_state[prefix + "-report-view-" + identifier] = view
    state["focus"] = study_id


def _open_cell(state, study_id, report, site, region, kind):
    prefix = "md-browser-" + study_id
    md_browser_ui._open_report(prefix, report.report_id, report.replicas[0])
    st.session_state[prefix + "-report-view-" + report.report_id] = "Interactions"
    chart = prefix + "-matrix-" + report.report_id
    st.session_state[chart + "-region"] = region
    st.session_state[chart + "-type"] = kind
    st.session_state[chart + "-band"] = "All"
    st.session_state[chart + "-pick"] = report.labels[site]
    state["focus"] = study_id


def _study_report(database, user, index, outcome, letter, dynamics):
    observations = study_observations(database, user, outcome)
    choices = report_choices(observations, category="analysis")
    if not choices:
        st.caption("No accessible saved analysis. Choose another study.")
        return
    labels = report_labels(choices)
    chosen = md_browser_ui._study_choice(
        f"Analysis for study {letter}", list(labels), format_func=labels.get,
        key="ensemble-analysis-" + outcome["id"], label_visibility="collapsed",
        disabled=len(choices) == 1)
    choice = next(row for row in choices if row["id"] == chosen)
    def read(row):
        return md_browser_ui._reader(database, user, index, outcome, row)

    try:
        if dynamics:
            analysis = saved_analysis(observations, choice, read)
            replica = md_browser_ui._study_choice(f"Replica for study {letter}", sorted(analysis.series),
                                                   format_func=lambda i: f"Replica {i}",
                                                   key="ensemble-trace-" + outcome["id"], label_visibility="collapsed")
            st.caption(analysis.window)
            return analysis, replica
        report = saved_means(outcome, observations, choice, read)
    except ComparisonUnavailable as exc:
        st.warning(str(exc))
        return
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        st.warning("The saved analysis or its source could not be verified. Open the study to review it.")
        return
    count = len(report.replicas)
    status = f"{report.window} · {count} replica" + ("s" if count != 1 else "")
    if report.omitted:
        status += f" · {report.omitted} ambiguous or unmatched rows omitted"
    st.caption(status)
    return report


def _chart(state, studies, reports):
    regions = [region for region in REGIONS if any(region in r.means for r in reports)]
    type_box, region_box, filter_box, residue_box = st.columns([1.2, 1, 1, 1.15], gap="small")
    with region_box:
        region = md_browser_ui._study_choice("Protein region", regions, format_func=REGIONS.get,
                                            key="ensemble-region", disabled=len(regions) == 1)
    available = {kind for r in reports for values in r.means.get(region, {}).values() for kind in values}
    with type_box:
        kind = md_browser_ui._study_choice("Interaction type", [k for k in INTERACTIONS if k in available],
                                          format_func=lambda k: INTERACTIONS[k][0], key="ensemble-kind")
    rows = comparison_rows(reports, region, kind)
    shared = {site: values for site, values in rows.items() if None not in values}
    with filter_box:
        coverage = md_browser_ui._study_choice("Measured in", ["All studies", "Any study"],
                                               key="ensemble-coverage-mode")
    shown = shared if coverage == "All studies" else rows
    if not shown:
        st.info("No shared measurements for these settings. Choose Any study to see partial coverage.")
        return
    names = {":".join(key): key for key in shown}
    key = "ensemble-position"
    with residue_box:
        selected = md_browser_ui._study_choice("Snapshot residue", ["", *names], key=key,
                                               format_func=lambda s: s or "All residues")
    st.caption(f"{len(shared)} of {len(rows)} residues measured in every study · Snapshot numbering · "
               "Select a cell to open its report.")
    columns = [(letter, letter + " · " + s.name, residue_charts.ACCENT) for letter, s in zip(_LETTERS, studies)]
    chart = [(name, [max(shown[site]) - min(shown[site]) if site in shared else None, ""],
              [[value, r.labels.get(site, "")] for value, r in zip(shown[site], reports)])
             for name, site in names.items()]

    def pick(i, letter):
        name = chart[i][0]
        if letter:
            md_browser_ui._remember(key, name)
            j = _LETTERS.index(letter)
            _open_cell(state, studies[j].id, reports[j], names[name], region, kind)
        else:
            st.session_state[key] = "" if name == selected else name

    residue_charts.profile_chart(chart, columns, metric="Occupancy range", percentage_points=True,
                                 active=list(names).index(selected) if selected else -1, key="ensemble-means",
                                 pick=pick, replica_ids=list(_LETTERS[:len(studies)]))
    if selected:
        site = names[selected]
        with st.container(horizontal=True, vertical_alignment="center"):
            st.write(f"**{_plain(selected)}** · Open in report")
            for letter, study, report, value in zip(_LETTERS, studies, reports, shown[site]):
                if value is not None:
                    st.button(f"{letter} · {_plain(report.labels[site])}", key="ensemble-source-" + letter,
                              on_click=_open_cell, args=(state, study.id, report, site, region, kind))
    st.caption("Cells show saved mean occupancy. Bars show the difference between the highest and lowest "
               "means in percentage points (pp), only for complete rows. A dash marks an unavailable value.")


def render(database, user, index, state, studies, outcomes):
    reports = []
    dynamics = state.get("comparison_mode") == "Dynamics"
    for letter, study, column in zip(_LETTERS, studies, st.columns(len(studies), gap="small")):
        with column.container(border=True, gap="xsmall"):
            st.button(letter + " · " + _plain(study.name), icon=":material/chevron_right:", type="tertiary",
                      key="ensemble-detail-" + study.id, on_click=_inspect, args=(state, study.id),
                      width="stretch", help="Open this study and inspect the selected report.")
            report = _study_report(database, user, index, outcomes[study.id], letter, dynamics)
            if report:
                reports.append(report)
    if len(reports) != len(studies):
        st.info("Choose another report or change the checked studies. Each column needs a verified source.")
        return
    windows = {r[0].window if dynamics else r.window for r in reports}
    if len(windows) != 1 or "Window not recorded" in windows:
        st.warning("Analysis windows differ or are unknown. Each column uses its own saved time window.")
    try:
        if dynamics:
            from .ensemble_dynamics_ui import compare

            compare(database, user, index, [outcomes[s.id] for s in studies], reports)
        else:
            validate_comparison(reports)
            _chart(state, studies, reports)
    except ComparisonUnavailable as exc:
        st.info(str(exc))
