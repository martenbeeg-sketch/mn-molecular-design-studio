"""Plot individual saved replica traces on their original axes."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

import streamlit as st

from . import ensemble_plots_ui, md_browser_ui
from .ensemble_comparison import ComparisonUnavailable, validate_comparison, verified_positions
from .ensemble_plots_ui import curve_points, report_curves
from .md_results_ui import _finite

RMSF = "protein_rmsf_angstrom"


@dataclass(frozen=True)
class Fluctuations:
    target: tuple
    residues: tuple
    values: list


def rmsf_values(row):
    axis, data = row.get("protein_rmsf_residues"), row.get(RMSF)
    if not isinstance(axis, list) or not isinstance(data, list) or len(axis) != len(data):
        return []
    return [v if (v := _finite(value)) is not None and v >= 0 else None for value in data]


def site_values(series, site):
    readings = {}
    for replica, row in series.items():
        labels = row.get("protein_rmsf_residues")
        values = rmsf_values(row)
        if values and labels.count(site) == 1:
            value = values[labels.index(site)]
            if value is not None:
                readings[replica] = value
    return readings


def fluctuation_view(series, focus, chart, contacts):
    from .ensemble_interactions import InteractionSelection
    from .ensemble_interactions_ui import _show_structure

    key = chart + "-rmsf"
    axis = series.get(focus, {}).get("protein_rmsf_residues")
    if not isinstance(axis, list) or not axis or not all(isinstance(s, str) and s for s in axis):
        st.info("This replica has no usable residue list. Follow another replica.")
        return
    counts = Counter(axis)
    data = {}
    for i, row in series.items():
        if row.get("protein_rmsf_residues") == axis:
            values = [v if counts[s] == 1 else None for s, v in zip(axis, rmsf_values(row))]
            if any(v is not None for v in values):
                data[i] = values
    if focus not in data:
        st.info("No unique residue fluctuations for this replica. Follow another replica.")
        return
    sites = [s for s, v in zip(axis, data[focus]) if v is not None]
    requested = st.session_state.pop(key + "-pick", None) or st.session_state.get(chart + "-residue")
    if requested in sites:
        st.session_state[key + "-site"] = requested
    if st.session_state.get(key + "-site") not in sites:
        st.session_state[key + "-site"] = None
    with st.container(horizontal=True, vertical_alignment="bottom"):
        site = st.selectbox("Residue", [None, *sites], key=key + "-site", format_func=lambda s: s or "All residues")
        if site and not st.session_state.get("ensemble-structure"):
            st.button("Show in 3D", key=key + "-show", on_click=_show_structure)
    if site:
        st.write("**Cα RMSF** · " + " · ".join(f"R{i} {v:.2f} Å" for i, v in
                                                site_values({i: series[i] for i in data}, site).items()))
    if len(data) < len(series) or len(counts) != len(axis):
        st.caption("Only matching residue lists and unique labels are shown.")
    if contacts:
        st.session_state[chart + "-pick"] = site
    points = curve_points({f"Replica {i}": (list(range(1, len(axis)+1)), vs) for i, vs in data.items()})
    for point in points:
        point["Site"] = axis[point["Order"]]
    ensemble_plots_ui._chart(points, "RMSF (Å)", positions=True, focus=f"Replica {focus}",
                             selected=site, axis_title="Position in report")
    return InteractionSelection(key, tuple(sites), site or "", axis)


def _profile(outcome, analysis, replica, read):
    target, residues, labels = verified_positions(outcome, analysis, read)
    row = analysis.series[replica]
    by_label = dict(zip(row["protein_rmsf_residues"], rmsf_values(row)))
    values = [by_label.get(labels.get(site)) for site in residues]
    if not any(v is not None for v in values):
        raise ComparisonUnavailable("No saved fluctuations have verified residue labels.")
    return Fluctuations(target, residues, values)


def comparison_options(rows):
    options = None
    for row in rows:
        available = report_curves({1: row})
        if any(v is not None for v in rmsf_values(row)):
            available[RMSF] = ("Protein Cα RMSF", "RMSF (Å)")
        options = available if options is None else {k: v for k, v in options.items() if k in available}
    return options or {}


def compare(database, user, index, outcomes, reports):
    rows = [analysis.series[i] for analysis, i in reports]
    options = comparison_options(rows)
    if not options:
        st.info("No shared measurements for these replicas. Select another report or replica.")
        return
    field = md_browser_ui._study_choice("Measurement", list(options), key="ensemble-dynamics-metric",
                                        format_func=lambda k: options[k][0])
    names = [f"{letter} · Replica {i}" for letter, (_, i) in zip("ABCD", reports)]
    if field == RMSF:
        profiles = []
        for outcome, (analysis, i) in zip(outcomes, reports):
            def read(row, source=outcome):
                return md_browser_ui._reader(database, user, index, source, row)
            try:
                profiles.append(_profile(outcome, analysis, i, read))
            except ComparisonUnavailable:
                raise
            except (OSError, ValueError, TypeError, KeyError) as exc:
                raise ComparisonUnavailable("A snapshot could not be verified for the RMSF comparison.") from exc
        validate_comparison(profiles)
        residues = profiles[0].residues
        points = curve_points({name: (list(range(1, len(residues)+1)), profile.values)
                               for name, profile in zip(names, profiles)})
        for point in points:
            point["Site"] = ":".join(residues[point["Order"]])
        st.caption("Ordered protein positions in matching snapshots. Missing and ambiguous positions leave gaps.")
    else:
        points = curve_points({name: (row["time_ns"], row[field]) for name, row in zip(names, rows)})
        st.caption("One trace per selected replica. Times and values come directly from each report.")
    ensemble_plots_ui._chart(points, options[field][1], positions=field == RMSF)
