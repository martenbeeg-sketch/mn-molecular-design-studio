"""Plot individual saved replica traces on their original axes."""
from __future__ import annotations

from dataclasses import dataclass

import streamlit as st

from . import md_browser_ui
from .ensemble_comparison import ComparisonUnavailable, validate_comparison, verified_positions
from .ensemble_plots_ui import _chart, curve_points, report_curves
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
    _chart(points, options[field][1], positions=field == RMSF)
