"""Plot existing measurements without combining replicas or continuing over gaps."""
from __future__ import annotations

import streamlit as st

from . import browser_charts

from .md_plot_matrix import TIME_PLOTS
from .md_results_ui import _finite


def curve_points(series, *, scale=1):
    """Keep row order and start a separate line after a missing pair or time reset."""
    points = []
    for label, (times, values) in series.items():
        if not isinstance(times, list) or not isinstance(values, list):
            continue
        part, previous = 0, None
        for position, (time, value) in enumerate(zip(times, values)):
            x, y = _finite(time), _finite(value)
            if x is None or y is None:
                part += 1
                previous = None
                continue
            if previous is not None and x < previous:
                part += 1
            previous = x
            points.append({"Series": label, "Time": x / scale, "Value": y, "Part": part, "Order": position})
    return points


def _chart(points, units, *, focus=None, positions=False, selected=None, axis_title="Position in snapshot"):
    names = list(dict.fromkeys(point["Series"] for point in points))
    color = {"field": "Series", "type": "nominal", "sort": names,
             "scale": {"range": list(browser_charts.SERIES)}}
    spec = {
        **browser_charts.line_style(),
        "params": [{"name": "zoom", "select": {"type": "interval", "encodings": ["x"]}, "bind": "scales"}],
        "encoding": {
            "x": {"field": "Time", "type": "quantitative", "title": "Time (ns)", "scale": {"zero": False}},
            "y": {"field": "Value", "type": "quantitative", "title": units, "scale": {"zero": False}},
            "color": {**color, "legend": {"title": None, "orient": "top", "symbolStrokeWidth": 3}},
            "detail": {"field": "Part", "type": "nominal"},
            "order": {"field": "Order", "type": "quantitative"},
            "tooltip": [{"field": "Series", "type": "nominal", "title": "Trace"},
                        {"field": "Time", "type": "quantitative", "title": "Time (ns)", "format": ".6~g"},
                        {"field": "Value", "type": "quantitative", "title": units, "format": ".6~g"}],
        },
        "mark": {"type": "line", "clip": True, "point": len(points) < 70},
    }
    if positions:
        spec["encoding"]["x"].update(title=axis_title, axis={"tickMinStep": 1})
        spec["encoding"]["tooltip"][1] = {"field": "Site", "type": "nominal", "title": "Residue"}
    if focus in names:
        spec["encoding"]["strokeWidth"] = {
            "condition": {"test": {"field": "Series", "equal": focus}, "value": 2.7}, "value": 1.35}
    if selected and positions:
        spec["layer"] = [{"mark": spec.pop("mark"), "params": spec.pop("params")},
                         {"transform": [{"filter": {"field": "Site", "equal": selected}}],
                          "mark": {"type": "point", "filled": True, "size": 115, "clip": True}}]
    st.vega_lite_chart(points, spec, width="stretch")
    st.caption("Hover for recorded values. Scroll over the plot to zoom, drag to pan and double-click to reset.")


def report_curves(series):
    """Only offer fields with recorded time–value pairs."""
    options = {}
    for title, units, fields in TIME_PLOTS.values():
        for field in fields:
            if not any(isinstance(row.get("time_ns"), list) and isinstance(row.get(field), list)
                       and any(_finite(t) is not None and _finite(v) is not None
                               for t, v in zip(row["time_ns"], row[field])) for row in series.values()):
                continue
            suffix = " · " + field.split("_")[0] if len(fields) > 1 else ""
            options[field] = (title + suffix, units)
    return options


def render_report_curve(series, field, units, linked, focus):
    points = curve_points({f"Replica {i}": (row.get("time_ns"), row.get(field)) for i, row in series.items()})
    shown = {point["Series"] for point in points}
    missing = [str(i) for i in linked if f"Replica {i}" not in shown]
    if missing:
        st.caption("No verified trace for replica " + ", ".join(missing) + " in this report.")
    _chart(points, units, focus=f"Replica {focus}")


def render_segment_curve(rmsd, structural, key):
    """Return False for the original complete plot and table view."""
    times = structural.get("time_ps")
    rmsd_times = rmsd.get("time_ps")
    gyration = structural.get("radius_of_gyration")
    secondary = structural.get("secondary_structure")
    choices = {"RMSD": ("RMSD (Å)", {"Protein backbone": (rmsd_times, rmsd.get("backbone_rmsd_angstrom")),
                                     "Ligand": (rmsd_times, rmsd.get("ligand_rmsd_angstrom"))})}
    if isinstance(gyration, dict):
        choices["Radius of gyration"] = ("Rg (Å)", {name.title(): (times, gyration.get(name + "_angstrom"))
                                                   for name in ("protein", "ligand", "complex")})
    if isinstance(secondary, dict):
        choices["Secondary structure"] = ("Fraction", {name.replace("_", " ").capitalize(): (times, values)
                                                       for name, values in secondary.items()})
    curves = {name: (units, points) for name, (units, traces) in choices.items()
              if (points := curve_points(traces, scale=1000))}
    if not curves:
        return False
    chosen = st.selectbox("Measurement", [*curves, "All plots and tables"], key=key + "-segment-metric")
    if chosen not in curves:
        return False
    units, points = curves[chosen]
    _chart(points, units)
    return True
