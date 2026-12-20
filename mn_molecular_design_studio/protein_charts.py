"""Link a chart of one saved measurement series to the ProteinScope listing."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import hashlib
from html import escape

import streamlit as st

from .browser_home_ui import _plain
from .binderscope_table import DEFAULT_FIELDS, PREFIX
from .data_browser_table import column_label
from .database_actions_ui import ERRORS, _chosen_files, read_only_workspace, selection_summary
from .protein_filters import assignment_label
from .protein_scope import HIGHLIGHTS, row_title
from .result_explorer import _histogram, matching_entries

HISTOGRAM = "Distribution"
SCATTER = "Scatter"
PRIORITY = {"Result · " + key: i for i, (key, _) in enumerate(HIGHLIGHTS)}
LABELS = {"Result · " + key: label for key, label in HIGHLIGHTS}
KEY_FIELDS = set(LABELS) | {PREFIX + field for field in DEFAULT_FIELDS}


def _token(value):
    return hashlib.sha256(repr(value).encode()).hexdigest()[:20]


def histogram_groups(values, positions):
    """Match the browser's inclusive last interval, including ties and the constant case."""
    ordered = sorted(positions, key=values.get)
    summary, labels, counts = _histogram(values[i] for i in ordered)
    groups = []
    start = 0
    for count in counts:
        groups.append(ordered[start:start + count])
        start += count
    return summary, labels or [summary[0]], groups


def point_rows(indices, groups):
    return {i for n in indices if type(n) is int and 0 <= n < len(groups) for i in groups[n]}


def measurement_groups(fields):
    """Keep long menus searchable by source. Every saved field stays available."""
    groups = {}
    highlights = [field for field in fields if field in KEY_FIELDS]
    if len(fields) > 12 and 1 < len(highlights) < len(fields):
        groups["Key measurements"] = highlights
    for field in fields:
        source, _, detail = field.partition(" · ")
        if source == "Analysis":
            source = detail.partition(" · ")[0]
        elif source == "Result":
            source = "Native results"
        groups.setdefault(source, []).append(field)
    return groups


def _axis(side, title, groups, labels, columns, total, key, *, exclude=""):
    options = {name: [f for f in fields if f != exclude] for name, fields in groups.items()}
    options = {name: fields for name, fields in options.items() if fields}
    if len(groups) > 1:
        source = side.selectbox(title + " source", list(options), key=key + "-source",
            format_func=lambda name: f"{name} · {len(options[name])}",
            help="Choose the source of the measurement. Key measurements are shortcuts to the most common fields.")
    else:
        source = next(iter(options))

    def label(field):
        count = len(columns[field])
        return labels[field] if count == total else f"{labels[field]} · {count:,}/{total:,}"

    return side.selectbox(title, options[source], format_func=label, key=key + "-" + _token(source),
                          label_visibility="collapsed" if len(groups) > 1 else "visible",
                          help="Partial coverage shows the number of rows with a recorded value.")


def _comparable(entries):
    from .protein_comparison import LIMIT

    if not 2 <= len(entries) <= LIMIT:
        return False
    structures = set()
    for entry in entries:
        ids = [entry["structure_id"]] if entry["structure_id"] else entry["result"]["structure_ids"]
        if len(ids) != 1:
            return False
        structures.add(ids[0])
    return len(structures) == len(entries)


def _hover(entry, runs):
    label = row_title(entry)
    lines = [escape(str(label))]
    if runs:
        lines.extend(f"Foldseek {letter} · {escape(assignment_label(run, entry['structure_id']))}"
                     for letter, run in zip("ABCD", runs))
    return "<br>".join(lines)


def _plot(entries, x, y, labels, positions, runs):
    import plotly.graph_objects as go

    selected = dict(marker=dict(color="#bf6527", opacity=1))
    unselected = dict(marker=dict(opacity=0.25))
    if y is None:
        summary, intervals, groups = histogram_groups(x, positions)
        trace = go.Bar(x=intervals, y=[len(group) for group in groups],
                       marker_color="#28745d", selected=selected, unselected=unselected,
                       hovertemplate="%{x}<br>%{y} rows<extra></extra>")
        y_label = "Rows"
        st.caption(" · ".join(f"{key} {value}" for key, value in zip(("Min", "Median", "Max"), summary)))
    else:
        groups = [[i] for i in positions]
        scatter = go.Scattergl if len(groups) > 2500 else go.Scatter
        trace = scatter(x=[x[i] for i in positions], y=[y[i] for i in positions], mode="markers",
                        text=[_hover(entries[i], runs) for i in positions],
                        marker=dict(color="#18755e", size=9 if len(groups) < 500 else 6, opacity=.76),
                        selected=selected, unselected=unselected,
                        hovertemplate="%{text}<br>%{x:.5g} · %{y:.5g}<extra></extra>")
        y_label = labels[1]
    figure = go.Figure(trace)
    # Streamlit disables individual clicks when Plotly starts in box/lasso mode.
    figure.update_layout(height=275, margin=dict(t=30, l=8, r=14, b=4), dragmode="pan",
                         clickmode="event+select", bargap=.09, showlegend=False,
                         xaxis_title=escape(labels[0]), yaxis_title=escape(y_label),
                         plot_bgcolor="#f6faf8", font=dict(color="#31524c", size=12))
    figure.update_xaxes(automargin=True, gridcolor="#dceae6", zeroline=False)
    figure.update_yaxes(automargin=True, gridcolor="#dceae6", zeroline=False)
    if y is None:
        figure.update_xaxes(type="category", nticks=5, tickangle=0, tickfont_size=10)
        figure.update_yaxes(rangemode="tozero")
    return figure, groups


def _bounds(field, label, key):
    st.caption(_plain(label))
    left, right = st.columns(2)
    return tuple(side.number_input(name, value=None, format="%.12g", placeholder=placeholder,
                 key=key + _token(field) + name)
                 for side, name, placeholder in ((left, "Minimum", "No minimum"), (right, "Maximum", "No maximum")))


def _reset(key):
    st.session_state[key] = st.session_state.get(key, 0) + 1


def _selection(entries, x, y, labels, positions, runs, key):
    plotted = [(entries[i]["id"], entries[i].get("structure_id"), entries[i]["result"].get("evaluation_id"),
                x[i], y[i] if y is not None else None) for i in positions]
    fig, groups = _plot(entries, x, y, labels, positions, runs)
    event = st.plotly_chart(fig, width="stretch", on_select="rerun",
        key="protein-plot-" + _token((key, plotted, st.session_state.get(key + "-revision", 0))),
        selection_mode=("points", "box", "lasso"),
        config={"displaylogo": False, "scrollZoom": False, "displayModeBar": True,
                "modeBarButtonsToRemove": ["zoomIn2d", "zoomOut2d", "zoom2d", "autoScale2d", "toImage"]})
    points = event.selection.point_indices
    return point_rows(points, groups) if points else None


@dataclass
class ProteinChart:
    enabled: bool
    runs: list
    focus: str = ""
    check: bool = False
    save: bool = False
    compare: bool = False
    second: str = ""

    def render(self, entries, columns, fields, key):
        fields.sort(key=lambda name: PRIORITY.get(name, len(PRIORITY)))
        labels = {field: LABELS.get(field, column_label(field)) for field in fields}
        counts = Counter(labels.values())
        for field in fields:
            if counts[labels[field]] > 1:
                labels[field] = field
        with st.container(horizontal=True, vertical_alignment="center", horizontal_alignment="distribute"):
            modes = [SCATTER, HISTOGRAM] if len(fields) > 1 else [HISTOGRAM]
            mode = st.segmented_control("Plot", modes, required=True, default=modes[0],
                                        label_visibility="collapsed", key=key + "-plot-type")
            options = st.popover("Filter values", icon=":material/tune:")
        if any(not entry["structure_id"] and entry["outcome"]["structure_count"] > 1 for entry in entries):
            st.caption("Some results group multiple models. Choose Per model to plot individual structures.")
        left, right = st.columns(2) if mode == SCATTER else (st, None)
        groups = measurement_groups(fields) if len(fields) > 12 else {"All": fields}
        first = _axis(left, "X axis" if right else "Measurement", groups, labels, columns, len(entries), key + "-field")
        second = _axis(right, "Y axis", groups, labels, columns, len(entries), key + "-y",
                       exclude=first) if right else ""
        self.second = second
        key += "-" + _token((first, second))
        x = columns[first]
        y = columns[second] if second else None
        with options:
            show = st.selectbox("Show", ["All rows", "With value", "Missing value", "Within range"], key=key + "-show",
                                help="Scatter plots require both measurements. Bounds include both endpoints.")
            order = st.selectbox("Order by X", ["Original order", "Lowest first", "Highest first"],
                                 disabled=show == "Missing value", key=key + "-order")
            bounds = {}
            if show == "Within range":
                for field in filter(None, (first, second)):
                    bounds[field] = _bounds(field, labels[field], key)
        indices = range(len(entries))
        available = {i: value for i, value in x.items() if y is None or i in y}
        for field, (low, high) in bounds.items():
            if low is not None and high is not None and low > high:
                st.warning("The minimum exceeds the maximum. Adjust the range in Filter values.")
                return [], first
            available = {i: v for i, v in available.items() if
                         (low is None or columns[field][i] >= low) and (high is None or columns[field][i] <= high)}
        matched = matching_entries(indices, available, order=order, mode=show)
        positions = [i for i in matched if i in available]
        if show != "All rows" or order != "Original order":
            controls = [show, order]
            for field, (low, high) in bounds.items():
                controls.append(f"{labels[field]} {low if low is not None else '…'} to {high if high is not None else '…'}")
            st.caption(_plain(" · ".join(controls)))
        selected = _selection(entries, x, y, (labels[first], labels.get(second)), positions, self.runs, key) if positions else None
        if selected is not None:
            matched = [i for i in matched if i in selected]
            st.caption(f"Showing {len(matched):,} of {len(positions):,} plotted rows across all pages.")
        elif positions:
            st.caption(f"{len(positions):,} plotted · {len(matched) - len(positions):,} missing · "
                       "Click to filter the table. Shift-click to add, or use box or lasso above.")
        elif matched:
            st.info(f"{len(matched):,} matching rows. No values to plot with these axes and filters.")
        rows = [entries[i] for i in matched]
        if rows and (selected is not None or show != "All rows"):
            self._actions(key, rows, selected is not None)
        return rows, first

    def _actions(self, key, rows, marked):
        # Back navigation restores measurement controls. Keep action keys separate.
        count = len(rows)
        with st.container(horizontal=True, vertical_alignment="center", gap="small"):
            if _comparable(rows):
                self.compare = st.button(f"Compare {count}", icon=":material/compare:", key="protein-compare-" + key,
                                         help="Open just these models in 3D without changing your table checks.")
            self.check = st.button(f"Check {count:,} row{'s' if count != 1 else ''}", key="protein-check-" + key,
                                   help="Add these matches to existing table checks across all pages.")
            self.save = st.button("Save selection", type="primary", key="protein-save-" + key,
                                  disabled=read_only_workspace(),
                                  help="Save just the matching rows, independent of other table checks.")
            if marked:
                st.button("Clear plot selection", key="protein-clear-" + key, on_click=_reset, args=(key + "-revision",))


@st.dialog("Save chart selection")
def save_chart_selection(database, user, projects, entries, cache, index, filters):
    from .database_ui import result_project_reference
    from .datasets import create_dataset, result_provenance

    if read_only_workspace() or cache.get_index(database, user, **filters) is not index:
        st.warning("Refresh the results before saving this selection.")
        return
    sources = {}
    for entry in entries:
        result = entry["result"]
        sources.setdefault(result["molecule_id"], result["group_id"])
    provenance = result_provenance(entries)
    try:
        files, _ = _chosen_files(database, user, entries, choose=False)
        st.caption(selection_summary(sources, files))
        if len(entries) != len(sources):
            st.caption("Repeated molecules are saved once with all selected models.")
        name = st.text_input("Selection name", key="chart-selection-name")
        project = result_project_reference(database, user, projects, sources, provenance, "chart-selection-project")
        if st.button("Save to my selections", type="primary", disabled=not name.strip(), key="chart-selection-confirm"):
            create_dataset(database, user, name.strip(), molecule_ids=list(sources), from_results=True,
                           source_groups=sources, source_structures=files, project_ids=[project] if project else [],
                           **provenance)
            st.session_state["protein-chart-saved"] = True
            st.rerun(scope="app")
    except ERRORS as exc:
        st.error(str(exc))
