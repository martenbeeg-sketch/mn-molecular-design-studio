"""Optional, read-only exploration of recorded measurements across a folder."""
from __future__ import annotations

from bisect import bisect_left
from collections import defaultdict
import hashlib
import math

import streamlit as st

from mn_molecular_design_studio.data_browser_table import accessible_entries, column_label, result_table
from mn_molecular_design_studio.database_browser_labels import tool_label

# Keep one sparse numeric projection in this session. The source rows can also
# contain structures, sequences and nested evidence, so only hydrate a page at a time.
CHUNK_SIZE = 250
MAX_VALUES = 1_000_000


def measurement_columns(database, index, entries, *, cache=None):
    columns = defaultdict(dict)
    count = 0
    for start in range(0, len(entries), CHUNK_SIZE):
        chunk = entries[start:start + CHUNK_SIZE]
        rows = result_table(database, index, chunk, cache=cache)
        if len(rows) != len(chunk):
            raise ValueError("Access to these results changed. Refresh the folder before exploring measurements.")
        for position, row in enumerate(rows, start):
            for field, raw in row.items():
                if not field.startswith(("Result · ", "Analysis · ", "Admission evidence · ")):
                    continue
                if isinstance(raw, bool) or raw is None:
                    continue
                try:
                    value = float(raw)
                except (TypeError, ValueError, OverflowError):
                    continue
                if math.isfinite(value):
                    count += 1
                    if count > MAX_VALUES:
                        raise ValueError("This listing contains too many measurements to chart at once. "
                                         "Refine the folder or search for a smaller set.")
                    columns[field][position] = value
    return dict(columns)


def matching_entries(entries, values, *, order="Original order", mode="All rows", lower=None, upper=None):
    """Stable numeric order. Absent and nonfinite values always sort last."""
    if lower is not None and upper is not None and lower > upper:
        raise ValueError("The minimum exceeds the maximum. Adjust the range to see matching rows.")
    present = [i for i in range(len(entries)) if i in values
               and (lower is None or values[i] >= lower) and (upper is None or values[i] <= upper)]
    if mode == "Missing value":
        return [entry for i, entry in enumerate(entries) if i not in values]
    if order != "Original order":
        present.sort(key=values.get, reverse=order == "Highest first")
    if mode == "All rows":
        if order == "Original order":
            return entries
        present.extend(i for i in range(len(entries)) if i not in values)
    return [entries[i] for i in present]


def _method(entry):
    result = entry["result"]
    return (str(result.get("tool") or ""), str((result.get("evaluation") or {}).get("engine_version") or ""),
            str(entry["outcome"].get("activity") or ""))


def _method_label(method):
    tool, version, activity = method
    return " · ".join(filter(None, (tool_label(tool) if tool else "Method unrecorded", version, activity)))


def _histogram(values):
    """Keep distinct bin labels even for differences at floating point precision."""
    numbers = sorted(values)
    size = len(numbers)
    low, high = numbers[0], numbers[-1]
    a, b = numbers[(size - 1) // 2], numbers[size // 2]
    midpoint = (a + b) / 2 if math.isfinite(a + b) else a / 2 + b / 2
    bins = min(15, math.ceil(math.sqrt(size)))
    edges = [low]
    for i in range(1, bins):
        fraction = i / bins
        edge = (low * (1 - fraction) + high * fraction if low < 0 < high
                else low + (high - low) * fraction)
        if edges[-1] < edge < high:
            edges.append(edge)
    if low < high:
        edges.append(high)
    indices = [0, *(bisect_left(numbers, edge) for edge in edges[1:-1]), size]
    counts = [end - start for start, end in zip(indices, indices[1:])]
    distinct = set(edges) | {midpoint}
    for precision in (5, 8, 12, 17):
        labels = {number: format(number, f".{precision}g") for number in distinct}
        if len(set(labels.values())) == len(labels):
            break
    intervals = [f"{labels[left]} – {labels[right]}" for left, right in zip(edges, edges[1:])]
    return (labels[low], labels[midpoint], labels[high]), intervals, counts


def _distribution(values):
    import pandas as pd

    (low, midpoint, high), intervals, counts = _histogram(values.values())
    st.caption(f"Minimum {low} · Median {midpoint} · Maximum {high}")
    if not intervals:
        return
    st.bar_chart(pd.DataFrame({"Interval": intervals, "Rows": counts}),
                 x="Interval", y="Rows", sort=False, height=180)
    st.caption("Counts cover all matching pages before applying a range. The last interval includes its upper limit.")


def explore_measurements(database, index, entries, snapshot, signature, *, cache, chart=None):
    """Return original entry objects, so the viewer, selection and CSV all agree."""
    key = "data-browser-explore-" + signature
    enabled = chart.enabled if chart is not None else st.toggle("Explore measurements across pages", key=key,
        help="Load numeric results for one method. Filter, sort or inspect missing values.")
    if not enabled:
        st.session_state.pop("data-browser-measurements", None)
        return entries, ""
    with st.container(border=True):
        groups = defaultdict(list)
        for entry in accessible_entries(index, entries):
            groups[_method(entry)].append(entry)
        if not groups:
            return [], ""
        methods = sorted(groups, key=_method_label)
        if chart is not None:
            methods.sort(key=lambda method: -len(groups[method]))
            if len(methods) > 1 and chart.focus and key + "-method" not in st.session_state:
                # Changing the row grouping must not silently open a different method.
                for method, group in groups.items():
                    if any(row["id"] == chart.focus for row in group):
                        st.session_state[key + "-method"] = method
                        break
        if len(methods) > 1:
            selected = st.selectbox("Method and version", methods, key=key + "-method",
                format_func=lambda method: f"{_method_label(method)} ({method[0] or 'unknown'}) · {len(groups[method]):,}")
        else:
            selected = methods[0]
            st.caption(_method_label(selected))
        scoped = groups[selected]
        token = (snapshot, signature, selected)
        saved = st.session_state.get("data-browser-measurements")
        if not saved or saved[0] != token:
            try:
                with st.spinner(f"Reading {len(scoped):,} saved results…"):
                    columns = measurement_columns(database, index, scoped, cache=cache)
            except ValueError as exc:
                st.warning(str(exc))
                return scoped, ""
            st.session_state["data-browser-measurements"] = (token, columns)
        else:
            columns = saved[1]
        if not columns:
            st.info("No numeric measurements are recorded for this method in the current listing.")
            return scoped, ""
        key += "-" + hashlib.sha256(repr(selected).encode()).hexdigest()[:12]
        options = sorted(columns, key=lambda field: (not field.startswith("Result · "), column_label(field), field))
        if chart is not None:
            return chart.render(scoped, columns, options, key)
        field = st.selectbox("Measurement", options, key=key + "-field", format_func=column_label)
        values = columns[field]
        st.caption(f"{field} · {len(values):,} measured · {len(scoped) - len(values):,} missing or nonnumeric")
        _distribution(values)
        key += "-" + hashlib.sha256(field.encode()).hexdigest()[:12]
        left, right = st.columns(2)
        mode = left.selectbox("Show", ["All rows", "With value", "Missing value", "Within range"], key=key + "-mode")
        order = right.selectbox("Order", ["Original order", "Lowest first", "Highest first"],
                                disabled=mode == "Missing value", key=key + "-order")
        lower = upper = None
        if mode == "Within range":
            left, right = st.columns(2)
            lower = left.number_input("Minimum (inclusive)", value=None, format="%.15g", placeholder="No minimum", key=key + "-min")
            upper = right.number_input("Maximum (inclusive)", value=None, format="%.15g", placeholder="No maximum", key=key + "-max")
        try:
            matched = matching_entries(scoped, values, order=order, mode=mode, lower=lower, upper=upper)
        except ValueError as exc:
            st.warning(str(exc))
            return [], field
        st.caption(f"Showing {len(matched):,} of {len(scoped):,} rows for this method. "
                   "Selection and CSV export use these matches. Saved values and admission decisions stay unchanged.")
        return matched, field
