"""Synchronize native Mol* author-site picks and the Datasets range controls."""
from __future__ import annotations

import json
import re
from collections import defaultdict

import streamlit as st

from mn_molecular_design_studio.molecular_preparation import parse_residue_ranges


def intervals(bounds):
    return (bounds,) if bounds and isinstance(bounds[0], int) else bounds or ()


def trim_preview(report, chosen):
    """Keep the original polymer visible. Count individual sites, never absent positions."""
    excluded = defaultdict(list)
    marks = report["marks"].copy()
    for site in report["sites"]:
        chain, number, _ = site
        if not any(start <= number <= end for start, end in intervals(chosen.get(chain))):
            marks[site] = "excluded"
            excluded[chain].append(number)
    removed = sum(map(len, excluded.values()))
    kept = len(report["sites"]) - removed
    return {**report, "marks": marks}, kept, excluded


def _span(start, end):
    return f"{start}–{end}" if start != end else str(start)


def range_summary(chosen):
    parts = [chain + " " + ", ".join(_span(*span) for span in intervals(bounds))
             for chain, bounds in chosen.items() if bounds]
    label = " · ".join(parts)
    return label if len(label) <= 64 else f"{len(parts)} chains · {sum(len(intervals(b)) for b in chosen.values())} ranges"


def _removed_labels(numbers):
    spans = []
    for number in sorted(set(numbers)):
        if spans and spans[-1][1] == number - 1:
            spans[-1] = (spans[-1][0], number)
        else:
            spans.append((number, number))
    return ", ".join(_span(*span) for span in spans)


def read_selection(value, sites):
    """Accept only native polymer picks matching the current source, including insertion codes."""
    def site(item):
        chain = (item["chainId"] or "_").strip() or "_"
        point = chain, int(item["residueNumber"]), item["insertionCode"].strip()
        if sites.get(point) != item["residueName"] or point not in sites:
            raise ValueError("The picked residue does not belong to this model.")
        return point

    try:
        event = json.loads(value) if isinstance(value, str) else value
        first = site(event["residuePick"])
        last = site(event["rangeEnd"]) if event.get("rangeEnd") else first
        if first[0] == last[0]:
            return tuple(sorted((first, last)))
    except (ValueError, KeyError, TypeError, AttributeError):
        return None


def _dismiss(key):
    st.session_state.pop(key + "-focus", None)
    viewer = st.session_state.get(key + "-trim-viewer")
    st.session_state[key + "-dismissed"] = (viewer, st.session_state.get(viewer) if viewer else None)


def _set_bounds(key, chain, bounds):
    st.session_state[f"{key}-{chain}"] = bounds
    st.session_state[f"{key}-{chain}-ranges"] = ""
    _dismiss(key)


def _without_selection(bounds, first, last):
    remaining = []
    for low, high in intervals(bounds):
        if low < first:
            remaining.append((low, min(high, first - 1)))
        if high > last:
            remaining.append((max(low, last + 1), high))
    return remaining


def _exclude(key, chain, spans):
    if len(spans) == 1:
        _set_bounds(key, chain, spans[0])
    else:
        st.session_state[f"{key}-{chain}-ranges"] = ", ".join(_span(*span) for span in spans)
        _dismiss(key)


def select_ranges(keep, ranges, key):
    chosen = {}
    for chain in keep:
        bounds = ranges[chain]
        widget = f"{key}-{chain}"
        separate = st.session_state.get(widget + "-ranges", "").strip()
        if bounds and bounds[0] < bounds[1]:
            if separate:
                st.caption(f"Chain {chain} · Keeping separate ranges · {separate}")
                st.button(f"Use full range for chain {chain}", on_click=_set_bounds,
                          args=(key, chain, bounds), key=widget + "-full")
            else:
                bounds = tuple(st.slider(f"Chain {chain} residue range", min_value=bounds[0], max_value=bounds[1],
                                         value=bounds, key=widget, on_change=_dismiss, args=(key,)))
        chosen[chain] = bounds
    actions = st.container()
    if any(bounds is not None for bounds in chosen.values()):
        with st.expander("Keep separate residue ranges"):
            for chain, bounds in chosen.items():
                if bounds is None:
                    continue
                selection = st.text_input(f"Chain {chain} ranges", placeholder="12-30, 45-60",
                                          help="These ranges replace the slider. Clear to use the full range.",
                                          key=f"{key}-{chain}-ranges", on_change=_dismiss, args=(key,))
                if selection.strip():
                    segments = parse_residue_ranges(selection)
                    minimum, maximum = ranges[chain]
                    if any(not minimum <= start <= end <= maximum for start, end in segments):
                        raise ValueError(f"Chain {chain} ranges must be within {minimum} to {maximum}.")
                    chosen[chain] = segments
    return chosen, actions


def _highlights(first, last):
    chain, start, insertion = first
    if not re.fullmatch(r"[^:\s^]+", chain):
        return []
    if first == last and re.fullmatch("[A-Za-z0-9]?", insertion):
        return [f"{chain}:{start}^{insertion or '_'}"]
    # The viewer expands range selectors. Avoid allocating unbounded arrays
    # when a file uses sparse author numbering.
    if last[1] - start > 10000:
        return [f"{chain}:{start}", f"{chain}:{last[1]}"]
    return [f"{chain}:{start}-{last[1]}"]


def trim_actions(key, viewer, report, ranges, chosen):
    st.session_state[key + "-trim-viewer"] = viewer
    value = st.session_state.get(viewer)
    if not value or st.session_state.get(key + "-dismissed") == (viewer, value):
        return []
    sites = report["sites"]
    picked = read_selection(value, sites)
    if not picked:
        st.caption("Select a polymer residue to change a trim.")
        return []
    first, last = picked
    chain, start, insertion = first
    end = last[1]
    label = f"{sites[first]} {start}{insertion}"
    if last != first:
        label += f" – {sites[last]} {end}{last[2]}"
    st.markdown(f":green-background[Selected] · **{chain} · {label}**")
    if any(c == chain and n in (start, end) and code for c, n, code in sites):
        st.caption("Trimming includes every insertion at a boundary number.")
    if chosen[chain] != ranges[chain] and not isinstance(chosen[chain][0], int):
        st.caption("Setting a new boundary replaces the separate ranges for this chain.")
    lower = min(a for a, _ in intervals(chosen[chain]))
    upper = max(b for _, b in intervals(chosen[chain]))
    with st.container(horizontal=True):
        if first == last:
            st.button("Set start", key=key + "-start", on_click=_set_bounds, args=(key, chain, (start, upper)),
                      disabled=start > upper)
            st.button("Set end", key=key + "-end", on_click=_set_bounds, args=(key, chain, (lower, end)),
                      disabled=end < lower)
        else:
            st.button("Keep selected range", key=key + "-keep", on_click=_set_bounds, args=(key, chain, (start, end)))
            spans = _without_selection(chosen[chain], start, end)
            if spans and any(c == chain and start <= n <= end and report["marks"].get((c, n, ins)) != "excluded"
                             for c, n, ins in sites):
                st.button("Trim selection", key=key + "-exclude", on_click=_exclude, args=(key, chain, spans))
        st.button("Clear selection", key=key + "-clear", on_click=_dismiss, args=(key,))
    return _highlights(first, last)


def trim_summary(key, kept, excluded, ranges):
    count = sum(map(len, excluded.values()))
    st.markdown(f"**{kept:,} kept** · {count:,} trimmed · Polymer residues")
    for chain, numbers in excluded.items():
        st.caption(f"Trimmed from {chain} · {_removed_labels(numbers)}")
        if not st.session_state.get(f"{key}-{chain}-ranges", "").strip():
            st.button(f"Reset chain {chain}", key=f"{key}-{chain}-reset",
                      on_click=_set_bounds, args=(key, chain, ranges[chain]))
