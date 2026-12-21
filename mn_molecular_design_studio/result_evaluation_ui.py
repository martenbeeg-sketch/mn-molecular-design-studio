"""Shared evaluation controls for the records already visible to this user."""
from __future__ import annotations

from collections import Counter
import hashlib
import json

import streamlit as st

from .result_evaluation import Criterion, NUMERIC, PRESENCE, TEXT, evaluate, number


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()


def _replace(state, key, rules, match_any=False):
    # A new editor revision discards old widget values, including those for a removed rule.
    state[key + "-revision"] = state.get(key + "-revision", 0) + 1
    state[key + "-rules"] = rules
    state[key + "-any"] = match_any


def _add(state, key, widget, numeric, rows):
    field = state.pop(widget, None)
    if not field:
        return
    if field in numeric:
        values = (number(row.get(field)) for row in rows)
        rule = Criterion(field, "≥", min((n for n in values if n is not None), default=0.0))
    else:
        rule = Criterion(field, "contains", "")
    _replace(state, key, [*state.get(key + "-rules", []), rule], state.get(key + "-any", False))


def _edit(rows, numeric, fields, key):
    state = st.session_state
    rules = state.get(key + "-rules", [])
    rev = key + "-" + str(state.get(key + "-revision", 0))
    controls = st.container(horizontal=True, vertical_alignment="bottom")
    controls.selectbox("Add filter", fields, index=None, placeholder="Choose a measurement or property",
                       key=rev + "-add", on_change=_add, args=(state, key, rev + "-add", numeric, rows))
    match_any = state.get(key + "-any", False)
    if len(rules) > 1:
        choices = ["All", "Any"]
        match_any = controls.segmented_control("Match criteria", choices, default=choices[int(match_any)],
                                               required=True, key=rev + "-logic", persist_state="session") == "Any"
        state[key + "-any"] = match_any
    if rules:
        controls.button("Clear filters", key=rev + "-clear", on_click=_replace, args=(state, key, []))
    edited, details = [], []
    for i, rule in enumerate(rules):
        prefix = f"{rev}-{i}"
        numeric_field = rule.field in numeric
        choices = [*(NUMERIC if numeric_field else TEXT), *PRESENCE]
        row = st.container(horizontal=True, vertical_alignment="bottom")
        test = row.selectbox(rule.field, choices, index=choices.index(rule.test), key=prefix + "-op",
                             persist_state="session")
        if test in PRESENCE:
            value = None
        elif numeric_field:
            value = row.number_input("Threshold", value=number(rule.value), format="%0.8g", key=prefix + "-n",
                                     persist_state="session")
        else:
            value = row.text_input("Text to match", value=rule.value or "", key=prefix + "-text", max_chars=200,
                                   persist_state="session")
        details.append(row.empty())
        row.button("Remove", key=prefix + "-remove", icon=":material/close:", on_click=_replace,
                   args=(state, key, rules[:i] + rules[i + 1:], match_any))
        edited.append(Criterion(rule.field, test, value))
    state[key + "-rules"] = edited
    return edited, match_any, details


def _distribution(rows, rules, matches, key):
    """Bin on the server so even a large result sends only counts to the plot."""
    fields = list(dict.fromkeys(r.field for r in rules if r.test in NUMERIC))
    if not fields:
        return
    panel = st.expander("Score distribution", key=key + "-distribution", on_change="rerun")
    if not panel.open:
        return
    import numpy as np
    import plotly.graph_objects as go

    field = fields[0] if len(fields) == 1 else panel.selectbox("Measurement", fields, key=key + "-histogram")
    values = np.asarray([number(row.get(field)) for row in rows], dtype=float)
    finite = values[np.isfinite(values)]
    if not len(finite):
        panel.caption("No measured values for this field.")
        return
    total, edges = np.histogram(finite, bins=min(40, max(1, int(len(finite) ** 0.5))))
    selected, _ = np.histogram(values[matches], bins=edges)
    fig = go.Figure()
    for name, counts, color in (("Measured", total, "#bbcec9"), ("Match", selected, "#237c66")):
        fig.add_bar(x=(edges[:-1] + edges[1:]) / 2, width=np.diff(edges), y=counts, name=name,
                    marker_color=color)
    for rule in rules:
        if rule.field == field and rule.test in NUMERIC:
            fig.add_vline(x=rule.value, line_color="#bf592a", line_dash="dash")
    fig.update_layout(height=200, margin=dict(t=6, b=4, l=12, r=12), barmode="overlay",
                      xaxis_title=field, yaxis_title="Records", legend=dict(orientation="h"))
    panel.plotly_chart(fig, key=key + "-hist", width="stretch", config={"displayModeBar": False})


def filter_records(rows, labels, measures, *, key, projection=None):
    """Filter before pagination. Keep additional source fields off the default table."""
    user = (st.session_state.get("_molecular_database_user") or {}).get("id")
    scope = "evaluate-" + _digest([user, key])[:24]
    if not st.toggle("Evaluate", key=scope, persist_state="session",
                     help="Filter all available records in this view before search and paging."):
        return range(len(rows))
    records = projection() if projection else rows
    prefix = scope + "-" + _digest([records, labels])[:24]
    names = dict.fromkeys(k for row in records for k in row if not k.startswith("_"))
    numeric = dict.fromkeys([*(m for m in measures if m in names),
                             *(k for row in records for k, v in row.items()
                               if k in names and type(v) in (float, int))])
    fields = list(dict.fromkeys([*numeric, *names]))
    with st.container(border=True):
        native = Counter(r.get("Design Status") for r in records)
        summary = f"{len(rows):,} available records · before search and paging"
        if native["Accepted"] or native["Not accepted"]:
            summary += (f" · Tool accepted {native['Accepted']:,} · Not accepted {native['Not accepted']:,}"
                        f" · Unreported {len(rows) - native['Accepted'] - native['Not accepted']:,}")
        st.caption(summary)
        rules, match_any, details = _edit(records, numeric, fields, prefix)
        try:
            result = evaluate(records, rules, numeric, match_any=match_any)
        except ValueError as exc:
            st.info(str(exc))
            return []
        for slot, n, gaps in zip(details, result.counts, result.missing):
            slot.caption(f"{n:,} match · {gaps:,} missing")
        order = result.matches
        if rules:
            st.progress(len(order) / len(rows), text=f"{len(order):,} of {len(rows):,} match · {len(order)/len(rows):.1%}")
            _distribution(records, rules, order, prefix)
        if not order:
            st.info("No records match. Adjust a threshold or clear the filters.")
        return order
