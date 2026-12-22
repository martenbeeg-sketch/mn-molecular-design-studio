"""Shared evaluation controls for the records already visible to this user."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

import streamlit as st

from . import result_evaluation_store as store
from .result_evaluation import Criterion, NUMERIC, PRESENCE, TEXT, evaluate, number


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
    controls.selectbox("Add filter", fields, index=None, placeholder="Choose a field",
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


def _chart_range(finite):
    """Offer a focused axis only when long tails would flatten the central distribution."""
    import numpy as np

    low, high = float(finite.min()), float(finite.max())
    if len(finite) < 20:
        return low, high
    left, right = map(float, np.quantile(finite, [0.25, 0.75]))
    spread = right - left
    if spread <= 0 or high - low <= 20 * spread:
        return low, high
    return max(low, left - 3 * spread), min(high, right + 3 * spread)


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
    low, high = _chart_range(finite)
    outside = int(((finite < low) | (finite > high)).sum())
    if outside:
        full = panel.checkbox("Show full range", key=key + "-full-range",
                              help="The focused chart extends three interquartile ranges beyond each quartile.")
        if full:
            low, high = float(finite.min()), float(finite.max())
        else:
            panel.caption(f"Focused on {low:.5g} to {high:.5g}. {outside:,} values outside this range "
                          "still count toward the filters and totals.")
    total, edges = np.histogram(finite, range=(low, high), bins=min(40, max(1, int(len(finite) ** 0.5))))
    selected, _ = np.histogram(values[matches], bins=edges)
    fig = go.Figure()
    for name, counts, color in (("Measured", total, "#bbcec9"), ("Match", selected, "#237c66")):
        fig.add_bar(x=(edges[:-1] + edges[1:]) / 2, width=np.diff(edges), y=counts, name=name,
                    marker_color=color)
    for rule in rules:
        if rule.field == field and rule.test in NUMERIC:
            if edges[0] <= rule.value <= edges[-1]:
                fig.add_vline(x=rule.value, line_color="#bf592a", line_dash="dash")
            else:
                panel.caption(f"Threshold {rule.value:g} lies outside the chart.")
    fig.update_layout(height=226, margin=dict(t=12, b=4, l=12, r=12), barmode="overlay",
                      xaxis_title=field, yaxis_title="Records",
                      legend=dict(orientation="h", y=1.02, yanchor="bottom"))
    panel.plotly_chart(fig, key=key + "-hist", width="stretch", config={"displayModeBar": False})


def evaluation_controls(key):
    user = (st.session_state.get("_molecular_database_user") or {}).get("id")
    scope = "evaluate-" + store.digest([user, key])[:24]
    tools = st.container(horizontal=True, vertical_alignment="center")
    if tools.toggle("Evaluate", key=scope, persist_state="session",
                    help="Filter all available records in this view before search and paging."):
        return tools, user, scope
    return None


def filter_records(rows, labels, measures, *, key, projection=None, controls=None, registration=None):
    """Filter before pagination. Keep additional source fields off the default table."""
    if registration:
        st.session_state["result-selection-source"] = (registration.location, registration.kind)
    controls = controls or evaluation_controls(key)
    if not controls:
        return range(len(rows)), None
    tools, user, scope = controls
    records = projection() if projection else rows
    source = store.digest([key, records, labels])
    prefix = scope + "-" + source[:24]
    names = dict.fromkeys(k for row in records for k in row if not k.startswith("_"))
    numeric = dict.fromkeys([*(m for m in measures if m in names),
                             *(k for row in records for k, v in row.items()
                               if k in names and type(v) in (float, int))])
    fields = list(dict.fromkeys([*numeric, *names]))
    try:
        items = store.available(user, source, fields, numeric, size=len(rows))
    except OSError:
        st.warning("Private evaluations could not be read on this workstation.")
        items = []
    with st.container(border=True):
        state = st.session_state
        if opened := state.pop(prefix + "-open", None):
            state[prefix + "-mode"] = "Saved"
            state[prefix + "-saved"] = opened
            state.pop(prefix + "-title", None)
            state.pop(prefix + "-note", None)
            state.pop(prefix + "-draft-note", None)
            st.success("Evaluation saved privately.")
        if items:
            options = ["Review", "Saved"] + (["Compare"] if len(items) > 1 else [])
            mode = tools.segmented_control("Evaluations", options, default="Review", required=True,
                                           label_visibility="collapsed", key=prefix + "-mode",
                                           persist_state="session")
            if mode != "Review":
                return _saved_view(items, mode, prefix, rows, labels, registration)
        if state.pop(prefix + "-copied", None):
            st.caption("Editing a copy. Give it a new name to save a separate version.")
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
            return [], None
        for slot, n, gaps in zip(details, result.counts, result.missing):
            slot.caption(f"{n:,} match · {gaps:,} missing")
        order = result.matches
        if rules:
            st.progress(len(order) / len(rows), text=f"{len(order):,} of {len(rows):,} match · {len(order)/len(rows):.1%}")
            _distribution(records, rules, order, prefix)
        if not order:
            st.info("No records match. Adjust a threshold or clear the filters.")
        visible, review = _personal(prefix, order)
        if user:
            presets = tools.popover("Filter presets", key=prefix + "-presets", on_change="rerun")
            save = tools.popover("Save evaluation", key=prefix + "-save-panel", on_change="rerun",
                                 icon=":material/bookmark_add:")
            for panel, render, args in (
                (presets, _presets, (user, prefix, rules, match_any, fields, numeric)),
                (save, _save, (user, source, prefix, fields, numeric, len(rows), rules, match_any, order, review)),
            ):
                if panel.open:
                    with panel:
                        try:
                            render(*args)
                        except ValueError as exc:
                            st.warning(str(exc))
                        except OSError:
                            st.warning("Private storage is unavailable on this workstation.")
        if registration and visible and state.get(review.key + "-view") == "Shortlist":
            from .result_registration_ui import action
            action(tools, registration, visible, labels, prefix, title="Shortlist")
        return visible, review


def _mark(key, indexes, action):
    """Apply a personal decision. Bulk selection always respects explicit exclusions."""
    decisions = dict(st.session_state.get(key, {}))
    for index in indexes:
        if action == "Clear":
            decisions.pop(index, None)
        elif action == "Add":
            decisions.setdefault(index, "Shortlist")
        else:
            decisions[index] = action
    st.session_state[key] = decisions


def pick_records(widget, order, review, destination, *, plot=False):
    """Map table checks and box selections through the exact page and plotted positions."""
    selection = (st.session_state.get(widget) or {}).get("selection") or {}
    if plot:
        positions = [p.get("point_index", p.get("point_number")) for p in selection.get("points", [])]
    else:
        positions = selection.get("rows", [])
    if not isinstance(positions, list) or any(type(i) is not int or not 0 <= i < len(order) for i in positions):
        return
    chosen = [order[i] for i in positions]
    if not plot:
        if "rows" not in selection:
            return
        removed = set(order).difference(chosen)
        _mark(review.key, [i for i in removed if review.decisions.get(i) == "Shortlist"], "Clear")
    _mark(review.key, chosen, "Add")
    if chosen:
        st.session_state[destination] = chosen[-1]


@dataclass(frozen=True)
class Review:
    key: str
    decisions: dict
    picking: bool

    def actions(self, index):
        bar = st.container(horizontal=True, vertical_alignment="center")
        for action, undo, icon in (("Shortlist", "Remove from shortlist", "star"),
                                   ("Exclude", "Undo exclusion", "block")):
            active = self.decisions.get(index) == action
            bar.button(undo if active else action, key=f"{self.key}-{action}-{index}",
                       icon=f":material/{icon}:", type="primary" if active else "secondary",
                       on_click=_mark, args=(self.key, [index], "Clear" if active else action))
        if self.picking:
            bar.caption("Check rows or drag a box on the plot to shortlist. Excluded records stay excluded.")


def _personal(prefix, matches):
    key = prefix + "-personal"
    decisions = st.session_state.get(key, {})
    groups = {"Matches": matches,
              "Shortlist": sorted(i for i, status in decisions.items() if status == "Shortlist"),
              "Excluded": sorted(i for i, status in decisions.items() if status == "Exclude"),
              "Unreviewed": [i for i in matches if i not in decisions]}
    bar = st.container(horizontal=True, vertical_alignment="bottom")
    view = bar.segmented_control("Review", list(groups), default="Matches", required=True, wrap=True,
                                 key=key + "-view",
                                 format_func=lambda v: f"{v} · {len(groups[v]):,}", persist_state="session",
                                 help="Matches and Unreviewed use your filters. Shortlist and Excluded show all "
                                      "your decisions in this set, even when you change the filters.")
    if view == "Matches":
        bar.button("Shortlist matches", key=key + "-add", disabled=not groups["Unreviewed"],
                   on_click=_mark, args=(key, matches, "Add"),
                   help="Add every matching record across all pages except your exclusions.")
    picking = view == "Matches" and len(matches) > 1 and bar.checkbox("Pick several", key=key + "-pick",
                                                                     persist_state="session")
    if view in ("Shortlist", "Excluded"):
        st.caption("Showing your decisions across this set, including records outside the current filters.")
        if groups[view]:
            with bar.popover("Clear list", key=key + "-clear-list"):
                st.caption("This affects only the current draft. Saved evaluations stay unchanged.")
                st.button("Clear shortlist" if view == "Shortlist" else "Undo all exclusions",
                          key=key + "-reset-" + view, on_click=_mark, args=(key, groups[view], "Clear"))
    if view != "Matches" and not groups[view]:
        st.caption("Nothing here yet. Open Matches to review records.")
    return groups[view], Review(key, decisions, picking)


def _describe(item):
    joiner = " OR " if item.match_any else " AND "
    return joiner.join(f"{rule.field} {rule.test}" + ("" if rule.test in PRESENCE else f" {rule.value}")
                       for rule in item.rules) or "No filters"


def _copy(key, item):
    state = st.session_state
    _replace(state, key, item.rules, item.match_any)
    state[key + "-personal"] = {**dict.fromkeys(item.shortlist, "Shortlist"),
                                **dict.fromkeys(item.excluded, "Exclude")}
    state[key + "-personal-view"] = item.choice
    state[key + "-mode"] = "Review"
    state[key + "-draft-note"] = item.note
    state[key + "-copied"] = item.name


def _presets(user, key, rules, match_any, fields, numeric):
    st.caption("Only the filters are reused. The same field names and types must be available.")
    items = store.available(user, None, fields, numeric)
    if items:
        item = _choose_saved("Filter preset", items, key + "-preset")
        st.text(_describe(item))
        st.button("Apply filters", key=key + "-apply", on_click=_replace,
                  args=(st.session_state, key, item.rules, item.match_any))
    if rules:
        with st.form(key + "-preset-form"):
            name = st.text_input("New preset name", key=key + "-preset-name", max_chars=80)
            submit = st.form_submit_button("Save filters")
        if submit:
            store.save(user, None, name, rules, match_any, fields, numeric)
            st.success("Filters saved for compatible runs.")
    elif not items:
        st.caption("Add a filter to save your first preset.")


def _save(user, source, key, fields, numeric, size, rules, match_any, matches, review):
    st.caption("Private on this workstation. Saving leaves the original run and Data Browser unchanged.")
    count = Counter(review.decisions.values())
    kept = sum(review.decisions.get(i) != "Exclude" for i in matches)
    options = {"Matches": f"Matches except exclusions · {kept:,}",
               "Shortlist": f"Entire shortlist · {count['Shortlist']:,}"}
    with st.form(key + "-save-form", enter_to_submit=False):
        choice = st.radio("Save which records?", list(options), format_func=options.get,
                          index=int(bool(count["Shortlist"])), key=key + "-target")
        st.caption("Includes all pages, regardless of the search box. Your filters and review decisions are retained.")
        name = st.text_input("Evaluation name", key=key + "-title", max_chars=80)
        note = st.text_area("Review note (optional)", value=st.session_state.get(key + "-draft-note", ""),
                            key=key + "-note", max_chars=500, height=70)
        submit = st.form_submit_button("Save privately", type="primary")
    if submit:
        job = st.session_state.get("result-review-job", {})
        job_key = job.get("key") if (st.session_state.get("page") == "Job details" and
            job.get("reference") == st.session_state.get("selected-job-reference") and job.get("user") == user) else None
        item = store.save(user, source, name, rules, match_any, fields, numeric, size=size, job_key=job_key,
                          matches=matches, decisions=review.decisions, choice=choice, note=note)
        st.session_state[key + "-open"] = item.name
        st.rerun()


def _choose_saved(label, items, key):
    by_name = {item.name: item for item in items}
    return by_name[st.selectbox(label, list(by_name), key=key)]


def _report(item, size):
    st.caption(f"{item.created[:16].replace('T', ' ')} UTC · {item.choice}")
    st.text(_describe(item))
    if item.note:
        st.text(item.note)
    st.progress(len(item.selected) / size,
                text=f"{len(item.selected):,} of {size:,} saved · {len(item.selected)/size:.1%}")
    st.caption(f"{len(item.matches):,} matched · {len(item.shortlist):,} shortlisted · {len(item.excluded):,} excluded")


def _csv(rows, labels, order):
    import csv
    import io
    from .csv_export import spreadsheet_cell

    fields = dict.fromkeys(k for row in rows for k in row if not k.startswith("_"))
    out = io.StringIO()
    writer = csv.writer(out)
    writer.writerow(["View row", "Result label", *map(spreadsheet_cell, fields)])
    for i in order:
        writer.writerow([i + 1, spreadsheet_cell(labels[i]), *(spreadsheet_cell(rows[i].get(k)) for k in fields)])
    return out.getvalue().encode("utf-8-sig")


def _saved_view(items, mode, key, rows, labels, registration):
    if mode == "Saved":
        item = _choose_saved("Saved evaluation", items, key + "-saved")
        _report(item, len(rows))
        order = list(item.selected)
        versions, title = [item], "Saved evaluation"
        actions = st.container(horizontal=True)
        actions.button("Edit a copy", key=key + "-copy", on_click=_copy, args=(key, item),
                       help="Replace your current draft with these filters and decisions. Saved versions stay intact.")
    else:
        left, right = st.columns(2)
        with left:
            first = _choose_saved("Evaluation A", items, key + "-left")
            _report(first, len(rows))
        with right:
            second = _choose_saved("Evaluation B", [i for i in items if i != first], key + "-right")
            _report(second, len(rows))
        groups = store.comparison(first, second)
        actions = st.container(horizontal=True, vertical_alignment="bottom")
        choice = actions.segmented_control("Compare saved records", list(groups), wrap=True,
                                           format_func=lambda v: f"{v} · {len(groups[v]):,}",
                                           default="Both", required=True, key=key + "-comparison")
        order = groups[choice]
        versions, title = [first, second], "Comparison · " + choice
    if order:
        if registration:
            from .result_registration_ui import action
            action(actions, registration, order, labels, key, title=title, snapshots=versions)
        title = "Download 1 record" if len(order) == 1 else f"Download {len(order):,} records"
        actions.download_button(title, data=lambda: _csv(rows, labels, order),
                                file_name="evaluation.csv", mime="text/csv", key=key + "-csv",
                                on_click="ignore", help="All selected rows, before search or paging.")
    else:
        st.info("There are no records in this selection.")
    return order, None
