"""Lightweight, read-only navigation over rows already authorized for this run.

Callbacks translate *visible* positions to the original row numbers. Viewers
and downloads continue to use their existing source records and checks.
"""
from __future__ import annotations

from collections import Counter
import hashlib
from html import escape

import streamlit as st


from .result_evaluation import number

PAGE_SIZE = 100


def source_index(state, order, *, plot=False):
    """Missing values can make the plotted index differ from the visible row."""
    selection = (state or {}).get("selection") or {}
    if plot:
        points = selection.get("points") or []
        if not points:
            return None
        index = points[-1].get("point_index", points[-1].get("point_number"))
    else:
        indexes = selection.get("rows") or []
        if not indexes:
            return None
        index = indexes[-1]
    if type(index) is int and 0 <= index < len(order):
        return order[index]
    return None


def _choose(widget, order, destination, plot=False):
    index = source_index(st.session_state.get(widget), order, plot=plot)
    if index is not None:
        st.session_state[destination] = index


def sync_table(state, key, position):
    """Update an existing table in place so sorting and scrolling survive a selection."""
    return _sync_positions(state, key, [position] if position is not None else [])


def _sync_positions(state, key, positions):
    desired = {"selection": {"rows": positions}}
    if key in state and (state[key].get("selection") or {}).get("rows") != desired["selection"]["rows"]:
        state[key] = desired
    return desired


def _figure(rows, order, labels, selected, x_field, y_field):
    import plotly.graph_objects as go

    xs = [number(rows[i].get(x_field)) if x_field else i + 1 for i in order]
    ys = [number(rows[i].get(y_field)) for i in order]
    points = [(i, x, y) for i, x, y in zip(order, xs, ys) if x is not None and y is not None]
    ids = [i for i, _, _ in points]
    figure = go.Figure()
    figure.add_scatter(
        x=[x for _, x, _ in points], y=[y for _, _, y in points], mode="markers",
        marker=dict(color=["#d36c29" if i == selected else "#27816c" for i in ids],
                    size=[13 if i == selected else 8 for i in ids],
                    line=dict(width=1, color="white")),
        text=[escape(str(labels[i])[:140]) for i in ids],
        hovertemplate=("%{text}<br>" + escape(x_field or "Record number") + " · %{x:.6g}<br>"
                       + escape(y_field) + " · %{y:.6g}<extra></extra>"),
    )
    figure.update_layout(
        height=214, margin=dict(l=12, r=20, t=10, b=12), showlegend=False,
        xaxis_title=x_field or "Record number", yaxis_title=y_field,
        font=dict(size=12), clickmode="event+select", dragmode=False,
    )
    return figure, ids


def _unique_labels(labels):
    counts = Counter(labels)
    return [label if counts[label] == 1 else f"{label} · row {i + 1}" for i, label in enumerate(labels)]


def select_record(label, labels, rows, *, key, measures=(), default=0, projection=None,
                  evaluation=None, horizontal=None, registration=None):
    """Show one selector, a bounded table and a linked scatter plot over one page."""
    if not labels or len(labels) != len(rows):
        raise ValueError("A result label is required for every row.")
    total = len(rows)
    labels = _unique_labels([str(value) for value in labels])
    default = default if 0 <= default < total else 0
    current = st.session_state.get(key, default)
    if type(current) is not int or not 0 <= current < total:
        st.session_state.pop(key, None)
        current = default
    from .result_evaluation_ui import filter_records, pick_records

    order, review = filter_records(rows, labels, measures, key=key, projection=projection, controls=evaluation,
                                   registration=registration)
    direct_save = registration and evaluation is None and isinstance(order, range)

    def single_action(selected):
        if direct_save:
            from .result_registration_ui import action
            action(st, registration, [selected], labels, key)

    if not order:
        return None
    picking = review and review.picking
    if total == 1:
        selected = st.selectbox(label, [0], format_func=labels.__getitem__, key=key)
        if review:
            review.actions(selected)
        single_action(selected)
        return selected

    # A large run sends only one page of labels and values to the browser.
    if total > PAGE_SIZE:
        toolbar = st.container(horizontal=True, vertical_alignment="bottom")
        search = toolbar.text_input(f"Find {label.lower()}", key=key + "-find", icon=":material/search:",
                                    placeholder="Search by name or ID", persist_state="session").strip().casefold()
        if search:
            order = [i for i in order if search in labels[i].casefold()]
            if not order:
                st.info("No matches in this selection. Clear the search or change your filters.")
                return None
        page_key = key + "-page"
        pages = (len(order) + PAGE_SIZE - 1) // PAGE_SIZE
        start = order.index(current) // PAGE_SIZE if current in order else 0
        query = (search, len(order), order[0], order[-1])
        if st.session_state.get(key + "-last-query") != query:
            st.session_state[key + "-last-query"] = query
            st.session_state.pop(page_key, None)
        # A dialog rerun can restore the formatted label instead of the integer index.
        current_page = st.session_state.get(page_key, 0)
        if type(current_page) is not int or not 0 <= current_page < pages:
            st.session_state.pop(page_key, None)
        matches = len(order)
        page = toolbar.selectbox("Page", range(pages), index=start, key=page_key, persist_state="session",
                                 format_func=lambda i: f"{i + 1} of {pages} · {matches:,} records")
        order = order[page * PAGE_SIZE:(page + 1) * PAGE_SIZE]
    if current not in order:
        current = order[0]
        st.session_state.pop(key, None)
    available = [name for name in measures if any(number(rows[i].get(name)) is not None for i in order)]
    bar = st.container(horizontal=True, vertical_alignment="bottom")
    selected = bar.selectbox(label, order, index=order.index(current), format_func=labels.__getitem__,
                             key=key, persist_state="session")
    modes = ["Both", "Table", "Plot", "Focus"] if available else ["Table", "Focus"]
    if st.session_state.get(key + "-display", modes[0]) not in modes:
        st.session_state.pop(key + "-display", None)
    mode = bar.segmented_control("Show", modes, default=modes[0], required=True, key=key + "-display",
                                 persist_state="session",
                                 help="Focus hides the comparison while keeping the selected record.")
    if review:
        review.actions(selected)
    if mode == "Focus":
        single_action(selected)
        return selected
    x_field = horizontal
    y_field = None
    if mode in {"Both", "Plot"}:
        y_field = available[0]
        if len(available) > 1:
            if st.session_state.get(key + "-measure", y_field) not in available:
                st.session_state.pop(key + "-measure", None)
            y_field = bar.selectbox("Plot measurement", available, key=key + "-measure", persist_state="session")
            if mode == "Plot":
                x_options = [*([horizontal] if horizontal else []), "Record number",
                             *(name for name in available if name != y_field)]
                axis = bar.selectbox("Horizontal axis", x_options, key=key + "-x", persist_state="session")
                x_field = None if axis == "Record number" else axis
    if not picking:
        st.caption("Select a row or a point to inspect it. Orange marks the current record."
                   if mode == "Both" else "Select a point to inspect it." if mode == "Plot"
                   else "Select a row to inspect it.")
    table, chart = st.columns([1.13, 1]) if mode == "Both" else (st, st)
    # The table identity changes only for a new page or projection.
    context = (list(order), [labels[i] for i in order], y_field, bool(picking))
    stamp = hashlib.sha256(repr(context).encode()).hexdigest()[:14]
    if mode in {"Table", "Both"}:
        widget = key + "-rows-" + stamp
        fields = dict.fromkeys(field for i in order for field in rows[i])
        if y_field and fields:
            names = list(fields)
            first = names[0]
            names.remove(y_field)
            names.insert(0 if y_field == first else 1, y_field)
        else:
            names = list(fields)
        positions = ([j for j, i in enumerate(order) if review.decisions.get(i) == "Shortlist"]
                     if picking else [order.index(selected)])
        table.dataframe(
            [{field: rows[i].get(field) for field in names} for i in order],
            key=widget, width="stretch", hide_index=True, height=min(214, 38 + 35 * len(order)),
            selection_mode="multi-row" if picking else "single-row-required",
            on_select=lambda: pick_records(widget, order, review, key) if picking else _choose(widget, order, key),
            selection_default=_sync_positions(st.session_state, widget, positions),
        )
    if y_field:
        figure, ids = _figure(rows, order, labels, selected, x_field, y_field)
        plot_key = f"{key}-points-{stamp}-{x_field}-{selected}"
        if ids:
            if picking:
                figure.update_layout(dragmode="select")
                figure.update_traces(marker_symbol=[
                    {"Shortlist": "diamond", "Exclude": "x"}.get(review.decisions.get(i), "circle") for i in ids])
            chart.plotly_chart(figure, key=plot_key, width="stretch",
                               selection_mode=["points", "box"] if picking else "points",
                               on_select=lambda: (pick_records(plot_key, ids, review, key, plot=True) if picking
                                                  else _choose(plot_key, ids, key, True)),
                               config={"displayModeBar": False, "scrollZoom": False})
        if len(ids) < len(order):
            chart.caption(f"{len(order) - len(ids):,} records have no plotted value.")
    single_action(selected)
    return selected


def candidate_source(run_dir, candidates, *, kind='candidate', peer=None):
    if run_dir is not None or peer:
        from pathlib import Path
        from .result_registration import Source
        return Source(None if peer else Path(run_dir), kind, candidates, peer)


def candidate_fields(candidate, row):
    """Include saved scalar properties for evaluation without filling the table with columns."""
    metrics = candidate.get("metrics") or {}
    fields = {k: v for k, v in metrics.items() if isinstance(k, str) and type(v) in (str, float, int, bool)}
    values = {**fields, **row}
    if "Design Status" not in values:
        passed = fields.get("native_pass_filters")
        if passed is False or fields.get("backbone_integrity_status") == "rejected":
            values["Design Status"] = "Not accepted"
        elif passed is True:
            values["Design Status"] = "Accepted"
    sequence = candidate.get("binder_sequence") or candidate.get("sequence")
    if sequence:
        values.setdefault("Sequence", sequence)
    values["_source"] = [candidate.get(k) for k in ("candidate_id", "model_id", "complex_pdb", "binder_pdb")]
    return values


def select_design(label, candidates, rows, *, key, labels=None, default=0, run_dir=None, peer=None):
    """Reuse the tool's table, labels and default without reordering its source objects."""
    labels = labels or [str(item.get("candidate_id") or f"Design {i + 1}") for i, item in enumerate(candidates)]
    if len(rows) == 1:
        st.dataframe(rows, hide_index=True, width="stretch")
    elif rows:
        # Some design tables contain only identifiers. Offer existing numeric
        # fields when recorded, leaving unavailable measurements empty.
        extra = {"binder_length": "Length", "generated_residue_count": "Total Residues",
                 "binder_ca_count": "Binder Cα count", "binder_ca_radius_of_gyration": "Binder Cα radius of gyration"}
        rows = [dict(row) for row in rows]
        existing = set().union(*(row.keys() for row in rows))
        for field, column in extra.items():
            if column in existing:
                continue
            values = [number((item.get("metrics") or {}).get(field, item.get(field))) for item in candidates]
            if any(value is not None for value in values):
                for row, value in zip(rows, values):
                    row[column] = value
    fields = dict.fromkeys(field for row in rows for field, value in row.items()
                           if field not in {"Rank", "Design", "Candidate", "RF2 model"}
                           and type(value) in (int, float) and number(value) is not None)
    # Initially show a measurement that varies if the entire run has the same length.
    def constant(field):
        first = number(rows[0].get(field))
        return all(number(row.get(field)) == first for row in rows)
    return select_record(label, labels, rows, key=key, default=default, measures=sorted(fields, key=constant),
                         registration=candidate_source(run_dir, candidates, peer=peer),
                         projection=lambda: [candidate_fields(c, r) for c, r in zip(candidates, rows, strict=True)])


def matching_structure(run_dir, candidate, allowed):
    """Match only the candidate's explicit file against this user's visible artifacts."""
    from .cofolding_results import local_artifact

    raw = candidate.get("raw_metadata") or {}
    for value in (candidate.get("complex_pdb"), raw.get("structure_file"), candidate.get("binder_pdb")):
        try:
            path = local_artifact(run_dir, value)
        except (ValueError, OSError, RuntimeError):
            continue
        if path is not None and path in allowed:
            return allowed[path]
    return None


def select_candidate(candidates, rows, scope, *, key, run_dir=None):
    """Preserve original indexes when filtering, including repeated candidate IDs."""
    indexes = [i for i, row in enumerate(rows) if scope == "All" or row["Design Status"] == scope]
    if not indexes:
        st.caption("No candidate records match this set. Inspect the saved structure files below.")
        return None
    labels = [str(rows[i]["Candidate"]) for i in indexes]
    fields = ("Candidate", "Design Status", "Length", "Stage", "Tool")
    metrics = dict.fromkeys(k for i in indexes for k, v in rows[i].items()
                            if k not in fields and type(v) in (float, int))
    # Keep the comparison compact even for tools that save hundreds of columns.
    priority = ("plddt_mean", "ptm", "iptm", "ranking_score", "score", "rmsd", "confidence")
    selected_fields = list(dict.fromkeys([*(k for k in priority if k in metrics), *metrics]))[:8]
    from .result_details_ui import result_field_label

    titles = {"binder_ca_count": "Binder Cα count", "binder_ca_radius_of_gyration": "Binder Cα radius of gyration",
              "iptm": "ipTM", "ptm": "pTM", "plddt_mean": "Mean pLDDT"}
    headings = {k: titles.get(k) or result_field_label(k) for k in selected_fields}
    table = [{**{k: rows[i].get(k) for k in fields},
              **{name: rows[i].get(k) for k, name in headings.items()}} for i in indexes]
    selection = select_record("Candidate details", labels, table, key=key,
                              measures=[*headings.values(), "Length"],
                              registration=candidate_source(run_dir, [candidates[i] for i in indexes]),
                              projection=lambda: [candidate_fields(candidates[i], {**rows[i], **table[j]})
                                                  for j, i in enumerate(indexes)])
    return indexes[selection] if selection is not None else None


def select_pose(poses, result, *, key, run_dir=None, peer=None):
    from .docking_results import default_pose_index

    scores = {"best_score_kcal_mol": "Score (kcal/mol)", "estimated_dg_reu": "Score (REU)",
              "cnn_score": "CNN score", "cnn_affinity": "CNN affinity"}
    columns = {field: title for field, title in scores.items()
               if any(number(row.get(field)) is not None for row in poses)}
    fields = [("replicate", "Replicate"), ("pose_rank", "Pose")]
    fields = [(f, title) for f, title in fields if any(p.get(f) not in (None, "") for p in poses)]
    rows = [{"Compound": row.get("compound_id") or row.get("compound") or row["_pose_label"],
             **{title: row.get(field) for field, title in fields},
             **{title: number(row.get(field)) for field, title in columns.items()}} for row in poses]
    return select_record("Docked pose", [row["_pose_label"] for row in poses], rows,
                         key=key, default=default_pose_index(poses, result), measures=columns.values(),
                         registration=(candidate_source(run_dir, poses, kind="pose", peer=peer)
                                       if all("_score_row_index" in p for p in poses) else None),
                         projection=lambda: [
                             {**r, "_source": [p.get("_score_row_index"), p.get("pose_path")],
                              "Name": p.get("compound_name"), "SMILES": p.get("smiles")}
                             for r, p in zip(rows, poses, strict=True)])
