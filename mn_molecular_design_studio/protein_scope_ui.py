"""ProteinScope reads the same authorized listing, selection and saved evaluations as Explore."""
from __future__ import annotations

from collections import Counter
from html import escape

import streamlit as st

from .binderscope_table import inspector_choices
from .browser_home_ui import _plain
from .browser_selection import coordinate_role, identity, model_reference, push_view, saved_models
from .data_browser import PROTEIN_TYPES, admission_measurements, molecule_type
from .data_browser_table import evaluation_entries, result_table
from .protein_scope import (
    HIGHLIGHTS, analysis_summaries, binder_measurements, binder_summary, comparison_rows, methods, model_caption,
    native_scores, row_title, split_refold_scores,
)
from .result_details_ui import render_result_details, result_field_label, result_value_text


def _switch_listing():
    state = st.session_state
    push_view(state)
    if state.get("data-browser-layout") != "Table":
        state["protein-switch-model"] = (state.get("data-browser-page-selection") or {}).get("preview_model")


def listing_control(exact):
    key = "data-browser-listing"
    if exact:
        # Preserve the previous widget value while an exact list takes precedence.
        st.session_state[key] = st.session_state[key]
        st.caption("Per model · Lists & Foldseek")
        return "All saved structures"
    modes = {"Saved results": "Per result", "All saved structures": "Per model"}
    return st.segmented_control("Rows", list(modes), format_func=modes.get, required=True,
        key=key, label_visibility="collapsed", on_change=_switch_listing,
        help="Group saved results or show one row per saved structure. Switching clears row checks. Back restores them.")


def switched_model(entries):
    previous = st.session_state.pop("protein-switch-model", None)
    if previous:
        outcome, reference = previous
        for entry in entries:
            if entry["outcome"]["id"] == outcome:
                match = model_reference(entry, reference[1])
                if match and match[1:] == reference[1:]:
                    return match
        st.caption("The previous model is unavailable in this listing.")
    return None


def filters(index, outcomes):
    """Counts describe the active branch, before the free-text and method filters."""
    counts = Counter(molecule_type(index, outcome) for outcome in outcomes)
    options = {"": f"All types · {len(outcomes):,}"}
    for key, label in (("single_protein", "Single"), ("protein_complex", "Complex"), ("protein_ligand", "With ligand")):
        total = counts[PROTEIN_TYPES[key]]
        if total or st.session_state.get("data-browser-type") == key:
            options[key] = f"{label} · {total:,}"
    if st.session_state.get("data-browser-type") not in options:
        st.session_state["data-browser-type"] = ""
    if len(options) > 1:
        selected = st.selectbox("Protein type", list(options), key="data-browser-type", format_func=options.get,
            width=158, label_visibility="collapsed",
            help="Counts in this folder before search, method and list filters.")
    else:
        selected = ""
    return selected or ""


def method_filter(outcomes):
    choices = sorted({method for outcome in outcomes for method in methods(outcome)})
    key = "data-browser-protein-method"
    if st.session_state.get(key) not in choices:
        st.session_state[key] = ""
    return st.selectbox("Method", ["", *choices], key=key, format_func=lambda value: value or "All methods",
                        label_visibility="collapsed")


def _move(signature, page, reference):
    state = st.session_state
    state["data-browser-page-" + signature] = page
    state["data-browser-protein-focus"] = (signature, reference)
    state.pop("data-browser-focused-result-" + signature + str(page), None)


def follow_move(selection, visible, signature):
    pending = st.session_state.pop("data-browser-protein-focus", None)
    if pending is None:
        return
    expected, reference = pending
    match = next((entry for entry in visible if entry["id"] == reference[0]), None)
    if expected != signature or not match or identity(match) != reference:
        selection["needs_choice"] = True
        return
    selection.pop("needs_choice", None)
    selection["inspected"] = selection["focused"] = match["id"]


def heading(index, entries, entry, signature, row):
    position = next(i for i, item in enumerate(entries) if item["id"] == entry["id"])
    amount = st.session_state["data-browser-rows-shown"]
    size = len(entries) if amount == "All" else int(amount)
    outcome = entry["outcome"]
    with st.container(horizontal=True, vertical_alignment="center", horizontal_alignment="distribute", gap="small"):
        kind = escape(molecule_type(index, outcome) or outcome["activity"])
        name = escape(row_title(entry))
        st.html(f'<div style="font-size:.8rem;opacity:.72">{position + 1:,} of {len(entries):,} · {kind}</div>'
                f'<div style="font-size:1.16rem;font-weight:650;overflow-wrap:anywhere;line-height:1.3">{name}</div>',
                width="content")
        with st.container(horizontal=True, width="content", gap="small"):
            for delta, label, icon in ((-1, "Previous result", "chevron_left"), (1, "Next result", "chevron_right")):
                i = position + delta
                valid = 0 <= i < len(entries)
                st.button("", icon=f":material/{icon}:", help=label, key="protein-" + icon, disabled=not valid,
                          on_click=_move, args=(signature, i // size + 1, identity(entries[i]) if valid else None))
    target = row.get("Target")
    st.caption(" · ".join(_plain(value) for value in (row["Method"], row["Project"], target, model_caption(entry),
                                                     row.get("Coordinate role") if entry["structure_id"] else "") if value))


def _metrics(scores):
    cells = "".join(
        f'<div title="{escape(str(key))}" style="min-width:0;flex:1">'
        f'<span style="font-size:.77rem;opacity:.78">{escape(label)}</span>'
        f'<div style="font-size:1.27rem;font-weight:600;font-variant-numeric:tabular-nums">{value:.4g}</div></div>'
        for key, label, value in scores[:3])
    if cells:
        st.html('<div style="display:flex;gap:.65rem;background:rgba(48,142,118,.085);'
                'border-radius:8px;padding:.65rem .85rem;overflow-wrap:anywhere">' + cells + '</div>')


def _measurements(values):
    st.dataframe([{"Measurement": result_field_label(key), "Value": result_value_text(value, summarize_fields=True),
                   "Source field": key} for key, value in values.items()], hide_index=True, width="stretch")


def _sequences(record):
    proteins = [item for item in record["components"] if item.get("type") == "protein" and item.get("sequence")]
    if not proteins:
        return
    with st.expander("Saved protein sequences", expanded=not record["structures"]):
        for item in proteins:
            sequence = item["sequence"]
            chain = "Chain " + str(item["chain"]) if item.get("chain") else "Protein"
            st.caption(" · ".join(filter(None, (chain, item.get("role"), f"{len(sequence):,} aa"))))
            st.code(sequence, language=None, wrap_lines=True)


def _refold_evidence(values):
    if values:
        with st.expander("Refolding scores saved with the design"):
            st.caption("These scores describe the refolding calculation. They do not measure the generated coordinates.")
            _measurements(values)


def _scores(database, index, cache, entry, record, metrics, refold):
    if not metrics:
        st.caption("No native scores are linked to this model.")
    original = evaluation_entries([entry])
    if len(original) > 1 or (original and not entry["result"].get("evaluation_id")):
        st.markdown("**Saved evaluations**")
        st.caption("Scores use each method’s original scale. Some evaluations have no linked coordinates.")
        if len(original) > 50:
            page = st.number_input("Evaluation page", min_value=1, max_value=(len(original) + 49) // 50, step=1,
                                   key="protein-evaluations-" + entry["id"])
            original = original[50 * (page - 1):50 * page]
        rows = result_table(database, index, original, cache=cache)
        models = saved_models(entry["outcome"], distinct=False)
        for row in rows:
            if not row.get("Coordinate role") and row["Structure ID"] in models:
                row["Coordinate role"] = coordinate_role(models[row["Structure ID"]])
        comparison = list(comparison_rows(rows, entry["result"]))
        st.dataframe(comparison, hide_index=True, width="stretch", column_config={
            name: st.column_config.NumberColumn(label, help=name) for name, label in HIGHLIGHTS
            if any(name in values for values in comparison)})
        if rows:
            with st.expander("Inspect any evaluation"):
                choice = st.selectbox("Evaluation", range(len(rows)),
                    format_func=lambda i: f"{i + 1} · {comparison[i]['Evaluation']} · {rows[i]['Method']}",
                    key="protein-score-detail-" + entry["id"])
                row = rows[choice]
                st.caption("Run · " + _plain(row["Run"]))
                values = {k.removeprefix("Result · "): v for k, v in row.items() if k.startswith("Result · ")}
                selected, evidence = split_refold_scores(values, row.get("Coordinate role"))
                if selected:
                    _measurements(selected)
                _refold_evidence(evidence)
    if metrics:
        st.markdown("**Selected evaluation**")
        _measurements(metrics)
    _refold_evidence(refold)
    admission = admission_measurements(record)
    if admission:
        with st.expander("Design admission evidence"):
            st.caption("These measurements explain the saved admission decision for the design.")
            st.dataframe(admission, hide_index=True, width="stretch")


@st.dialog("Compare saved models", width="large")
def compare(database, user, cache, index, index_filters, entries, selection):
    """Dialog reruns must still use the same accessible snapshot and exact evaluations."""
    from .protein_comparison import LIMIT, choice_labels, choices, comparison_data, comparison_document

    if cache.get_index(database, user, **index_filters) is not index:
        st.warning("The available results changed. Close this comparison and reopen it to refresh the models.")
        return
    models, defaults, skipped = choices(entries, selection)
    if len(models) < 2:
        st.info("Comparison needs two saved structures. Broaden the filters or choose a result with several models.")
        return
    if skipped:
        st.caption("Results without coordinates are excluded from model comparison.")
    if len(defaults) > LIMIT:
        st.caption(f"{len(defaults)} checked results have structures. Choose up to {LIMIT} to compare.")
        defaults = []
    labels = choice_labels(models)
    chosen = st.multiselect("Models to compare", list(models), default=defaults, format_func=labels.get,
                            max_selections=LIMIT, placeholder="Find a result, method or model",
                            help="Includes filtered results and checked rows from other pages. Browser checks stay unchanged.")
    if len(chosen) < 2:
        st.caption("Choose two to four saved models. Each view will follow the same camera movements.")
        return
    try:
        data = comparison_data(database, user, index, [models[key] for key in chosen])
    except PermissionError:
        st.warning("Access or saved coordinates changed. Close this comparison and reopen it to refresh the models.")
        return
    except (OSError, ValueError):
        st.warning("Could not compare these models. Choose different saved structures or reopen the results.")
        return
    mode = st.segmented_control("Comparison view", ["Side by side", "Superposition", "Sequence comparison"],
                                default="Side by side", required=True, label_visibility="collapsed",
                                key="protein-comparison-mode")
    if mode == "Side by side":
        st.iframe(comparison_document(data), height=640, alt="Linked structure viewers and saved measurements")
        return
    from .protein_alignment import aligned_models, read_chains

    chains = [read_chains(model) for model in data["models"]]
    available = [i for i, group in enumerate(chains) if group]
    if len(available) < 2:
        st.info("Choose at least two models with observed protein chains to compare sequences or superpose structures.")
        return
    controls = st.columns([1.5] + [1] * len(chains))
    references = {chosen[i]: "ABCD"[i] + " · " + data["models"][i]["name"] for i in available}
    if st.session_state.get("protein-align-reference") not in references:
        st.session_state.pop("protein-align-reference", None)
    reference = chosen.index(controls[0].selectbox("Reference", list(references),
        format_func=references.get, key="protein-align-reference"))
    selected = []
    for i, group in enumerate(chains):
        chain = controls[i + 1].selectbox("ABCD"[i] + " · Chain", list(group),
            format_func=lambda name, group=group: f"{name} · {len(group[name])} aa",
            disabled=not group, placeholder="Unavailable", key="protein-align-" + chosen[i])
        selected.append((chain, group.get(chain, [])))
    try:
        aligned = aligned_models(data["models"], selected, reference, overlay=mode == "Superposition")
    except ValueError as exc:
        st.warning(str(exc))
        return
    st.iframe(comparison_document(aligned), height=570, alt="Aligned protein chains with linked 3D selection")


def _show_analyses():
    st.session_state["data-browser-protein-tab"] = "Analyses"


def _binder_interface(database, user, index, entry, row, signature):
    from .binderscope_ui import open_saved_inspector, saved_browser_assessment
    from .binderscope_view import render_linked_inspector

    saved = saved_browser_assessment(database, user, index, entry, row, signature=signature, inline=True)
    if not saved:
        return
    result, current, token = saved
    key = "protein-interface-" + token + "-" + current["observation_id"]
    with st.container(horizontal=True, vertical_alignment="center", horizontal_alignment="distribute"):
        st.markdown("**BinderScope** · Saved assessment")
        if st.button("Full report", icon=":material/open_in_full:", key=key):
            open_saved_inspector(result, database, user, key)
    scores = current["metrics"]
    _metrics(binder_measurements(scores))
    render_linked_inspector(result, database, user, key=key, inline=True)
    if scores:
        with st.expander("Saved measurements · BinderScope"):
            _measurements(scores)


def _analyses(database, user, index, entry, row, signature, read_only, record):
    summaries = list(analysis_summaries(row))
    structure = next((item for item in record["structures"] if item["id"] == entry["structure_id"]), None)
    if structure:
        from .saved_ligand_interactions_ui import render_saved_interactions

        render_saved_interactions(database, user, structure["group_id"], record["id"], structure["id"],
                                  key="data-browser", read_only=read_only)
    if not summaries:
        st.caption("No post-analysis measurements are recorded for this selection.")
    for tool, status, scores in summaries:
        if tool == "BinderScope" and inspector_choices(row):
            if status != "Recorded":
                st.caption(status)
            _binder_interface(database, user, index, entry, row, signature)
            continue
        st.markdown("**" + _plain(tool) + "**")
        st.caption(status)
        if tool == "BinderScope" and status == "Other model":
            st.caption("Select the assessed model above to open its report.")
        if scores:
            with st.expander("Saved measurements · " + _plain(tool)):
                _measurements(scores)


def _history(database, user, index, entry, record, read_only):
    from .entity_properties_ui import render_record_properties

    render_record_properties(database, user, record, index=index, outcome=entry["outcome"],
                             read_only=read_only, key_prefix="data-browser-result")
    st.caption("Source · " + str(entry["result"]["collection"]))
    st.dataframe([{"Method": row["tool"], "Run": row["run_id"], "Model": row["model"],
                   "Collection": row["collection"], "Candidate": row.get("candidate", "")}
                  for row in entry["outcome"]["originals"]], hide_index=True, width="stretch")
    for observation in record["observations"]:
        with st.expander("Parameters & context"):
            render_result_details(st, observation["context"])
    with st.expander("Source evidence"):
        render_result_details(st, {"Original name": entry["outcome"]["name"], "Molecule ID": record["id"],
                                   "Admission": entry["outcome"].get("acceptance_level"),
                                   "Design creation": record["metadata"].get("design_creation"),
                                   "Admission policy": record["metadata"].get("validation_acceptance")})
        render_result_details(st, record["sources"])


def inspect(database, user, cache, index, entry, row, record, signature, *, preview, read_only):
    """Only the currently selected model can supply coordinates, measurements or report links."""
    from .rfd4_representations import expects_refolded_model

    role = coordinate_role(entry["result"])
    metrics = record["observations"][0]["metrics"] if record["observations"] else {}
    metrics, refold = split_refold_scores(metrics, role)
    if not role and expects_refolded_model(record):
        st.warning("The expected refolded coordinates are missing. Confidence from the refold is separate from the generated model.")
    elif refold:
        st.caption("Refolding measurements are listed separately under Scores.")
    scores = native_scores(metrics)
    has_report = bool(inspector_choices(row))
    if not has_report or st.session_state.get("data-browser-protein-tab") != "Analyses":
        _metrics(scores)
        if has_report:
            summary = " · ".join(f"{label} {value:.4g}" for _, label, value in binder_summary(row))
            st.button("Explore BinderScope", key="protein-open-interface", icon=":material/hub:",
                      help=summary or "Show saved assessments for this model", on_click=_show_analyses)
    tabs = st.tabs(["Structure", "Scores", "Analyses", "History"], key="data-browser-protein-tab", on_change="rerun")
    if tabs[0].open:
        with tabs[0]:
            if entry["structure_id"]:
                preview(database, user, record, entry["structure_id"], browser_entry=entry["id"], select_structure=False)
            else:
                st.caption("No coordinates are linked to this evaluation.")
            _sequences(record)
    elif tabs[1].open:
        with tabs[1]:
            _scores(database, index, cache, entry, record, metrics, refold)
    elif tabs[2].open:
        with tabs[2]:
            _analyses(database, user, index, entry, row, signature, read_only, record)
    elif tabs[3].open:
        with tabs[3]:
            _history(database, user, index, entry, record, read_only)
