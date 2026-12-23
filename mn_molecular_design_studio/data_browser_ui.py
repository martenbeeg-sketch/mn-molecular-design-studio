"""The Database workspace: scientific folders, saved results and linked details."""
from __future__ import annotations

from contextlib import nullcontext
import hashlib
import json
import math
import os
from pathlib import Path

import streamlit as st

from mn_molecular_design_studio import workspace_controls as controls_ui

from mn_molecular_design_studio import protein_scope_ui
from . import browser_home_style, browser_shortlist_ui as shortlist
from mn_molecular_design_studio.protein_scope import distinguish_rows, methods, row_title

from mn_molecular_design_studio.result_details_ui import render_result_details, result_field_label, result_value_text
from mn_molecular_design_studio.data_browser import (
    PROTEIN_TYPES, ReadOnlyLibrary, admission_measurements, concise_result_label, expand_scope, listed_results, load_saved_record, matches_search,
    matches_type, molecule_type,
    navigation_tree, producing_evaluations, saved_receptor_file, scientific_inventory, scope_path, source_collection_scope, dataset_results_scope,
)
from mn_molecular_design_studio.browser_home import VIEWS, view_inventory
from mn_molecular_design_studio.browser_home_ui import home_filters, open_partner_scope, resolve_home
from mn_molecular_design_studio.database_browser_cache import BrowserCache, project_labels
from mn_molecular_design_studio.browser_selection import (
    MODEL_OUTCOMES, binder_candidate, coordinate_role, exact_model, identity, model_options, model_reference, push_view,
    reconcile, restore_view, save_view, set_page_checks,
)
from mn_molecular_design_studio.database_browser_labels import calculation_label, run_label, tool_label
from mn_molecular_design_studio.database_design_evaluations import analysis_results, connected_evaluations, design_subject
from mn_molecular_design_studio.folder_tree import render_tree
from mn_molecular_design_studio.scientific_browser_tree import scientific_branches, scientific_scopes, scope_counts, source_jobs, target_constructs
from mn_molecular_design_studio.data_browser_table import (
    COLUMN_PRESETS, column_label, default_columns, evaluation_entries, result_table, table_columns, table_csv, table_profile,
)
from mn_molecular_design_studio.binderscope_table import NUMBER_FORMATS, PREFIX, VIEWER_COLUMN, inspector_choices, inspector_label
from mn_molecular_design_studio.database_actions_ui import read_only_workspace, render_library_notice, render_selection_actions
from mn_molecular_design_studio.navigation import database_destination, open_project_results
from mn_molecular_design_studio.resizable_panes_ui import resizable_columns


def _cache(database):
    cached = st.session_state.get("data-browser-cache")
    if not isinstance(cached, BrowserCache) or cached.path != database.path.resolve():
        if isinstance(cached, BrowserCache):
            cached.close()
        cached = BrowserCache(database.path)
        st.session_state["data-browser-cache"] = cached
    return cached


def _clear_result_search():
    st.session_state["data-browser-result-query"] = ""


def _reset_folder_refinements(scope_id, selected_id):
    _clear_result_search()
    st.session_state.pop("data-browser-protein-filter", None)
    st.session_state.pop("data-browser-protein-charts", None)
    st.session_state["data-browser-type"] = ""
    st.session_state["data-browser-coordinates"] = False
    st.session_state["data-browser-protein-method"] = ""
    st.session_state["data-browser-activity-" + scope_id] = ""
    st.session_state["data-browser-construct-" + selected_id] = ""


def _change_workspace():
    layout = st.session_state.get("data-browser-layout") or "Split"
    st.session_state["data-browser-layout"] = layout
    st.session_state["data-browser-pin-folders"] = layout == "Split" and st.session_state.get("data-browser-scope") != "protein"


def _workspace(scope_toolbar=None):
    settings = None
    if scope_toolbar is not None:
        controls = tools = scope_toolbar
        pin_control = settings = scope_toolbar.popover("Layout", icon=":material/tune:")
    else:
        controls, pin_control, tools = st.columns([3, 1.5, 2.5], vertical_alignment="bottom")
    with controls:
        st.session_state.setdefault("data-browser-layout", "Split")
        layout = st.segmented_control("Workspace", ["Split", "Table", "Structure"],
            key="data-browser-layout", persist_state="session", label_visibility="collapsed", on_change=_change_workspace,
            help="Split shows the table and structure together. Table or Structure gives that pane more room.") or "Split"
    with pin_control:
        st.session_state.setdefault("data-browser-pin-folders", True)
        pinned = st.toggle("Pin folders", key="data-browser-pin-folders",
            help="Keep the folder tree beside the content, or unpin it to open it as an overlay.")
    toolbar = scope_toolbar if scope_toolbar is not None else tools.container(horizontal=True, horizontal_alignment="right", gap="small")
    if not pinned:
        navigation = toolbar.popover("Folders", icon=":material/folder_open:",
            help="Browse or refine folders without leaving this focused workspace.")

    if layout == "Split" and pinned:
        navigation, table, details = resizable_columns("data-browser-split", (27, 43, 30), toolbar=toolbar, settings=settings, adjustable={
            0: ("folders", "Folders", (12, 34)),
            2: ("details", "Structure and details", (16, 50)),
        })
        return layout, navigation, table, details
    if layout == "Split":
        table, details = resizable_columns("data-browser-split-unpinned", (59, 41), toolbar=toolbar, settings=settings, adjustable={
            1: ("details", "Structure and details", (20, 75)),
        })
        return layout, navigation, table, details
    if pinned:
        navigation, pane = resizable_columns(f"data-browser-{layout.lower()}-pinned", (27, 73), toolbar=toolbar, settings=settings, adjustable={
            0: ("folders", "Folders", (12, 55)),
        })
    else:
        pane = st.container()
    return layout, navigation, pane, pane if layout == "Structure" else None


def _page_selection(context, page, visible, *, inventory=None):
    state, removed = reconcile(st.session_state.get("data-browser-page-selection"),
                               context, visible, visible if inventory is None else inventory)
    st.session_state["data-browser-page-selection"] = state
    if removed:
        st.info(f"{removed:,} checked results changed or became unavailable and were removed from the selection.")
    return state


def _inspect_row(key, context, identifiers):
    event = st.session_state.get(key)
    state = st.session_state.get("data-browser-page-selection")
    if event and state and state["context"] == context and 0 <= event["row"] < len(identifiers):
        state.pop("needs_choice", None)
        state["inspected"] = identifiers[event["row"]]
        if st.session_state.get("data-browser-layout") == "Table":
            st.session_state["data-browser-layout"] = "Split"


def _remember_version(key, entry_id):
    state = st.session_state["data-browser-page-selection"]
    if st.session_state[key]:
        state["versions"][entry_id] = st.session_state[key]
    else:
        state["versions"].pop(entry_id, None)


def _inspect_choice(key):
    state = st.session_state["data-browser-page-selection"]
    state.pop("needs_choice", None)
    state["inspected"] = st.session_state[key]


def _listing_window(entries, signature, *, focus_molecule="", focus_entry="", compact=False, unit="result"):
    options = ["50", "100", "250", "500", *(["All"] if len(entries) <= 1000 else [])]
    key = "data-browser-rows-shown"
    st.session_state.setdefault(key, "All" if len(entries) <= 1000 else "50")
    limited = st.session_state[key] not in options
    if limited:
        st.session_state[key] = "50"
    total = f"{len(entries):,} {unit}" + ("s" if len(entries) != 1 else "")
    label = total if compact else total + " · " + ("all shown" if st.session_state[key] == "All" else "paged")
    with st.popover(label, icon=":material/table_rows:", width="content" if compact else "stretch"):
        amount = st.selectbox("Rows shown", options, key=key,
            format_func=lambda value: f"All {len(entries):,} · no paging" if value == "All" else value,
            help="Show the whole matching view for up to 1,000 entries. Larger folders retain paging to limit transfer and memory.")
        size = max(1, len(entries)) if amount == "All" else int(amount)
        pages = max(1, math.ceil(len(entries) / size))
        view_signature = hashlib.sha256(json.dumps([signature, amount]).encode()).hexdigest()[:20]
        position = None
        if focus_entry:
            position = next((i for i, row in enumerate(entries) if row["id"] == focus_entry), None)
        elif focus_molecule:
            position = next((i for i, row in enumerate(entries) if row["result"]["molecule_id"] == focus_molecule), None)
        page_key = "data-browser-page-" + view_signature
        previous = st.session_state.setdefault("data-browser-recent-pages", {})
        if position is not None and pages > 1:
            st.session_state[page_key] = position // size + 1
        elif pages > 1 and page_key not in st.session_state and page_key in previous:
            st.session_state[page_key] = min(pages, previous[page_key])
        page = int(st.number_input("Page", min_value=1, max_value=pages, value=1, step=1,
            key=page_key)) if pages > 1 else 1
        if pages > 1:
            previous.pop(page_key, None)
            previous[page_key] = page
            if len(previous) > 10:
                previous.pop(next(iter(previous)))
        visible = entries[(page - 1) * size:page * size]
        st.caption(f"All {len(entries):,} matching entries · no paging" if amount == "All" else
            f"{len(entries):,} matching entries · page {page} of {pages} · {len(visible):,} shown")
        if limited:
            st.caption("This folder has more than 1,000 entries; paging is enabled to keep the table responsive.")
    return visible, page, view_signature


def _table_controls(database, index, entries, visible, snapshot, signature, page, *, cache=None, runs=(), exact=False):
    from .protein_filters import export_assignments
    table_key = ("binderscope-summary-v5", snapshot, signature, page)
    cached = st.session_state.get("data-browser-page-table")
    if not cached or cached[0] != table_key:
        cached = (table_key, result_table(database, index, visible, cache=cache))
        st.session_state["data-browser-page-table"] = cached
    rows = cached[1]
    available = [field for field in table_columns(rows)
                 if not (field.startswith("Analysis · ") and field.endswith(" · Records"))]
    automatic = table_profile(rows)
    with st.expander("Table columns & CSV export"):
        st.caption(automatic + " columns · original scores and separately linked post-analysis")
        preset = st.selectbox("Column preset", COLUMN_PRESETS, key="data-browser-column-preset", persist_state="session")
        details = st.toggle("Show optional BinderScope details", key="data-browser-binderscope-details", persist_state="session",
            disabled=preset in {"Compact", "All columns"},
            help="Add model, version, confidence, terminal accessibility and target-reference RMSD to activity presets. Compact stays compact; All columns includes everything.") if PREFIX + "Status" in available else False
        columns_key = hashlib.sha256(json.dumps([available, table_profile(rows, preset), details]).encode()).hexdigest()[:16]
        columns = st.multiselect("Visible columns", available, default=[field for field in default_columns(rows, preset, binderscope_details=details) if field in available],
            format_func=column_label,
            key="data-browser-columns-v4-" + columns_key, persist_state="session")
        st.caption("Native scores and inputs belong to each row’s displayed evaluation, not a best-score merge. "
            "Analysis numbers require one completed, verified same-structure evaluation (or the exact MD segment). "
            "Other models, derived structures and repeated evaluations are labelled separately. "
            "Missing values stay blank; native scales can differ between tools.")
        if PREFIX + "Status" in available:
            st.caption("BinderScope is post-analysis, not an admission decision. Hotspots show contacted / requested. "
                "Tag accessibility is geometry-based; terminal confidence describes its reliability, not experimental validation.")
        export_mode = "Current listing" if exact else st.selectbox(
            "CSV rows", ["Current listing", "All original evaluations"], key="data-browser-csv-mode")
        st.caption(f"Exports all {len(entries):,} matching entries across every page, with all columns, "
            "including recorded input parameters, native results and source identifiers. "
            "Linked analysis includes its stored evidence. The evaluation option expands "
            "original models / replicates without adding analysis-only rows.")
        export_key = ("binderscope-summary-v5", snapshot, signature, export_mode)
        prepared = st.session_state.get("data-browser-prepared-csv")
        if prepared and prepared[0] != export_key:
            st.session_state.pop("data-browser-prepared-csv", None)
            prepared = None
        if st.button("Prepare CSV", key="data-browser-prepare-csv"):
            with st.spinner("Preparing matching results…"):
                selected = evaluation_entries(entries) if export_mode == "All original evaluations" else entries
                exported = result_table(database, index, selected, cache=cache)
                if runs:
                    exported = export_assignments(exported, selected, runs)
                prepared = (export_key, table_csv(exported), len(exported))
                st.session_state["data-browser-prepared-csv"] = prepared
        if prepared:
            st.download_button(f"Download CSV ({prepared[2]:,} rows)", prepared[1], file_name="saved-results-" + signature + ".csv",
                mime="text/csv", on_click="ignore", key="data-browser-table-csv")
    return rows, columns


def _result_table_cell(field, value):
    if isinstance(value, str) and field.startswith(("Analysis · ", "Input · ", "Result · ")) and value[:1] in {"[", "{"}:
        try:
            structured = json.loads(value)
        except ValueError:
            return value
        return result_value_text(structured, summarize_fields=True)
    return value


def _render_structure(database, user, record, preferred, **kwargs):
    """Callers that need a usable structure must only receive a successfully opened ID."""
    chosen, opened = render_structure_preview(database, user, record, preferred, **kwargs)
    return chosen if opened else None


def render_structure_preview(database, user, record, preferred, *, render_overlay=None, select_structure=True,
                             preparation_first=False, preview_key=None, inspect_dataset=False, initial_structure=None, browser_entry=None):
    """Keep the exact chosen ID separate from whether its coordinates were available."""
    from mn_molecular_design_studio.molecular_database_peer import RemoteStructureUnavailable

    structures = record["structures"]
    if not structures:
        if (record.get("selected_evaluation") or {}).get("representation_id"):
            st.warning("This evaluation has an unresolved saved-pose reference. Other structures may exist for this molecule, "
                "but a different run, replicate or tool's pose is not substituted for its scores.")
        else:
            st.info("No saved coordinates are attached to this result. This does not mean the molecule has no other structures; "
                "some calculations contain scores only.")
        return None, False
    if record.get("structure_link_status"):
        st.caption("Pose recovered by exact checksum and matching source context; the original legacy reference is retained.")
    lookup = {entry["id"]: entry for entry in structures}
    selected_evaluation = record.get("selected_evaluation") or {}
    model_context = (record["id"], preferred, selected_evaluation.get("id"))
    remembered = st.session_state.get("data-browser-model-choice") or {}
    default = remembered.get("chosen") if remembered.get("context") == model_context else initial_structure or preferred
    widget_key = "data-browser-structure-" + record["id"] + (preferred or "") + str(selected_evaluation.get("id") or "")
    callback = {}
    if browser_entry:
        # A previous inspection of this molecule in another evaluation cannot choose its version here.
        default = initial_structure or preferred
        widget_key += "-" + browser_entry
        if default and default not in lookup:
            st.warning("The requested structure is no longer available for this result. Refresh the saved data.")
            return None, False
        if not preferred:
            callback = {"on_change": _remember_version, "args": (widget_key, browser_entry)}
    if select_structure:
        chosen = st.selectbox("Saved structure", list(lookup),
            index=list(lookup).index(default) if default in lookup else 0,
            format_func=lambda value: lookup[value]["label"],
            key=widget_key, **callback)
        st.session_state["data-browser-model-choice"] = {"context": model_context, "chosen": chosen}
    else:
        chosen = preferred if preferred in lookup else next(iter(lookup))
    history_container = st.container() if preparation_first else None
    large_viewer = (not preview_key and not getattr(database, "input_only", False)
                    and st.session_state.get("data-browser-layout") == "Structure")
    viewer_height = 720 if large_viewer else 320
    viewer_key = (preview_key or "data-browser-molstar-native-") + chosen
    structure = lookup[chosen]
    if selected_evaluation.get("representation_id") and chosen != selected_evaluation["representation_id"]:
        st.caption("Comparison model: the scores below remain attached to the selected evaluation’s own structure, not these comparison coordinates.")
    context = structure.get("context") or {}
    try:
        if context.get("_replica_node"):
            with st.spinner("Loading saved coordinates…"):
                path = database.structure_file(user, chosen)
        else:
            path = database.structure_file(user, chosen)
        from mn_molecular_design_studio.database_ui import _structure_text
        from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component
        from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer.dataclasses import StructureVisualization

        if path.stat().st_size > 50_000_000:
            st.caption("This structure is too large for the inline viewer. Download it for inspection.")
            if inspect_dataset:
                st.caption("Structure health unavailable for files over 50 MB.")
        elif render_overlay and render_overlay(chosen, path, viewer_height):
            pass
        elif (inspect_dataset and path.suffix.lower() in {".pdb", ".ent", ".cif", ".mmcif"}
              and any(c["type"] in {"protein", "dna", "rna"} for c in record["components"])):
            from mn_molecular_design_studio.dataset_health_ui import saved_structure_health

            saved_structure_health(database, user, structure, path, viewer_key)
        elif record["type"] == "small_molecule" and context.get("database_structure_policy") in {"best_docking_pose", "selected_docking_pose", "best_prediction"}:
            from mn_molecular_design_studio.docking_results import pose_visualizations
            visualizations = pose_visualizations(path.read_text(errors="replace"), path.name,
                include_pocket_sidechains=False)
            if not getattr(database, "input_only", False) and not any(item.representation_type == "cartoon" for item in visualizations):
                try:
                    receptor = saved_receptor_file(database, user, structure)
                    visualizations = pose_visualizations(path.read_text(errors="replace"), path.name,
                        receptor_text=receptor.read_text(errors="replace"), receptor_name=receptor.name,
                        include_pocket_sidechains=False)
                except (OSError, ValueError, PermissionError) as exc:
                    st.warning("Ligand coordinates only; the receptor frame could not be verified: " + str(exc))
            molstar_custom_component(visualizations, key=viewer_key, height=viewer_height,
                show_controls=False, show_structure_tools=False)
        else:
            representation = "ball-and-stick" if record["type"] == "small_molecule" else "cartoon"
            molstar_custom_component([StructureVisualization(pdb=_structure_text(path, context), color="chain-id",
                representation_type=representation)], key=viewer_key, height=viewer_height,
                show_controls=False, show_structure_tools=False)
        if preview_key:
            return chosen, True
        filename = record["name"][:70] + path.suffix
        content = path.read_bytes()
        st.download_button("Download selected structure", content, file_name=filename,
            key="data-browser-download-" + chosen)
        if history := context.get("preparation_history"):
            from mn_molecular_design_studio.preparation_history import portable_bundle, sha256, validate_history

            container = history_container if history_container is not None else st
            try:
                validate_history(history, sha256(content))
            except ValueError as exc:
                container.warning(str(exc))
            else:
                with container.expander("Preparation history"):
                    st.caption(history.get("application") or "Source preparation")
                    if history.get("imported_from_bundle"):
                        st.caption("Imported with a coordinate-matched preparation manifest.")
                    elif history.get("verification") == "archive_sha256":
                        st.caption("Recovered from an exact coordinate match in the MN-Ligand archive.")
                    for step in history["steps"]:
                        st.write(step["label"])
                        if summary := step.get("summary"):
                            st.caption(summary)
                        if details := step.get("details"):
                            render_result_details(st, details)
                    if runs := list(dict.fromkeys(item["run_id"] for item in history.get("artifacts", [])
                                                  if item.get("run_id"))):
                        st.caption("Source runs · " + ", ".join(runs))
                    st.download_button("Download structure with history", lambda: portable_bundle(filename, content, history),
                        file_name=Path(filename).stem + "-preparation.zip", mime="application/zip",
                        key="data-browser-preparation-download-" + chosen)
        elif history_container is not None and context.get("input_version"):
            history_container.caption("No preparation history was recorded for this version.")
    except RemoteStructureUnavailable as exc:
        st.warning(str(exc))
        # A click reruns this same authorised lookup, with the same version selected.
        st.button("Retry loading structure", key=viewer_key + "-retry", icon=":material/refresh:")
        return chosen, False
    except (OSError, ValueError) as exc:
        st.warning("The saved coordinates could not be opened: " + str(exc))
        return chosen, False
    if context.get("rfd4_pae") and st.toggle("Show internal refold PAE", key=f"saved-rfd4-pae-{chosen}"):
        from mn_molecular_design_studio.cofolding_results_ui import render_openfold3_pae

        try:
            model = database.rfd4_pae_file(user, chosen, "model")
            pae = database.rfd4_pae_file(user, chosen, "matrix")
            render_openfold3_pae(model, pae, key=f"saved-pae-{chosen}")
        except (OSError, ValueError, RuntimeError) as exc:
            st.info(f"The saved OpenFold3 confidence could not be opened. {exc}")
    return chosen, True


def _model_control(index, entry, *, protein=False):
    """Choose one coordinate file and follow its own result into the inspector."""
    outcome = entry["outcome"]
    if outcome["outcome_kind"] not in MODEL_OUTCOMES and not protein:
        return entry
    options = model_options(entry)
    version = st.session_state.get("data-browser-page-selection", {}).get("versions", {}).get(entry["id"])
    current = entry["result"].get("structure_ids") or []
    chosen = entry.get("structure_id") or version or next(iter(current), "")
    evaluations = {row["evaluation_id"]: row for row in outcome["originals"] if row.get("evaluation_id")}
    if not protein and not entry.get("structure_id") and (len(evaluations) > 1 or len(options) > 1):
        counts = [f"{len(options)} saved model" + ("s" if len(options) != 1 else ""),
                  f"{len(evaluations)} evaluation" + ("s" if len(evaluations) != 1 else "")]
        missing = sum(not row.get("structure_ids") for row in evaluations.values())
        if missing:
            counts.append(f"{missing} without linked coordinates")
        st.caption(" · ".join(counts))
    if not entry.get("structure_id") and (len(options) > 1 or (options and not current)):
        labels = {} if current else {"": "Selected evaluation · scores only"}
        for number, (sid, row) in enumerate(options.items(), 1):
            parts = [f"{number} of {len(options)}", coordinate_role(row) or tool_label(row.get("tool"))]
            if row.get("replicate") is not None:
                replicate = row["replicate"]
                parts.append("Replicate " + (format(replicate, "g") if isinstance(replicate, float) else str(replicate)))
            if row.get("model") not in (None, ""):
                parts.append("Model " + str(row["model"]))
            labels[sid] = " · ".join(filter(None, parts))
        key = "data-browser-model-" + hashlib.sha256(repr(identity(entry)).encode()).hexdigest()[:20]
        chosen = st.selectbox("Saved structure", list(labels), index=list(labels).index(chosen),
            label_visibility="collapsed" if protein else "visible",
            format_func=labels.get, key=key, on_change=_remember_version, args=(key, entry["id"]),
            help="Each coordinate file appears once. Changing models also changes the displayed evaluation and its scores.")
    if not protein:
        _partner_link(index, entry, chosen)
    if chosen:
        return {**entry, "result": options[chosen], "structure_id": chosen}
    return entry


def _partner_link(index, entry, chosen):
    outcome = entry["outcome"]
    scope = st.session_state.get("data-browser-scope")
    shared = matches_type(index, outcome, "protein_ligand")
    if (shared and scope in {"protein", "small"}) or (scope not in VIEWS and matches_type(index, outcome, "protein")):
        partner = "small" if scope == "protein" else "protein"
        st.button("Open in " + VIEWS[partner][0], icon=":material/swap_horiz:", key="data-browser-open-partner",
            type="tertiary", on_click=open_partner_scope, args=(partner, model_reference(entry, chosen),
                "All saved structures" if entry.get("structure_id") else "Saved results", "protein_ligand" if shared else ""))


def _render_details(database, user, cache, index, entry):
    from .browser_connections_ui import result_button

    st.markdown("#### " + concise_result_label(entry["outcome"]))
    original = entry
    entry = _model_control(index, original)
    result = entry["result"]
    record = load_saved_record(database, user, result)
    if record is None:
        st.warning("This result is no longer accessible. Choose another folder or refresh.")
        return
    if entry["outcome"]["outcome_kind"] != "Dynamics":
        result_button(st, entry["outcome"]["id"], model_reference(original, entry.get("structure_id", "")))
    from mn_molecular_design_studio.entity_properties_ui import render_record_properties
    render_record_properties(database, user, record, index=index, outcome=entry["outcome"],
        read_only=read_only_workspace(), key_prefix="data-browser-result")
    st.caption(" · ".join(value for value in [entry["outcome"].get("target_reference_label") or entry["outcome"].get("target_name"),
        ", ".join(tool_label(tool) for tool in entry["outcome"]["origin_tools"]),
        entry["outcome"].get("design_created_at") if entry["outcome"]["outcome_kind"] == "Design" else run_label(result["run_id"])] if value))
    st.caption(" · ".join(filter(None, (molecule_type(index, entry["outcome"]), entry["outcome"]["activity"],
                                        entry["outcome"]["eligibility"], coordinate_role(result)))))
    from mn_molecular_design_studio.rfd4_representations import expects_refolded_model
    if not coordinate_role(result) and expects_refolded_model(record):
        st.warning("Only the generated model is saved for this result. Refolding scores exist, but the refolded coordinates have not been recovered; this model is not a substitute.")
    version = st.session_state.get("data-browser-page-selection", {}).get("versions", {}).get(entry["id"])
    chosen = _render_structure(database, user, record, entry["structure_id"],
                               initial_structure=version, browser_entry=entry["id"],
                               select_structure=not entry["structure_id"])
    structure = next((item for item in record["structures"] if item["id"] == chosen), None)
    if structure:
        from mn_molecular_design_studio.saved_ligand_interactions_ui import render_saved_interactions

        render_saved_interactions(database, user, structure["group_id"], record["id"], chosen,
                                  key="data-browser", read_only=read_only_workspace())
    for observation in record.get("observations", []):
        if evidence := observation.get("context", {}).get("campaign_evidence"):
            from .campaign_evidence_ui import render as show_reports
            show_reports(database, user, observation["id"], evidence["count"], "result")
    cohort = design_subject(index, result)
    if cohort:
        cohort_results = cache.get_results(database, index, cohort, include_metrics=True)
        connected, unresolved = connected_evaluations(index, result, cohort_results)
    else:
        cohort_results, connected, unresolved = [], [], 0
    original_results = producing_evaluations(index, entry["outcome"], connected)
    originals = {row["id"] for row in original_results}
    analyses = analysis_results(connected)
    validations = [row for row in connected if row not in analyses and (
        row.get("receipt", {}).get("role") == "design_validation" or row.get("receipt", {}).get("design_refold"))]
    other_calculations = [row for row in connected if row["id"] not in originals and row not in analyses and row not in validations]
    scores_tab, parameters_tab, history_tab = st.tabs(
        ["Scores & analyses", "Parameters", "History"], key="data-browser-detail-tabs", on_change="rerun",
    )
    from mn_molecular_design_studio.database_ui import _render_evaluation_measurements
    if scores_tab.open:
        with scores_tab:
            st.markdown("**Original result scores**")
            if not original_results:
                preserved = admission_measurements(record)
                if preserved:
                    st.caption("These original measurements were saved with the design.")
                    st.dataframe(preserved, hide_index=True, width="stretch", column_order=["Value", "Measurement", "Tool"],
                        column_config={"Value": st.column_config.TextColumn(width="small")})
                elif record["observations"]:
                    for observation in record["observations"]:
                        st.dataframe([{"Metric": result_field_label(name), "Value": result_value_text(value, summarize_fields=True)}
                            for name, value in observation["metrics"].items()], hide_index=True, width="stretch")
                else:
                    st.caption("This saved result has no original measurements. A missing value does not mean zero.")
            for original in original_results:
                label = calculation_label(original)
                if original["evaluation_id"] != result["evaluation_id"]:
                    label += " · " + (coordinate_role(original) or original["structure_relation"])
                with st.expander(label, expanded=original["evaluation_id"] == result["evaluation_id"]):
                    st.caption(original["structure_relation"])
                    _render_evaluation_measurements(original, compact=True)
            st.markdown("**Attached post-analysis**")
            if not analyses:
                st.caption("No post-analysis is recorded for this design / target context.")
            for analysis in sorted(analyses, key=lambda a: a["group_id"] != result["group_id"]):
                title = tool_label(analysis["tool"]) + " · " + analysis["structure_relation"]
                if len(analyses) > 1:
                    title += " · " + run_label(analysis["run_id"])
                with st.expander(title,
                                 expanded=analysis["tool"] == "binderscope" and len(analyses) == 1
                                 and analysis["structure_relation"] == "Selected structure"):
                    if analysis["tool"] == "binderscope":
                        from mn_molecular_design_studio.binderscope_ui import render_design_result
                        from mn_molecular_design_studio.binderscope import saved_result
                        assessment = saved_result(database, user, analysis)
                        if assessment:
                            assessment = {**assessment, "_studio_target_label": entry["outcome"].get("target_reference_label") or entry["outcome"].get("target_name") or "Saved target"}
                            render_design_result(assessment, database=database, user=user, key=analysis["observation_id"], compact=True)
                        else:
                            st.caption("This assessment is no longer accessible.")
                    else:
                        if analysis["tool"] == "native_ligand_interactions":
                            from .result_registration_ui import saved_contacts
                            saved_contacts(database, user, analysis)
                        _render_evaluation_measurements(analysis, compact=True)
            if validations:
                with st.expander(f"Design-internal refolding ({len(validations)})"):
                    for validation in validations:
                        st.markdown("**" + tool_label(validation["tool"]) + "**")
                        _render_evaluation_measurements(validation, compact=True)
            if unresolved:
                noun = "calculation" if unresolved == 1 else "calculations"
                st.caption(f"Could not verify the link to {unresolved} other {noun}. Their scores are excluded here.")
    if parameters_tab.open:
        with parameters_tab:
            validation = record.get("metadata", {}).get("validation_acceptance")
            if validation:
                with st.expander("Saved admission policy and measurement provenance"):
                    render_result_details(st, validation)
            if record["observations"]:
                for observation in record["observations"]:
                    st.caption(observation["namespace"] + " · saved parameters and context")
                    render_result_details(st, observation["context"])
            elif not validation:
                st.caption("No calculation parameters are recorded for this saved molecular identity.")
    if history_tab.open:
        with history_tab:
            st.caption("Display labels do not rename scientific identities. Original names and identifiers remain here.")
            render_result_details(st, {"Original name": entry["outcome"]["name"], "Molecule ID": record["id"],
                      "Admission": entry["outcome"].get("acceptance_level", "Not recorded")})
            naming = record.get("metadata", {}).get("studio_naming") or {}
            if naming.get("native_names"):
                render_result_details(st, {"Native names": naming["native_names"]})
            creation = record.get("metadata", {}).get("design_creation")
            if creation:
                with st.expander("Design creation time and original output evidence"):
                    render_result_details(st, creation)
            st.dataframe([{"Tool": tool_label(row["tool"]), "Run": row["run_id"], "Candidate": row.get("candidate", ""),
                           "Model / pose": row["model"], "Collection": row["collection"]} for row in entry["outcome"]["originals"]],
                         hide_index=True, width="stretch")
            with st.expander("Source evidence"):
                render_result_details(st, record["sources"])
            if other_calculations:
                with st.expander(f"Other calculations for this molecule ({len(other_calculations)})"):
                    st.caption("These are not asserted to be post-analysis of the selected result. Open their own saved result to inspect scores.")
                    st.dataframe([{"Method": tool_label(row["tool"]), "Run": row["run_id"],
                        "Relationship": row["structure_relation"]} for row in other_calculations],
                        hide_index=True, width="stretch")
    return chosen


def _resume_explorer():
    st.session_state.pop("data-browser-pending-destination", None)
    if st.session_state.get("data-browser-view") == "Results":
        st.session_state.update(st.session_state.get("data-browser-current-view", {}))
    elif st.session_state.get("data-browser-view") == "Home":
        st.session_state.get("data-browser-home", {}).pop("connections", None)
        st.session_state.pop("browser-shortlist-return", None)


def _back():
    if st.session_state.get("data-browser-entry-v2") == "ensemble":
        from .ensemble_scope_ui import back

        if back():
            return
    if st.session_state.get("data-browser-back-stack"):
        restore_view(st.session_state)
    elif st.session_state.get("browser-shortlist-return"):
        shortlist.show()
    else:
        st.session_state["data-browser-view"] = "Home"


def render_data_browser(user, projects, *, database=None, workflow_schema=None, submit=None, start_page="Results"):
    if database is None:
        configured = os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip()
        database = ReadOnlyLibrary(Path(configured) if configured else None)
    st.html(browser_home_style.workspace_style())
    destination = database_destination(st.session_state)
    if destination is not None:
        st.session_state.pop("data-browser-pending-destination", None)
    viewer = (str(database.path.resolve()), user["id"], user.get("role"), tuple(sorted(p["id"] for p in projects)),
              bool(st.session_state.get("data-browser-indexed-history")))
    if st.session_state.get("data-browser-viewer") != viewer:
        shortlist.reset()
    if destination is not None or st.session_state.get("data-browser-viewer") != viewer:
        st.session_state.pop("browser-shortlist-return", None)
        st.session_state["data-browser-viewer"] = viewer
        for key in list(st.session_state):
            if str(key).startswith(("screen-", "ensemble-")) or key in {"data-browser-screening", "data-browser-ensemble"}:
                st.session_state.pop(key, None)
        for key in ("data-browser-home", "data-browser-home-catalogue", "data-browser-home-root",
                    "data-browser-home-origin", "data-browser-home-request", "data-browser-model-link",
                    "home-search", "home-category", "home-project"):
            st.session_state.pop(key, None)
        for key in ("data-browser-back-stack", "data-browser-current-view", "data-browser-page-selection",
                    "data-browser-protein-filter", "data-browser-foldseek-selection",
                    "data-browser-model-choice", "data-browser-recent-pages", "md-browser-controls", "binderscope-browser-preflight"):
            st.session_state.pop(key, None)
    if "workspace-browser-filter" in st.session_state:
        pid = st.session_state.pop("workspace-browser-filter")
        if not destination:
            from .browser_home_ui import _reset_explorer
            _reset_explorer()
            value = "project:" + pid if pid else ""
            st.session_state["data-browser-home"] = {"project": value}
            st.session_state["home-project"] = value
            st.session_state["data-browser-view"] = start_page
    if destination and destination.get("foldseek_members"):
        st.session_state["data-browser-foldseek-selection"] = {
            "project_id": destination["project_id"], "members": destination["foldseek_members"],
        }
        st.session_state["data-browser-rows-shown"] = "All"
        if destination.get("molecule_id") and st.session_state.get("data-browser-layout") == "Table":
            st.session_state.pop("data-browser-layout")
    dataset_request = st.session_state.pop("dataset-results-request", None)
    requested_structure = ""
    if destination and dataset_request and destination.get("group_id") == dataset_request["group_id"]:
        requested_structure = dataset_request.get("structure_id", "")
        if requested_structure and st.session_state.get("data-browser-layout") == "Table":
            st.session_state["data-browser-layout"] = "Split"
        st.session_state["data-browser-dataset-context"] = dataset_request
    if destination:
        st.session_state["data-browser-view"] = "Results"
        st.session_state.pop("project-shortlist-request", None)
        if destination.get("from_history"):
            pid = destination["project_id"]
            if not any(p["id"] == pid for p in projects):
                st.warning("This project is no longer available.")
                return
            st.session_state["data-browser-home"] = {"project": "project:" + pid}
            if destination.get("shortlist"):
                st.session_state.pop("saved-selection-open", None)
                st.session_state["project-shortlist-request"] = (pid, destination["shortlist"])
                shortlist.show()
    if st.session_state.pop("data-browser-show-saved-selections", False):
        st.session_state["browser-shortlist-tab"] = "Saved datasets"
        st.session_state["data-browser-view"] = "Saved selections"
    if requested_run := st.session_state.pop("open-screening-run", None):
        from .screening_browser_ui import launch

        st.session_state.pop("data-browser-home", None)
        st.session_state.pop("home-project", None)
        launch(requested_run)
    st.session_state.setdefault("data-browser-view", start_page)
    in_screen = st.session_state["data-browser-view"] == "Results" and st.session_state.get("data-browser-screening")
    scope_key = ""
    if st.session_state["data-browser-view"] == "Results":
        scope_key = "small" if in_screen else (st.session_state.get("data-browser-home-request")
                                               or st.session_state.get("data-browser-entry-v2"))
    in_protein, in_ensemble = scope_key == "protein", scope_key == "ensemble"
    with st.container(key="browser-heading"):
        title, actions = st.columns([2, 3], vertical_alignment="center")
        if scope_key in VIEWS:
            title.container(key="browser-title-" + scope_key).subheader(VIEWS[scope_key][0])
        else:
            controls_ui.title(title, "Data Browser")
    from mn_molecular_design_studio.entity_properties_ui import render_notice
    render_notice()
    render_library_notice()
    with actions.container(horizontal=True, horizontal_alignment="right", vertical_alignment="center", gap="xsmall"):
        compact = controls_ui.compact(user)
        if st.session_state["data-browser-view"] == "Results" and (
                st.session_state.get("data-browser-back-stack") or st.session_state.get("data-browser-home-origin")):
            label = "Back to connections" if (st.session_state.get("data-browser-home", {}).get("connections")
                and not st.session_state.get("data-browser-back-stack")) else "Back"
            if st.session_state.get("browser-shortlist-return") and not st.session_state.get("data-browser-back-stack"):
                label = "Back to shortlist"
            if in_ensemble and (ensemble := st.session_state.get("data-browser-ensemble")) and not ensemble.get("from_connections"):
                if ensemble.get("focus") and ensemble.get("compare"):
                    label = "Back to comparison"
                elif not ensemble.get("from_shortlist") and any(ensemble.get(key) for key in ("focus", "compare", "folders")):
                    label = "Back to studies"
            st.button(label, icon=":material/arrow_back:", key="data-browser-back", on_click=_back)
        shortlist.heading()
        from .database_actions_ui import render_library_actions

        render_library_actions(database, user, projects, browser_only=True, compact=compact)
    screen_toolbar = scope_toolbar = None
    if in_screen:
        navigation, screen_toolbar = st.container(key="scope-navigation").columns([3, 5], vertical_alignment="center")
        project_control = None
    elif in_protein or in_ensemble:
        navigation, workspace_control = st.container(key="browser-navigation").columns([3, 5], vertical_alignment="center")
        scope_toolbar = workspace_control.container(horizontal=True, horizontal_alignment="right", vertical_alignment="center")
        project_control = None
    elif st.session_state["data-browser-view"] == "Home":
        navigation, project_control = st.columns([2, 1], vertical_alignment="center")
    else:
        navigation, project_control = st, None
    mode = navigation.segmented_control("Browse", ["Home", "Results", "Saved selections"],
        format_func={"Home": "Home", "Results": "Explore", "Saved selections": "Shortlists & datasets"}.get,
        label_visibility="collapsed", required=True, key="data-browser-view", on_change=_resume_explorer, persist_state="session")
    if mode != "Results" or not st.session_state.get("data-browser-screening"):
        st.session_state.pop("screen-snapshot", None)
    if mode == "Saved selections":
        from mn_molecular_design_studio.saved_selection_ui import render_saved_selections

        if st.session_state.get("saved-selection-open"):
            st.session_state["browser-shortlist-tab"] = "Saved datasets"
        st.session_state.setdefault("browser-shortlist-tab", "Saved datasets")
        selected_tab = st.segmented_control("Saved selection type", ["Saved datasets", "Shortlists"],
            key="browser-shortlist-tab", label_visibility="collapsed", required=True)
        if selected_tab == "Saved datasets":
            render_saved_selections(database, user, projects)
            return
    home = st.session_state.setdefault("data-browser-home", {})
    filters = home_filters(projects, home, project_control)
    groups = {}
    if mode != "Results" or st.session_state.get("data-browser-screening"):
        from .screening_browser_ui import available, render_screening

        groups, evidence = available(database, user, filters)
        if mode == "Results":
            render_screening(groups, evidence, user, projects, database, filters,
                             workflow_schema=workflow_schema, submit=submit, toolbar=screen_toolbar)
            return
    if not database.path.is_file():
        if mode == "Saved selections":
            shortlist.render(database, user, filters, {}, groups, projects)
        elif mode == "Home" and home.get("connections"):
            from . import browser_connections_ui
            browser_connections_ui.render(database, user, home, {}, groups)
        elif mode == "Home" and groups:
            from .screening_browser_ui import shortcuts
            shortcuts(groups, "", latest_only=False)
        else:
            from .getting_started_ui import empty_browser
            empty_browser()
        return
    cache = _cache(database)
    if mode in {"Home", "Saved selections"} and not home.get("project") and not st.session_state.get("data-browser-indexed-history"):
        from .browser_home_index import open_home
        from .browser_home_ui import render_home

        with st.spinner("Opening saved data…"):
            try:
                items, counts, docking = open_home(cache, database, user, projects)
            except ValueError as exc:
                st.warning(str(exc))
                return
        st.session_state["data-browser-home-catalogue"] = (None, items, counts)
        if mode == "Saved selections":
            shortlist.render(database, user, filters, items, groups, projects)
            return
        render_home(database, user, home, items, counts, groups, has_docking=docking,
                    projects={p["id"]: p["name"] for p in projects})
        return
    with st.spinner("Opening saved data…"):
        index_filters = dict(filters, collection="all" if st.session_state.get("data-browser-indexed-history") else "library",
                             hide_smoke_test=False, include_related=True, hide_pipeline_batches=True)
        index = cache.get_index(database, user, **index_filters)
    if st.session_state.get("data-browser-indexed-history"):
        st.info("History is included. Some records may be unreviewed. Use Manage to return to saved results only.")
    index["project_names"] = {project["id"]: project["name"] for project in projects}
    index["project_labels"] = project_labels(projects)
    if destination is not None:
        st.session_state["data-browser-source-group"] = destination.get("group_id")
    source_group = st.session_state.get("data-browser-source-group")
    dataset_context = st.session_state.get("data-browser-dataset-context")
    scopes_key = ("scientific-tree-v3-cached-navigation", cache.index_key, id(index), source_group,
        tuple(sorted((dataset_context or {}).items())),
        index["project_labels"])
    if st.session_state.get("data-browser-scopes-key") != scopes_key:
        st.session_state["data-browser-scopes"] = scientific_scopes(index, projects, expand_projects=False)
        st.session_state.pop("data-browser-home-catalogue", None)
        st.session_state["data-browser-scopes-key"] = scopes_key
        st.session_state.pop("data-browser-inventory", None)
        st.session_state.pop("data-browser-inventory-key", None)
    scopes = st.session_state["data-browser-scopes"]
    if mode == "Saved selections":
        items = resolve_home(database, user, home, False, cache, index, scopes, scopes_key, groups, shortlist=True)
        shortlist.render(database, user, filters, items, groups, projects)
        return
    resolve_home(database, user, home, mode == "Home", cache, index, scopes, scopes_key, groups)
    if mode == "Home":
        return
    dataset_context = st.session_state.get("data-browser-dataset-context")
    if source_scope := source_collection_scope(index, source_group):
        scopes[source_scope["id"]] = scopes.get(source_scope["id"], source_scope)
    connected_scope = dataset_results_scope(scopes, index, dataset_context["group_id"],
        dataset_context.get("molecule_id", "")) if dataset_context else None
    if dataset_context and dataset_context.get("molecule_id") and connected_scope is None:
        st.warning("No unique connected-data route was found for this dataset member. Its input data remains available in Datasets; result relationships have not been guessed.")
    if destination is None:
        destination = st.session_state.pop("data-browser-pending-destination", None)
    if destination is not None:
        desired = "collection:" + str(destination["group_id"]) if destination.get("group_id") else (
            "project:" + (destination.get("project_id") or "personal") if "project_id" in destination else "projects")
        if destination.get("campaign"):
            desired = "campaign:" + destination["campaign"]
        desired = connected_scope or desired
        if desired not in scopes:
            # Keep the requested scope across reruns. Never show the root's
            # records until the user deliberately broadens the search.
            st.session_state["data-browser-pending-destination"] = destination
            root = "collections" if destination.get("group_id") else "projects"
            st.session_state.update({"data-browser-entry-v2": root, "data-browser-scope": root,
                                     "data-browser-folder": root, "data-browser-focus-molecule": ""})
            project_id = destination.get("project_id")
            if destination.get("campaign"):
                st.warning("This saved run is no longer available in the project.")
            elif root == "projects" and project_id in index["project_names"]:
                st.info(f"No saved data is visible for {index['project_names'][project_id]} in this view. "
                        "You can still check the project's runs in My Results.")
                if st.button("Open My Results", key="data-browser-project-results", type="primary"):
                    open_project_results(st.session_state, project_id)
                    st.rerun()
            else:
                st.warning("The requested collection or project has no accessible saved data in this view. "
                           "No other collection has been substituted.")
            if st.button(f"Browse all {root}", key="data-browser-browse-all"):
                st.session_state.pop("data-browser-pending-destination")
                st.session_state.pop("data-browser-source-group", None)
                st.session_state.pop("data-browser-dataset-context", None)
                st.rerun()
            return
        st.session_state.update({"data-browser-entry-v2": scope_path(scopes, desired)[0],
            "data-browser-scope": desired, "data-browser-folder": desired,
            "data-browser-focus-molecule": "" if connected_scope else destination.get("molecule_id") or ""})
    for ancestor in st.session_state.get("data-browser-scope-path", []):
        if ancestor in scopes:
            expand_scope(scopes, index, ancestor)
    if not index["molecules"] and not index["groups"]:
        st.info("No saved molecules are accessible to this account.")
        return
    if in_ensemble and st.session_state.get("data-browser-entry-v2") == "ensemble" and "ensemble" in scopes:
        from . import ensemble_scope_ui

        ensemble = st.session_state.setdefault("data-browser-ensemble", {})
        if not ensemble.get("focus") and not ensemble.get("compare"):
            scope_toolbar.button("Studies" if ensemble.get("folders") else "Folders & table",
                icon=":material/table_rows:", key="ensemble-layout", on_click=ensemble_scope_ui.switch_layout)
        if not ensemble.get("folders"):
            # The folder selector owns this key in other Scopes. Retain the
            # route while that widget is absent, including comparison reruns.
            st.session_state["data-browser-entry-v2"] = "ensemble"
            st.session_state["data-browser-scope"] = "ensemble"
            st.session_state.pop("data-browser-current-view", None)
            saved = cache.get_saved_results(database, index, scopes["ensemble"]["subject"])
            ensemble_scope_ui.render(database, user, index, view_inventory("ensemble", index, scientific_inventory(saved)),
                                     scope_toolbar)
            return
    source_details = st.container()
    layout, left, middle, right = _workspace(scope_toolbar)
    roots = {"projects": "Projects", "targets": "Targets", "ligands": "Compounds", "collections": "Libraries & datasets"}
    roots["campaigns"] = "Experiments"
    if key := st.session_state.get("data-browser-home-root"):
        roots = {key: VIEWS[key][0] if key in VIEWS else "Selected result", **roots}
    with left:
        root = st.selectbox("Start at", list(roots), format_func=roots.get, key="data-browser-entry-v2", persist_state="session", label_visibility="collapsed",
                            on_change=push_view, args=(st.session_state,))
    default = next((key for key, scope in scopes.items() if scope["parent"] == root), root)
    scope_id = st.session_state.get("data-browser-scope", default)
    if scope_id not in scopes or scope_path(scopes, scope_id)[0] != root:
        retained = [key for key in st.session_state.get("data-browser-scope-path", []) if key in scopes and scope_path(scopes, key)[0] == root]
        scope_id = retained[-1] if retained else default
        st.session_state["data-browser-scope"] = scope_id
        st.session_state["data-browser-folder"] = scope_id
    st.session_state["data-browser-scope"] = scope_id
    scope = scopes[scope_id]
    protein = scope_id == "protein"
    if scope_id.startswith("collection:"):
        from .result_registration_ui import collection_origin
        with source_details:
            collection_origin(database, user, scope_id.removeprefix("collection:"))
    expand_scope(scopes, index, scope_id)
    st.session_state["data-browser-scope-path"] = scope_path(scopes, scope_id)
    collection_view = any(scopes[ancestor].get("route") == "collection" for ancestor in scope_path(scopes, scope_id))
    inventory = cache.home_proteins(index, scope["subject"]) if protein and scope.get("home_view") else None
    if inventory is None:
        with st.spinner("Reading this folder’s saved results…"):
            inventory = cache.get_saved_results(database, index, scope["subject"], run_view=scope["run_view"],
                include_references=collection_view, fallback_references=(scope.get("entity") or {}).get("kind") == "target" or
                    scope.get("route") == "scientific-project")
            inventory = scientific_inventory(inventory)
        if scope.get("home_view"):
            inventory = view_inventory(scope_id, index, inventory)
    if scope.get("prepared_snapshot") != scopes_key:
        scope_counts(scopes, index, scope, inventory)
        children, selections = scientific_branches(index, scope, inventory)
        scope["result_branches"] = children
        scope["result_selections"] = selections
        scope["prepared_snapshot"] = scopes_key
    children, selections = scope["result_branches"], scope["result_selections"]
    if scope.get("home_view") and scope_id.startswith("result:"):
        study = next((key for key, option in selections.items()
                      if option.get("md_outcome_id") and not option.get("md_replica")), "")
        if study and st.session_state.get("data-browser-folder") == scope_id:
            st.session_state["data-browser-folder"] = study
    selected_id = st.session_state.get("data-browser-folder", scope_id)
    if selected_id not in selections and selected_id != scope_id:
        selected_id = scope_id
    search_context = (str(database.path.resolve()), str(user["id"]), scope_id, selected_id)
    if st.session_state.get("data-browser-result-query-context") != search_context:
        _clear_result_search()
        st.session_state.pop("data-browser-protein-filter", None)
        st.session_state["data-browser-result-query-context"] = search_context
        st.session_state.pop("binderscope-browser-preflight", None)
    with left:
        query = st.text_input("Find a folder", placeholder="Find a folder…", label_visibility="collapsed", key="data-browser-folder-query", persist_state="session")
        with st.expander("Refine this level"):
            type_options = {"": "All molecule types", "protein": "Proteins", **PROTEIN_TYPES,
                            "small_molecule": "Small molecules", "dna": "DNA", "rna": "RNA"}
            selected_type = "" if protein else st.selectbox("Molecule type", list(type_options), format_func=type_options.get, key="data-browser-type", persist_state="session")
            activities = sorted({row["activity"] for row in inventory})
            activity = st.selectbox("Activity", ["", *activities], format_func=lambda value: value or "All activities", key="data-browser-activity-" + scope_id, persist_state="session")
            construct_inventory = [row for row in inventory if not activity or row["activity"] == activity]
            constructs = target_constructs(index, [entry["outcome"] for entry in listed_results(
                construct_inventory, selection=selections.get(selected_id, {}))])
            construct = st.selectbox("Target construct", ["", *constructs],
                format_func=lambda value: constructs.get(value, "All constructs"), key="data-browser-construct-" + selected_id) if len(constructs) > 1 else ""
            if len(constructs) > 1:
                st.caption("Constructs refine this activity tree; they are not duplicate folders. "
                    "Results without an exact recorded construct remain visible with All constructs.")
            coordinates_only = st.checkbox("With saved coordinates", key="data-browser-coordinates", persist_state="session")
            st.caption("These controls refine the selected folder, not the stored records.")
        limit = st.session_state.get("data-browser-folder-limit", 100)
        nodes, hidden = navigation_tree(scopes, active_scope=scope_id, children=children, query=query, limit=limit, root=root,
            molecule_type="" if selected_type in PROTEIN_TYPES else selected_type)
        expanded = [*scope_path(scopes, scope_id), *st.session_state.get("data-browser-expanded", [])]
        if selected_id in selections:
            expanded += [node["id"] for node in children if selected_id.startswith(node["id"])]
        event = render_tree(nodes, selected_id=selected_id, expanded_ids=expanded, key="data-browser-folders-v2")
        if event and event.get("token") != st.session_state.get("data-browser-tree-event"):
            st.session_state["data-browser-tree-event"] = event.get("token")
            chosen = event.get("selectedId")
            branch_scope = next((identifier for identifier, entry in scopes.items()
                                 if chosen in entry.get("result_selections", {})), None)
            if chosen in scopes or branch_scope:
                if chosen != selected_id:
                    push_view(st.session_state)
                destination = chosen if chosen in scopes else branch_scope
                st.session_state["data-browser-folder"] = chosen
                st.session_state["data-browser-scope"] = destination
                st.session_state["data-browser-scope-path"] = scope_path(scopes, destination)
                st.session_state["data-browser-expanded"] = event.get("expandedIds", [])
                st.rerun()
        if hidden and st.button(f"Show more folders ({hidden:,} remaining)", key="data-browser-more-folders"):
            st.session_state["data-browser-folder-limit"] = limit + 100
            st.rerun()
        if controls_ui.refresh("data-browser-refresh", "saved results"):
            cache.close()
            st.session_state.pop("data-browser-cache", None)
            st.rerun()
    md_context = None
    with middle:
        selection = selections.get(selected_id, {})
        foldseek = st.session_state.get("data-browser-foldseek-selection") or {}
        foldseek_structures = set()
        if scope_id == "project:" + str(foldseek.get("project_id") or "") and selected_id == scope_id:
            from mn_molecular_design_studio.data_browser import foldseek_membership

            original_ids, foldseek_structures = foldseek_membership(inventory, foldseek["members"])
            inventory = [outcome for outcome in inventory if any(row["id"] in original_ids for row in outcome["originals"])]
            selection = {**selection, "original_ids": original_ids}
            st.caption(f"Foldseek selection · {len(foldseek_structures):,} of {len(foldseek['members']):,} saved structures available")
            if st.button("Clear Foldseek selection", key="data-browser-clear-foldseek"):
                st.session_state.pop("data-browser-foldseek-selection", None)
                st.rerun()
        breadcrumb = [scopes[key]["label"] for key in scope_path(scopes, scope_id)]
        if not (scope.get("home_view") and scope_id.startswith("result:") and selection.get("md_outcome_id")):
            breadcrumb += selection.get("path", [])
        if not protein or len(breadcrumb) > 1:
            st.caption(" / ".join(breadcrumb))
        if scope.get("reference_family"):
            st.caption("Includes uniquely matching target crops. Exact construct identities and measurements remain separate for every result.")
        from mn_molecular_design_studio.entity_properties_ui import render_folder_properties
        if selected_id == scope_id:
            render_folder_properties(database, user, index, scope, projects,
                read_only=read_only_workspace(), key_prefix="data-browser-folder")
            entity = scope.get("entity") or {}
            if entity.get("kind") == "dataset" and not index["groups"].get(
                    entity.get("group_id"), {}).get("origin", {}).get("result_registration"):
                if st.button("Open dataset input members", icon=":material/library_books:", key="data-browser-dataset-members"):
                    from mn_molecular_design_studio.navigation import open_datasets
                    open_datasets(st.session_state, group_id=scope["entity"]["group_id"])
                    st.rerun()
        model_link = st.session_state.pop("data-browser-model-link", None)
        if requested := st.session_state.pop("data-browser-requested-model", None):
            key, sid = requested
            candidates = [e for e in listed_results(inventory, structures=True)
                          if "result:" + e["outcome"]["id"] == key and e["structure_id"] == sid]
            if len(candidates) != 1:
                st.warning("The requested structure is no longer available. Return to search to select another.")
                return
            model_link = model_reference(candidates[0], sid)
            st.session_state["data-browser-listing"] = "All saved structures"
        requested_entry = model_link[0] if model_link else ""
        if requested_structure:
            candidates = [e for e in listed_results(inventory, selection=selection, structures=True)
                          if e["result"]["molecule_id"] == dataset_request["molecule_id"]
                          and e["structure_id"] == requested_structure]
            if len(candidates) == 1:
                requested_entry = candidates[0]["id"]
                st.session_state["data-browser-listing"] = "All saved structures"
            st.session_state.pop("data-browser-focus-molecule", None)
        inline_controls = layout == "Split" or (protein and layout == "Table")
        result_controls = st.container() if inline_controls else st.popover("Results, filters & analysis", icon=":material/table_view:")
        md_selected = bool(selection.get("md_outcome_id"))
        from . import protein_filters_ui
        active = st.session_state.get(protein_filters_ui.STATE, {}) if protein and not md_selected else {}
        exact = protein_filters_ui.exact_structures(active)
        selected_runs = []
        chart = None
        show_charts = False
        method = ""
        all_entries = None
        options_panel = result_controls
        with result_controls:
            if md_selected:
                listing, query = "Saved results", ""
            else:
                listing = st.session_state.setdefault("data-browser-listing", "Saved results")
                if protein:
                    with st.container(horizontal=True, horizontal_alignment="distribute", vertical_alignment="center", gap="xsmall"):
                        listing = protein_scope_ui.listing_control(exact)
                        all_entries = listed_results(inventory, selection=selection, structures=listing == "All saved structures")
                        distinguish_rows(all_entries)
                        branch = [item["outcome"] for item in all_entries]
                        selected_type = protein_scope_ui.filters(index, branch)
                        show_charts = st.toggle("Charts", key="data-browser-protein-charts",
                            help="Plot saved measurements across all matching pages. Select points to narrow the table.")
                        options_panel = st.popover("Options", icon=":material/tune:",
                            help="Edit table columns and export CSV.")
                    search_column, clear_column, method_column, filter_column = st.columns(
                        [3, 0.8, 2.4, 2.6], vertical_alignment="center", gap="small")
                    if filter_column.button("Lists & Foldseek", key="protein-filter", icon=":material/filter_alt:"):
                        protein_filters_ui.edit(database, user, index, cache, index_filters, inventory, selection,
                                                st.session_state["data-browser-listing"], active)
                    with method_column:
                        method = protein_scope_ui.method_filter(branch)
                else:
                    if not foldseek_structures:
                        listing = options_panel.segmented_control("Listing", ["Saved results", "All saved structures"], key="data-browser-listing", persist_state="session", label_visibility="collapsed",
                            help="Passed designs met the recorded native or final filters. Later analyses can have different outcomes. Folder counts precede refinements.",
                            on_change=push_view, args=(st.session_state,)) or "Saved results"
                    search_column, clear_column = st.columns([5, 1], vertical_alignment="bottom")
                with search_column:
                    query = controls_ui.search("Search this folder", "Search this folder…", "data-browser-result-query")
                clear_column.button("" if protein else "Clear", icon=":material/close:" if protein else None,
                    key="data-browser-clear-result-query", on_click=_clear_result_search,
                    disabled=not bool(query), help="Clear this folder’s search. Choosing another folder also clears it.")
        # Checks belong to the folder and listing. Filter the same authorized entries for display.
        if all_entries is None:
            all_entries = listed_results(inventory, selection=selection,
                                         structures=listing == "All saved structures" or bool(foldseek_structures))
        if foldseek_structures:
            all_entries = [entry for entry in all_entries if entry["structure_id"] in foldseek_structures]
        filtered_entries = all_entries
        if active:
            filtered_entries, selected_runs = protein_filters_ui.filtered(database, index, all_entries, active)
        terms = query.casefold().split()

        def included(entry):
            row = entry["outcome"]
            return ((not activity or row["activity"] == activity)
                    and (not construct or row.get("target_id") == construct)
                    and (not coordinates_only or row["structure_count"])
                    and matches_type(index, row, selected_type)
                    and (not method or method in methods(row))
                    and (matches_search(row, terms) or (protein and all(
                        term in (row_title(entry) + " " + entry["structure_id"]).casefold() for term in terms))))

        entries = [entry for entry in filtered_entries if included(entry)]
        entries.sort(key=lambda entry: not bool(entry["result"]["structure_ids"]))
        filter_key = hashlib.sha256(json.dumps(active).encode()).hexdigest()[:20] if active else ""
        context_key = (*search_context, user.get("role"), listing, bool(st.session_state.get("data-browser-indexed-history")),
                       tuple(sorted(foldseek_structures)))
        signature = hashlib.sha256(json.dumps([viewer, scope_id, selected_id, query, listing, filter_key,
            [identity(entry) for entry in entries]]).encode()).hexdigest()[:20]
        measurement_key = ""
        measurement = ""
        if protein and st.session_state.pop("protein-chart-saved", False):
            st.success("Saved under Shortlists & datasets. Your current filters are still active.")
        if protein and not model_link:
            model_link = protein_scope_ui.switched_model(entries)
            if model_link:
                requested_entry = model_link[0]
        if not md_selected and not foldseek_structures and entries:
            from mn_molecular_design_studio.result_explorer import explore_measurements

            previous = st.session_state.get("data-browser-page-selection") or {}
            if protein:
                from .protein_charts import ProteinChart
                chart = ProteinChart(show_charts, selected_runs, focus=requested_entry or previous.get("focused", ""))
            with nullcontext() if protein else options_panel:
                original = entries
                measurement_key = "data-browser-explore-" + signature
                if previous.get("context") == context_key and previous.get("versions"):
                    versions = previous["versions"]
                    measured = [exact_model(previous, row) if row["id"] in versions and
                                previous["identities"].get(row["id"]) == identity(row) else row for row in entries]
                    snapshot = (scopes_key, tuple(sorted(versions.items())))
                else:
                    measured, snapshot = entries, scopes_key
                if show_charts and model_link and model_link[1] and listing == "Saved results":
                    version = {"versions": {requested_entry: model_link[1]}}
                    measured = [exact_model(version, row) if row["id"] == requested_entry and
                                model_reference(row, model_link[1]) == model_link else row for row in measured]
                    snapshot = (snapshot, model_link)
                matches, measurement = explore_measurements(database, index, measured, snapshot, signature, cache=cache, chart=chart)
                if matches is not measured:
                    by_id = {entry["id"]: entry for entry in original}
                    entries = [by_id[match["id"]] for match in matches]
                    signature = hashlib.sha256(json.dumps([signature, measurement,
                        [(entry["id"], entry["structure_id"]) for entry in entries]]).encode()).hexdigest()[:20]
        if md_selected:
            visible, page, view_signature = entries[:50], 1, signature
            analysis_toolbar = None
        else:
            if protein:
                window_control = analysis_toolbar = st.container(horizontal=True, vertical_alignment="center", gap="small")
            else:
                window_control, analysis_toolbar = st.columns([1, 2], vertical_alignment="bottom")
            with window_control:
                visible, page, view_signature = _listing_window(entries, signature, compact=protein,
                    unit="model" if protein and listing == "All saved structures" else "result",
                    focus_molecule=st.session_state.get("data-browser-focus-molecule", ""), focus_entry=requested_entry)
        page_selection = _page_selection(context_key, page, visible, inventory=all_entries)
        if chart and chart.check:
            set_page_checks(page_selection, entries, [entry["id"] for entry in entries])
            page_selection["table_revision"] = page_selection.get("table_revision", 0) + 1
        if protein:
            protein_scope_ui.follow_move(page_selection, visible, view_signature)
        if model_link:
            match = next((row for row in visible if row["id"] == requested_entry), None)
            if match and model_reference(match, model_link[1]) == model_link:
                page_selection["inspected"] = page_selection["focused"] = requested_entry
                if model_link[1] and not match.get("structure_id"):
                    page_selection["versions"][requested_entry] = model_link[1]
            else:
                page_selection["needs_choice"] = True
        if requested_structure:
            if requested_entry and any(row["id"] == requested_entry for row in visible):
                page_selection["inspected"] = page_selection["focused"] = requested_entry
            else:
                page_selection["needs_choice"] = True
        if page_selection.get("needs_choice"):
            st.info("The requested version has no unique visible result here. Open a row to inspect its own saved structure.")
            page_selection["focused"] = ""
        if focus_molecule := st.session_state.pop("data-browser-focus-molecule", ""):
            match = next((entry for entry in visible if entry["result"]["molecule_id"] == focus_molecule), None)
            if match:
                page_selection["inspected"] = page_selection["focused"] = match["id"]
            else:
                st.info("The requested molecular record has no saved scientific outcome at this level. It may be a reusable input or unreviewed run output; no passing result has been inferred.")
        resolved_entries = [exact_model(page_selection, entry) for entry in entries] if not md_selected else []
        if chart and chart.compare:
            selection_for_plot = {**page_selection, "selected": [entry["id"] for entry in resolved_entries]}
            protein_scope_ui.compare(database, user, cache, index, index_filters, resolved_entries, selection_for_plot)
        if chart and chart.save and resolved_entries:
            from .protein_charts import save_chart_selection
            save_chart_selection(database, user, projects, resolved_entries, cache, index, index_filters)
        if visible and md_selected:
            focused = visible[0]
        elif visible:
            displayed = [exact_model(page_selection, entry) for entry in visible]
            model_snapshot = (scopes_key, tuple(sorted(page_selection["versions"].items())))
            with options_panel:
                rows, columns = _table_controls(database, index, resolved_entries, displayed, model_snapshot,
                                               view_signature, page, cache=cache, runs=selected_runs,
                                               exact=exact or bool(foldseek_structures))
            if layout == "Structure":
                lookup = {entry["id"]: entry for entry in visible}
                focus_key = "data-browser-focused-result-" + view_signature + str(page)

                def focus_label(value):
                    entry = lookup[value]
                    return row_title(entry) if protein or foldseek_structures else concise_result_label(entry["outcome"])

                focus_id = st.selectbox("Result on this page", list(lookup), index=list(lookup).index(page_selection["focused"]) if page_selection["focused"] else None,
                    format_func=focus_label,
                    key=focus_key, on_change=_inspect_choice, args=(focus_key,))
                if focus_id and selected_runs:
                    protein_filters_ui.assignment_caption(lookup[focus_id], selected_runs)
            else:
                from mn_molecular_design_studio.binderscope_ui import request_saved_row

                context = view_signature + ":" + str(page)
                click_key = "data-browser-binderscope-row-" + context
                requests = [{"entry_id": entry["id"], "label": inspector_label(row),
                    "assessments": [(choice["evaluation_id"], choice["observation_id"]) for choice in inspector_choices(row)]
                    if entry["outcome"]["outcome_kind"] == "Design" else []} for entry, row in zip(visible, rows)]
                has_viewers = any(request["assessments"] for request in requests)
                displayed_rows = [{**row, VIEWER_COLUMN: request["label"] if request["assessments"] else None}
                    for row, request in zip(rows, requests)] if has_viewers else rows
                displayed_columns = list(columns)
                axes = [field for field in (measurement, chart.second) if field] if chart else []
                if axes:
                    displayed_columns = [field for field in displayed_columns if field not in axes]
                elif measurement and measurement not in displayed_columns:
                    displayed_columns.insert(1 if "Name" in displayed_columns else 0, measurement)
                if not displayed_columns and not axes:
                    displayed_columns = ["Name"]
                if has_viewers:
                    displayed_columns.insert(displayed_columns.index("Name") + 1 if "Name" in displayed_columns else 0, VIEWER_COLUMN)
                displayed_rows = [{field: _result_table_cell(field, row.get(field)) for field in displayed_columns + axes}
                                  for row in displayed_rows]
                if (protein or foldseek_structures) and "Name" in displayed_columns:
                    for row, entry in zip(displayed_rows, visible):
                        row["Name"] = row_title(entry)
                run_columns = protein_filters_ui.decorate_table(
                    displayed_rows, displayed_columns, visible, selected_runs) if exact or foldseek_structures else {}
                if axes:
                    # Keep both axes next to the name, even with multiple Foldseek columns.
                    position = displayed_columns.index("Name") + 1 if "Name" in displayed_columns else 0
                    displayed_columns[position:position] = axes
                table_key = "data-browser-table-" + view_signature + str(page)
                inspect_key = "data-browser-inspect-" + context
                displayed_columns.insert(0, "Inspect")
                for row, item in zip(displayed_rows, visible):
                    row["Inspect"] = "Viewing" if layout == "Split" and item["id"] == page_selection["focused"] else "Open"
                with window_control if protein else result_controls:
                    if foldseek_structures:
                        select = st.button(f"Select all {len(visible):,} shown", key=f"data-browser-select-foldseek-{view_signature}")
                    else:
                        select = controls_ui.select_page("data-browser-select-page")
                    if select:
                        set_page_checks(page_selection, visible, [entry["id"] for entry in visible])
                        page_selection["table_revision"] = page_selection.get("table_revision", 0) + 1
                table_key += f'-{page_selection.get("table_revision", 0)}'
                checked = set(page_selection["selected"])
                retained_rows = [position for position, entry in enumerate(visible) if entry["id"] in checked]
                event = st.dataframe(displayed_rows, hide_index=True, width="stretch",
                    height=min(720 if layout == "Table" else 565, 40 + 36 * len(displayed_rows)),
                    column_order=displayed_columns,
                    column_config={**{field: column_label(field) for field in table_columns(rows)},
                        **run_columns,
                        **{field: st.column_config.NumberColumn(column_label(field), format=number_format)
                            for field, number_format in NUMBER_FORMATS.items() if field in table_columns(rows)},
                        "Inspect": st.column_config.ButtonColumn("Preview", type="tertiary", width=76,
                            pinned=True, help="Inspect this result without changing checked rows.",
                            key=inspect_key, on_click=_inspect_row,
                            args=(inspect_key, context_key, [entry["id"] for entry in visible])),
                        "Name": st.column_config.TextColumn(width="medium" if protein else "small", pinned=has_viewers and not protein),
                        **({VIEWER_COLUMN: st.column_config.ButtonColumn("BinderScope", type="tertiary", width=155, pinned=True,
                            help="Open this row’s saved analysis, without selecting it or starting another calculation.",
                            key=click_key, on_click=request_saved_row, args=(click_key, context, requests))} if has_viewers else {}),
                        "Method": st.column_config.TextColumn(width="small"),
                        "Project": st.column_config.TextColumn(width="medium"),
                        "Target": st.column_config.TextColumn(width="medium"),
                        "Run": st.column_config.TextColumn(width="medium"),
                        "Structures": st.column_config.NumberColumn(width="small"),
                        "Admission": st.column_config.TextColumn(width="small")},
                    on_select="rerun", selection_mode="multi-row", selection_default={"selection": {"rows": retained_rows}},
                    key=table_key)
                selected_ids = [visible[position]["id"] for position in event.selection.rows if 0 <= position < len(visible)]
                set_page_checks(page_selection, visible, selected_ids)
            focused = next((entry for entry in visible if entry["id"] == page_selection["focused"]), None)
            from mn_molecular_design_studio.binderscope_ui import render_saved_browser_action, render_saved_row_request
            if layout == "Structure" and focused and not protein:
                position = next(position for position, entry in enumerate(visible) if entry["id"] == focused["id"])
                render_saved_browser_action(database, user, index, displayed[position], rows[position], signature=signature)
            elif layout != "Structure":
                render_saved_row_request(database, user, index, displayed, context=context)
        else:
            focused = None
            if measurement:
                st.info("No rows match. Adjust Filter values or switch off Charts." if protein else
                        "No rows match the measurement filter. Change the range or switch off measurement exploration.")
            elif inventory:
                st.info(f'No saved results match the search “{query}” in this folder. Clear the search to see other saved results.' if query else
                    "No saved results match the current refinements. Clear filters to see other saved results.")
                if query or activity or construct or coordinates_only or selected_type or method or active:
                    st.button("Show this folder’s saved data", key="data-browser-reset-result-refinements",
                        on_click=_reset_folder_refinements, args=(scope_id, selected_id),
                        help="Clear the search and result refinements without changing any saved records.")
            elif scope.get("home_view") and scope_id in VIEWS:
                st.info(f"No saved results for {VIEWS[scope_id][0]} here. Return to Home to choose another project or view.")
            elif (scope.get("entity") or {}).get("kind") == "dataset":
                st.info("No saved results are linked here. Choose Open dataset input members to inspect the inputs.")
            else:
                st.info("No saved results in this folder. Check Datasets for inputs or My Results for runs awaiting selection.")
        checked = set(page_selection["selected"])
        selected_entries = [exact_model(page_selection, entry) for entry in all_entries if entry["id"] in checked]
        if protein and not md_selected and (entries or checked):
            compare_label = "Compare checked" if checked else "Compare models"
            if window_control.button(compare_label, key="protein-compare", icon=":material/compare:",
                                     help="Compare two to four saved structures. Start with checked rows or the open result."):
                candidates = [*entries, *(entry for entry in all_entries if entry["id"] in checked)]
                protein_scope_ui.compare(database, user, cache, index, index_filters, candidates, page_selection)
        if checked:
            hidden_count = len(checked.difference(entry["id"] for entry in visible))
            label = f"{len(checked):,} selected" + (f" · {hidden_count:,} off page or filtered" if hidden_count else "")
            with st.container(horizontal=True, vertical_alignment="center"):
                with st.popover(label, icon=":material/checklist:"):
                    st.caption("Checked results include other pages and filtered rows.")
                    st.dataframe([{"Result": row_title(row) if protein else row["label"], "Structure": row["structure_id"] or "Saved result"}
                                  for row in selected_entries], hide_index=True)
                shortlist.add_entries(selected_entries)
                if controls_ui.clear_selection("data-browser-clear-page"):
                    page_selection["selected"] = []
                    page_selection["table_revision"] = page_selection.get("table_revision", 0) + 1
                    st.rerun()
        from mn_molecular_design_studio.binderscope_ui import render_browser_action
        if protein and analysis_toolbar is not None:
            eligible = any(binder_candidate(index, row) for row in resolved_entries) or any(
                binder_candidate(index, row) for row in selected_entries)
            analysis_toolbar = analysis_toolbar.popover("Analyze designs", icon=":material/analytics:") if eligible else None
        if analysis_toolbar is not None:
            with analysis_toolbar:
                render_browser_action(database, user, index, resolved_entries, selected_entries, signature=signature,
                                      workflow_schema=workflow_schema, submit=submit)
        if not md_selected:
            project_id = (scope.get("entity") or {}).get("project_id", "")
            actions = st.container()
        if selection.get("experiment"):
            jobs = source_jobs(index, inventory, selection)
            with result_controls.expander(f"Source jobs & provenance ({len(jobs):,})"):
                st.caption("Execution batches are retained here; they are not separate scientific experiments.")
                st.dataframe(jobs, hide_index=True, width="stretch")
        if focused and focused["outcome"]["outcome_kind"] == "Dynamics":
            from .browser_connections_ui import result_button
            from mn_molecular_design_studio.md_browser_ui import render_md_study
            result_button(st, focused["outcome"]["id"])
            context_panel = st.popover("MD analysis & snapshot selection", icon=":material/analytics:") if layout == "Structure" else st.container()
            with context_panel:
                md_context = render_md_study(database, user, index, focused, selection, show_structure=right is not None)
    if right is not None:
        with right:
            if focused and md_context is not None:
                from mn_molecular_design_studio.md_browser_ui import render_md_structure
                render_md_structure(database, user, focused, md_context)
            elif focused and protein:
                position = next(i for i, item in enumerate(visible) if item["id"] == focused["id"])
                with st.container(key="protein-inspector", gap="xsmall"):
                    protein_scope_ui.heading(index, entries, focused, view_signature, rows[position])
                    chosen = _model_control(index, focused, protein=True)
                    reference = model_reference(focused, chosen["structure_id"])
                    page_selection["preview_model"] = (focused["outcome"]["id"], reference) if reference and reference[1] else None
                    record = load_saved_record(database, user, chosen["result"])
                    if record is None:
                        st.warning("This model is no longer accessible. Refresh the browser to see the available models.")
                    else:
                        from .browser_connections_ui import result_button

                        result_button(st, focused["outcome"]["id"], reference)
                        protein_scope_ui.inspect(database, user, cache, index, chosen, rows[position], record, signature,
                                                 preview=_render_structure, read_only=read_only_workspace())
                        _partner_link(index, focused, chosen.get("structure_id"))
            elif focused:
                _render_details(database, user, cache, index, focused)
            else:
                st.caption("Select a saved result to open its structure, parameters and attached analyses.")
    if not md_selected:
        with actions:
            render_selection_actions(database, user, projects, selected_entries, project_id=project_id)
    save_view(st.session_state, scope_id, selected_id, "data-browser-page-" + view_signature,
              measurement_key, focused["outcome"]["id"] if focused and md_context else None)
