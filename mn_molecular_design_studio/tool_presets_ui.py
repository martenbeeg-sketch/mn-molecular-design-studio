"""Views over the existing tile and editor registries. No graph transformations."""
from __future__ import annotations

from functools import lru_cache
import hashlib
import re
import sqlite3
import uuid

import streamlit as st

from mn_molecular_design_studio import tool_levels as levels, tool_links
from mn_molecular_design_studio.cluster import config, tool_presets as presets
from mn_molecular_design_studio.preset_checklist import category_selection, checklist, student_selection

# Match the published catalog taxonomy, including tags on grouped tiles. A
# category can appear in more than one view. Unedited views follow new releases.
_FUNCTIONS = {
    "design": {"Design engine", "Design pipeline", "De Novo Binder Design", "Sequence design engine",
               "Inverse Folding", "Antibody Design", "Antibody Sequence Design", "Protein Sequence Design",
               "Antibody Numbering", "Sequence Analysis", "Diversity Analysis", "Validation & Acceptance"},
    "prediction": {"Cofolding & Structure Prediction", "Structure Prediction", "Structure Quality",
                   "Result analysis", "Interface Analysis"},
    "docking": {"Molecular Docking", "Molecular Docking & Affinity", "Affinity Prediction",
                "Binding-site Detection", "Protein–Ligand Analysis", "Complex Preparation"},
    "screening": {"Library Preparation", "Active learning", "Molecular Docking",
                  "Molecular Docking & Affinity", "Affinity Prediction", "Diversity Analysis"},
    "dynamics": {"Molecular Dynamics", "MD Analysis", "Complex Preparation", "Conformational Ensemble Sampling"},
    "ligands": {"Ligand Generation", "Binding-site Detection", "Diversity Analysis"},
    "analysis": {"Structure Quality", "Result analysis", "Validation & Acceptance", "Structure Scoring",
                 "Structure Scoring & Relaxation", "BinderScope", "Antibody Numbering", "Binding-site Detection"},
}
_SHARED = {"molecule_source", "run_source", "filter", "results", "candidate_merge",
           "candidate_rank", "campaign_stop"}
_CATEGORIES = {
    "design": {"Target inputs", "Target context"},
    "prediction": {"Cofolding input", "Target inputs", "Structure prediction"},
    "docking": {"Docking", "Target inputs"},
    "screening": {"Library screening", "Ligand library"},
    "dynamics": {"Molecular dynamics"},
    "ligands": {"Ligand generation", "Target inputs"},
    "analysis": {"Analysis", "Collection", "Input"},
}
# Include the upstream sources needed by the built-in tools and collections.
_INPUTS = {
    "design": {"design_source", "generation_source", "project_design_source", "backbone_source", "structure_set_input"},
    "prediction": {"design_source", "project_design_source", "compound_set_input", "sequence_set_input", "structure_set_input"},
    "docking": {"compound_set_input", "ligand_sdf_input", "docked_pose_source"},
    "screening": {"target", "ligand_sdf_input", "compound_set_input", "docked_pose_source"},
    "dynamics": {"target", "md_source", "docked_pose_source", "ligand_sdf_input", "structure_set_input"},
    "analysis": {"target", "tile_pose_redocking"},
    "ligands": {"ligand_sdf_input", "compound_set_input"},
}
_KEY = "studio-tool-preset"


def clear_filters():
    # A fresh widget identity also clears any browser-side, unsubmitted text.
    st.session_state["tool-filter-version"] = st.session_state.get("tool-filter-version", 0) + 1


def filter_key(name):
    return f"tools-{name}-{st.session_state.get('tool-filter-version', 0)}"


def _matches(key, functions):
    return bool(_FUNCTIONS[key].intersection(functions)) or (
        key == "analysis" and any("Analysis" in tag for tag in functions))


def _display_categories(tiles, nodes):
    try:
        labels = presets.read().get("categories", {})
    except (OSError, ValueError, RecursionError):
        labels = {}
    return tool_links.categories(tiles, nodes, labels)


def tile_rows(preset):
    """Filter links and copy rows without putting per-user data in the shared cache."""
    tiles, nodes, _ = _inventory()
    categories = _display_categories(tiles, nodes)
    selected = set(preset["tiles"]) if preset else tiles.keys()
    visible = set(preset["nodes"]) if preset and "nodes" in preset else nodes.keys()
    return [dict(row, category=categories["tile:" + key],
                 node_labels=[nodes[op]["label"] for op in row["node_ids"] if op in visible])
            for key, row in tiles.items() if key in selected], len(tiles)


def canvas_rows(catalog, preset):
    """Decorate only the browser projection. Execution and graph definitions stay untouched."""
    tiles, nodes, _ = _inventory()
    categories = _display_categories(tiles, nodes)
    visible = set(preset.get("tiles", ())) if preset else tiles.keys()
    return {op: dict(spec, category=categories.get("node:" + op, spec["category"]),
                     tile_labels=[tiles[t]["display_title"] for t in nodes.get(op, {}).get("tile_ids", ())
                                  if t in visible])
            for op, spec in catalog.items()}


def _inventory():
    from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import workflow_catalog
    from mn_molecular_design_studio.tool_connections import canvas_catalog

    return _views(workflow_catalog, canvas_catalog)


@lru_cache(maxsize=1)
def _views(workflow_catalog, canvas_catalog):
    from mn_molecular_design_studio.tool_connections import registered_tiles

    tiles, nodes = tool_links.catalog(registered_tiles(workflow_catalog), canvas_catalog([]),
                                      lambda row: row["registered_modes"])
    views = {}
    for key, name in presets.BUILTINS.items():
        tile_ids = [k for k, row in tiles.items() if _matches(key, row["tags"]["functions"])]
        node_ids = [k for k, spec in nodes.items() if (
            k in _SHARED or spec["category"] in _CATEGORIES[key]
            or _matches(key, spec["palette"].get("functions", []))
            or k in _INPUTS.get(key, ())
        )]
        views[key] = {"name": name, "tiles": tile_ids, "nodes": node_ids, "enabled": True}
        limits, fallbacks = levels.default_levels(views[key], tiles, nodes)
        views[key].update(levels=limits, nodes=list(limits["nodes"]), node_fallbacks=fallbacks)
    return tiles, nodes, views


def current_level():
    actor = st.session_state.get("_molecular_database_user") or {}
    return st.session_state.get("studio-current-level", presets.assignment_for(presets.initial(), actor)["level"])


def _remember(preference, widget):
    try:
        levels.remember_level(preference, st.session_state[widget])
    except OSError:
        st.session_state["level-save-failed"] = True


def _preset_context(actor):
    try:
        doc = presets.read()
    except (OSError, ValueError, RecursionError):
        st.warning("Shared tool presets are unavailable. Ask an administrator to check the settings.")
        doc = presets.initial()
        if actor.get("role") != "admin":
            doc["assignments"] = {str(actor.get("id")): dict(presets.assignment_for(doc, actor), presets=[])}
    assignment = presets.assignment_for(doc, actor)
    names = presets.choices_for(doc, actor)
    scope = (actor.get("id"), assignment)
    if st.session_state.get(_KEY) not in names or st.session_state.get("tools-scope") != scope:
        start = assignment["start"] or doc["default"]
        st.session_state[_KEY] = start if start in names else "all"
        st.session_state["tools-scope"] = scope
    return doc, assignment, names


def _select_level(actor, key, assignment, *, level_column=None, inline=False):
    preference = levels.preference_key(actor, key, assignment)
    widget = "studio-tool-level-" + preference
    if st.session_state.get(widget) not in levels.VIEWS:
        default = assignment["overrides"].get(key, assignment["level"])
        st.session_state[widget] = levels.starting_view(levels.load_level(preference, default))
    level = (level_column if level_column is not None else st).selectbox(
        "View", levels.VIEWS, format_func=levels.view_name, key=widget, persist_state="session",
        on_change=_remember, args=(preference, widget),
        label_visibility="collapsed" if inline else "visible", width=132 if inline else "stretch",
        help="Compact guides you through the main choices. Full shows more tools and controls within your assigned presets.",
    )
    if st.session_state.pop("level-save-failed", False):
        st.warning("Your view changed in this session. Studio could not save it for your next visit.")
    st.session_state["studio-current-level"] = level
    return level, preference


def workspace_view(actor):
    """Use the same account and preset preference even when opening Datasets first."""
    _, assignment, _ = _preset_context(actor)
    level, _ = _select_level(actor, st.session_state[_KEY], assignment, inline=True)
    return level


def current_preset(actor):
    """Resolve the same menu outside Tools, without rendering a second selector."""
    doc, assignment, _ = _preset_context(actor)
    key = st.session_state[_KEY]
    preference = levels.preference_key(actor, key, assignment)
    level = st.session_state.get("studio-tool-level-" + preference)
    if level not in levels.VIEWS:
        default = assignment["overrides"].get(key, assignment["level"])
        level = levels.starting_view(levels.load_level(preference, default))
    return levels.view(doc, key, level, actor, _inventory())


def visible_workflows(actor, *, preset=None):
    """Apply the same tile choices to new actions outside the Tools page."""
    tiles, _ = tile_rows(current_preset(actor) if preset is None else preset)
    visible = {workflow for tile in tiles for workflow in tile.get("workflow_ids", [])}
    if any(tile.get("optimized_engine") == "boltz2" for tile in tiles):
        visible.add("boltz2")
    return visible


def selector(*, level_column=None):
    """Use the authenticated account's menu, with a personal level per preset."""
    actor = st.session_state.get("_molecular_database_user") or {}
    doc, assignment, names = _preset_context(actor)
    key = st.selectbox("Tool preset", list(names), format_func=names.get, key=_KEY, persist_state="session",
                       help="All tools combines your available presets. Changing views keeps every existing step.")
    if key not in names:
        key = "all"
    level, preference = _select_level(actor, key, assignment, level_column=level_column)
    marker = (preference, level, doc.get("categories"),
              presets.revision(doc) if key == "all" else doc["overrides"].get(key))
    if st.session_state.get("tools-active-view") != marker:
        if "tools-active-view" in st.session_state:
            clear_filters()
        st.session_state["tools-active-view"] = marker
    if key == "all" and level == levels.ADVANCED and actor.get("role") == "admin":
        return None
    if len(names) == 1:
        st.info("No presets are available for this account. Ask an administrator to assign one.")
    return levels.view(doc, key, level, actor, _inventory())


def _preview(prefix, tiles, nodes, changes):
    with st.expander("Preview this preset before saving"):
        level = st.radio("Preview view", levels.VIEWS, format_func=levels.view_name, horizontal=True, key=prefix + "-preview")
        first, second = st.columns(2)
        for col, field, registry, label in ((first, "tiles", tiles, "title"), (second, "nodes", nodes, "label")):
            visible = levels.included(changes[field], level) & registry.keys()
            names = sorted(registry[k][label] for k in visible)
            col.markdown(f"**{len(names)} {field}**")
            col.text(" · ".join(names) or "None")
        allowed = levels.included(changes["decisions"], level)
        st.caption("Decision controls · " + (" · ".join(
            label for k, label in levels.DECISION_LABELS.items() if k in allowed) or "None"))


def _after_save(key):
    st.session_state.pop("preset-settings-base", None)
    st.session_state["preset-settings-next"] = key
    st.session_state["preset-settings-notice"] = True
    st.rerun()


def settings(actor):
    st.subheader("Tool presets")
    if actor.get("role") != "admin" or actor.get("disabled") or actor.get("mcp_session") or config.is_worker():
        st.info("Manage shared presets as an administrator on a Studio peer or coordinator.")
        return
    try:
        doc = presets.read()
    except (OSError, ValueError, RecursionError):
        st.error("Could not read the shared preset settings. Check the settings file before saving.")
        return
    if "preset-settings-edit" not in st.session_state:
        st.session_state.pop("preset-settings-base", None)
    latest = doc
    doc = st.session_state.setdefault("preset-settings-base", latest)
    stale = presets.revision(doc) != presets.revision(latest)
    if stale:
        st.warning("An administrator changed the presets. Your edits are still shown. Reload to discard them and see the new version.")
        if st.button("Reload shared presets"):
            st.session_state.pop("preset-settings-base", None)
            st.rerun()
    if st.session_state.pop("preset-settings-notice", False):
        st.success("Saved. Other computers receive changes on their next connection. Open pages update on the next interaction.")
    names = presets.choices(doc, include_hidden=True)
    visible = presets.choices(doc)
    tiles, nodes, defaults = _inventory()
    entries = defaults | doc["overrides"]
    labels = {k: name + (" · hidden" if k not in visible else " · default" if k == doc["default"]
                         else " · assigned" if entries[k].get("assigned_only") else "")
              for k, name in names.items() if k != "all"}
    labels["new"] = "＋ New preset"
    if next_key := st.session_state.pop("preset-settings-next", None):
        st.session_state["preset-settings-edit"] = next_key
    if st.session_state.get("preset-settings-edit") not in labels:
        st.session_state["preset-settings-edit"] = next(iter(labels))
    key = st.session_state["preset-settings-edit"]
    source = key
    picker = st.empty()
    sources = {"empty": "Empty selection", **{k: names[k] for k in entries}}
    if key == "new":
        source = st.session_state.get("preset-settings-source", "empty")
        if source not in sources:
            source = st.session_state["preset-settings-source"] = "empty"
    revision = presets.revision(doc)
    prefix = f"preset-edit-views-{key}-{source}-{revision}-{st.session_state.get('preset-discard', 0)}"
    entry = entries.get(source, {"name": "", "tiles": [], "nodes": [], "enabled": True})
    name_col, audience_col, default_col = st.columns([2, 1.5, 1], vertical_alignment="bottom")
    name = name_col.text_input("Preset name", value=entry["name"] if key != "new" else "",
                               max_chars=48, key=prefix + "-name").strip()
    audiences = ["Public", "Assignment only", "Hidden"]
    initial = "Assignment only" if key == "new" else (
        "Hidden" if not entry["enabled"] else "Assignment only" if entry.get("assigned_only") else "Public")
    audience = audience_col.selectbox("Visibility", audiences, index=audiences.index(initial),
                                      help="Public presets are included in unrestricted menus. Assignment only requires "
                                           "an explicit student assignment. Hidden removes this preset from all menus.",
                                      key=prefix + "-audience")
    enabled = audience != "Hidden"
    private = audience == "Assignment only" or (not enabled and entry.get("assigned_only", False))
    default = default_col.toggle("Studio default", value=doc["default"] == key, disabled=not enabled or private,
                                 key=prefix + "-default")
    if doc["default"] == key and (not default or audience != "Public"):
        st.info("All tools will become the starting preset for accounts using the Studio default.")
    if private and enabled:
        st.caption("Assign this preset in People & permissions after saving.")
    summary = st.empty()
    minimums = presets.minimums(entry)
    cats = tool_links.categories(tiles, nodes, doc.get("categories", {}))
    tools_tab, nodes_tab, controls_tab = st.tabs(["Tool tiles", "Pipeline nodes", "Decision controls"],
                                                key=prefix + "-tabs", on_change="rerun")
    with tools_tab:
        st.caption("Compact includes the tile and its nodes in both views. Select Full alone for the expanded menu.")
        tile_options = {k: (t["display_title"], cats["tile:" + k]) for k, t in tiles.items()}
        related = {k: "Nodes · " + " · ".join(nodes[op]["label"] for op in t["node_ids"])
                   if t["node_ids"] else "Tile only" for k, t in tiles.items()}
        chosen_tiles = checklist("Tool tiles", tile_options, minimums["tiles"], prefix + "-tiles", links=related)
    with nodes_tab:
        st.caption("A selected tile locks the ticks it needs. You can still add a Full node to Compact.")
        required = tool_links.required(tiles, chosen_tiles)
        independent = tool_links.independent(entry, nodes)
        node_options = {k: (n["label"], cats["node:" + k]) for k, n in nodes.items()}
        related = {}
        for op, spec in nodes.items():
            titles = [tiles[k]["display_title"] + (f" ({levels.view_name(chosen_tiles[k])})" if k in chosen_tiles else "")
                      for k in spec["tile_ids"]]
            related[op] = "Tiles · " + " · ".join(titles) if titles else "Standalone node"
        manual = checklist("Pipeline nodes", node_options, independent, prefix + "-nodes",
                           links=related, required=required)
        chosen_nodes, fallbacks = tool_links.merge_nodes(manual, required)
        fallbacks.update({k: v for k, v in entry.get("node_fallbacks", {}).items() if k not in nodes})
    with controls_tab:
        st.caption("If / Else and While also tick Report. Unticking Report removes both in that view.")
        decisions = checklist("Decision controls", {k: (v, "") for k, v in levels.DECISION_LABELS.items()},
                              minimums["decisions"], prefix + "-decisions", decisions=True)
    changes = {"tiles": chosen_tiles, "nodes": chosen_nodes, "decisions": decisions}
    dirty = (name != ("" if key == "new" else entry["name"]) or audience != initial
             or default != (doc["default"] == key) or chosen_tiles != minimums["tiles"]
             or manual != independent or decisions != minimums["decisions"])
    with picker.container():
        left, right, back = st.columns([2, 1.5, 1], vertical_alignment="bottom")
        left.selectbox("Edit preset", list(labels), format_func=labels.get, key="preset-settings-edit",
                       disabled=dirty or stale)
        if key == "new":
            right.selectbox("Start from", list(sources), format_func=sources.get, key="preset-settings-source",
                            disabled=dirty or stale)
        else:
            right.caption("Default for new sessions")
            right.text(names[doc["default"]])
        if back.button("All presets", icon=":material/arrow_back:", width="stretch", disabled=dirty):
            st.session_state.pop("preset-manager-editing", None)
            st.session_state.pop("preset-settings-base", None)
            st.rerun()
    with summary.container(horizontal=True, vertical_alignment="center"):
        for level in levels.VIEWS:
            tile_count = len(levels.included(chosen_tiles, level) & tiles.keys())
            node_count = len(levels.included(chosen_nodes, level) & nodes.keys())
            st.badge(f"{levels.view_name(level)} · {tile_count} tiles · {node_count} nodes",
                     color="green" if level == levels.BASIC else "blue")
        if dirty:
            st.badge("Unsaved changes · Save or discard before switching presets", color="orange")
    _preview(prefix, tiles, nodes, changes)
    if stale:
        return dirty
    if not chosen_nodes or not chosen_tiles:
        st.info("A list with no selections will be empty in this view.")
    elif not all(levels.BASIC in changes[field].values() for field in ("tiles", "nodes")):
        st.info("Compact will have an empty tile or node list. Check the preview before saving.")
    referenced = sum(key in (a["presets"] or []) for a in doc.get("assignments", {}).values())
    if not enabled and referenced:
        st.warning(f"Hiding this preset affects {referenced} explicit assignments. Saved work remains usable.")
    save, undo, reset = st.columns(3)
    try:
        if save.button("Save preset", type="primary", key=prefix + "-save", width="stretch"):
            target = key if key != "new" else "custom-" + uuid.uuid4().hex
            presets.save(actor, revision, target, {"name": name, "enabled": enabled,
                         "tiles": list(chosen_tiles), "nodes": list(chosen_nodes), "levels": changes,
                         **({"node_fallbacks": fallbacks} if fallbacks else {}),
                         **({"assigned_only": True} if private else {})},
                         make_default=enabled and not private and default)
            _after_save(target)
        if undo.button("Discard edits", key=prefix + "-discard", width="stretch"):
            st.session_state["preset-discard"] = st.session_state.get("preset-discard", 0) + 1
            st.rerun()
        if key in doc["overrides"]:
            builtin = key in defaults
            with reset.popover("Restore built-in" if builtin else "Delete preset", width="stretch"):
                st.write("Remove this preset’s saved changes?" if builtin else "Delete this preset for everyone?")
                if referenced:
                    st.caption(f"Explicit assignments affected · {referenced}")
                if st.button("Confirm", key=prefix + "-confirm"):
                    presets.save(actor, revision, key, None, make_default=builtin and doc["default"] == key)
                    _after_save(key if builtin else "new")
    except (ValueError, PermissionError) as exc:
        st.error(str(exc))
    except OSError:
        st.error("Could not write tool presets. Check storage and try again.")
    return dirty


def category_settings(actor):
    st.subheader("Categories & links")
    if actor.get("role") != "admin" or actor.get("disabled") or actor.get("mcp_session") or config.is_worker():
        st.info("Manage categories as an administrator on a Studio peer or coordinator.")
        return
    try:
        doc = presets.read()
    except (OSError, ValueError, RecursionError):
        st.error("Could not read the shared categories. Check preset settings before editing.")
        return
    if notice := st.session_state.pop("category-notice", None):
        st.success(notice)
    revision = presets.revision(doc)
    if ("category-destination" in st.session_state and "category-base" in st.session_state
            and st.session_state["category-base"] != revision):
        st.warning("The shared settings changed. Reload before editing categories.")
        if st.button("Reload categories"):
            st.session_state.pop("category-destination", None)
            st.session_state["category-base"] = revision
            st.rerun()
        return
    st.session_state["category-base"] = revision
    tiles, nodes, _ = _inventory()
    groups = list(tool_links.category_rows(tiles, nodes, doc.get("categories", {})))
    choices = {n["category"] for n in nodes.values()} | {t["tags"]["functions"][0] for t in tiles.values()}
    choices.update(g["category"] for g in groups)
    choices = sorted({c.casefold(): c for c in sorted(choices, reverse=True)}.values(), key=str.casefold)
    st.caption("Each row moves together across all presets and computers. Search by tile, node or category. "
               "Moving an item keeps the same presets, views and pipeline steps.")
    rows = []
    for group in groups:
        names = [tiles[k]["display_title"] for k in group["tiles"]]
        operations = [nodes[k]["label"] for k in group["nodes"]]
        title = " · ".join(names or operations)
        detail = ("Nodes · " + " · ".join(operations) if operations else "Tile only") if names else "Standalone node"
        rows.append([group["id"], title, group["category"], 1, detail])
    selection = category_selection(rows, "category-move-" + revision)
    chosen = [group for group in groups if group["id"] in selection]
    members = [key for group in chosen for key in group["members"]]
    if chosen:
        count = sum(len(group["tiles"]) for group in chosen)
        node_count = len(members) - count
        st.caption(f"Selected {count} {'tile' if count == 1 else 'tiles'} and "
                   f"{node_count} {'node' if node_count == 1 else 'nodes'}, including selections outside the filter.")
    left, middle, right = st.columns([2, 1, 1], vertical_alignment="bottom")
    destination = left.selectbox("Move to category", choices, index=None, accept_new_options=True,
                                 placeholder="Choose or type a new category", key="category-destination")
    move = middle.button("Move selected", type="primary", width="stretch", disabled=not members or not destination)
    restore = right.button("Restore categories", width="stretch", disabled=not any(g["custom"] for g in chosen),
                           help="Use the original category for the ticked groups.")
    if chosen:
        with st.expander("Review linked items before moving"):
            st.dataframe([{"Item": title, "Linked items": detail, "Current category": category,
                           "Move to": destination or "Choose a category", "Original": group["default"]}
                          for group, (_, title, category, _, detail) in zip(groups, rows)
                          if group["id"] in selection], hide_index=True, width="stretch")
    if move or restore:
        try:
            anchors = [key for group in chosen for key in group["anchors"]]
            presets.save_categories(actor, revision, anchors, destination.strip() if move else None)
        except (ValueError, PermissionError) as exc:
            st.error(str(exc))
        except OSError:
            st.error("Could not save categories. Check storage and try again.")
        else:
            st.session_state.pop("category-base", None)
            st.session_state["category-notice"] = "Categories updated. Connected computers update on their next sync."
            st.rerun()


def result_guide(status, failure=None, *, remote=False):
    """Keep diagnostics available without pushing the saved outputs off screen."""
    state = str(status or "").casefold()
    if failure or state in {"failed", "error", "interrupted", "aborted", "lost", "timed_out"}:
        hint = "Review the recorded error and saved files." if remote else "Open Logs for the recorded output."
        st.error(f"This run reported a problem. {hint}")
        if failure:
            with st.expander("Technical details"):
                st.code(str(failure), language="text", wrap_lines=True)
    elif state in {"cancelled", "canceled", "partial", "mixed"}:
        st.warning("Some outputs may be incomplete. Check which items finished before using these results.")
    elif state in {"running", "preparing", "starting", "staging"}:
        st.caption("Work is in progress. Refresh to see the latest saved outputs.")
    elif state in {"queued", "pending", "waiting", "waiting_for_workstation"}:
        st.caption("Waiting for resources. You can leave this page and return from My results.")
    elif state in {"completed", "succeeded"} and current_level() == levels.BASIC:
        st.caption("Review the saved results and any warnings before drawing conclusions.")


def _student_checklist(options, private, selection, prefix):
    """Individual changes switch the student from a public menu to an explicit list."""
    public = [k for k in options if k not in private]
    all_key = prefix + "-all"
    widgets = {k: prefix + "-item-" + k for k in options}
    state = st.session_state
    state.setdefault(all_key, selection is None)
    for k, widget in widgets.items():
        state.setdefault(widget, k in (public if selection is None else selection))

    def set_public():
        if state[all_key]:
            for k, widget in widgets.items():
                state[widget] = k in public

    def customize():
        state[all_key] = False

    def clear():
        customize()
        for widget in widgets.values():
            state[widget] = False

    with st.container(border=True):
        menu, reset = st.columns([4, 1], vertical_alignment="center")
        all_presets = menu.checkbox("Include all current and future public presets", key=all_key, on_change=set_public)
        reset.button("Clear all", key=prefix + "-clear", on_click=clear, width="stretch")
        st.caption("Tick individual presets to customise this student’s menu. This turns off automatic additions.")
        columns = st.columns(2)
        assigned = []
        for i, (k, name) in enumerate(options.items()):
            # Custom names are plain text, even when they contain Markdown.
            label = re.sub(r"([\\`*_{}\[\]()<>#!|~:$])", r"\\\1", name)
            if columns[i % 2].checkbox(label, key=widgets[k], on_change=customize):
                assigned.append(k)
    return (None if all_presets else assigned), assigned


def _student_tools(doc, selected, saved, prefix):
    """Resolve the same assigned presets as the student's menus, without touching an account."""
    inventory = _inventory()
    tiles, nodes, _ = inventory
    actor = {"id": "preview", "role": "user"}
    assignment = {"presets": selected, "start": None, "overrides": {}, "level": levels.BASIC}
    preview = dict(doc, assignments={actor["id"]: assignment})
    compact, full = [levels.view(preview, "all", level, actor, inventory) for level in levels.VIEWS]
    initial = saved if saved is not None else compact
    categories = tool_links.categories(tiles, nodes, doc.get("categories", {}))
    linked = {op for k in full["tiles"] for op in tiles[k]["node_ids"]}
    tile_options = {k: (tiles[k]["display_title"], categories["tile:" + k],
                        " · ".join(nodes[op]["label"] for op in tiles[k]["node_ids"])) for k in full["tiles"]}
    node_options = {k: (nodes[k]["label"], categories["node:" + k], "")
                    for k in full["nodes"] if k not in linked}
    scope = prefix + "-" + hashlib.sha256(repr(selected).encode()).hexdigest()[:12]
    st.caption("Start with Compact. Tick tools to add or remove them in both views. "
               "Each tile includes the pipeline nodes listed below it.")
    first, second = st.tabs(["Tool tiles", "Other pipeline nodes"])
    with first:
        chosen_tiles = student_selection("Student tiles", tile_options, set(initial["tiles"]), scope+"-tiles")
    with second:
        chosen_nodes = student_selection("Student nodes", node_options, set(initial["nodes"]), scope+"-nodes")
    choices = {"tiles": sorted(chosen_tiles | (set(initial["tiles"]) - tiles.keys())),
               "nodes": sorted(chosen_nodes | (set(initial["nodes"]) - nodes.keys()))}
    assignment["tools"] = choices
    menu = levels.view(preview, "all", levels.BASIC, actor, inventory)
    st.markdown(f"**{len(menu['tiles'])} tool tiles · {len(menu['nodes'])} pipeline nodes**")
    if not menu["tiles"] and not menu["nodes"]:
        st.warning("No tools will be shown. Existing work stays available.")
    return choices


def _menu_values(assignment):
    # Older saved levels and arbitrary selection order have the same menu in the editor.
    normalized = dict(assignment, level=levels.starting_view(assignment["level"]),
                      overrides={key: levels.starting_view(value) for key, value in assignment["overrides"].items()})
    if assignment["presets"] is not None:
        normalized["presets"] = sorted(assignment["presets"])
    if "tools" in assignment:
        normalized["tools"] = {key: sorted(ids) for key, ids in assignment["tools"].items()}
    return normalized


def account_settings(actor, users, *, person_id=None, edit_key=""):
    """Administrator-only assignment of menus, separate from project and compute access."""
    if actor.get("role") != "admin" or actor.get("disabled") or actor.get("mcp_session") or config.is_worker():
        return
    st.subheader("Student tools")
    students = {str(user["id"]): user for user in users if user["role"] == "user"}
    if not students:
        st.caption("Create a student account to assign presets.")
        return
    st.caption("Choose the presets this account can browse. Students can switch between Compact and Full "
               "inside those presets. These choices do not change project or compute permissions.")
    try:
        doc = presets.read()
    except (OSError, ValueError, RecursionError):
        st.error("Could not load the preset assignments. Check the settings file before saving.")
        return
    if notice := st.session_state.pop("assignment-notice", None):
        st.success(notice)
    revision = presets.revision(doc)
    if "assignment-user" not in st.session_state or "assignment-revision" not in st.session_state:
        st.session_state["assignment-revision"] = revision
    if st.session_state.get("assignment-revision") != revision:
        st.warning("The preset settings changed. Reload assignments before editing.")
        if st.button("Reload assignments"):
            st.session_state["assignment-revision"] = revision
            st.rerun()
        return
    labels = {uid: f"{user['display_name']} · {user['username']}" + (" · disabled" if user.get("disabled") else "")
              for uid, user in students.items()}
    if person_id is None:
        user_col, copy_col = st.columns(2)
        if st.session_state.get("assignment-user") not in students:
            st.session_state["assignment-user"] = next(iter(students))
        uid = user_col.selectbox("Student account", list(students), format_func=labels.get, key="assignment-user")
    else:
        if person_id not in students or students[person_id].get("disabled"):
            return False
        uid, copy_col = person_id, st
    sources = {"": "Keep current settings", **{k: v for k, v in labels.items() if k != uid}}
    source = copy_col.selectbox("Copy settings from", list(sources), format_func=sources.get,
                                key=f"assignment-copy-{uid}-{revision}{edit_key}", disabled=len(students) == 1)
    old = presets.assignment_for(doc, students[source or uid])
    prefix = f"assignment-{uid}-{source}-{revision}{edit_key}"
    names = presets.choices(doc, include_hidden=True)
    visible = presets.choices(doc)
    private = {k for k, entry in doc["overrides"].items() if entry.get("assigned_only")}
    options = {k: v + (" · hidden" if k not in visible else " · assignment only" if k in private else "")
               for k, v in names.items() if k != "all"}
    selected, assigned = _student_checklist(options, private, old["presets"], prefix)
    start_choices = {"": "Studio default", "all": presets.ALL, **{k: options[k] for k in assigned}}
    start_col, level_col = st.columns(2)
    start_key = prefix + "-start"
    if st.session_state.get(start_key) not in start_choices:
        st.session_state[start_key] = old["start"] if old["start"] in start_choices else ""
    start = start_col.selectbox("Starting preset", list(start_choices), key=start_key, format_func=start_choices.get)
    level = level_col.radio("Starting view", levels.VIEWS, format_func=levels.view_name,
                            index=levels.VIEWS.index(levels.starting_view(old["level"])),
                            horizontal=True, key=prefix + "-level")
    overrides = {}
    if assigned:
        with st.expander("Starting views by preset"):
            values = ("Use account view", *levels.VIEWS)
            for key in assigned:
                label, control = st.columns([1, 2], vertical_alignment="center")
                label.text(options[key])
                previous = levels.starting_view(old["overrides"][key]) if key in old["overrides"] else values[0]
                chosen = control.radio(options[key], values, index=values.index(previous),
                                       format_func=lambda value: value if value == values[0] else levels.view_name(value),
                                       key=prefix + "-override-" + key, horizontal=True, label_visibility="collapsed")
                if chosen in levels.VIEWS:
                    overrides[key] = chosen
    assignment = {"level": level, "overrides": overrides, "presets": selected, "start": start or None}
    if st.toggle("Customize tools for this student", value="tools" in old, key=prefix+"-personal",
                 help="Turn this off and save to return to the shared presets. Existing pipelines stay usable."):
        assignment["tools"] = _student_tools(doc, selected, old.get("tools"), prefix)
    shown = [k for k in assigned if k in visible]
    if not shown:
        st.warning("This account will have no visible tool tiles or new nodes. Existing work stays available.")
    else:
        count = f"{len(shown)} visible preset" + ("" if len(shown) == 1 else "s")
        st.caption(f"{count} · All tools combines only the visible presets.")
    if person_id is not None:
        preview = dict(doc, assignments={uid: assignment})
        choices = presets.choices_for(preview, students[uid])
        first = start or doc["default"]
        if first not in choices:
            first = "all"
        mode = overrides.get(first, level)
        menu = levels.view(preview, first, mode, students[uid], _inventory())
        st.text(f"Starting menu · {choices[first]} · {levels.view_name(mode)} · "
                f"{len(menu['tiles'])} tiles · {len(menu['nodes'])} nodes")
        st.caption("Menu choices apply to browsing and adding new nodes. Existing pipelines remain usable.")
    if st.button("Save student presets", type="primary", key=prefix + "-save"):
        try:
            updated = presets.assign(actor, revision, uid, assignment)
        except (ValueError, PermissionError) as exc:
            st.error(str(exc))
        except (OSError, sqlite3.Error):
            st.error("Could not save this account’s presets. Check account storage and try again.")
        else:
            st.session_state["assignment-revision"] = presets.revision(updated)
            st.session_state["assignment-notice"] = "Updated presets for " + students[uid]["username"] + "."
            st.rerun()
    return _menu_values(assignment) != _menu_values(presets.assignment_for(doc, students[uid]))
