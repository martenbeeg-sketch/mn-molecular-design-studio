"""Tools browser. Only the authenticated menu is projected into the component."""
from __future__ import annotations

from hashlib import sha256
from pathlib import Path

import streamlit as st

from mn_molecular_design_studio import workspace_controls as controls_ui

from . import tool_levels, tool_presets_ui
from .design_capabilities import ANALYSIS_TASKS
from .navigation import open_workflow_tool
from .quality_tools import TOOLS as QUALITY_TOOLS
from .tool_catalog_history import tool_discovery_category


# Short descriptions shared with the capability matrix replace the generic
# batch-processing description for many analysis tools.
_PURPOSE = {kind: text for group in ANALYSIS_TASKS.values() for kind, text in group.items()}
_PURPOSE.update({
    "docked_pose_assess": "Evaluate a collection of docked ligand poses.",
    "tile_complex_prepare": "Check and repair a protein or complex before simulation.",
    "tile_prepare_library": "Prepare a searchable compound library and fingerprints.",
    "tile_affinity_nesso": "Estimate protein–ligand affinity for a compound set.",
    "rosetta_fastrelax": "Relax and score a saved ligand pose with Rosetta.",
    "tile_bioemu2": "Sample protein conformations or propagate a saved complex.",
    "tile_bioemu2_cuda": "Sample protein conformations or propagate a complex on CUDA.",
    "af2": "Predict a structure from templates and optional partner sequences.",
})


def _family(row):
    """Offer broad tasks without replacing the assigned category or preset."""
    workflow = row.get("workflow") or ""
    if workflow.startswith(("design.", "sequence.")):
        return "Design"
    if workflow.startswith("refolding.") or row["group_id"]:
        return "Prediction"
    if workflow.startswith(("ligand.generation.", "library.")):
        return "Ligands"
    if "Binding-site Detection" in row["tags"]["functions"]:
        return "Sites"
    if workflow.startswith(("ligand.docking.", "ligand.affinity.")):
        return "Docking"
    if workflow.startswith(("simulation.", "ligand.md.", "ligand.complex.")):
        return "Dynamics"
    return "Analysis"


def catalog_item(row, highlight_days=30):
    tags = row["tags"]
    description = row["description"]
    summary = next((_PURPOSE[k] for k in row["node_ids"] if k in _PURPOSE), description)
    if not summary.endswith((".", "!", "?")):
        summary += "."
    if (row.get("workflow") or "").removeprefix("analysis.") in QUALITY_TOOLS:
        description = summary + " Runs as a batch with a separate status for each item."
    keywords = list(row["workflow_ids"])
    keywords.extend(member["description"] for member in row["workflow_rows"]
                    if member["description"] != row["description"])
    name = row["display_title"].lower().replace(" ", "")
    for number in ("2", "3"):
        if "alphafold" + number in name:
            keywords.append("AF" + number)
    if "Ligand" in tags["modalities"]:
        keywords.append("small molecules")
    if "Binding-site Detection" in tags["functions"]:
        keywords.append("binding sites")
    return {
        "id": row["key"], "title": row["display_title"], "family": _family(row),
        "category": row["category"], "summary": summary, "description": description,
        "inputs": tags["input_types"], "functions": tags["functions"], "modalities": tags["modalities"],
        "nodes": row["node_labels"], "references": row["references"],
        "version": row.get("engine_version"), "optimized": bool(row.get("engine_optimized")),
        "modes": list(row.get("modes", {})),
        "update": tool_discovery_category(row, highlight_days),
        "keywords": keywords,
    }


def setup_item(state, rows):
    """Match the active setup against visible tiles, including grouped and shared routes."""
    workflow = state.get("selected_workflow")
    group = state.get("selected_workflow_group")
    engine = state.get("selected_workflow_engine")
    for row in rows:
        if row["group_id"] != group:
            continue
        for mode in row["registered_modes"]:
            if (mode["workflow"], mode.get("engine_profile")) == (workflow, engine):
                return catalog_item(row)
    return None


def open_tile(state, rows, key):
    """Resolve the click against this user's current view, never a browser-supplied workflow."""
    row = next((item for item in rows if item["key"] == key), None)
    if row is None:
        return False
    open_workflow_tool(state, row.get("workflow"))
    if context := state.get("tools-project"):
        state["tool-project-default"] = context
    if row["group_id"]:
        state.pop("selected_workflow", None)
        state["selected_workflow_group"] = row["group_id"]
    elif row.get("optimized_engine"):
        state["selected_workflow_engine"] = row["optimized_engine"]
    return True


def _browser(**kwargs):
    component = st.components.v2.component(
        "studio_tool_browser",
        html='<section class="browser" aria-label="Tool catalog"></section>',
        css=Path(__file__).with_suffix(".css").read_text(encoding="utf-8"),
        js=Path(__file__).with_suffix(".js").read_text(encoding="utf-8"),
    )
    return component(**kwargs)


def _return_view(action, items):
    """Keep only search controls that exist in the current menu."""
    source = action.get("view")
    if not isinstance(source, dict):
        return {}
    query, family, limit = (source.get(key) for key in ("query", "family", "limit"))
    filters = {}
    for key in ("inputs", "modalities", "functions", "category", "update"):
        values = source.get(key)
        if isinstance(values, list):
            allowed = {v for item in items for v in (
                item[key] if isinstance(item[key], list) else [item[key]]) if v}
            filters[key] = sorted({v for v in values if isinstance(v, str) and v in allowed})
    return {
        "query": query[:180] if isinstance(query, str) else "",
        "family": family if any(item["family"] == family for item in items) else "",
        "limit": min(limit, len(items)) if isinstance(limit, int) and limit > 0 else 0,
        "anchor": None if action.get("compare") else action.get("id"),
        "filters": filters,
    }


def render_catalog(*, highlight_days):
    heading, picker, level = st.container(key="tools-directory-controls").columns(
        [1.25, 1.1, .85], vertical_alignment="center",
    )
    controls_ui.title(heading, "Tools")
    with picker:
        preset = tool_presets_ui.selector(level_column=level)
    rows, _ = tool_presets_ui.tile_rows(preset)
    key = tool_presets_ui.filter_key("browser")
    actor = st.session_state.get("_molecular_database_user") or {}
    scope = (actor.get("id"), key, tuple(row["key"] for row in rows))
    if st.session_state.get("tools-return", {}).get("scope") != scope:
        st.session_state.pop("tools-return", None)
        st.session_state.pop("tools-compare", None)
    if not rows:
        st.info("This view has no tools. Choose another preset or check Pipelines for available steps.")
        return

    if preset is None and st.session_state.get("tools-compare"):
        if st.button("Back to Tools", icon=":material/arrow_back:", key="tools-compare-back"):
            st.session_state.pop("tools-compare", None)
            st.rerun()
        from .design_capabilities_ui import render_design_tasks
        from .pipeline_graph_ui import open_capability_graph

        render_design_tasks("all-tools-capabilities", open_capability_graph)
        return
    st.session_state.pop("tools-compare", None)
    items = [catalog_item(row, highlight_days) for row in rows]
    restore = st.session_state.pop("tools-return", {}).get("view", {})
    result = _browser(
        data={"items": items, "restore": restore,
              "viewKey": sha256(repr((st.session_state.get("workspace-tab"), scope)).encode()).hexdigest(),
              "compact": bool(preset and preset["level"] == tool_levels.BASIC),
              "compare": preset is None, "days": highlight_days},
        key=key, on_action_change=lambda: None,
    )
    action = result.get("action")
    if not isinstance(action, dict):
        return
    if action.get("compare") and preset is None:
        st.session_state["tools-compare"] = True
    elif not open_tile(st.session_state, rows, action.get("id")):
        st.warning("This tool is no longer in the selected view. Choose another tool or preset.")
        return
    st.session_state["tools-return"] = {"scope": scope, "view": _return_view(action, items)}
    st.rerun()
