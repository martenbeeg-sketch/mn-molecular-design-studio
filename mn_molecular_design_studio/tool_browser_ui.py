"""Tools browser. Only the authenticated menu is projected into the component."""
from __future__ import annotations

from pathlib import Path

import streamlit as st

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


def catalog_item(row, highlight_days):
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


def open_tile(state, rows, key):
    """Resolve the click against this user's current view, never a browser-supplied workflow."""
    row = next((item for item in rows if item["key"] == key), None)
    if row is None:
        return False
    open_workflow_tool(state, row.get("workflow"))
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


def render_catalog(*, highlight_days):
    heading, picker, level = st.columns([1.25, 1.1, .85], vertical_alignment="center")
    heading.title("Tools")
    with picker:
        preset = tool_presets_ui.selector(level_column=level)
    rows, _ = tool_presets_ui.tile_rows(preset)
    if not rows:
        st.info("This view has no tools. Choose another preset or check Pipelines for available steps.")
        return

    if preset is None and st.session_state.get("tools-compare"):
        if st.button("Back to tools", icon=":material/arrow_back:", key="tools-compare-back"):
            st.session_state.pop("tools-compare", None)
            st.rerun()
        from .design_capabilities_ui import render_design_tasks
        from .pipeline_graph_ui import open_capability_graph

        render_design_tasks("all-tools-capabilities", open_capability_graph)
        return
    st.session_state.pop("tools-compare", None)
    result = _browser(
        data={"items": [catalog_item(row, highlight_days) for row in rows],
              "compact": bool(preset and preset["level"] == tool_levels.BASIC),
              "compare": preset is None, "days": highlight_days},
        key=tool_presets_ui.filter_key("browser"), on_action_change=lambda: None,
    )
    action = result.get("action")
    if not isinstance(action, dict):
        return
    if action.get("compare") and preset is None:
        st.session_state["tools-compare"] = True
        st.rerun()
    if open_tile(st.session_state, rows, action.get("id")):
        st.rerun()
    st.warning("This tool is no longer in the selected view. Choose another tool or preset.")
