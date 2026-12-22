"""Shared presentation for checked rows, whole datasets and exact result selections."""
import streamlit as st

from . import selection_destinations, tool_presets_ui

_LABELS = {"tool": "Run a tool", "pipeline": "Build a pipeline",
           "analysis": "Analyse", "save": "Save as dataset"}


def menu(preset):
    from .pipeline_graph import NODE_CATALOG

    tiles, _ = tool_presets_ui.tile_rows(preset)
    nodes = NODE_CATALOG if preset is None else NODE_CATALOG.keys() & set(preset["nodes"])
    return selection_destinations.Menu.registered(tiles, nodes)


def summary(source, quantities):
    st.text(source)
    st.caption(quantities)


def destination(routes, key, *, save=False, project=True, analysis_reason="", prefer_analysis=False):
    reasons = routes.unavailable(save=save, project=project, analysis_reason=analysis_reason)
    options = [k for k, message in reasons.items() if not message]
    if routes.hint:
        st.caption(routes.hint)
    choice = None
    if options:
        if key in st.session_state and st.session_state[key] not in options:
            del st.session_state[key]
        default = "analysis" if prefer_analysis and "analysis" in options else options[0]
        choice = st.segmented_control("What would you like to do?", options, default=default,
                                      format_func=_LABELS.get, required=True, key=key)
    missing = {}
    for kind, message in reasons.items():
        if message:
            missing.setdefault(message, []).append(_LABELS[kind])
    if missing:
        with st.expander("Why are some options unavailable?", expanded=not options or not project):
            for reason, labels in missing.items():
                st.caption(" · ".join(labels) + " — " + reason)
    return choice


def exact_versions(records):
    # None explicitly excludes coordinates. Empty string rejects ambiguous versions
    # in the single-file adapters, even when the database has a default structure.
    return {r["id"]: (r["structures"][0]["id"] if len(r["structures"]) == 1
                      else "" if r["structures"] else None) for r in records}


def analysis_notice(action):
    from .quality_tools import WORKFLOWS
    if WORKFLOWS[action]["kind"] == "sequence":
        st.caption("Uses sequences only. No structure files are sent.")
    else:
        st.caption("Uses the selected structure version for each molecule.")
