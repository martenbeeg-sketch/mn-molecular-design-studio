"""Continue work using the active account's tool menu and pipeline builder."""

from __future__ import annotations

from collections import Counter

import streamlit as st

from . import navigation


def tool_picker(preset_selector, launch):
    from .tool_presets_ui import tile_rows

    with st.popover("Start a tool", icon=":material/play_arrow:"):
        picker = st.container()
        rows, _ = tile_rows(preset_selector())
        with picker:
            if not rows:
                st.caption("No tools in this view. Try another preset.")
                return
            titles = {row["key"]: row["display_title"] for row in rows}
            key = st.selectbox("Find a tool", sorted(titles, key=titles.get), index=None,
                               format_func=titles.get, key="project-tile", placeholder="Search by tool name")
            if st.button("Open setup", type="primary", key="project-setup", disabled=key not in titles):
                launch(rows, key)
            st.divider()


def _unsaved(prefix, graph, saved):
    """The builder adds a default execution policy when opening older drafts."""
    from . import candidate_execution, pipeline_graph

    if not saved or st.session_state.get(prefix + "-save-error") or st.session_state.get(prefix + "-draft-conflict"):
        return True
    def normalized(value):
        execution = candidate_execution.policy(value.get("candidate_execution"))
        return pipeline_graph.clean_graph({**value, "candidate_execution": execution})

    try:
        return normalized(graph) != normalized(saved["graph"])
    except (ValueError, KeyError, TypeError, RecursionError):
        return True


def _summary(graph):
    n = len(graph["nodes"])
    return f"{graph['name']} · {n:,} {'step' if n == 1 else 'steps'}"


def pipelines(viewer, pid, *, writable, read_only):
    from . import pipeline_graph, pipeline_graph_ui as builder

    prefix = "visual-pipeline-" + pid
    try:
        definitions = builder._compatible_drafts(pipeline_graph.list_definitions(viewer, pid), prefix)
    except (OSError, ValueError) as exc:
        st.error(f"Could not load your pipelines. {exc}")
        return
    drafts = {item["graph"]["id"]: item for item in definitions}
    current = st.session_state.get(prefix + "-graph") if writable else None
    pending = st.session_state.get("pipeline-pending-draft") or {}
    incoming = writable and pending.get("project_id") == pid

    def go(action, draft=None):
        navigation.open_project_pipelines(st.session_state, pid, st.query_params)
        st.session_state["project-origin"] = (viewer, pid)
        if action == "new":
            builder.start_new_pipeline(prefix)
        elif action == "resume":
            st.session_state[prefix + "-view"] = "editor"
        elif draft:
            builder._open_saved_pipeline(prefix, draft)
            if action == "runs":
                st.session_state[prefix + "-view"] = "runs"
        st.rerun()

    locked = False
    if current:
        changed = _unsaved(prefix, current, drafts.get(current["id"]))
        with st.container(border=True):
            with st.container(horizontal=True, vertical_alignment="center"):
                st.badge("Unsaved changes" if changed else "Open in this tab", color="orange" if changed else "green")
                st.text(_summary(current))
                if not incoming and st.button("Resume editing", key="project-pipeline-resume",
                                              icon=":material/edit:", type="primary"):
                    go("resume")
            if changed:
                st.caption("Save your edits in the builder before switching pipelines.")
                locked = not st.checkbox("Allow replacing these unsaved edits", key="project-replace-" + current["id"])
    if incoming:
        st.info("A pipeline is waiting to open from another workspace.")
        if st.button("Continue with incoming pipeline", key="project-pending-pipeline", disabled=locked):
            go("resume")
        if st.button("Dismiss incoming pipeline", key="project-dismiss-pending"):
            st.session_state.pop("pipeline-pending-draft")
            st.rerun()
        return

    with st.container(horizontal=True, vertical_alignment="center"):
        st.subheader(f"My saved pipelines · {len(drafts):,}", anchor=False)
        if writable and st.button("New pipeline", key="project-pipeline-new", icon=":material/add:", disabled=locked):
            go("new")
        if not read_only and st.button("Pipeline library", icon=":material/account_tree:",
                                       key="project-pipeline-library", disabled=locked):
            go("library")
    if not drafts:
        st.caption("No saved pipelines for this project on this workstation." +
                   (" The library also has templates." if writable else ""))
        return
    st.caption("Saved drafts and versions are local to this workstation. Open Runs to find executions on other workstations.")
    query = st.text_input("Search pipelines", placeholder="Search by pipeline name, tool or step",
                          key="project-pipeline-query-" + pid, label_visibility="collapsed", persist_state="session")
    matches = {k: d for k, d in drafts.items() if builder._matches_draft(d["graph"], query)}
    if not matches:
        st.info("No matching pipelines. Clear the search to see them all.")
        return
    key = "project-pipeline-selected-" + pid
    if st.session_state.get(key) not in matches:
        st.session_state[key] = next(iter(matches))

    names = {k: _summary(d["graph"]) + " · " + d["saved_at"][:16].replace("T", " ") + " UTC"
             for k, d in matches.items()}
    duplicates = Counter(names.values())

    def label(k):
        return names[k] + (" · " + k[:8] if duplicates[names[k]] > 1 else "")

    with st.container(border=True):
        choice = st.selectbox("Saved pipeline", list(matches), key=key, persist_state="session", format_func=label)
        draft = matches[choice]
        graph = draft["graph"]
        labels = [node["data"].get("label") or node["data"]["kind"] for node in graph["nodes"]]
        count = draft["versions"]
        st.caption(f"{count:,} saved {'version' if count == 1 else 'versions'} · " +
                   (" · ".join(labels[:6]) + (f" · +{len(labels)-6} more" if len(labels) > 6 else "") or "Empty canvas"))
        if writable:
            # A changed or removed draft must not redirect an in-flight click.
            revision = draft["revision"]
            with st.container(horizontal=True):
                if st.button("Open in builder", icon=":material/edit:", key="project-pipeline-open-" + revision, disabled=locked,
                             type="secondary" if current else "primary"):
                    go("edit", draft)
                if st.button("View pipeline runs", icon=":material/history:", key="project-pipeline-runs-" + revision, disabled=locked):
                    go("runs", draft)
