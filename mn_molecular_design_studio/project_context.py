"""Session-local working project. Browsing filters never grant access to data."""
from __future__ import annotations

from collections import Counter

import streamlit as st

from .project_lifecycle import project_writable

_CURRENT = "workspace-project"
_PICKER = "workspace-project-choice"


def request(state, project_id):
    """Defer until before widgets are drawn, then recheck the user's project list."""
    state["workspace-project-request"] = project_id or ""


def _choose():
    state = st.session_state
    pid = state[_PICKER]
    request(state, pid)
    for key in ("project-origin", "tools-project", "tool-project-default", "workspace-return"):
        state.pop(key, None)
    if state.get("page") == "Projects":
        if pid:
            state["projects-detail"] = pid
        else:
            state.pop("projects-detail", None)
    if state.get("page") == "Pipelines":
        from .navigation import _clear_pipeline_link
        _clear_pipeline_link(state, st.query_params)
        state.pop("visual-pipeline-shared-template-open", None)
    if state.get("page") == "Job details":
        state["page"] = "My runs"


def current(state):
    return state.get(_CURRENT, "")


def resolve(state, viewer, projects):
    available = {p["id"] for p in projects if project_writable(p)}
    fresh = state.get("workspace-viewer") != viewer
    previous = current(state)
    if fresh:
        if state.get("workspace-viewer") is not None:
            for key in ("project-pending-selection", "project-origin", "tools-project", "tool-project-default",
                        "datasets-page-selection", "data-browser-page-selection", "data-browser-selection-dialog"):
                state.pop(key, None)
        state["workspace-viewer"] = viewer
        state.pop("workspace-return", None)
        state.pop("workspace-project-request", None)
        previous = next(iter(available)) if len(available) == 1 else ""
        linked = state.get("project-pending-selection", {}).get("visual-pipeline-project-id")
        if linked in available and state.get("page") == "Pipelines":
            previous = linked
    requested = state.pop("workspace-project-request", previous)
    if requested and requested not in available:
        requested = ""
        for key in ("workspace-return", "tools-project", "tool-project-default"):
            state.pop(key, None)
    if fresh or requested != previous:
        state[_CURRENT] = requested
        state["workspace-auto-project"] = bool(fresh and requested)
        state["workspace-applied"] = {}
        if not fresh:
            state.pop("projects-inventory", None)
            stack = state.get("workspace-return") or []
            if stack:
                for _, _, source in stack:
                    state["workspace-applied"][source] = True
            else:
                for key in ("data-browser-selection-dialog", "datasets-page-selection", "data-browser-page-selection"):
                    state.pop(key, None)
    return requested


def render(user, projects):
    state = st.session_state
    if state.get("workspace-viewer") == user["id"] and "workspace-project-request" not in state:
        focus = state.get("projects-focus")
        pending = state.get("project-pending-selection") or {}
        if focus:
            request(state, focus)
        elif state.get("page") in {"Pipelines", "Workflow setup"} and len(pending) == 1:
            destination = next(iter(pending.values()))
            if destination:
                request(state, destination)
    pid = resolve(state, user["id"], projects)
    rows = [p for p in projects if project_writable(p)]
    names = Counter(p["name"].casefold() for p in rows)
    options = {"": "All projects"}
    for row in rows:
        name = row["name"]
        options[row["id"]] = name if names[name.casefold()] == 1 else f"{name} · {row['id'][:8]}"
    if state.get(_PICKER) != pid:
        state[_PICKER] = pid
    st.selectbox("Current project", list(options), key=_PICKER, format_func=options.get,
                 disabled=not rows, on_change=_choose,
                 help="Sets the starting project for tools, pipelines and browsing. Choose All projects to browse freely.")
    if not rows:
        st.caption("Create a project in Projects or ask your instructor for access.")


def apply_scope(state, page):
    """Set each section once per project change. Keep subsequent local filters and deep links."""
    if page not in {"My runs", "Job details", "Data Browser", "Datasets"} or _CURRENT not in state:
        return
    page = "My runs" if page == "Job details" else page
    applied = state.setdefault("workspace-applied", {})
    if applied.get(page):
        return
    applied[page] = True
    pid = current(state)
    if page == "My runs":
        from .run_listing_ui import clear_selection
        clear_selection()
        clear_selection(cluster=True)
        state.update({"results-project-filter": pid, "cluster-results-project": pid,
                      "results-page": 0, "cluster-results-overview-page": 1,
                      "cluster-results-page": 1, "cluster-results-force-refresh": True})
    elif page == "Datasets":
        from .datasets_ui import _set_filter
        if not any(state.get(key) for key in ("datasets-open-project", "datasets-open-group",
                                              "saved-selection-open", "molecular-import-open")):
            # First login should still show unlinked personal inputs. Explicit
            # switches and project shortcuts narrow the library to that project.
            library = "" if state.get("workspace-auto-project") else pid
            for key in ("datasets-project", "saved-selection-project"):
                _set_filter(key, library)
    elif not any(state.get(key) for key in ("data-browser-open", "molecular-preselect-group",
                                            "open-screening-run", "project-shortlist-request")):
        state.pop("data-browser-pending-destination", None)
        state["workspace-browser-filter"] = pid


def default_project(state, key, options):
    """Keep local overrides until the user switches the working project."""
    if _CURRENT not in state:
        return
    applied = state.setdefault("workspace-applied", {})
    if key not in applied or state.get(key) not in options:
        pid = current(state)
        if pid in options:
            state[key] = pid
        applied[key] = True
