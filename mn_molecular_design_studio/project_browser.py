"""Present only authorized project summaries and resolve clicks on the server."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import re

import streamlit as st

from mn_molecular_design_studio.results_calendar_ui import _submission_time
from mn_molecular_design_studio.run_listing_ui import status_group


def job_state(job):
    state = str(job.get("status") or "").casefold().replace(" ", "_")
    group = status_group(state)
    if group != "Active":
        return group
    if state in {"paused", "holding"}:
        return "Paused"
    if state in {"cancelling", "cancel_requested"}:
        return "Cancelling"
    if state in {"submitted", "queued", "pending", "scheduled", "waiting", "waiting_for_workstation"}:
        return "Waiting"
    return "Running"


def run_state(run):
    # The shared run grouping calls every non-terminal state "running".
    if run["status"] != "running":
        return run["status"].capitalize()
    states = {job_state(job) for job in run["jobs"]}
    return next((state for state in ("Running", "Cancelling", "Waiting", "Paused", "Other", "Needs attention")
                 if state in states), "Other")


def card(item):
    project, activity = item["project"], item["activity"]
    counts = Counter(map(job_state, activity["jobs"]))
    color = str(project.get("color") or "")
    updated = _submission_time(activity["updated_at"])
    return {
        "name": project["name"], "aliases": project.get("name_aliases") or [],
        "description": str(project.get("description") or "").strip(),
        "color": color if re.fullmatch(r"#[\da-fA-F]{6}", color) else "",
        "archived": bool(project.get("archived_at")),
        "runs": len(activity["logical_runs"]), "jobs": len(activity["jobs"]),
        "counts": dict(counts), "updated": updated.isoformat() if updated else "",
    }


def _browser(**kwargs):
    return st.components.v2.component(
        "studio_project_browser", html='<section class="projects" aria-label="Project directory"></section>',
        css=Path(__file__).with_suffix(".css").read_text(encoding="utf-8"),
        js=Path(__file__).with_suffix(".js").read_text(encoding="utf-8"),
    )(**kwargs)


def _view(value):
    view = value if isinstance(value, dict) else {}
    return {
        "query": view["query"][:180] if isinstance(view.get("query"), str) else "",
        "filter": view.get("filter") if view.get("filter") in (
            "current", "active", "attention", "paused", "empty", "archived", "all") else "current",
        "order": view.get("order") if view.get("order") in ("recent", "name", "runs") else "recent",
        "page": max(0, view["page"]) if type(view.get("page")) is int else 0,
    }


def render(items, viewer):
    """Client-side sorting and search keep their original, access-scoped indices."""
    ids = list(items)
    scope = sha256(repr((viewer, ids)).encode()).hexdigest()[:24]
    result = _browser(key="projects-browser", on_action_change=lambda: None,
                      data={"scope": scope, "cards": [card(item) for item in items.values()],
                            "restore": _view(st.session_state.get("projects-browser-view"))})
    action = result.get("action")
    if not isinstance(action, dict) or action.get("scope") != scope:
        return None
    index = action.get("index")
    if type(index) is not int or not 0 <= index < len(ids) or action.get("kind") != "open":
        return None
    st.session_state["projects-browser-view"] = _view(action.get("view"))
    return ids[index]
