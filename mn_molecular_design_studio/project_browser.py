"""Present only authorized project summaries and resolve clicks on the server."""

from collections import Counter
from datetime import timezone
from hashlib import sha256
from heapq import nlargest
from pathlib import Path
import re

import streamlit as st

from mn_molecular_design_studio import logical_runs
from mn_molecular_design_studio.cluster.ui import display_tool_label
from mn_molecular_design_studio.project_lifecycle import project_writable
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


RECENT_LIMIT = 4


def _last_update(row):
    return (_submission_time(row.get("updated_at")) or _submission_time(row.get("completed_at"))
            or _submission_time(row.get("created_at")))


def time_key(value):
    date = _submission_time(value)
    return date.astimezone(timezone.utc).isoformat() if date else ""


def job_time(job):
    date = _last_update(job)
    return date.astimezone(timezone.utc).isoformat() if date else ""


def order_runs(activity):
    """Apply the same actual update time to Runs, History and Recent activity."""
    for run in activity["logical_runs"]:
        run["updated_at"] = max(map(job_time, run["jobs"]), default="")
    activity["logical_runs"].sort(key=lambda run: run["updated_at"], reverse=True)


def workstation(job):
    name = str(job.get("node_name") or job.get("node_id") or "Not recorded")
    state = {"offline": "offline", "unreachable": "unreachable", "disabled": "disabled",
             "storage_unavailable": "storage unavailable", "files_unavailable": "files unavailable",
             "cached": "last known"}.get(job.get("availability"))
    return f"{name} ({state})" if state else name


def run_workstations(run):
    return ", ".join(sorted({workstation(job) for job in run["jobs"]}))


def _recent(activity):
    """Keep one update per run. A grouped campaign has no single result file."""
    def updates():
        for run in activity["logical_runs"]:
            dated = ((_last_update(row), row) for row in run["jobs"])
            latest = max((entry for entry in dated if entry[0]), key=lambda entry: entry[0], default=None)
            if latest:
                yield latest[0], latest[1], run

    for date, latest, run in nlargest(RECENT_LIMIT, updates(), key=lambda entry: entry[0]):
        pipeline = logical_runs.is_visual_pipeline(run["root"])
        job = run["root"] if pipeline else latest
        tool = display_tool_label(job)
        name = run["name"]
        if name in ("Run", job.get("tool")):
            name = tool or name
        identity = (run["id"], logical_runs.reference(job), job.get("cluster_job_id"), job.get("owner_id"))
        yield {
            "key": sha256(repr(identity).encode()).hexdigest()[:24],
            "name": name, "updated": date.isoformat(), "status": run_state(run),
            "jobs": run["job_count"], "latestJob": not pipeline and run["job_count"] > 1,
            "code": str(job.get("job_code") or ""),
            "workstation": workstation(job) if job.get("node_name") else "",
        }, job


def card(item, latest=None):
    project, activity = item["project"], item["activity"]
    counts = Counter(map(job_state, activity["jobs"]))
    color = str(project.get("color") or "")
    updated = max(filter(None, (_last_update(project), _submission_time(latest))), default=None)
    return {
        "name": project["name"], "aliases": project.get("name_aliases") or [],
        "description": str(project.get("description") or "").strip(),
        "tags": str((project.get("entity_properties") or {}).get("tags") or "").strip(),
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


def shortcuts(project, *, datasets, launch):
    actions = ["results", "database"]
    if datasets:
        actions.append("datasets")
    if launch and project_writable(project):
        actions.extend(("tools", "pipelines"))
    return actions


def render(items, viewer, *, datasets=False, launch=False, recent_only=False):
    """Client-side sorting and search keep their original, access-scoped indices."""
    ids = list(items)
    scope = sha256(repr((st.session_state.get("workspace-tab"), viewer, ids)).encode()).hexdigest()[:24]
    cards, targets = [], {}
    for pid, item in items.items():
        recent = list(_recent(item["activity"]))
        summary = card(item, recent[0][0]["updated"] if recent else None)
        available = shortcuts(item["project"], datasets=datasets, launch=launch)
        cards.append(dict(summary, recent=[row for row, _ in recent], shortcuts=available))
        for row, job in recent:
            targets[pid, row["key"]] = job
    result = _browser(key="project-activity" if recent_only else "projects-browser", on_action_change=lambda: None,
                      data={"scope": scope, "cards": cards, "recentLimit": RECENT_LIMIT, "recentOnly": recent_only,
                            "restore": _view(st.session_state.get("projects-browser-view"))})
    action = result.get("action")
    if not isinstance(action, dict) or action.get("scope") != scope:
        return None
    index = action.get("index")
    if type(index) is not int or not 0 <= index < len(ids):
        return None
    pid, kind = ids[index], action.get("kind")
    job = None
    if kind == "recent":
        key = action.get("key")
        job = targets.get((pid, key)) if isinstance(key, str) else None
        if not job:
            st.warning("Recent activity changed. Choose a run from the updated list.")
            return None
    elif kind == "attention" and not recent_only:
        if not cards[index]["counts"].get("Needs attention"):
            st.info("No jobs need attention in this project now.")
            return None
    elif recent_only or (kind != "open" and kind not in cards[index]["shortcuts"]):
        return None
    if not recent_only:
        st.session_state["projects-browser-view"] = _view(action.get("view"))
    return kind, pid, job
