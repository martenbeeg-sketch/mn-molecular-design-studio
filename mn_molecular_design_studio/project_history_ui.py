"""Cross-links between current Results and project-scoped Data Browser evidence."""

from datetime import timezone
import sqlite3

import streamlit as st

from . import browser_shortlist, datasets, datasets_ui, logical_runs, navigation, project_browser
from .cluster.ui import display_tool_label
from .database_browser import run_subjects
from .database_browser_labels import tool_label
from .results_calendar_ui import _submission_time


def _analysis(task, tools):
    return task in {"analysis", "md-analysis", "benchmark"} or any(
        str(tool).startswith(("analysis.", "benchmark.")) for tool in tools)


def _events(activity, index, pid, local_node):
    # Use the same scoped provenance keys as the Data Browser, including the
    # workstation and owner. A run name or code alone cannot establish a link.
    events, sources = [], {}
    for run in activity["logical_runs"]:
        root = run["root"]
        jobs = sorted(run["jobs"], key=project_browser.job_time, reverse=True)
        primary = root if logical_runs.is_visual_pipeline(root) else jobs[0]
        tools = sorted({display_tool_label(j) for j in jobs if j.get("tool") or j.get("job_type")})
        analyses = [j for j in jobs if _analysis(j.get("task_group"), [j.get("tool")])]
        name = display_tool_label(primary) if run["name"] == primary.get("tool") else run["name"]
        event = dict(name=name, date=run["updated_at"], job=primary, analyses=analyses,
                     categories={"My Results"}, saved=[], details=[project_browser.run_state(run),
                     f"{len(jobs)} {'job' if len(jobs) == 1 else 'jobs'}", project_browser.run_workstations(run), *tools],
                     search=[str(j.get(k) or "") for j in jobs for k in ("job_code", "run_id", "node_name")])
        if analyses:
            event["categories"].add("Analyses")
        events.append(event)
        for job in jobs:
            if job.get("owner_id") and job.get("task_group") and job.get("project_id") == pid:
                sources[(job.get("node_id") or local_node, job["task_group"], job.get("run_id"),
                         job["owner_id"], pid)] = event

    covered = set()
    for subject in run_subjects(index):
        covered.update(subject["group_ids"])
        runs = [index["runs"][key] for key in subject["run_keys"]]
        if not (subject["group_ids"] & index["history_visible_groups"] or any(
                r.get("analysis_receipts") for r in runs)):
            continue
        if not any(row["output_molecule_ids"] & index["visible_ids"] and
                   row["id"] not in index.get("pipeline_batch_run_keys", ()) for row in runs):
            continue
        if not all(row["project_id"] == pid for row in runs):
            continue
        linked = {}
        for row in runs:
            node, *rest = row["reference"]
            event = sources.get((local_node if node == "local" else node, *rest))
            if event:
                linked[id(event)] = event
        if len(linked) == 1:
            event = next(iter(linked.values()))
        else:
            event = dict(name=subject["name"], categories=set(), details=[], saved=[], search=[], date="")
            events.append(event)
        event["categories"].add("Data Browser")
        event["saved"].append(("campaign", subject["id"], subject["name"]))
        event["date"] = max(event["date"], subject["updated_at"], key=project_browser.time_key)
        event["search"].extend(subject["names"])
        event["details"].extend(sorted(tool_label(tool) for tool in subject["tools"]))
        if any(_analysis(r["task_group"], r["tools"]) for r in runs):
            event["categories"].add("Analyses")
    # Imported collections without recorded run links remain reachable.
    for gid, group in index["groups"].items():
        if group.get("project_id") == pid and gid not in covered and gid in index["history_visible_groups"]:
            events.append(dict(name=group["name"], date=group["updated_at"], categories={"Data Browser"},
                               saved=[("group_id", gid, group["name"])], details=["Collection"], search=[]))
    return events


def _history(user, pid, projects, activity):
    from .cluster import config
    from .data_browser_ui import _cache

    db = datasets_ui._library_database()
    index = {"groups": {}, "molecules": {}, "runs": {}, "visible_ids": set(), "history_visible_groups": set()}
    if db.path.is_file():
        try:
            loaded = _cache(db).get_index(db, user, project_id=pid, scope="all", collection="library",
                                         hide_smoke_test=False, include_related=True, hide_pipeline_batches=True)
            index = dict(loaded, history_visible_groups={g["id"] for g in db.groups(
                user, project_id=pid, scope="all", collection="library")
                if g["import_method"] != "tool_inputs" and g["collection_kind"] != "reference"
                and not datasets.is_dataset(g)})
        except (OSError, sqlite3.Error, ValueError):
            st.warning("Data Browser history could not be verified. Refresh to try again.")
    events = _events(activity, index, pid, config.identity())
    try:
        for group in datasets_ui.project_datasets(user, pid, projects):
            kind = "Selections" if group["source_kind"] == "results" else "Datasets"
            events.append(dict(name=group["display_label"], date=group["updated_at"], categories={kind},
                               dataset=group["id"], details=[group["visibility"].title(), group["category"]], search=[]))
    except (OSError, sqlite3.Error, ValueError):
        st.warning("Saved selections could not be checked.")
    try:
        metadata = {}
        saved, invalid, _ = browser_shortlist.snapshots(db, user, metadata=metadata)
        if invalid:
            st.warning("Some private lists could not be read.")
        for name, info in metadata.items():
            if info.get("project") == pid:
                size = len(saved[name])
                events.append(dict(name=name, date="", categories={"Shortlists"}, shortlist=info["revision"],
                                   details=["Private", f"{size} saved links", info.get("question", "")], search=[]))
    except (OSError, sqlite3.Error, ValueError):
        st.warning("Your private shortlists could not be checked.")
    return events


def _card(event, user, pid):
    def go(kind, value):
        if kind == "job":
            navigation.open_project_job(st.session_state, pid, value)
        elif kind == "dataset":
            navigation.open_project_datasets(st.session_state, pid, group_id=value)
        else:
            navigation.open_project_database(st.session_state, pid)
            st.session_state["data-browser-open"].update({kind: value, "from_history": True})
        st.session_state["project-origin"] = (user["id"], pid)
        st.rerun()

    job = event.get("job")
    saved = event.get("saved", [])
    code = job.get("job_code") if job else ""
    token = logical_runs.stable_id(pid, user["id"], logical_runs.reference(job) if job else "",
                                   saved, event.get("shortlist"), event.get("dataset"))
    with st.container(border=True):
        with st.container(horizontal=True, vertical_alignment="center", gap="small"):
            if date := _submission_time(event["date"]):
                st.caption(date.astimezone(timezone.utc).strftime("%d %b %Y · %H:%M UTC"))
            for kind in sorted(event["categories"]):
                st.badge(kind, color="green" if kind == "Data Browser" else "gray")
        st.text((f"#{code} · " if code else "") + event["name"])
        details = list(dict.fromkeys(filter(None, event["details"])))
        if details:
            st.caption(" · ".join(details[:6]) + (f" · +{len(details)-6} more" if len(details) > 6 else ""))
        with st.container(horizontal=True, vertical_alignment="center", gap="small"):
            if job:
                label = "Open run" if logical_runs.is_visual_pipeline(job) else "Open job"
                if st.button(label, key="history-job-" + token, icon=":material/query_stats:"):
                    go("job", job)
            if saved:
                key = st.selectbox("Saved run", range(len(saved)), format_func=lambda i: saved[i][2],
                                   key="history-saved-" + token) if len(saved) > 1 else 0
                kind, value, _ = saved[key]
                if st.button("Open Data Browser", key="history-data-" + token, icon=":material/storage:"):
                    go(kind, value)
            if "shortlist" in event and st.button("Review shortlist", key="history-list-" + token):
                go("shortlist", event["shortlist"])
            if "dataset" in event:
                label = "Open selection" if "Selections" in event["categories"] else "Open dataset"
                if st.button(label, key="history-selection-" + token):
                    go("dataset", event["dataset"])
        if analyses := [a for a in event.get("analyses", []) if a != job]:
            with st.expander(f"Analysis jobs · {len(analyses)}"):
                choices = {logical_runs.reference(row): row for row in analyses}
                def title(ref):
                    row = choices[ref]
                    return " · ".join([display_tool_label(row), project_browser.job_state(row), row.get("job_code") or ref])
                chosen = st.selectbox("Analysis", list(choices), format_func=title, key="history-analysis-" + token)
                if st.button("View analysis", key="history-view-" + token):
                    go("job", choices[chosen])


def render(user, project, projects, activity):
    pid = project["id"]
    events = _history(user, pid, projects, activity)
    st.subheader("Research history", anchor=False)
    st.caption("My Results shows current work. Data Browser marks saved data. Only verified run links are combined.")
    search, scope = st.columns([2, 1])
    words = search.text_input("Search history", placeholder="Name, tool, job code or question",
                              key="project-history-query-" + pid, persist_state="session").casefold().split()
    categories = ["All", "My Results", "Data Browser", "Analyses", "Datasets", "Selections", "Shortlists"]
    counts = {k: sum(k == "All" or k in e["categories"] for e in events) for k in categories}
    source = scope.selectbox("Show", categories, format_func=lambda k: f"{k} · {counts[k]}",
                             key="project-history-kind-" + pid, persist_state="session")
    matches = []
    for event in events:
        if source != "All" and source not in event["categories"]:
            continue
        terms = " ".join([event["name"], *event["search"], *event["details"]]).casefold()
        if all(word in terms for word in words):
            matches.append(event)
    if not matches:
        st.info("No matching history here. Try another filter." if words or source != "All"
                else "No current runs, saved data or private shortlists for this project yet.")
        return
    matches.sort(key=lambda e: project_browser.time_key(e["date"]), reverse=True)
    total = (len(matches) + 7) // 8
    page_key = "project-history-page-" + logical_runs.stable_id(pid, source, words)
    if st.session_state.get(page_key, 1) > total:
        st.session_state[page_key] = total
    page = st.number_input("History page", 1, total, key=page_key, width=145, persist_state="session") if total > 1 else 1
    for event in matches[(page - 1) * 8:page * 8]:
        _card(event, user, pid)
