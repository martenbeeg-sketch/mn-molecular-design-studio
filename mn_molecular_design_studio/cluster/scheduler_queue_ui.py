"""On-demand administrator view of the shared queues, independent of placement."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime

import streamlit as st

from . import config, transport

_APP_NAMES = {
    "mn-benchmark": "MN-Benchmark",
    "mn-molecular-design-studio": "Molecular Design Studio",
}
_COLUMNS = {
    "waiting": "Waiting to run",
    "paused": "Paused jobs",
    "paused_campaigns": "Paused campaigns",
    "running": "Running",
    "unverified": "Unverified",
}


def _read_queue(peer):
    from ..engine.workflow_engine.core.central_scheduler import scheduler_status

    try:
        if peer is None:
            return scheduler_status()["queue"]
        report = transport.node_request("/peer/scheduler-queue", base_url=peer["url"], timeout=10)
        if not isinstance(report, dict) or report.get("node_id") != peer["id"]:
            return None
        queue = report.get("queue")
        if isinstance(queue, list) and all(
            isinstance(row, dict) and isinstance(row.get("app_id"), str)
            and all(type(row.get(key)) is int and row[key] >= 0 for key in _COLUMNS)
            for row in queue
        ):
            return queue
    except (OSError, RuntimeError, ValueError, KeyError, TypeError):
        return None
    return None


def workstation_queues(current):
    peers = current["peers"] if current["mode"] == "peer" else []
    names = [current["name"], *(p.get("name") or p["id"] for p in peers)]
    with ThreadPoolExecutor(max_workers=6) as pool:
        queues = pool.map(_read_queue, [None, *peers])
        return [(config.display_name(name), queue) for name, queue in zip(names, queues)]


def render_queues(reports):
    missing = [name for name, queue in reports if queue is None]
    if missing:
        st.warning("No scheduler report from " + ", ".join(missing) + ". Check the connection and try again.")
    if len(missing) == len(reports):
        return

    rows = []
    for name, queue in reports:
        for app in queue or []:
            app_id = app["app_id"]
            rows.append({"Workstation": name, "App": _APP_NAMES.get(app_id, app_id or "Unreported"),
                         **{label: app[key] for key, label in _COLUMNS.items()}})

    unknown = sum(row["Unverified"] for row in rows)
    if unknown:
        noun = "job" if unknown == 1 else "jobs"
        st.warning(f"Could not classify {unknown:,} {noun}. The queue may have changed or returned incomplete "
                   "details. Check again to refresh. Totals include verified jobs only.")
    elif missing:
        st.caption("Totals include only the workstations that responded.")

    for column, label in zip(st.columns(3), ("Waiting to run", "Paused jobs", "Running")):
        count = sum(row[label] for row in rows)
        column.metric(label, f"{count:,}" if count or not (unknown or missing) else "—")

    if rows:
        if not unknown:
            for row in rows:
                del row["Unverified"]
        st.dataframe(rows, hide_index=True, width="stretch")
        st.caption("Waiting jobs need an available worker and resources. Paused jobs wait for their campaign "
                   "to resume. Jobs already running can finish.")
    empty = [name for name, queue in reports if queue == []]
    if empty:
        st.caption("No waiting, paused or running jobs on " + ", ".join(empty) + ".")


@st.fragment
def queue_panel(current):
    with st.container(border=True):
        title, action = st.columns([3, 1], vertical_alignment="center")
        title.subheader("Shared scheduler")
        if not action.button("Check queues", icon=":material/refresh:", key="settings-check-queues",
                             width="stretch"):
            st.caption("See waiting, paused and running jobs for each app and workstation.")
            return
        with st.spinner("Checking scheduler queues…"):
            reports = workstation_queues(current)
        st.caption(f"All apps · Checked at {datetime.now().astimezone():%H:%M:%S %Z} · Check again to refresh")
        render_queues(reports)
