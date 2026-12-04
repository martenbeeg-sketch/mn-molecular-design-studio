"""Browse visible runs by their submission date on the Studio workstation."""
from calendar import Calendar
from collections import defaultdict
from datetime import date, datetime, timezone
from pathlib import Path

import streamlit as st
import streamlit.components.v1 as components


_component = None


def _render_component(*, key, **data):
    global _component
    if _component is None:
        _component = components.declare_component(
            "studio_results_calendar", path=str(Path(__file__).parent / "components/results_calendar"),
        )
    return _component(key=key, default=None, **data)


def _submission_time(value):
    if not isinstance(value, str) or len(value) < 10:
        return None
    try:
        submitted = datetime.fromisoformat(value.strip().replace("Z", "+00:00"))
        return (submitted if submitted.tzinfo else submitted.replace(tzinfo=timezone.utc)).astimezone()
    except (ValueError, OverflowError, OSError):
        return None


def render_results_calendar(runs, *, key):
    """Render a month and return a selected reference from the visible runs."""
    today = date.today()
    date_key = key + "-date"
    selected = st.session_state.get(date_key, today)
    run_days = defaultdict(list)
    for run in runs:
        submitted = _submission_time(run.get("created_at"))
        if submitted and (submitted.year, submitted.month) == (selected.year, selected.month):
            run_days[submitted.date().isoformat()].append({
                **{field: run[field] for field in ("reference", "name", "project", "status")},
                "timestamp": submitted.timestamp(),
                "time": submitted.strftime("%H:%M"),
            })
    weeks = [
        [{"date": day.isoformat(), "number": day.day, "inMonth": day.month == selected.month,
          "runs": sorted(run_days.get(day.isoformat(), ()), key=lambda run: run["timestamp"], reverse=True)}
         for day in week]
        for week in Calendar().monthdatescalendar(selected.year, selected.month)
    ]
    total = sum(map(len, run_days.values()))
    event = _render_component(key=key, weeks=weeks, month=selected.strftime("%B %Y"),
                              today=today.isoformat(), selected=selected.isoformat(), total=total)
    if not isinstance(event, dict) or not event.get("token") or event["token"] == st.session_state.get(key + "-event"):
        return None
    st.session_state[key + "-event"] = event["token"]
    try:
        day = date.fromisoformat(event.get("day", ""))
    except (TypeError, ValueError):
        return None
    # Keep adjacent dates available for the calendar grid and its month controls.
    if not 1900 <= day.year <= 9998:
        return None
    if event.get("action") == "select":
        if day != selected:
            st.session_state[date_key] = day
            st.rerun()
    if event.get("action") == "open":
        reference = event.get("reference")
        if any(run["reference"] == reference for run in run_days.get(day.isoformat(), ())):
            st.session_state[date_key] = day
            return reference
    return None
