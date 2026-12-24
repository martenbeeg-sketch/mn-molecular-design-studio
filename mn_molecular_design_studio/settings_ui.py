"""Admin navigation and the on-demand, read-only Studio overview."""

from datetime import datetime
import hashlib
import json
import time

import streamlit as st

from mn_molecular_design_studio import workspace_controls as controls_ui

from . import settings_health
from .cluster import config
from .release import release_label
from .settings_storage import free_space


SECTIONS = {
    "Workstations": "devices",
    "People & permissions": "manage_accounts",
    "Tools & presets": "apps",
    "Calculation defaults": "tune",
    "Storage & synchronisation": "database",
    "Advanced": "build",
}


def open_section(section):
    st.session_state["settings-section"] = section


def workstation_reports(current, api_url, *, refresh):
    """Share display-only checks between sections in one administrator's session."""
    actor = st.session_state.get("_molecular_database_user") or {}
    cacheable = actor.get("role") == "admin" and actor.get("id") and not (
        actor.get("mcp_session") or actor.get("disabled"))
    key = "settings-recent-reports"
    scope = hashlib.sha256(json.dumps([current, api_url, actor.get("id")], sort_keys=True).encode()).digest()
    cached = st.session_state.get(key)
    if cacheable and not refresh and cached and cached[0] == scope and 0 <= time.monotonic() - cached[1] < 15:
        return cached[2]
    st.session_state.pop(key, None)
    with st.spinner("Checking Studio…"):
        rows, api = settings_health.snapshot(current, api_url)
    result = rows, api, datetime.now().astimezone()
    if cacheable:
        st.session_state[key] = (scope, time.monotonic(), result)
    return result


def open_workstations(tab):
    st.session_state["workstations-target"] = tab
    open_section("Workstations")


def pending(changed, label="Unsaved changes"):
    if changed:
        st.badge(label, icon=":material/edit:", color="orange")


def scope(label, hint):
    with st.container(horizontal=True, vertical_alignment="center", gap="small"):
        st.badge(label, color="blue")
        st.caption(hint)


def _health_panel(rows, current):
    from .cluster.scheduler_queue_ui import queue_panel

    st.subheader("Workstation health", anchor=False)
    summary = []
    for row in rows:
        volumes = settings_health.capacity(row)
        disks = {name: free_space(free) + (" · Low" if low else "")
                 for names, free, low in volumes for name in names}
        workers = row.get("workers")
        entry = {
            "Computer": row["name"], "Agent": row.get("agent") or "No report",
            "Workers": str(workers) if type(workers) is int else "—",
            **{name: disks.get(name, "—") for name in ("System", "Studio", "Results")},
        }
        if current["mode"] == "peer":
            conflicts = row.get("conflicts")
            sync = "—"
            if row.get("sharing") is False:
                sync = "Sharing off"
            elif type(conflicts) is int:
                sync = "No conflicts" if not conflicts else "1 conflict" if conflicts == 1 else f"{conflicts:,} conflicts"
            entry["Database sync"] = sync
        summary.append(entry)
    st.dataframe(summary, hide_index=True, width="stretch")
    st.caption("Online Studio workers and free space by location. Locations can share a disk. "
               "A dash means no report. Open Workstations for connections or Storage & synchronisation for details.")
    try:
        checked = config.validated(current)
    except (ValueError, KeyError, TypeError):
        st.warning("Check the workstation configuration before checking queues.")
    else:
        queue_panel(checked)


def _details(rows, api):
    with st.expander("Compare workstation reports"):
        def display(row, key):
            return f"{row[key]:,}" if type(row.get(key)) is int else "—"

        def version(row):
            return (row.get("studio_revision") or row.get("code_revision") or "—")[:12]

        def comparison(row, key):
            if not row.get(key) or not rows[0].get(key) or row[key] == "unavailable":
                return "—"
            return "Same" if row[key] == rows[0][key] else "Differs"

        st.caption(f"Studio interface · {version(rows[0])}   /   Workflow API · {version(api)}")
        st.dataframe([{
            "Computer": r["name"], "Version": version(r), "Workers": display(r, "workers"),
            "Accounts": comparison(r, "accounts"), "Compute rules": comparison(r, "access"),
            "Presets": comparison(r, "presets"), "Results": display(r, "jobs"),
            "Structures": display(r, "structures"),
        } for r in rows], hide_index=True, width="stretch")
        st.caption("Compared with this computer. Account checks include roles, sign-in status and project memberships. "
                   "Counts are per computer. A dash means no report was available.")


def _overview(current, api_url, workshop):
    title, action = st.columns([3, 1], vertical_alignment="center")
    refresh = action.button("Refresh", icon=":material/refresh:", key="settings-refresh", width="stretch")
    rows, api, checked_at = workstation_reports(current, api_url, refresh=refresh)
    cards = settings_health.summarize(rows, api, peer_mode=current["mode"] == "peer")
    title.subheader("System overview")
    source = "Signed in through Workshop" if workshop else "Direct Studio session"
    st.caption(f"{source} · {rows[0]['name']} · Checked at {checked_at:%H:%M:%S %Z}")
    if current["mode"] in ("worker", "coordinator"):
        st.info("Showing local checks. Open Workstations for the coordinator inventory.")
    for row in rows:
        for names, free, low in settings_health.capacity(row):
            if low:
                st.warning(f"Low space on {row['name']} · {' + '.join(names)} · {free_space(free)} free. "
                           "Review storage on that computer before starting large jobs.")
    st.html("""<style>
        [class*="st-key-settings-card-"] button {
            justify-content:flex-start; text-align:left; padding:1rem 1.15rem; min-height:9rem;
            border-radius:0.85rem; background:var(--st-secondary-background-color, light-dark(#fff,#24282d));
        }
        [class*="st-key-settings-card-"] button > div {width:100%; justify-content:flex-start;}
        [class*="st-key-settings-card-"] button:hover {box-shadow:0 3px 12px #16493014}
        [class*="st-key-settings-card-"] button [data-testid="stMarkdownContainer"] {
            display:block; text-align:left; overflow-wrap:anywhere; white-space:normal;
        }
        [class*="st-key-settings-card-"] button p {
            display:block !important; text-align:left; margin:0.25rem 0; line-height:1.45;
        }
        [class*="st-key-settings-card-"] button p:first-child {margin-bottom:0.65rem;}
        [class*="st-key-settings-card-"] button p:last-child {opacity:.78;}
        [class*="st-key-settings-card-"] button p [role="img"] {
            color:var(--st-primary-color,#398562); margin-right:0.28rem; font-size:1.35rem;
        }
        [class*="st-key-settings-card-"] button strong {font-size:1.04rem;}
    </style>""")
    sections = list(SECTIONS)
    for index in range(0, len(sections), 3):
        for col, section in zip(st.columns(3), sections[index:index + 3]):
            value, hint, warning = cards[section]
            state = ":orange[Review] ·" if warning else ":green[✓]"
            icon = SECTIONS[section]
            col.button(f":material/{icon}: **{section}**\n\n{state} {value}\n\n:small[{hint}]",
                       width="stretch", key="settings-card-" + icon,
                       on_click=open_section, args=(section,))
    _health_panel(rows, current)
    _details(rows, api)


def navigation(api_url, workshop):
    current = config.load()
    with controls_ui.header("settings-header"):
        controls_ui.title(st, "Settings")
        st.caption(f"Molecular Design Studio · {release_label()}")
    sections = ["Overview", *SECTIONS]
    if st.session_state.get("settings-section") not in sections:
        open_section("Overview")
    if st.session_state["settings-section"] == "Overview":
        _overview(current, api_url, workshop)
        return "Overview"
    back, select = st.columns([1, 2], vertical_alignment="center")
    back.button("Overview", icon=":material/arrow_back:", key="settings-back", width="stretch",
                on_click=open_section, args=("Overview",))
    return select.selectbox("Settings section", sections, key="settings-section", label_visibility="collapsed")
