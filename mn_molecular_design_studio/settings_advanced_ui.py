"""On-demand service checks for Studio administrators."""

from datetime import datetime
import json
import os

import streamlit as st

from . import release, settings_advanced as diagnostics, settings_health
from .cluster import config
from .service_address import service_address
from .settings_ui import open_section, open_workstations, pending, scope


def _address(value):
    try:
        return service_address(value)
    except ValueError:
        return ""


def _diagnostics(home, current, api_url, workshop):
    title, action = st.columns([3, 1], vertical_alignment="center")
    title.markdown("**Studio and workstation services**")
    action.button("Check again", key="advanced-refresh", icon=":material/refresh:", width="stretch")
    with st.spinner("Checking services…"):
        reports, api = settings_health.snapshot(current, api_url)
        checks = diagnostics.checks(home, current, api_url)
    rows = list(diagnostics.comparison(reports, api))
    st.caption(f"Checked at {datetime.now().astimezone():%H:%M:%S %Z} · "
               + ("Workshop session" if workshop else "Direct Studio session"))
    with st.container(horizontal=True, vertical_alignment="center"):
        st.badge("Interface · " + diagnostics.version(reports[0]), color="blue")
        state = rows[0]["Version"]
        st.badge("Workflow API · " + (diagnostics.version(api) if api else "Unavailable"),
                 color="green" if state == "Match" else "orange")
    st.dataframe([dict(r, Workers=str(r["Workers"]) if r["Workers"] is not None else "—") for r in rows],
                 hide_index=True, width="stretch",
                 column_order=["Computer", "Build", "Version", "Agent", "Workers", "Worker folders"])
    st.caption("Version compares this interface with its workflow API and each trusted peer’s API. "
               "Each computer compares its Studio workers with its own workspace and Results folder.")
    issues = []
    if state == "Unavailable":
        issues.append("The workflow API did not respond as Studio. Test its address in Workflow API.")
    if any(row["Version"] == "Unavailable" for row in rows[1:]):
        issues.append("A peer did not respond. Open Workstations to check its connection.")
    if any(row["Version"] in ("Differs", "Unverified") for row in rows):
        issues.append("Check Studio releases before submitting work. Some builds differ or could not be verified.")
    if any(row["Agent"] not in ("Recent", "Standalone") for row in rows if row["Version"] != "Unavailable"):
        issues.append("A workstation agent has no recent confirmed heartbeat. Check the agent on the affected computer.")
    if any(row["Worker folders"] == "Paths differ" for row in rows):
        issues.append("Some workers point to different folders. Check the owning computer’s storage and worker service before submitting.")
    if any(row["Worker folders"] in ("Incomplete labels", "Unverified") and row["Workers"] for row in rows):
        issues.append("Some worker registrations lack folder details. Verify their local settings on the affected computer.")
    if any(not row["Workers"] for i, row in enumerate(rows) if not i or row["Version"] != "Unavailable"):
        issues.append("Some computers have no confirmed online Studio workers. Check the scheduler and worker services in Workstations.")
    invalid = [key for key, value in checks.items() if value not in ("Valid", "Built-in defaults", "Configured")]
    if invalid:
        issues.append("Review local configuration · " + ", ".join(invalid))
    if issues:
        st.warning("\n\n".join(issues))
    else:
        st.success("All reported builds and worker folders match.")
    with st.container(horizontal=True):
        st.button("Workstations", key="advanced-status", on_click=open_workstations, args=("Status",))
        st.button("Scheduler queues", key="advanced-queues", on_click=open_workstations, args=("Queues",))
        st.button("Storage", key="advanced-storage", on_click=open_section, args=("Storage & synchronisation",))
    with st.expander("Local configuration checks", expanded=bool(invalid)):
        for name, result in checks.items():
            st.text(f"{name} · {result}")
        st.caption("These checks read the local settings files. They do not restart services or test credentials.")
    st.download_button("Download diagnostics", key="advanced-summary", icon=":material/download:",
                       data=json.dumps(diagnostics.support_report(rows, api, checks, workshop), indent=2),
                       file_name="studio-diagnostics.json", mime="application/json", on_click="ignore")
    st.caption("The report omits account and computer names, addresses, folder paths, job details and credentials.")


def _reset(saved):
    st.session_state["api-base"] = saved
    st.session_state["settings-api-address"] = _address(saved)
    st.session_state.pop("advanced-tested", None)


def _api(home, saved, api_url):
    effective = _address(api_url)
    st.markdown("**Workflow API**")
    if st.session_state.pop("advanced-saved", False):
        st.success("API address saved. New requests use this address.")
    if effective:
        st.text("In use · " + effective)
        st.link_button("Interactive API docs", effective + "/docs", icon=":material/open_in_new:")
    else:
        st.warning("The active API address is invalid.")
    locked = bool(os.environ.get("MDS_API_BASE_URL"))
    if locked:
        st.info("The launch environment sets MDS_API_BASE_URL. Editing the saved file would have no effect here.")
        st.text("Saved address · " + (_address(saved) or "Invalid"))
        requested = effective
    else:
        if "settings-api-address" not in st.session_state:
            _reset(saved)
        requested = st.text_input("Workflow API address", key="settings-api-address")
        stale = saved != st.session_state["api-base"]
        if stale:
            st.warning("The saved address changed. Reload before editing.")
        dirty = _address(requested) != _address(saved)
        pending(dirty)
        if stale:
            st.button("Reload address", on_click=_reset, args=(saved,), key="advanced-reload")
            return
    actions = st.container(horizontal=True)
    if not locked:
        actions.button("Discard edits", on_click=_reset, args=(saved,),
                       disabled=requested == _address(saved), key="advanced-discard")
    try:
        address = service_address(requested)
    except ValueError as exc:
        st.session_state.pop("advanced-tested", None)
        st.error(str(exc))
        return
    st.caption("Test sends a health request without your sign-in token. Use only a trusted Studio service. "
               "Saved addresses receive authenticated requests from this computer.")
    tested = st.session_state.get("advanced-tested")
    if tested and tested[0] != address:
        st.session_state.pop("advanced-tested")
        tested = None
    if actions.button("Test connection", key="advanced-test", type="primary"):
        with st.spinner("Checking the workflow API…"):
            report = settings_health.api_report(address)
        state = diagnostics.build_status(release.release_info(), report)
        tested = (address, state)
        st.session_state["advanced-tested"] = tested
    if not tested:
        return
    if tested[1] == "Unavailable":
        st.warning("No compatible Studio API responded. Check the host, port and service.")
    elif tested[1] != "Match":
        st.warning("The service could not confirm the same Studio build. Check its release before switching.")
    else:
        st.success("The workflow API responded and matches this Studio build.")
        if not locked and dirty and actions.button("Save API address", key="settings-save-api", type="primary"):
            try:
                diagnostics.save_address(home, saved, address)
            except (OSError, ValueError):
                st.error("Could not confirm and save this address. Check the service and reload local settings.")
            else:
                st.session_state["advanced-saved"] = True
                st.session_state["api-base"] = address
                st.session_state.pop("advanced-tested", None)
                st.rerun()


def _services(home, current):
    st.markdown("**Local services**")
    st.caption("The interface, workflow API and scheduler workers need the same Studio workspace. "
               "Keep the local service addresses separate from trusted peer addresses.")
    for name, description in (
        ("Workflow API", "Receives signed-in requests for jobs and pipeline changes."),
        ("Scheduler workers", "Claim work for this application. They read the saved Results folder before a new claim."),
        ("Workstation agent", "Reports resources and exchanges records between enrolled computers."),
    ):
        with st.container(border=True, gap="small"):
            st.markdown(f"**{name}**")
            st.caption(description)
            if name == "Workflow API":
                st.text("Workspace · " + str(home))
                st.caption("Set the request destination in Workflow API. Moving a listener requires service configuration.")
            elif name == "Scheduler workers":
                st.button("Check scheduler", on_click=open_workstations, args=("Queues",))
            else:
                st.text(f"Connection · {current['mode']}　·　Agent · {settings_health.agent_state(current)}")
                if current["mode"] != "disabled":
                    st.caption("A recent heartbeat is less than 45 seconds old. It confirms local agent activity only.")
                st.button("Edit connection", on_click=open_workstations, args=("Connection",))
    with st.expander("Configuration files"):
        st.text(str(home / "settings.json"))
        st.text(str(config.home() / "config.json"))
        st.caption("Keep configuration files private. The workstation file can contain enrollment credentials.")


def render(actor, home, settings, api_url, workshop):
    if actor.get("role") != "admin" or actor.get("disabled") or actor.get("mcp_session"):
        return
    current = config.load()
    st.subheader("Advanced")
    scope("This computer", config.display_name(current["name"]))
    view = st.segmented_control("Advanced view", ["Diagnostics", "Workflow API", "Services"],
                                key="advanced-view", required=True, wrap=True,
                                default="Diagnostics", label_visibility="collapsed")
    if view == "Diagnostics":
        _diagnostics(home, current, api_url, workshop)
    elif view == "Workflow API":
        _api(home, settings["api_base_url"], api_url)
    else:
        _services(home, current)
