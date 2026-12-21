"""Continue from a reviewed result, shortlist or saved comparison."""
import streamlit as st

from . import dataset_handoff_ui, result_continuation as continuation, tool_presets_ui
from .database_actions_ui import ERRORS


def _methods(plan, user):
    tiles, _ = tool_presets_ui.tile_rows(tool_presets_ui.current_preset(user))
    visible = {workflow for tile in tiles for workflow in tile.get("workflow_ids", [])}
    return continuation.analysis(plan, visible)


def _summary(plan, title, labels):
    count = len(plan.entries)
    molecules = len({entry.molecule for entry in plan.entries})
    st.subheader(f"{title} · {count:,} {'record' if count == 1 else 'records'}")
    st.caption(f"{plan.source.run_dir.name} · {molecules:,} distinct "
               f"{'molecule' if molecules == 1 else 'molecules'} · {plan.structures:,} saved structures")
    with st.expander("Review selected records"):
        st.dataframe([{"Record": label, "Source ID": str(e.identity[0]),
                       "Model / rank / row": str(e.identity[1] + 1 if plan.source.kind == "pose" else e.identity[1])}
                      for label, e in zip(labels, plan.entries)], hide_index=True, width="stretch")


def _analysis(plan, user, title, labels):
    from .results_followup_ui import open_followup

    _, methods = _methods(plan, user)
    st.write("Analyze these records")
    st.caption("Keep each selected record and its source job. Review the method before queuing a new job.")
    workflow = st.selectbox("Analysis method", list(methods), format_func=methods.get,
                            key="continue-method-" + plan.revision)
    if st.button("Review analysis", type="primary"):
        open_followup("selection", {}, {"source": plan.source, "revision": plan.revision,
                                        "workflow": workflow, "title": title, "labels": labels})


@st.dialog("Continue with selected results", width="large")
def dialog(plan, title, labels):
    user = st.session_state.get("_molecular_database_user") or {}
    if not dataset_handoff_ui.writable():
        st.warning("Open your writable Studio workspace to continue.")
        return
    _summary(plan, title, labels)
    try:
        _analysis(plan, user, title, labels)
    except ERRORS as exc:
        st.info(str(exc))


def analyze(selection, user, workflow_schema, submit):
    from .cluster import config

    st.title("Review analysis")
    if not dataset_handoff_ui.writable():
        st.warning("Open your writable Studio workspace to continue.")
        return
    try:
        plan = continuation.current(selection["source"], selection["revision"], user)
        params, methods = _methods(plan, user)
        workflow = selection["workflow"]
        if workflow not in methods:
            raise ValueError("This method is no longer available for the selection.")
        schema = workflow_schema(workflow)
        params = continuation.parameters(plan, params, schema)
        _summary(plan, selection["title"], selection["labels"])
        st.write(methods[workflow])
        st.caption("Uses the standard method settings in the source project. Your original results stay unchanged.")
        if st.button("Queue analysis", key="queue-" + plan.revision + workflow, type="primary"):
            settings = {"_execution": {"placement": "auto"}} if config.enabled() else {}
            submit(schema, workflow, params, plan.project, settings, methods[workflow])
    except ERRORS as exc:
        st.warning(f"Could not continue with this analysis. {exc}")
