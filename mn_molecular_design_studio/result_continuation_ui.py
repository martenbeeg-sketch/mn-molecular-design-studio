"""Continue from a reviewed result, shortlist or saved comparison."""
import streamlit as st

from . import dataset_handoff_ui, result_continuation as continuation, selection_ui, tool_presets_ui
from .selection_destinations import Routes
from .database_actions_ui import ERRORS


def _methods(plan, user):
    tiles, _ = tool_presets_ui.tile_rows(tool_presets_ui.current_preset(user))
    visible = {workflow for tile in tiles for workflow in tile.get("workflow_ids", [])}
    return continuation.analysis(plan, visible)


def _summary(plan, title, labels):
    count = len(plan.entries)
    molecules = len({entry.molecule for entry in plan.entries})
    selection_ui.summary(f"My Results · {plan.source.label} · {title}",
        f"{count:,} {'record' if count == 1 else 'records'} · {molecules:,} distinct "
        f"{'molecule' if molecules == 1 else 'molecules'} · {plan.structures:,} saved "
        f"{'structure' if plan.structures == 1 else 'structures'}")
    if getattr(plan, "analyses", None) or getattr(plan, "attached", 0):
        st.caption("Linked analyses stay with their source. Use Save to Data Browser to collect their measurements.")
    field = {"pose": "Score row", "ranking": "Final rank"}.get(plan.source.kind, "Model")
    with st.expander("Review selected records"):
        st.dataframe([{"Record": label, "Source ID": str(e.identity[0]),
                       field: str(e.identity[1] + 1 if plan.source.kind == "pose"
                                  else e.context.get("model_id") or e.identity[1])}
                      for label, e in zip(labels, plan.entries)], hide_index=True, width="stretch")


def _analysis(plan, methods, title, labels):
    from .results_followup_ui import open_followup

    st.caption("Keep each selected record and its source job. Review the method before queuing a new job.")
    workflow = st.selectbox("Analysis method", list(methods), format_func=methods.get,
                            key="continue-method-" + plan.revision)
    if st.button("Review analysis", type="primary"):
        open_followup("selection", {}, {"source": plan.source, "revision": plan.revision,
                                        "workflow": workflow, "title": title, "labels": labels})


def _routes(plan, menu, amounts, *, source_available=True):
    tools, nodes = menu.collection(amounts, source_receptor="small_molecule" in amounts)
    if "small_molecule" in amounts and "small_molecule" not in nodes:
        nodes = {}
    methods, reason = {}, ""
    if plan.project and not source_available:
        reason = "The source project is no longer available for new analyses."
    elif plan.project:
        try:
            _, methods = continuation.analysis(plan, menu.workflows)
        except ERRORS as exc:
            reason = str(exc)
    else:
        reason = "Choose a completed project job to analyse its records."
    return Routes(tools, nodes, methods), reason


@st.dialog("Use selected data", width="large")
def dialog(plan, title, labels):
    from . import result_input_dataset

    user = st.session_state.get("_molecular_database_user") or {}
    if not dataset_handoff_ui.writable():
        st.warning("Open your writable Studio workspace to continue.")
        return
    _summary(plan, title, labels)
    _keep(plan, user)
    try:
        menu = selection_ui.menu(tool_presets_ui.current_preset(user))
        amounts = result_input_dataset.counts(plan)
        projects = _projects(user)
        source = next((p["name"] for p in projects if p["id"] == plan.project), None)
        routes, reason = _routes(plan, menu, amounts, source_available=source is not None)
        pose_methods = []
        if plan.source.kind == "pose" and source and "run_source" in menu.nodes:
            from . import pipeline_graph, run_graph
            pose_methods = [kind for kind in pipeline_graph.NODE_CATALOG
                            if kind in menu.nodes and run_graph.compatible_docking_pose_analysis(kind)]
            if pose_methods and not routes.pipelines:
                routes = Routes(routes.tools, {"pose": "run_source"}, routes.analyses)
        destination = selection_ui.destination(routes, "continue-destination-" + plan.revision,
            save=bool(amounts), project=bool(projects), analysis_reason=reason, prefer_analysis=True)
        if destination == "analysis":
            st.caption("Project · " + source)
            _analysis(plan, routes.analyses, title, labels)
        elif destination:
            if destination == "pipeline" and pose_methods:
                if ("pose" in routes.pipelines or st.radio("Start from", ["Compounds and receptor", "Saved poses"],
                                                            horizontal=True) == "Saved poses"):
                    _pose_pipeline(plan, user, menu.nodes, pose_methods)
                    return
            _prepare(plan, user, destination, projects, amounts, routes)
    except ERRORS as exc:
        st.info(str(exc))


def analyze(selection, user, workflow_schema, submit):
    from .cluster import config

    st.title("Review analysis")
    if not dataset_handoff_ui.writable():
        st.warning("Open your writable Studio workspace to continue.")
        return
    try:
        plan = continuation.current(selection["source"], selection["revision"], user,
                                    token=st.session_state.get("studio-session-token"))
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


def _projects(user):
    from . import auth, workspace
    from .project_lifecycle import project_writable

    allowed = set(auth.accessible_project_ids(user))
    return [p for p in workspace.load_organization().get("projects", []) if project_writable(p)
            and (user.get("role") == "admin" or p["id"] in allowed)]


def _project(plan, user, projects):
    from . import auth, workspace
    from .database_ui import _projects
    if len(projects) == 1:
        st.caption("Project · " + projects[0]["name"])
        project = projects[0]["id"]
    else:
        project = _projects(projects, "continue-project-" + plan.revision, default=plan.project,
                            optional=False, label="Destination project")
    auth.require_project_access(user, project)
    return workspace.validate_project_id(project)


def _prepare(plan, user, destination, projects, amounts, routes):
    from . import dataset_picker, navigation, result_input_dataset as inputs

    saving = destination == "save"
    project = "" if saving else _project(plan, user, projects)
    if not saving and not project:
        return
    source_receptor = "small_molecule" in amounts and "structure" in amounts
    if "small_molecule" in amounts:
        count = amounts["small_molecule"]
        st.write(f"{count:,} distinct {'compound' if count == 1 else 'compounds'}"
                 + (" + source receptor" if source_receptor else ""))
        st.caption("Use the original SMILES for new calculations. Docked positions and scores stay in Results.")
    else:
        labels = {"protein": ("protein sequence", "protein sequences"), "structure": ("structure", "structures")}
        st.write(" · ".join(f"{n:,} {labels[k][n != 1]}" for k, n in amounts.items()))
        st.caption("Sequences use distinct molecules. Structures use each record’s primary file, "
                   "including the full complex when available.")
    database = dataset_picker.library()
    saved = st.session_state.setdefault("results-prepared-inputs", {})
    key = plan.revision
    if key not in saved:
        if plan.source.peer:
            st.caption(f"Prepare a private dataset here using only the selected inputs from {plan.source.peer.name}. "
                       "The original run stays on its workstation. No job starts.")
        else:
            st.caption("Create a private dataset to choose inputs. You can reuse it in Datasets. No job starts.")
        name = st.text_input("Private dataset name", value=f"{plan.source.label} · {len(plan.entries)} selected",
                             key="result-input-name-" + key, max_chars=250)
        if not st.button("Save dataset" if saving else "Prepare inputs", type="primary",
                         disabled=not name.strip(), key="prepare-inputs-" + key):
            return
        with st.spinner("Verifying and preparing the selected inputs…"):
            saved[key] = inputs.create(database, user, plan, name.strip(),
                                       token=st.session_state.get("studio-session-token"))
        st.rerun(scope="fragment")
    try:
        group, choices = inputs.inputs(database, user, project, plan, saved[key])
    except ERRORS:
        saved.pop(key, None)
        st.warning("These inputs changed or are unavailable. Review the source before preparing them again.")
        st.button("Review inputs")
        return
    with st.container(horizontal=True, vertical_alignment="center"):
        st.text("Private dataset · " + group["name"])
        if st.button("View dataset", icon=":material/folder_open:"):
            navigation.open_datasets(st.session_state, project_id=project, group_id=group["id"])
            st.rerun(scope="app")
    if destination == "pipeline":
        dataset_handoff_ui._pipeline(database, user, project, group, choices, routes.pipelines, from_results=True)
    elif destination == "tool":
        dataset_handoff_ui._tool(database, user, project, group, choices, routes.tools, source_receptor=source_receptor)
    else:
        st.success("Saved privately in Datasets → From results.")


def _pose_pipeline(plan, user, visible, methods):
    from . import pipeline_graph

    count = len(plan.entries)
    st.caption("Keep the saved positions in the source project. No dataset is created.")
    nodes = pipeline_graph.NODE_CATALOG
    method = None
    if "results" in visible:
        method = st.selectbox("First analysis (optional)", methods, index=None, placeholder="Start with the input only",
                              format_func=lambda k: nodes[k]["label"], key="pose-step-" + plan.revision)
    if method:
        st.caption("Opens an editable pipeline with the poses, analysis and Results already connected.")
    else:
        st.caption("Use + on the Run results node to add a pose analysis, then connect Results.")
    name = f"{plan.source.label} · {count} selected"
    if dataset_handoff_ui.open_pipeline_button(plan.project, ready=True):
        params = continuation.pose_inputs(plan, user, st.session_state.get("studio-session-token", ""))
        label = f"{count:,} saved {'pose' if count == 1 else 'poses'}"
        graph = pose_graph(name, params, label, method)
        dataset_handoff_ui.open_pipeline(plan.project, graph)


def pose_graph(name, params, label, method):
    from . import pipeline_graph, run_graph

    sources = [("run_source", params, label)]
    if not method:
        return dataset_handoff_ui.input_graph(name, sources)
    if not run_graph.compatible_docking_pose_analysis(method):
        raise ValueError("Choose a compatible pose analysis.")
    graph = dataset_handoff_ui.input_graph(name, sources + [(method, {}, None), ("results", {}, None)])
    for i, node in enumerate(graph["nodes"]):
        node["position"] = {"x": 80, "y": 60 + i * 265}
    graph["edges"] = [{"id": f"link-{i}", "source": start, "target": end,
                       "sourceHandle": "out", "targetHandle": "in"}
                      for i, (start, end) in enumerate([("run_source", method), (method, "results")])]
    return pipeline_graph.clean_graph(graph)


def _keep(plan, user):
    from . import result_selections

    if len(plan.entries) > 1000:
        return
    with st.popover("Save shortlist", icon=":material/bookmark_add:"):
        st.caption("Only you can reopen these records in Use results → My shortlists. "
                   "Keep the original workstation online to use them elsewhere. "
                   "Saving the same selection again updates its name.")
        with st.form("save-records-" + plan.revision, enter_to_submit=False):
            name = st.text_input("Shortlist name", max_chars=80, placeholder="Name these records")
            save = st.form_submit_button("Save private shortlist", type="primary")
        if save:
            if not name.strip():
                st.info("Enter a name for your selection.")
                return
            try:
                result_selections.save(plan, user, name, st.session_state.get("studio-session-token"))
            except ERRORS:
                st.warning("Could not save this selection. Refresh the results and check workstation access.")
            else:
                st.session_state.pop("loaded-result-selections", None)
                st.success("Saved privately. Find it in Use results → My shortlists.")


def saved_controls(reference, run_dir=None, *, job=None):
    """Offer saved records even when the user has not inspected this run in this session."""
    from . import result_selections

    user = st.session_state.get("_molecular_database_user") or {}
    if not user.get("id") or not dataset_handoff_ui.writable():
        return
    if job and user.get("id") != job.owner and user.get("role") != "admin":
        return
    token = st.session_state.get("studio-session-token")
    scope = (user["id"], reference, job)
    loaded, items = st.session_state.get("loaded-result-selections", (None, []))
    if st.button("My shortlists", key="saved-records-" + reference, icon=":material/bookmarks:"):
        try:
            with st.spinner("Checking shortlists…"):
                items = result_selections.access(run_dir, job, user, token)
        except ERRORS:
            st.warning("Could not load your selections. Check the original job and workstation access.")
            st.session_state.pop("loaded-result-selections", None)
            return
        loaded = scope
        st.session_state["loaded-result-selections"] = (scope, items)
    if loaded != scope:
        return
    if not items:
        st.caption("No shortlists for this job. Choose records, then select Use selected data → Save shortlist.")
        return
    with st.container(border=True):
        by_id = {i["id"]: i for i in items}

        def label(identifier):
            item = by_id[identifier]
            noun = "record" if item["count"] == 1 else "records"
            return f"{item['name']} · {item['count']:,} {noun} · {item['created'][:10]}"

        chosen = st.selectbox("Your shortlists", list(by_id), format_func=label,
                              key="selected-records-" + reference)
        st.caption("Private to you · Select My shortlists again to refresh this list.")
        with st.container(horizontal=True):
            open_selection = st.button("Open shortlist", icon=":material/arrow_forward:", type="primary")
            with st.popover("Forget…"):
                st.write("Remove this private shortlist? The job and any prepared datasets stay unchanged.")
                forget = st.button("Forget shortlist")
        if not (open_selection or forget):
            return
        try:
            with st.spinner("Checking the original job…"):
                plan = result_selections.access(run_dir, job, user, token, revision=chosen, forget=forget)
        except ERRORS:
            st.warning("Could not verify this selection. Refresh the list and check the original records and access.")
            return
        if forget:
            st.session_state["loaded-result-selections"] = (scope, [i for i in items if i["id"] != chosen])
            st.rerun()
        dialog(plan, "Private shortlist", [e.record["name"] for e in plan.entries])
