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
    st.caption(f"{plan.source.label} · {molecules:,} distinct "
               f"{'molecule' if molecules == 1 else 'molecules'} · {plan.structures:,} saved "
               f"{'structure' if plan.structures == 1 else 'structures'}")
    field = {"pose": "Score row", "ranking": "Final rank"}.get(plan.source.kind, "Model")
    with st.expander("Review selected records"):
        st.dataframe([{"Record": label, "Source ID": str(e.identity[0]),
                       field: str(e.identity[1] + 1 if plan.source.kind == "pose"
                                  else e.context.get("model_id") or e.identity[1])}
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
    options = ["Tool", "Pipeline"]
    if plan.source.kind != "ranking" and plan.project:
        options.insert(0, "Analysis")
    destination = st.segmented_control("Continue in", options, default=options[0], required=True,
                                       key="continue-destination-" + plan.revision)
    try:
        if destination == "Analysis":
            _analysis(plan, user, title, labels)
        else:
            _prepare(plan, user, pipeline=destination == "Pipeline")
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


def _project(plan, user):
    from . import auth, workspace
    from .database_ui import _projects
    from .project_lifecycle import project_writable

    allowed = set(auth.accessible_project_ids(user))
    projects = [p for p in workspace.load_organization().get("projects", []) if project_writable(p)
                and (user.get("role") == "admin" or p["id"] in allowed)]
    if not projects:
        st.info("Create or join a project before opening these inputs.")
        return None
    if len(projects) == 1:
        st.caption("Project · " + projects[0]["name"])
        project = projects[0]["id"]
    else:
        project = _projects(projects, "continue-project-" + plan.revision, default=plan.project,
                            optional=False, label="Destination project")
    auth.require_project_access(user, project)
    return workspace.validate_project_id(project)


def _prepare(plan, user, *, pipeline):
    from . import dataset_picker, navigation, result_input_dataset as inputs

    preset = tool_presets_ui.current_preset(user)
    if (pipeline and not plan.source.peer and plan.source.kind == "pose" and plan.project
            and (preset is None or "run_source" in preset["nodes"])):
        mode = st.radio("Start from", ["Compounds and receptor", "Saved poses"], horizontal=True)
        if mode == "Saved poses":
            _pose_pipeline(plan, user, preset)
            return
    project = _project(plan, user)
    if not project:
        return
    amounts = inputs.counts(plan)
    if not amounts:
        st.info("This selection has no inputs supported by the dataset picker.")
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
        if not st.button("Prepare inputs", type="primary", disabled=not name.strip(), key="prepare-inputs-" + key):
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
    if pipeline:
        dataset_handoff_ui._pipeline(database, user, project, group, choices, preset, from_results=True)
    else:
        dataset_handoff_ui._tool(database, user, project, group, choices, preset, source_receptor=source_receptor)


def _pose_pipeline(plan, user, preset):
    from . import pipeline_graph, run_graph

    count = len(plan.entries)
    st.caption("Keep the saved positions in the source project. No dataset is created.")
    nodes = pipeline_graph.NODE_CATALOG
    visible = preset["nodes"] if preset else nodes
    methods = [kind for kind in nodes if kind in visible and run_graph.compatible_docking_pose_analysis(kind)]
    if not methods:
        st.info("Your tool menu has no analysis steps for saved poses.")
        return
    method = None
    if "results" in visible:
        method = st.selectbox("First analysis (optional)", methods, index=None, placeholder="Start with the input only",
                              format_func=lambda k: nodes[k]["label"], key="pose-step-" + plan.revision)
    if method:
        st.caption("Opens an editable pipeline with the poses, analysis and Results already connected.")
    else:
        st.caption("Use + on the Run results node to add a pose analysis, then connect Results.")
    name = f"{plan.source.run_dir.name} · {count} selected"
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
