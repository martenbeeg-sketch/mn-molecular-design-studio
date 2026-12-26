"""Compact execution review with the same editable steps as the canvas."""
import re
import sqlite3
from html import escape

import streamlit as st

from mn_molecular_design_studio import dataset_structure_input
from mn_molecular_design_studio.pipeline_execution_review import (
    connected_sources, execution_rows, overview, quantity, reuse_plan, setting_values,
)
from mn_molecular_design_studio.pipeline_run_preview import step_labels
from mn_molecular_design_studio.pipeline_saved_inputs import graph_structure_names


# Keep native keyboard-accessible Streamlit disclosures. The five bold phrases
# in each summary line up with the headings, and wrap into pairs on narrow screens.
_REVIEW_STYLE = """
<style>
.st-key-run-review-grid {
    --review-columns: 1.38fr 1.2fr .76fr 1fr 1fr;
    --review-line: rgba(118, 135, 129, .24);
    container-type: inline-size;
    border: 1px solid var(--review-line);
    border-radius: 12px;
    overflow: hidden;
}
.st-key-run-review-grid .run-review-head,
.st-key-run-review-grid details > summary [data-testid="stMarkdownContainer"] p {
    display: grid;
    grid-template-columns: var(--review-columns);
    align-items: center;
    column-gap: 16px;
    margin: 0;
}
.st-key-run-review-grid .run-review-head {
    padding: 9px 16px 9px 40px;
    background: rgba(100, 146, 127, .09);
    font-size: .82rem;
    font-weight: 600;
}
.st-key-run-review-grid [data-testid="stExpander"] details {
    border: 0;
    border-top: 1px solid var(--review-line);
    border-radius: 0;
}
.st-key-run-review-grid details > summary {
    padding: 10px 16px 10px 12px;
    min-height: 46px;
}
.st-key-run-review-grid details > summary:hover, .st-key-run-review-grid details[open] > summary {
    background: rgba(100, 146, 127, .07);
}
.st-key-run-review-grid details > summary [data-testid="stMarkdownContainer"] {flex: 1; min-width: 0}
.st-key-run-review-grid summary p strong {
    min-width: 0;
    font-size: .91rem;
    font-weight: 400;
    line-height: 1.35;
    overflow-wrap: anywhere;
    font-variant-numeric: tabular-nums;
}
.st-key-run-review-grid summary p strong:first-child {font-weight: 600}
.st-key-run-review-grid summary p strong:nth-child(n+4) {font-weight:500}
.st-key-run-sources {container-type:inline-size}
.st-key-run-sources [data-testid="stHorizontalBlock"] {flex-wrap:nowrap}
.st-key-run-sources [data-testid="stHorizontalBlock"] > :first-child {flex:1 1 0; min-width:0}
.st-key-run-sources [data-testid="stHorizontalBlock"] > :last-child {flex:0 0 auto}
.st-key-run-sources .source-route {
    display:grid;
    grid-template-columns: 1fr 1.3fr 1.8fr;
    gap:.8rem;
    align-items:center;
    font-size:.88rem;
    line-height:1.35;
    overflow-wrap:anywhere;
}
.st-key-run-sources .source-route span:last-of-type {opacity:.85}
@container (max-width: 720px) {
    .st-key-run-sources .source-route {grid-template-columns:1fr; gap:3px}
    .st-key-run-review-grid .run-review-head {display:none}
    .st-key-run-review-grid details > summary [data-testid="stMarkdownContainer"] p {
        grid-template-columns: 1fr 1fr;
        row-gap: 4px;
    }
    .st-key-run-review-grid summary p strong:first-child {grid-column: 1 / -1}
    .st-key-run-review-grid summary p strong:nth-child(3)::before {content: "Batch · "}
    .st-key-run-review-grid summary p strong:nth-child(2)::before {content: "Input · "}
    .st-key-run-review-grid summary p strong:nth-child(4)::before {content: "Work · "}
    .st-key-run-review-grid summary p strong:last-child::before {content: "Per job · "}
}
</style>
"""


def workstation_snapshot(reports):
    from mn_molecular_design_studio.cluster.config import display_name
    from mn_molecular_design_studio.cluster.ui import _gpu_counts, _resource_report, _workstation_issue
    from mn_molecular_design_studio.cluster.workstation_access import usable

    rows = []
    for report in reports:
        if not report.get("permitted"):
            continue
        _, resources = _resource_report(report)
        ready = usable(report) and report.get("pool_enabled", True)
        free = _gpu_counts(report)[1] if ready else None
        rows.append({"Workstation": display_name(report["name"]),
                     "Status": "Accepting jobs" if ready else _workstation_issue(report) or "No current report",
                     "Free CPU cores": resources.get("cpu_free") if ready else None, "Free GPUs": free})
    accepting = [row for row in rows if row["Status"] == "Accepting jobs"]
    if not accepting:
        return "No workstations accepting jobs" if rows else "No workstation reports available", rows
    summary = quantity(len(accepting), "workstation") + " accepting jobs"
    if all(row["Free GPUs"] is not None for row in accepting):
        summary += " · " + quantity(sum(row["Free GPUs"] for row in accepting), "free GPU")
    return summary, rows


def show_workstations(prefix, owner_id):
    from mn_molecular_design_studio.cluster import config
    from mn_molecular_design_studio.cluster.store import Store

    local = {}
    try:
        local = config.load()
        rows = []
        if local["mode"] == "disabled":
            summary = ("Local scheduler · Automatic device assignment" if local["accept_jobs"]
                       else "New jobs paused on this workstation")
        elif local["mode"] == "worker":
            summary = "The coordinator checks workstation availability."
        else:
            summary, rows = workstation_snapshot(Store().workstation_reports(owner_id))
    except (OSError, sqlite3.Error, ValueError, KeyError, TypeError):
        summary, rows = "Workstation status is currently unavailable.", []
    with st.container(horizontal=True, vertical_alignment="center"):
        if summary in {"No workstations accepting jobs", "New jobs paused on this workstation"}:
            st.badge(summary, color="orange", icon=":material/pause_circle:")
        else:
            st.caption(summary)
        with st.popover("Workstations", icon=":material/computer:", on_change="rerun") as details:
            if details.open and local.get("mode") == "disabled" and local.get("accept_jobs"):
                # A local capacity probe can take several seconds. Only run it on demand.
                from mn_molecular_design_studio.cluster.capabilities import resources

                online, capacity = resources()
                if online:
                    st.caption(f"Local scheduler online · {capacity['cpu_free']:,} free CPU cores · "
                               + quantity(len(capacity["free_gpus"]), "free GPU"))
                else:
                    st.caption("Local scheduler unreachable.")
            if rows:
                st.table(rows, hide_index=True, border="horizontal")
            st.caption("Latest reports for your account. The scheduler checks tool and memory requirements "
                       "and assigns devices when work starts. Jobs may wait for capacity.")
            st.button("Refresh availability", key=prefix + "-refresh-workstations")


def _input_action(data, default="Configure input"):
    kind = data["kind"]
    if kind == "docked_pose_source" and data["params"].get("pose_input", "Docking scores") != "Docking scores":
        return "Choose saved step"
    if kind == "target" and data["params"].get("target_input") == "idr":
        return "Choose sequence"
    return {
        "target": "Choose structure", "structure_set_input": "Choose structures",
        "sequence_set_input": "Choose sequences", "compound_set_input": "Choose compounds",
        "md_source": "Choose MD results", "run_source": "Choose results",
        "molecule_source": "Choose proteins", "ligand_sdf_input": "Choose ligand",
        "docked_pose_source": "Set pose filters", "active_target": "Choose receptor",
        "interaction_reference": "Choose reference",
        "tile_prepare_library": "Choose library files", "tile_library_centroids": "Set up centroids",
    }.get(kind, default)


def show_problems(prefix, review, graph, open_editor, locate):
    """Keep issues and both possible fixes together, even for hidden supporting steps."""
    if review.ready:
        return
    labels = step_labels(graph)
    nodes = {node["id"]: node["data"] for node in graph["nodes"]}
    problems = {}

    def add(key, message, action):
        group = problems.setdefault(key, {"messages": [], "actions": set()})
        if message not in group["messages"]:
            group["messages"].append(message)
        group["actions"].add(action)

    for label, key, detail, missing in review.screening:
        if missing:
            if key:
                labels[key] = label
            add(key, detail, "configure")
    for issue in review.issues:
        add(issue.node_id, issue.message, issue.action)
    with st.container(horizontal=True, vertical_alignment="center"):
        guidance, color = review.guidance
        st.badge(guidance, color=color)
        if problems:
            st.caption(quantity(len(problems), "item") + " to resolve before running")
    for index, (node_id, problem) in enumerate(problems.items()):
        title, reason, fixes = st.columns([1.2, 3, 1.35], vertical_alignment="center")
        title.text(labels.get(node_id, "Pipeline"))
        for message in problem["messages"]:
            issue = next((i for i in review.issues if i.node_id == node_id and i.message == message), None)
            if issue and issue.unfinished:
                reason.info(message)
            elif issue and issue.invalid:
                reason.error(message)
            else:
                reason.warning(message)
        if node_id not in nodes or "connections" in problem["actions"]:
            target = node_id if node_id in nodes else None
            fixes.button("Show connections" if target else "Return to canvas",
                         key=f"{prefix}-run-locate-{index}", on_click=locate, args=(prefix, target))
        if node_id in nodes and "configure" in problem["actions"]:
            action = _input_action(nodes[node_id], "Edit step")
            if action == "Edit step" and any("docking box" in msg.lower() for msg in problem["messages"]):
                action = "Set docking box"
            fixes.button(action, key=prefix + "-run-input-" + node_id, width="stretch",
                         help=f"Configure {labels[node_id]}", on_click=open_editor, args=(prefix, node_id))


def show_readiness(check, *, graph, prefix, open_editor):
    from .cluster.workstation_access import DENIED

    if check.get("error"):
        st.error(check["error"])
        if check["error"] == DENIED or check["error"].startswith(("A saved worker ", "A saved GPU ")):
            labels = step_labels(graph)
            for node in graph["nodes"]:
                data = node["data"]
                if data["kind"] == "active_docking" and data["params"].get("worker_nodes"):
                    with st.container(horizontal=True, vertical_alignment="center"):
                        st.text(labels[node["id"]])
                        st.caption("Saved computers must be available to your account.")
                        st.button("Review computers", key=prefix + "-review-workers-" + node["id"],
                                  on_click=open_editor, args=(prefix, node["id"]))
        st.caption("Nothing was submitted. Resolve the issue and check readiness again.")
    elif check.get("valid"):
        if check.get("ready_to_run"):
            st.success("Connections and saved inputs verified. Compute is assigned separately.",
                       icon=":material/check_circle:")
        else:
            detail = check.get("file_validation") or "The assigned workstation checks saved files and runtime before starting."
            st.info("Connections and input selections verified. " + detail, icon=":material/info:")
        warnings = check.get("warnings") or []
        for warning in [warnings] if isinstance(warnings, str) else warnings:
            st.warning(str(warning))


def _setup_inputs(prefix, graph, review, rows, open_editor, owner_id, project_id):
    """Offer the actual source editors, including inputs embedded in the first tool."""
    from .pipeline_graph import accepts_trajectory_batch, consumer_kinds

    incoming = {edge["target"] for edge in graph["edges"] if not edge.get("loop_back")}
    sources = [n for n in graph["nodes"] if n["id"] not in incoming and n["data"].get("enabled", True)]
    nodes = {n["id"]: n["data"] for n in graph["nodes"]}
    labels = step_labels(graph)
    by_id = {row.node_id: row for row in rows}
    screen = {key: detail for _, key, detail, _ in review.screening}
    with st.container(border=True, gap="small"):
        st.subheader("Inputs", anchor=False)
        for node in sources:
            key, data = node["id"], node["data"]
            row = by_id.get(key)
            step = review.steps.get(key, {})
            selected = row.selection if row else None
            detail = " ".join(step.get("issues", [])) or screen.get(key)
            consumers = consumer_kinds(graph, key)
            if data["kind"] == "interaction_reference" and not detail:
                params = data["params"]
                detail = f'Native interactions · {params["analysis_run"]} · {params["analysis_item"]}'
            if data["kind"] == "docked_pose_source" and data["params"].get("source_step") and not detail:
                params = data["params"]
                detail = f'{params["pose_input"]} · {params["source_job"]} · {params["source_step"]}'
            if data["kind"] == "sequence_set_input" and not data["params"]["sequences"].strip():
                detail = "Select one or more protein sequences from Datasets."
            elif data["kind"] == "compound_set_input" and not data["params"]["compound_set_file"]:
                detail = "Select saved compounds or a collection from Datasets."
            elif data["kind"] == "structure_set_input" and not data["params"]["structure_paths"]:
                detail = "Select one or more structures from Datasets."
            elif data["kind"] == "target" and not data["params"]["target_pdb"] and data["params"]["target_input"] == "structure":
                detail = "Select a structure from Datasets. Connected steps share this target."
            elif data["kind"] == "molecule_source" and not (
                    data["params"].get("source_run_dir") or data["params"].get("grouped_inputs")):
                detail = ("Choose proteins with saved coordinates from Datasets for Foldseek."
                          if "foldseek" in consumers else "Choose proteins or complexes from Datasets.")
            elif data["kind"] == "run_source" and not data["params"].get("run_reference") and consumers & {"plip", "posebusters"}:
                detail = "Select a completed docking run and the poses to check in My Results."
            elif data["kind"] == "ligand_sdf_input" and not data["params"].get("ligand_sdf"):
                detail = "Choose the matching ligand SDF from Datasets."
            elif data["kind"] == "md_source" and not data["params"].get("source_run_dir") and not accepts_trajectory_batch(graph, key):
                detail = "Choose one production segment and its topology from My Results."
            if data["kind"] == "docked_pose_source" and not step.get("issues"):
                from .screening_workload import run_estimate

                try:
                    detail = run_estimate(graph, key, owner_id, project_id) or detail
                except (OSError, ValueError, KeyError, PermissionError):
                    detail = "Check access, scores, target and cutoff to estimate this selection."
            if not detail and selected:
                detail = selected.summary
                if selected.labels:
                    detail += " · " + " · ".join(selected.labels[:3])
                    if len(selected.labels) > 3:
                        detail += f" · +{len(selected.labels) - 3} more"
            title, value, action = st.columns([1.2, 2.7, 1.3], vertical_alignment="center")
            title.text(labels[key])
            value.text(detail or "Review the inputs in this step.")
            label = _input_action(data)
            action.button(label, key=prefix + "-setup-input-" + key, width="stretch",
                          on_click=open_editor, args=(prefix, key))
        for key, step in review.steps.items():
            if key in incoming and step["issues"]:
                title, value, action = st.columns([1.2, 2.7, 1.3], vertical_alignment="center")
                title.text(labels[key])
                value.text(" ".join(step["issues"]))
                label = _input_action(nodes[key], "Edit docking" if nodes[key]["kind"].startswith("tile_docking_") else "Edit step")
                action.button(label, key=prefix + "-setup-fix-" + key, width="stretch",
                              on_click=open_editor, args=(prefix, key))
        for issue in review.issues:
            if issue.node_id not in review.steps:
                st.info(issue.message)


def _show_sources(prefix, rows, labels, open_editor):
    sources = list(connected_sources(rows, labels))
    if not sources:
        return
    with st.container(key="run-sources", border=True, gap="small",
                      height=270 if len(sources) > 5 else "content"):
        st.markdown("**Selected inputs**")
        for key, detail, recipients in sources:
            with st.container(horizontal=True, vertical_alignment="center", gap="small"):
                destination = " → " + ", ".join(recipients) if recipients else ""
                st.html(f'<div class="source-route"><strong>{escape(labels[key])}</strong>'
                        f'<span>{escape(detail)}</span><span>{escape(destination)}</span></div>')
                st.button("Edit input", icon=":material/edit:", help="Edit input · " + labels[key],
                          key=prefix + "-source-edit-" + key, on_click=open_editor, args=(prefix, key))


def show_review(prefix, project_id, graph, review, open_editor, *, reuse, owner_id, search_jobs, basic=False,
                setup=False):
    def plain(text):
        # File, step and item names are text, even when they contain Markdown syntax.
        return re.sub(r"([\\\[\]<>*_~\x60$])", r"\\\1", text)

    def caption(text):
        st.caption(plain(text))

    def show_selection(selection, key):
        caption(selection.summary)
        if selection.labels:
            limit = 12
            pages = (len(selection.labels) + limit - 1) // limit
            start = 0
            if pages > 1:
                page_key = f"{prefix}-review-page-{graph['id']}-{key}-{pages}"
                page = st.number_input(f"Input page of {pages:,}", 1, pages, key=page_key, width=165)
                start = (page - 1) * limit
            caption(" · ".join(selection.labels[start:start + limit]))

    rows = execution_rows(review, read_path=dataset_structure_input.readable_input_path, names=graph_structure_names(graph, project_id))
    if setup:
        _setup_inputs(prefix, graph, review, rows, open_editor, owner_id, project_id)
    if not rows:
        if setup:
            st.info("Open the canvas to finish connecting steps before estimating the work.")
        return ""
    reuse_labels, reuse_summary = ({}, "") if setup else reuse_plan(
        rows, graph, reuse=reuse, owner_id=owner_id, project_id=project_id, search_jobs=search_jobs)
    by_id = {row.node_id: row for row in rows}
    labels = step_labels(graph)
    main = [row for row in rows if row.main]
    with st.container(horizontal=True, vertical_alignment="center"):
        st.subheader("Methods and batches" if setup else "What will run", anchor=False, width="content")
        st.caption(overview(rows))
        if main and len(main) < len(rows):
            show_all = st.toggle("All steps", key=f"{prefix}-all-steps-{graph['id']}",
                                 help="Include input sources, routing, screening rounds and Results.")
            if not show_all:
                rows = main
    st.html(_REVIEW_STYLE)
    if setup:
        st.caption("Open a row to check its connected inputs and edit the tool settings.")
    else:
        _show_sources(prefix, by_id.values(), labels, open_editor)
        st.caption("Open a step to review its inputs and settings. Estimates show the work before any reuse.")
    scheduler_key = f"{prefix}-{graph['id']}-scheduled-step"
    screening = {key: (label, detail) for label, key, detail, missing in review.screening if not missing}
    with st.container(key="run-review-grid", gap=None):
        st.html('<div class="run-review-head"><span>Step</span><span>Input</span>'
                '<span>Batch size</span><span>Expected work</span><span>Per job</span></div>')
        for row in rows:
            node_id, data, step = row.node_id, row.data, row.step
            selection, connections = row.selection, row.connections
            batch = "Tool managed" if row.batch == "Native" else row.batch
            values = [labels[node_id], row.inputs, batch, row.work, row.compute]
            heading = " ".join(f"**{plain(' '.join(value.split()) or '—')}**" for value in values)
            with st.expander(heading):
                with st.container(horizontal=True, vertical_alignment="center"):
                    caption(" · ".join([step["status"], *step["outputs"]]))
                    if node_id in reuse_labels:
                        caption(reuse_labels[node_id])
                    if row.note:
                        caption(row.note)
                    if row.partition:
                        caption(row.partition)
                left, right = st.columns(2, gap="large")
                with left:
                    st.markdown("**Inputs**")
                    if selection and not (selection.unavailable and step["issues"]):
                        show_selection(selection, node_id)
                    # Include the underlying datasets for assembled prediction inputs.
                    sources = [by_id[src["id"]] for route in step["inputs"].values() for src in route["sources"]
                               if src["enabled"] and not src["feedback"] and src["id"] in by_id]
                    extra = [item for source in sources if source.data["kind"] == "cofold_input"
                             for item in source.connections]
                    for index, (origin, source_selection) in enumerate(connections + extra):
                        st.text(origin)
                        if source_selection:
                            show_selection(source_selection, f"{node_id}-{index}")
                        else:
                            st.caption("Input details resolve when the source step runs.")
                    if node_id in screening and not step["issues"]:
                        label, detail = screening[node_id]
                        caption(f"{label} · {detail}")
                native, scheduler, editor = step["native"], step["scheduler"], step["editor"]
                enabled = data.get("enabled", True) and not data.get("retained_run_dir")
                with right:
                    st.markdown("**Settings and resources**")
                    if row.resources:
                        caption(("Per job · " if row.main and enabled else "") + row.resources)
                    if selection and selection.expected_samples is not None:
                        caption(f"Requested prediction samples · {selection.expected_samples:,}")
                    if row.settings:
                        caption(" · ".join(row.settings))
                    if enabled:
                        for label, value in native:
                            caption(f"{label} · {value:,}" if value is not None else f"{label} · Tool default")
                        if scheduler:
                            caption(scheduler)
                    if values := list(setting_values(data)):
                        with st.popover("View settings"):
                            st.table(values, hide_index=True, height=300, border="horizontal")
                            st.caption("Open the step to review all settings and inputs.")
                    elif not (row.resources or row.settings or scheduler or native):
                        st.caption("Uses the connected inputs and saved configuration.")
                with st.container(horizontal=True):
                    if setup:
                        st.button("Edit step", key=prefix + "-setup-edit-" + node_id,
                                  on_click=open_editor, args=(prefix, node_id))
                    elif node_id in screening and not step["issues"]:
                        st.button("Configure", key=prefix + "-run-input-" + node_id,
                                  on_click=open_editor, args=(prefix, node_id))
                    elif native and enabled and not basic:
                        st.button("Edit tool batching", key=f"{prefix}-run-tool-batch-{node_id}",
                                  on_click=open_editor, args=(prefix, node_id))
                    elif node_id not in screening:
                        st.button("Edit step", key=f"{prefix}-run-edit-{node_id}",
                                  on_click=open_editor, args=(prefix, node_id))
                    if editor and enabled and not basic:
                        st.button("Edit scheduler batching", key=f"{prefix}-run-scheduler-batch-{node_id}",
                                  on_click=st.session_state.update, args=({prefix + "-resources-open": True,
                                      scheduler_key: node_id if editor == "step" else None},))
    if not setup and any(row.batch not in {"—", "Native"} for row in rows):
        st.caption("Inherited sizes follow the parent step. Tool batches can run inside one job. "
                   "≈ marks an estimate that depends on upstream results.")
    unavailable = [plain(labels[row.node_id]) for row in by_id.values()
                   if row.selection and row.selection.unavailable and not row.step["issues"]]
    if unavailable:
        st.warning("Preview unavailable for " + ", ".join(unavailable) +
                   ". Use Check readiness to verify saved inputs. Some files are checked on their owning workstation.")
    return reuse_summary
