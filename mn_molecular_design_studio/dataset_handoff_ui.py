"""Launch editable inputs from the same authorized memberships as the Datasets picker."""
from __future__ import annotations

import os
import uuid

import streamlit as st

from . import auth, dataset_picker, datasets, docking_preparations, selection_ui
from .selection_destinations import NODES, Routes
from .database_actions_ui import ERRORS, read_only_workspace
from .project_lifecycle import project_writable

_LABELS = {"structure": "Structures · PDB / mmCIF", "protein": "Protein sequences",
           "small_molecule": "Compounds · SMILES"}


def inputs(database, user, project, group_id, cache=None):
    auth.require_project_access(user, project)
    groups = dataset_picker._datasets(database, user, project, cache=cache)
    if group_id not in groups:
        raise PermissionError("This dataset is no longer available for the selected project.")
    group = groups[group_id]
    choices = {}
    for kind in _LABELS:
        records = dataset_picker.options(database, user, project, kind, dataset_id=group_id,
                                        groups={group_id: group}, limit=100_001)
        if len(records) > 100_000:
            raise ValueError("Select up to 100,000 inputs at a time for direct reuse.")
        if records:
            choices[kind] = list(records.values())
    return group, choices


def _target_chains(path):
    from .target_editor import _mmcif_sequence_entries_by_chain, _sequence_entries_by_chain

    chains = (_mmcif_sequence_entries_by_chain(path) if path.suffix.lower() in {".cif", ".mmcif"}
              else _sequence_entries_by_chain(path.read_text()))
    if not chains:
        raise ValueError("This file has no protein chains. Choose a protein structure for the target.")
    return ",".join(chains)


def _node(database, user, project, kind, records):
    from . import pipeline_molecule_inputs

    node = NODES[kind]
    if kind == "small_molecule":
        members = [(row["group_id"], row["molecule_id"]) for row in records]
        snapshot = database.compound_member_snapshot(user, members, project_id=project)
        params = {"compound_set_file": snapshot["path"]}
    elif kind == "protein":
        text = dataset_picker.sequence_text(records)
        pipeline_molecule_inputs.sequence_collection(text)
        params = {"sequences": text}
    else:
        paths = [database.structure_file(user, row["structure_id"]) for row in records]
        params = {"structure_paths": [str(path) for path in paths]}
        if len(paths) == 1:
            path = paths[0]
            node = "target"
            params = {"target_pdb": str(path), "target_chains": _target_chains(path),
                      "target_source_structure_id": records[0]["structure_id"],
                      "target_source_molecule_id": records[0]["molecule_id"]}
    return node, params


def pipeline_inputs(database, user, project, name, chosen):
    return input_graph(name, [(*_node(database, user, project, kind, records), None)
                              for kind, records in chosen.items()])


def input_graph(name, sources):
    from . import pipeline_graph

    nodes = []
    for node, params, label in sources:
        data = {"kind": node, "label": label or pipeline_graph.NODE_CATALOG[node]["label"], "params": params}
        nodes.append({"id": node, "type": "studio", "position": {"x": 80 + 320*len(nodes), "y": 80},
                      "data": data})
    return pipeline_graph.clean_graph({"schema_version": pipeline_graph.SCHEMA, "id": uuid.uuid4().hex,
        "name": name[:80], "nodes": nodes, "edges": [], "viewport": {"x": 0, "y": 0, "zoom": 1}})


def with_inputs(canvas, inputs):
    """Fork the open draft and keep every existing node, edge and setting."""
    from . import pipeline_graph

    copy = pipeline_graph.clean_graph(canvas)
    copy.update(id=inputs["id"], name=("Copy of " + copy["name"])[:160])
    top = max((n["position"]["y"] for n in copy["nodes"]), default=0) + 360
    ids = {node["id"]: node["id"] + "_" + uuid.uuid4().hex[:8] for node in inputs["nodes"]}
    for node in inputs["nodes"]:
        position = node["position"]
        copy["nodes"].append({**node, "id": ids[node["id"]],
                              "position": {**position, "y": top + position["y"]}})
    for edge in inputs["edges"]:
        copy["edges"].append({**edge, "id": uuid.uuid4().hex, "source": ids[edge["source"]],
                              "target": ids[edge["target"]]})
    return pipeline_graph.clean_graph(copy)


def sharing_notice():
    st.caption("Preparing inputs starts no job. When you submit, project members can see the run and its "
               "included inputs. The original dataset keeps its sharing settings.")


def open_pipeline_button(project, *, ready):
    canvas = st.session_state.get(f"visual-pipeline-{project}-graph")
    if canvas or st.session_state.get("pipeline-pending-draft"):
        if canvas:
            st.radio("Open inputs in", ["Copy of current canvas", "New canvas"], horizontal=True,
                     key="reuse-pipeline-mode-" + project)
        ready = st.checkbox("Leave the current canvas. Save any changes you want to keep first.") and ready
    return st.button("Open pipeline", type="primary", key="reuse-pipeline", disabled=not ready)


def open_pipeline(project, graph):
    canvas = st.session_state.get(f"visual-pipeline-{project}-graph")
    if canvas and st.session_state.get("reuse-pipeline-mode-" + project) == "Copy of current canvas":
        graph = with_inputs(canvas, graph)
    from .database_selections import queue_pipeline
    queue_pipeline(project, graph)
    st.rerun(scope="app")


def _pipeline(database, user, project, group, choices, allowed, *, from_results=False):
    sharing_notice()
    allowed = list(allowed)
    if not allowed or ("small_molecule" in choices and "small_molecule" not in allowed and from_results):
        st.info("Your current menu has no compatible input nodes for this selection.")
        return
    default = allowed if len(allowed) == 1 else []
    if from_results and len(allowed) > 1:
        default = allowed if "small_molecule" in allowed else ["structure"]
    selected = st.multiselect("Inputs to add", allowed, default=default,
        format_func=lambda k: f"{_LABELS[k]} ({len(choices[k]):,})")
    if not selected:
        st.info("Choose at least one input type above to open the pipeline.")
    st.caption("Each choice adds one input node. Use + on the canvas to connect a step, then add Results.")
    ready = bool(selected)
    if from_results and "small_molecule" in choices and "small_molecule" not in selected:
        st.info("Include compounds to carry your selected records into the pipeline.")
        ready = False
    if open_pipeline_button(project, ready=ready):
        graph = pipeline_inputs(database, user, project, group["name"], {k: choices[k] for k in selected})
        open_pipeline(project, graph)


def _tool(database, user, project, group, choices, tools, *, source_receptor=False):
    from . import database_selections

    kinds = list(tools)
    if not kinds:
        st.info("No compatible tools in your current menu. The dataset is still available in the Datasets picker.")
        return
    input_field, tool_field = st.columns(2)
    kind = input_field.selectbox("Input", kinds, format_func=lambda k: f"{_LABELS[k]} ({len(choices[k]):,})")
    rows = choices[kind]
    workflow = tool_field.selectbox("Tool", list(tools[kind]), format_func=tools[kind].get)
    receptor_id = None
    if kind == "small_molecule" and workflow in docking_preparations.WORKFLOWS and "structure" in choices:
        targets = choices["structure"]
        target = st.selectbox("Receptor from this dataset (optional)", range(len(targets)),
            index=0 if source_receptor and len(targets) == 1 else None,
            placeholder="Choose later in the tool", format_func=lambda i: f"{i+1} · {targets[i]['label']}")
        if target is not None:
            receptor_id = targets[target]["structure_id"]
    elif kind == "structure":
        index = st.selectbox("One receptor structure", range(len(rows)), index=None if len(rows) > 1 else 0,
            format_func=lambda i: f"{i+1} · {rows[i]['label']}")
        rows = [rows[index]] if index is not None else []
    elif kind == "protein":
        st.caption("Each protein record includes its other saved molecular components. No coordinates are sent.")
    sharing_notice()
    if st.button("Open tool", type="primary", disabled=not rows, key="reuse-tool"):
        ids = [row["molecule_id"] for row in rows]
        view = datasets.DatasetView(database, group["id"], saved_results=group["source_kind"] == "results",
                                    structure_ids=[r["structure_id"] for r in rows] if kind == "structure" else None)
        target = rows[0]["structure_id"] if kind == "structure" else receptor_id
        if target:
            _target_chains(view.structure_file(user, target))
        database_selections.open_in_tool(view, user, ids, workflow, project, receptor_id=receptor_id)
        st.rerun(scope="app")


def writable(database=None):
    from .runtime import app_home

    return (not read_only_workspace() and not os.getenv("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip()
            and (database is None or database.root.resolve() == (app_home() / "database").resolve()))


def _analysis(database, user, project, group, records, methods):
    from . import database_selections

    action = st.selectbox("Analysis method", list(methods), format_func=methods.get)
    selection_ui.analysis_notice(action)
    sharing_notice()
    if st.button("Review analysis", type="primary"):
        view = datasets.DatasetView(database, group["id"], saved_results=group["source_kind"] == "results")
        database_selections.open_in_tool(view, user, [r["id"] for r in records], action, project,
                                         structures=selection_ui.exact_versions(records))
        st.rerun(scope="app")


def _review_versions(choices, group_id):
    rows = choices.get("structure", [])
    if not rows:
        return
    if len(rows) == 1:
        st.caption("Selected structure · " + rows[0]["label"])
        return
    with st.expander(f"Review {len(rows):,} structure versions"):
        if len(rows) <= 200:
            by_id = {r["structure_id"]: r for r in rows}
            keep = st.multiselect("Structures to retain", list(by_id), default=list(by_id),
                format_func=lambda k: by_id[k]["label"] + " · " + k[-8:], key="reuse-versions-" + group_id)
            if keep:
                choices["structure"] = [by_id[k] for k in keep]
            else:
                del choices["structure"]
        else:
            st.caption("All versions are included. For a subset, select records in the dataset table.")
            st.dataframe([{"Version": r["label"], "ID": r["structure_id"]} for r in rows], hide_index=True)


def _records(choices):
    rows = {}
    for kind in ("protein", "small_molecule", "structure"):
        for member in choices.get(kind, []):
            mid = member["molecule_id"]
            row = rows.setdefault(mid, {"id": mid, "components": member["components"], "structures": []})
            if kind == "structure":
                row["structures"].extend(member["structures"])
    return list(rows.values())


@st.dialog("Use selected data", width="large")
def _destination(user, projects, group_id):
    from . import tool_presets_ui
    from .database_ui import _projects
    from .workspace import validate_project_id

    if not writable():
        st.warning("Open your writable Studio library to continue.")
        return
    try:
        database = dataset_picker.library()
        source = database.group(group_id, user)
        projects = [p for p in projects if project_writable(p) and datasets.in_scope(source, user, p["id"])]
        if not projects:
            st.info("Create or join a writable project with access to this dataset first.")
            return
        project = _projects(projects, "reuse-dataset-project", optional=len(projects) > 1,
                            empty_label="Choose a project")
        if not project:
            return
        validate_project_id(project)
        group, choices = inputs(database, user, project, group_id, st.session_state.setdefault("datasets-summary-cache", {}))
        _review_versions(choices, group_id)
        counts = {k: len(v) for k, v in choices.items()}
        amounts = " · ".join(f"{_LABELS[k].split(' · ')[0]} ({n:,})" for k, n in counts.items())
        count = group["molecule_count"]
        selection_ui.summary("Dataset · " + group["name"],
            f"{count:,} {'member' if count == 1 else 'members'} · " + (amounts or "No supported inputs"))
        st.caption("Choose which input types to use. The original dataset and its linked results stay unchanged.")
        menu = selection_ui.menu(tool_presets_ui.current_preset(user))
        tools, nodes = menu.collection(counts)
        records = _records(choices)
        complete = records and len(records) == count
        analyses = menu.records(records) if complete else Routes({}, {}, {})
        routes = Routes(tools, nodes, analyses.analyses, analyses.hint)
        target = selection_ui.destination(routes, "dataset-destination-" + group_id,
            analysis_reason="" if complete else "Select compatible records in the dataset table to analyse a subset.")
        if target == "pipeline":
            _pipeline(database, user, project, group, choices, nodes)
        elif target == "tool":
            _tool(database, user, project, group, choices, tools)
        elif target == "analysis":
            _analysis(database, user, project, group, records, analyses.analyses)
    except ERRORS as exc:
        st.warning(f"Could not open these inputs. {exc}")


def buttons(database, user, projects, group_id, *, whole_dataset=False):
    if not writable(database):
        return
    label = "Use entire dataset" if whole_dataset else "Use selected data"
    if st.button(label, icon=":material/arrow_forward:", key="dataset-use-" + group_id):
        _destination(user, projects, group_id)
