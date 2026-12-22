"""Launch editable inputs from the same authorized memberships as the Datasets picker."""
from __future__ import annotations

import os
import uuid

import streamlit as st

from . import auth, dataset_picker, datasets
from .database_actions_ui import ERRORS, read_only_workspace
from .project_lifecycle import project_writable

_DOCKING = {"ligand.docking.vina": "AutoDock Vina", "ligand.docking.gnina": "GNINA",
            "ligand.docking.unidock_pro": "Uni-Dock Pro", "ligand.docking.rosetta_ligand": "RosettaLigand"}
_LABELS = {"structure": "Structures · PDB / mmCIF", "protein": "Protein sequences",
           "small_molecule": "Compounds · SMILES"}
_NODES = {"structure": "structure_set_input", "protein": "sequence_set_input",
          "small_molecule": "compound_set_input"}


def inputs(database, user, project, group_id, cache=None):
    auth.require_project_access(user, project)
    groups = dataset_picker._datasets(database, user, project, cache=cache)
    if group_id not in groups or groups[group_id]["source_kind"] != "results":
        raise PermissionError("This dataset is no longer available for the selected project.")
    group = groups[group_id]
    choices = {}
    for kind in _LABELS:
        records = dataset_picker.options(database, user, project, kind, dataset_id=group_id,
                                        groups={group_id: group}, limit=100_001)
        if len(records) > 100_000:
            raise ValueError("Choose a smaller shortlist for direct reuse.")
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

    node = _NODES[kind]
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
    st.session_state.pop("visual-pipeline-shared-template-open", None)
    st.session_state["pipeline-pending-draft"] = {"project_id": project, "graph": graph}
    st.session_state.setdefault("project-pending-selection", {})["visual-pipeline-project-id"] = project
    st.session_state.update({"pipeline-workspace-view": "Node canvas", "page": "Pipelines"})
    st.rerun(scope="app")


def _pipeline(database, user, project, group, choices, preset, *, from_results=False):
    sharing_notice()
    allowed = []
    for kind, rows in choices.items():
        node = "target" if kind == "structure" and len(rows) == 1 else _NODES[kind]
        if preset is None or node in preset["nodes"]:
            allowed.append(kind)
    if not allowed or ("small_molecule" in choices and "small_molecule" not in allowed and from_results):
        st.info("Your current menu has no compatible input nodes for this selection.")
        return
    default = allowed if len(allowed) == 1 else []
    if from_results and len(allowed) > 1:
        default = allowed if "small_molecule" in allowed else ["structure"]
    selected = st.multiselect("Inputs to add", allowed, default=default,
        format_func=lambda k: f"{_LABELS[k]} ({len(choices[k]):,})")
    st.caption("Each choice adds one input node. Use + on the canvas to connect a step, "
               "then add Results. The canvas flags unconnected inputs until then.")
    ready = bool(selected)
    if from_results and "small_molecule" in choices and "small_molecule" not in selected:
        st.info("Include compounds to carry your selected records into the pipeline.")
        ready = False
    if open_pipeline_button(project, ready=ready):
        graph = pipeline_inputs(database, user, project, group["name"], {k: choices[k] for k in selected})
        open_pipeline(project, graph)


def _tool(database, user, project, group, choices, preset, *, source_receptor=False):
    from . import database_selections, tool_presets_ui

    tiles, _ = tool_presets_ui.tile_rows(preset)
    visible = {workflow for tile in tiles for workflow in tile.get("workflow_ids", [])}
    docking = {k: v for k, v in _DOCKING.items() if k in visible}
    boltz = any(row.get("optimized_engine") == "boltz2" for row in tiles)
    tools = {}
    if "small_molecule" in choices:
        tools["small_molecule"] = {**docking, **({"boltz2": "Boltz-2"} if boltz else {})}
    if "protein" in choices and boltz:
        tools["protein"] = {"boltz2": "Boltz-2"}
    if "structure" in choices and docking and not source_receptor:
        tools["structure"] = {k + ":receptor": v for k, v in docking.items()}
    kinds = [k for k in tools if tools[k]]
    if not kinds:
        st.info("No compatible tools in your current menu. The dataset is still available in the Datasets picker.")
        return
    input_field, tool_field = st.columns(2)
    kind = input_field.selectbox("Input", kinds, format_func=lambda k: f"{_LABELS[k]} ({len(choices[k]):,})")
    rows = choices[kind]
    workflow = tool_field.selectbox("Tool", list(tools[kind]), format_func=tools[kind].get)
    receptor_id = None
    if kind == "small_molecule" and workflow in docking and "structure" in choices:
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
        view = datasets.DatasetView(database, group["id"], saved_results=True,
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


@st.dialog("Use dataset", width="large")
def _destination(user, projects, group_id, pipeline):
    from . import tool_presets_ui
    from .database_ui import _projects
    from .workspace import validate_project_id

    if not writable():
        st.warning("Open your writable Studio library to continue.")
        return
    projects = [p for p in projects if project_writable(p)]
    project = _projects(projects, "reuse-dataset-project", optional=len(projects) > 1)
    if not project:
        return
    try:
        validate_project_id(project)
        database = dataset_picker.library()
        group, choices = inputs(database, user, project, group_id, st.session_state.setdefault("datasets-summary-cache", {}))
        st.text(f"{group['name']} · {group['molecule_count']:,} dataset members")
        st.caption("Only the chosen input types from this dataset will be used. Review settings before submitting.")
        preset = tool_presets_ui.current_preset(user)
        if pipeline:
            _pipeline(database, user, project, group, choices, preset)
        else:
            _tool(database, user, project, group, choices, preset)
    except ERRORS as exc:
        st.warning(f"Could not open these inputs. {exc}")


def buttons(database, user, projects, group_id, *, whole_dataset=False):
    if not writable(database):
        return
    if whole_dataset:
        st.caption("Use the whole dataset", width="content")
    if st.button("Use in tool", icon=":material/build:", key="dataset-to-tool"):
        _destination(user, projects, group_id, False)
    if st.button("Use in pipeline", icon=":material/account_tree:", key="dataset-to-pipeline"):
        _destination(user, projects, group_id, True)
