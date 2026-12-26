"""Read-only MolView previews from the exact ports feeding a pipeline step."""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import hashlib
from itertools import islice
import json
import re
from pathlib import Path

import streamlit as st

from mn_molecular_design_studio.dataset_structure_input import COORDINATE_FORMATS, readable_input_path
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, clean_graph, connected_target


CANDIDATE_TYPES = {"backbone", "sequence", "prediction", "candidates", "ligand_pose_evidence"}
STRUCTURE_TYPES = CANDIDATE_TYPES | {"prepared_complex", "prepared_amber_system", "md_trajectory", "ligand_sdf", "molecule_task", "docking_result", "structure_set"}
FORMATS = (*COORDINATE_FORMATS, "sdf")
PREVIEW_BYTES = 8 * 1024 * 1024
PREVIEW_CHOICES = 40
SAVED_COLLECTIONS = {"design_source", "generation_source", "backbone_source", "project_design_source", "molecule_source"}


@dataclass(frozen=True)
class Structure:
    path: Path
    label: str
    receptor: Path | None = None
    archive_member: str = ""


@dataclass(frozen=True)
class ConnectedInput:
    edge_id: str
    source: dict
    artifact_type: str
    port_label: str
    output: dict | None = None
    run_code: str = ""
    run_root: Path | None = None
    run_created_at: str = ""


def _structure_edges(node, graph):
    nodes = {item["id"]: item["data"] for item in graph["nodes"] if item["data"].get("enabled", True)}
    edges = []
    for edge in graph["edges"]:
        source = nodes.get(edge["source"])
        if edge["target"] != node["id"] or source is None or edge.get("loop_back"):
            continue
        handle = edge.get("sourceHandle", "out")
        port = next((p for p in NODE_CATALOG[source["kind"]]["outputs"] if p["id"] == handle), None)
        if port and (port["type"] in STRUCTURE_TYPES
                     or port["type"] == "target" and edge.get("targetHandle") == "structures"):
            edges.append((edge, source, port))
    return edges


def _lineage(graph, *, normalize=None):
    from mn_molecular_design_studio.cluster.workstation_access import automatic_graph

    graph = clean_graph(automatic_graph(graph))
    nodes = {node["id"]: node["data"] for node in graph["nodes"]}
    parents = {node: [] for node in nodes}
    for edge in graph["edges"]:
        if not edge.get("loop_back"):
            parents[edge["target"]].append(edge)
    calculating = set()

    @lru_cache(maxsize=None)
    def signature(node_id):
        if node_id in calculating:
            raise ValueError("Cycle in pipeline.")
        calculating.add(node_id)
        try:
            settings = {key: value for key, value in nodes[node_id].items() if key not in {"label", "description"}}
            if normalize is not None:
                settings = normalize(settings)
            upstream = [[edge["source"], edge.get("sourceHandle", "out"), edge.get("targetHandle", "in"),
                         signature(edge["source"])] for edge in parents[node_id]]
            payload = json.dumps([settings, upstream], sort_keys=True, separators=(",", ":"))
            return hashlib.sha256(payload.encode()).hexdigest()
        finally:
            calculating.remove(node_id)

    return signature


def _matching_output(edge, current, previous, execution):
    node_id = edge["source"]
    state = execution.get("nodes", {}).get(node_id) or {}
    if state.get("status") not in {"completed", "cached", "partial"}:
        return None
    try:
        if current(node_id) != previous(node_id):
            return None
    except (KeyError, ValueError, RecursionError):
        return None
    output = state.get("output") or {}
    handle = edge.get("sourceHandle", "out")
    return (output.get("port_outputs") or {}).get(handle, output if handle == "out" else None)


def _path(value, *, root=None):
    if not value:
        return None
    try:
        return resolve_stored_path(value, run_dir=root, must_exist=True)
    except (OSError, ValueError, RuntimeError):
        return None


def _recorded_run(job, graph_id):
    if not (root := _path(job.get("run_dir"))):
        return None
    snapshot = read_json(root / "graph_snapshot.json", preserve_foreign=True)
    if not snapshot:
        snapshot = (read_json(root / "input.json", preserve_foreign=True).get("params") or {}).get("graph") or {}
    if snapshot.get("id") != graph_id:
        return None
    try:
        previous = _lineage(snapshot)
    except (KeyError, ValueError):
        return None
    return root, read_json(root / "graph_execution.json", preserve_foreign=True), previous


def reuse_candidates(graph, node_ids, owner_id, project_id, search_jobs):
    """Bound the preview to recent accessible runs and existing local cache receipts.

    Only the runner can verify effective parameters, input contents and runtime
    identity. Never open past scientific outputs or treat a hint as a cache hit.
    """
    from mn_molecular_design_studio.pipeline_graph import scope_root

    if not (owner_id and project_id and search_jobs):
        return None
    found = {}
    try:
        cache = scope_root(owner_id, project_id) / "cache"
        if not node_ids or not cache.is_dir():
            return found
        current = _lineage(graph)
        jobs = search_jobs(project_id=project_id, task_group="campaign", tools=["visual_pipeline"],
                           limit=20, cursor=None)
        for job in jobs["items"][:20]:
            record = _recorded_run(job, graph["id"])
            if not record:
                continue
            _, execution, previous = record
            for key in node_ids - found.keys():
                state = execution.get("nodes", {}).get(key) or {}
                receipt = state.get("fingerprint")
                if state.get("status") not in {"completed", "cached"} or not re.fullmatch("[0-9a-f]{64}", str(receipt)):
                    continue
                try:
                    if current(key) == previous(key) and (cache / f"{receipt}.json").is_file():
                        found[key] = job.get("job_code") or ""
                except KeyError:
                    continue
            if len(found) == len(node_ids):
                break
    except (OSError, ValueError, RuntimeError, TypeError, KeyError, AttributeError):
        return None
    return found


def _run_outputs(graph, edges, project_id, search_jobs):
    """Choose the latest recorded matching output for each source and port."""
    try:
        current = _lineage(graph)
    except (KeyError, ValueError):
        return {}
    pending = {edge["id"]: edge for edge, _, _ in edges}
    found = {}
    cursor = None
    while pending:
        page = search_jobs(project_id=project_id, task_group="campaign", tools=["visual_pipeline"], limit=50, cursor=cursor)
        for job in page["items"]:
            record = _recorded_run(job, graph["id"])
            if not record:
                continue
            root, execution, previous = record
            for key, edge in list(pending.items()):
                if (output := _matching_output(edge, current, previous, execution)) is not None:
                    found[key] = (output, job.get("job_code") or root.name, root, job.get("created_at") or "")
                    del pending[key]
            if not pending:
                break
        cursor = page.get("next_cursor")
        if not cursor:
            break
    return found


def connected_inputs(node, graph, project_id, search_jobs):
    edges = _structure_edges(node, graph)
    try:
        records = _run_outputs(graph, edges, project_id, search_jobs) if edges and project_id else {}
    except (OSError, RuntimeError, ValueError, KeyError):
        records = {}
    inputs = []
    for edge, source, port in edges:
        if source["kind"] == "cofold_input":
            target = connected_target(graph, edge["source"], handle="target")
            if target:
                source = {**source, "params": {**source["params"], "target_pdb": target["target_pdb"]}}
        elif source["kind"] == "binder_context" and port["type"] == "target":
            target = connected_target(graph, node["id"], handle="structures")
            if target:
                source = {**source, "params": {**source["params"], "target_pdb": target["target_pdb"]}}
        inputs.append(ConnectedInput(edge["id"], source, port["type"], port["label"], *records.get(edge["id"], ())))
    return inputs


def _candidate_rows(output, *, read_path=None):
    root = _path(output.get("run_dir"))
    path = (read_path or readable_input_path)(_path(output.get("candidates_jsonl"), root=root), ("jsonl",))
    if path is None:
        return
    try:
        with path.open("rb") as stream:
            remaining = PREVIEW_BYTES
            while line := stream.readline(remaining + 1):
                remaining -= len(line)
                if remaining < 0:
                    break
                try:
                    row = json.loads(line)
                except ValueError:
                    continue
                if isinstance(row, dict) and row.get("candidate_id"):
                    yield row
    except OSError:
        return


def observed_candidates(inputs):
    """Supply Filter's measurement list from the same matching runs as MolView."""
    rows = (row for item in inputs if item.output and item.artifact_type in CANDIDATE_TYPES
            for row in _candidate_rows(item.output) if isinstance(row.get("metrics"), dict))
    return list(islice(rows, 5_000))


def _candidate_structures(output, *, selected_ids=None, read_path=None):
    root = _path(output.get("run_dir"))
    choices = []
    for row in _candidate_rows(output, read_path=read_path):
        identifier = row["candidate_id"]
        if selected_ids is not None and identifier not in selected_ids:
            continue
        raw = row.get("raw_metadata") or {}
        source = _path(raw.get("source_run_dir")) if isinstance(raw, dict) else None
        docked_pose = isinstance(raw, dict) and raw.get("artifact_kind") == "protein_ligand_pose"
        for field in ("complex_pdb", "binder_pdb"):
            structure = _path(row.get(field), root=root) or (_path(row.get(field), root=source) if source else None)
            if structure and structure.suffix.lower().lstrip(".") in (*FORMATS, "pdbqt") and structure.is_file():
                receptor = _path(row.get("target_pdb"), root=root) if docked_pose else None
                choices.append(Structure(structure, str(identifier), receptor=receptor))
                break
        if len(choices) >= PREVIEW_CHOICES:
            break
    return choices


def _md_structures(output, *, read_path=None):
    choices = []
    for item in (output.get("md_sources") or [output])[:PREVIEW_CHOICES]:
        pair = item.get("md_source") or {}
        topology = _path(pair.get("topology_path"))
        if topology is None:
            continue
        label = (item.get("source_metadata") or {}).get("label") or topology.name
        if topology.suffix.lower().lstrip(".") in COORDINATE_FORMATS:
            choices.append(Structure(topology, label + " · topology"))
        else:
            from mn_molecular_design_studio.md_sources import production_structure

            run = _path(pair.get("source_run_dir"))
            trajectory = (read_path or readable_input_path)(pair.get("trajectory_path"), ("dcd", "xtc", "trr", "nc", "netcdf", "h5", "hdf5"))
            if run and trajectory:
                endpoints = item.get("source_metadata") or {}
                paths = [endpoints["source_result_path"]] if endpoints.get("source_result_path") else [
                    "artifacts/md/result.json", "result.json",
                ]
                for report in paths:
                    if structure := production_structure(run, trajectory, report):
                        choices.append(Structure(structure, label + " · saved production structure"))
                        break
    return choices


def _docking_structures(root, row=None, *, read_path=None):
    if root is None:
        return []
    from mn_molecular_design_studio.engine.workflow_engine.workflows.quality_ligands import docking_pose_options
    from mn_molecular_design_studio.logical_runs import reference

    reader = read_path or readable_input_path
    scores = reader(root / "artifacts/docking_scores.csv", ("csv",))
    compounds = reader(root / "artifacts/input/compound_set.json", ("json",))
    if any(path is None or path.stat().st_size > PREVIEW_BYTES for path in (scores, compounds)):
        return []
    options = docking_pose_options(
        root, scores_text=scores.read_text(encoding="utf-8-sig"), compound_set_payload=compounds.read_bytes(),
        source_job_reference=reference(row) if row else "", source_node_id=str(row.get("node_id") or "") if row else "",
    )
    selected = set(row.get("selected_pose_ids") or ()) if row else None
    return [
        Structure(Path(pose["pose_path"]), pose["label"], receptor=Path(pose["receptor_path"]))
        for pose in options if pose["available"] and (selected is None or pose["pose_id"] in selected)
    ][:PREVIEW_CHOICES]


def _structures(output, artifact_type, run_root=None, *, read_path=None):
    if artifact_type == "structure_set":
        return [Structure(path, path.name) for value in (output.get("structure_paths") or [])[:PREVIEW_CHOICES]
                if (path := _path(value, root=run_root)) is not None]
    if artifact_type == "target":
        value = (output.get("target") or {}).get("target_pdb")
        return [Structure(path, path.name)] if (path := _path(value, root=run_root)) else []
    if artifact_type in CANDIDATE_TYPES:
        structures = _candidate_structures(output, read_path=read_path)
        from mn_molecular_design_studio.cluster.config import identity

        rows = output.get("run_sources") or []
        local = identity() if rows else None
        for row in rows[:PREVIEW_CHOICES]:
            root = _path(row.get("run_dir")) if row.get("node_id") == local else None
            if root and len(structures) < PREVIEW_CHOICES:
                choices = (_docking_structures(root, row, read_path=read_path) if row.get("selected_pose_ids")
                           else _candidate_structures(_collection(root), read_path=read_path))
                structures.extend(choices[:PREVIEW_CHOICES - len(structures)])
        return structures
    if artifact_type == "docking_result":
        root = output.get("run_dir") or (output.get("tile_run") or {}).get("run_dir")
        return _docking_structures(_path(root), read_path=read_path)
    if artifact_type == "md_trajectory":
        return _md_structures(output, read_path=read_path)
    if artifact_type == "molecule_task":
        value = (output.get("molecule_task") or {}).get("target_pdb")
    else:
        value = (output.get("tile_artifact") or {}).get("path")
    root = _path(output.get("run_dir") or (output.get("tile_run") or {}).get("run_dir")) or run_root
    path = _path(value, root=root)
    if path is None:
        return []
    member = "complex_solvated.pdb" if artifact_type == "prepared_amber_system" else ""
    return [Structure(path, member or path.name, archive_member=member)]


def _collection(root):
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import candidates_jsonl_path

    return {"run_dir": str(root), "candidates_jsonl": str(candidates_jsonl_path(root))}


def _saved_structures(source, artifact_type, *, owner_id, project_id):
    kind, params = source["kind"], source["params"]
    if kind == "ligand_sdf_input":
        return _structures({"tile_artifact": {"path": params.get("ligand_sdf")}}, artifact_type)
    if kind == "cofold_input":
        return _structures({"molecule_task": params}, artifact_type)
    if kind == "structure_set_input":
        return _structures(params, artifact_type)
    if kind in {"target", "binder_context"} and params.get("target_input") != "idr":
        return _structures({"target": params}, artifact_type)
    if kind == "md_source":
        from mn_molecular_design_studio.md_pipeline import resolve_source, source_selections

        pairs = []
        for selection in source_selections(params)[:PREVIEW_CHOICES]:
            try:
                run, topology, trajectory, _, option = resolve_source(selection, owner_id=owner_id, project_id=project_id)
            except (OSError, ValueError, RuntimeError, KeyError):
                continue
            pairs.append({"md_source": {"source_run_dir": run, "topology_path": topology, "trajectory_path": trajectory},
                          "source_metadata": {"label": option.get("label"), "source_result_path": option.get("source_result_path")}})
        return _md_structures({"md_sources": pairs})
    if kind == "run_source" and params.get("run_reference"):
        from mn_molecular_design_studio.auth import is_development_mode
        from mn_molecular_design_studio.run_graph import load_source

        output = load_source(params["run_reference"], owner_id=owner_id, project_id=project_id,
                             selected_docking_poses=params.get("selected_docking_poses"),
                             allow_development=is_development_mode(), token=st.session_state.get("studio-session-token") or "")
        return _structures(output, artifact_type)
    retained = source.get("retained_run_dir")
    if kind in SAVED_COLLECTIONS or retained:
        if root := _path(retained or params.get("source_run_dir")):
            selected = set(params.get("selected_candidate_ids") or ())
            return _candidate_structures(_collection(root), selected_ids=None if retained or kind == "molecule_source" else selected)
    return []


def _coordinates(item, *, read_path=None):
    reader = read_path or readable_input_path
    if item.archive_member:
        from zipfile import ZipFile

        path = reader(item.path, ("zip",))
        if path:
            with ZipFile(path) as archive, archive.open(item.archive_member) as stream:
                data = stream.read(PREVIEW_BYTES + 1)
            if len(data) <= PREVIEW_BYTES:
                return data.decode("utf-8", errors="replace")
        return ""
    path = reader(item.path, (*FORMATS, "pdbqt"))
    if path is None or path.stat().st_size > PREVIEW_BYTES:
        return ""
    if path.suffix.casefold() == ".sdf":
        from mn_molecular_design_studio.database_ui import _structure_text

        return _structure_text(path, {})
    return path.read_text(encoding="utf-8", errors="replace")


def _render_structure(item, coordinates, *, key, receptor_coordinates=None):
    from mn_molecular_design_studio.target_editor import render_input_structure

    if item.receptor or item.path.suffix.casefold() == ".pdbqt":
        from mn_molecular_design_studio.docking_results import pose_visualizations
        from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component

        receptor = receptor_coordinates
        if receptor is None and item.receptor:
            receptor = _coordinates(Structure(item.receptor, ""))
        st.markdown("#### MolView")
        molstar_custom_component(
            pose_visualizations(coordinates, item.path.name, receptor, item.receptor.name if item.receptor else ""),
            key=key, height=400, show_controls=True, show_structure_tools=False,
        )
    else:
        render_input_structure(coordinates, key=key, representation=(
            "ball-and-stick" if item.path.suffix.casefold() == ".sdf" else "cartoon+ball-and-stick"
        ))


def _local_choices(connection, *, owner_id, project_id):
    source = connection.source
    artifact_type = connection.artifact_type
    try:
        if connection.output is not None:
            return _structures(connection.output, artifact_type, connection.run_root)
        return _saved_structures(source, artifact_type, owner_id=owner_id, project_id=project_id)
    except (OSError, RuntimeError, TypeError, ValueError, LookupError):
        return []


def render_connected_structures(inputs, graph=None, *, key, owner_id, project_id, search_cluster_runs=None):
    # A previous run can also be sequence-only. There is no structure to look
    # up on a peer or report as missing in that case.
    inputs = [item for item in inputs if item.artifact_type != "molecule_task"
              or item.source["params"].get("target_pdb")
              or ((item.output or {}).get("molecule_task") or {}).get("target_pdb")]
    if not inputs:
        return
    local = {item.edge_id: choices for item in inputs
             if (choices := _local_choices(item, owner_id=owner_id, project_id=project_id))}

    if search_cluster_runs and project_id:
        @st.fragment(run_every=1.5)
        def preview():
            from mn_molecular_design_studio.pipeline_remote_previews_ui import remote_choices

            state, remote, pending = remote_choices(
                graph, inputs, local, key=key, owner_id=owner_id, project_id=project_id, search=search_cluster_runs,
            )
            _draw_connected_structures(inputs, local, remote, key=key, state=state, pending=pending, project_id=project_id)

        preview()
    else:
        _draw_connected_structures(inputs, local, {}, key=key, project_id=project_id)


def _draw_connected_structures(inputs, local, remote, *, key, state=None, pending=False, project_id=""):
    from zipfile import BadZipFile

    available = {}
    for connection in inputs:
        source = connection.source
        label = source["label"]
        if len(NODE_CATALOG[source["kind"]]["outputs"]) > 1:
            label += " · " + connection.port_label
        edge_id = connection.edge_id
        if edge_id in remote:
            job = remote[edge_id][0][0]
            workstation = job.get("node_name") or "owning workstation"
            detail = f"{label} · Run {job.get('job_code') or job['local_reference']} · {workstation}"
            available[edge_id] = (detail, remote[edge_id], True)
        elif edge_id in local:
            detail = f"{label} · Run {connection.run_code}" if connection.output is not None else f"{label} · Saved input"
            available[edge_id] = (detail, local[edge_id], False)
        elif not pending:
            if source["kind"] == "interaction_reference":
                continue
            if connection.output is None and source["kind"] == "ligand_sdf_input" and not source["params"].get("ligand_sdf"):
                st.caption(f"MolView · Choose a ligand in {label} to preview it.")
            elif connection.output is None and source["kind"] in {
                    "tile_complex_prepare", "filter", "tanimoto_diversity", "docked_pose_source", "interaction_similarity",
                    "docked_pose_assess", "tile_hybrid_pose_assessment", "tile_pose_redocking"}:
                st.caption(f"MolView · {label} will supply its structure after the step runs.")
            else:
                st.caption(f"MolView · {label} has no matching structure available on this workstation.")
    if pending:
        st.caption("Looking for connected structures on the owning workstation…")
    if not available:
        return

    with st.container(border=True):
        st.markdown("**Structure preview**")
        edge_id = next(iter(available))
        if len(available) > 1:
            edge_id = st.selectbox("Connected structure input", list(available), key=key + "-preview-input",
                                  format_func=lambda value: available[value][0])
        detail, choices, remote_input = available[edge_id]
        if len(available) == 1:
            st.caption(detail)
        step_key = f"{key}-connected-{edge_id}"
        if remote_input:
            from mn_molecular_design_studio.pipeline_remote_previews_ui import remote_model

            index = 0
            if len(choices) > 1:
                index = st.selectbox(
                    "Input structure", range(len(choices)), key=step_key + "-remote-structure",
                    format_func=lambda i: f"{choices[i][2]['label']} · {choices[i][2]['name']}",
                )
            model, waiting = remote_model(state, choices[index])
            if model:
                receptor = Path(model["receptor_name"]) if model.get("receptor_name") else None
                item = Structure(Path(model["name"]), "", receptor=receptor)
                _render_structure(item, model["coordinates"], key=step_key + "-molview",
                                  receptor_coordinates=model.get("receptor") or "")
            elif waiting:
                st.caption("Fetching coordinates from the owning workstation…")
            else:
                st.caption("MolView could not retrieve the recorded coordinates from the owning workstation.")
            return

        item = choices[0]
        if len(choices) > 1:
            from mn_molecular_design_studio.pipeline_saved_inputs import structure_names

            names = structure_names([model.path for model in choices], project_id)
            labels = [names.get(str(model.path), " · ".join(dict.fromkeys([model.label, model.path.name])))
                      for model in choices]
            choice = st.selectbox("Input structure", range(len(choices)), key=step_key + "-structure",
                                  format_func=lambda index: labels[index])
            item = choices[choice]
        try:
            if coordinates := _coordinates(item):
                _render_structure(item, coordinates, key=step_key + "-molview")
                return
        except (OSError, RuntimeError, TypeError, ValueError, ImportError, KeyError, BadZipFile):
            pass
        st.caption("The recorded structure is unavailable for MolView.")
