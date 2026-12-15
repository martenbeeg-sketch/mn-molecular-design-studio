"""Compile repeated MD steps into one native pipeline run."""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

OPENMM_WORKFLOW = "ligand.md.openmm"
OMM_CUDA_WORKFLOW = "ligand.md.openmm_omm_cuda"
OPENMM_MD_WORKFLOWS = frozenset({OPENMM_WORKFLOW, OMM_CUDA_WORKFLOW})
MD_WORKFLOWS = {
    OPENMM_WORKFLOW: "tile_md_openmm",
    OMM_CUDA_WORKFLOW: "tile_md_openmm_omm_cuda",
    "ligand.md.gromacs": "tile_md_gromacs",
}
OPENMM_MD_NODES = frozenset(MD_WORKFLOWS[workflow] for workflow in OPENMM_MD_WORKFLOWS)
_PREPARATION_FIELDS = (
    "complex_pdb", "ligand_sdf", "ligand_key", "forcefield_method", "protein_forcefield_method",
    "water_model", "box_shape", "padding_nm", "ionic_strength", "charge_method", "cpu_cores",
)


def replica_count(value):
    if type(value) is not int or not 1 <= value <= 16:
        raise ValueError("Choose between 1 and 16 MD replicas.")
    return value


def _step(identifier, kind, label, params, x, y):
    return {"id": identifier, "type": "studio", "position": {"x": x, "y": y},
            "data": {"kind": kind, "label": label, "params": params}}


def _edge(identifier, source, target, handle="in"):
    return {"id": identifier, "source": source, "target": target, "sourceHandle": "out", "targetHandle": handle}


def tile_submission(payload, project_id, request_dir):
    """Use the visual pipeline controller for a replicated standalone MD tile."""
    settings = payload.get("parameters")
    kind = MD_WORKFLOWS.get(payload.get("workflow"))
    if not kind or not isinstance(settings, dict) or replica_count(settings.get("replica_count", 1)) == 1:
        return None
    if not project_id:
        raise ValueError("Select a project for this MD experiment.")
    from mn_molecular_design_studio.cluster.service import schema_check

    schema_check({key: value for key, value in payload.items() if key != "execution"}, "workflow", request_dir)
    if payload.get("source_job") or payload.get("run_context"):
        raise ValueError("Select explicit complex and ligand inputs for repeated MD.")
    settings = dict(settings)
    resources = payload.get("resources") or {}
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path

    for key in ("complex_pdb", "ligand_sdf", "prepared_amber_system_file"):
        value = settings.get(key)
        if value and "://" not in value and not Path(value).is_absolute():
            resolved = resolve_stored_path(value, run_dir=request_dir, must_exist=True)
            if resolved is not None:
                settings[key] = str(resolved)
    for key in ("cpu_cores", "gpu_device"):
        if key in resources:
            settings[key] = resources[key]
    from mn_molecular_design_studio.pipeline_tile_workflows import TILES

    label = TILES[kind].label
    name = f"{label} · {settings['replica_count']} MD replicas"
    identity = hashlib.sha256(json.dumps([project_id, kind, settings], sort_keys=True).encode()).hexdigest()[:32]
    graph = {"id": identity, "name": name, "nodes": [
        _step("md", kind, label, {"workflow_parameters": settings}, 240, 100),
        _step("results", "results", "Results", {}, 790, 100),
    ], "edges": [_edge("md-results", "md", "results")]}
    return {"graph": graph, "project_id": project_id, "execution": payload.get("execution") or {},
            "reuse_completed": False}


def expand(graph):
    """Share one Amber preparation and give every simulation and analysis its own node."""
    kinds = set(MD_WORKFLOWS.values())
    repeated = [
        node for node in graph["nodes"] if node["data"]["kind"] in kinds and node["data"].get("enabled", True)
        and replica_count(node["data"]["params"]["workflow_parameters"].get("replica_count", 1)) > 1
    ]
    if not repeated:
        return graph
    graph = copy.deepcopy(graph)
    nodes = {node["id"]: node for node in graph["nodes"]}
    edges = graph["edges"]
    for original in repeated:
        identifier = original["id"]
        node = nodes.pop(identifier)
        kind = node["data"]["kind"]
        params = node["data"]["params"]["workflow_parameters"]
        count = params.pop("replica_count")
        seed = params.get("seed", 42)
        stem = "md-" + hashlib.sha256(identifier.encode()).hexdigest()[:18]
        incoming = [edge for edge in edges if edge["target"] == identifier]
        outgoing = [edge for edge in edges if edge["source"] == identifier]
        analyses = [nodes[edge["target"]] for edge in outgoing if nodes[edge["target"]]["data"]["kind"] == "md_analysis"]
        direct_results = [edge for edge in outgoing if nodes[edge["target"]]["data"]["kind"] == "results"]
        analysis_outputs = {analysis["id"]: [edge for edge in edges if edge["source"] == analysis["id"]]
                            for analysis in analyses}
        affected = {identifier, *analysis_outputs}
        edges = [edge for edge in edges if not ({edge["source"], edge["target"]} & affected)]
        for analysis in analyses:
            del nodes[analysis["id"]]

        x, y = node["position"]["x"], node["position"]["y"]
        prepare_id = stem + "-prepare"
        needs_preparation = not params.get("prepared_amber_system_file") and not any(
            edge.get("targetHandle") == "amber_system" for edge in incoming
        )
        if needs_preparation:
            preparation = {key: params[key] for key in _PREPARATION_FIELDS if key in params}
            preparation["engine"] = "openmm" if kind in OPENMM_MD_NODES else "gromacs"
            if preparation["engine"] == "gromacs":
                preparation["charge_method"] = "am1bcc"
            nodes[prepare_id] = _step(prepare_id, "tile_md_amber_prepare", "Shared Amber system",
                {"workflow_parameters": preparation}, x - 260, y)
            edges.extend({**edge, "id": f"{prepare_id}-in-{i}", "target": prepare_id} for i, edge in enumerate(incoming))

        for index in range(count):
            repeat_id = f"{stem}-r{index + 1}"
            suffix = f" · Replica {index + 1}"
            replica = copy.deepcopy(node)
            replica["id"] = repeat_id
            replica["position"]["y"] = y + 170 * index
            replica["data"]["label"] = node["data"]["label"][:100 - len(suffix)] + suffix
            replica_params = replica["data"]["params"]["workflow_parameters"]
            replica_params["seed"] = (seed - 1 + index) % 2_147_483_646 + 1
            if replica_params.get("use_gpu", True) and replica_params.get("gpu_device") in {None, "", "all", "auto", "any"}:
                replica_params["gpu_device"] = "auto"
            nodes[repeat_id] = replica
            if not (needs_preparation and kind in OPENMM_MD_NODES):
                edges.extend({**edge, "id": f"{repeat_id}-in-{i}", "target": repeat_id} for i, edge in enumerate(incoming))
            if needs_preparation:
                edges.append(_edge(f"{repeat_id}-system", prepare_id, repeat_id, "amber_system"))
            edges.extend({**edge, "id": f"{repeat_id}-out-{i}", "source": repeat_id}
                         for i, edge in enumerate(direct_results))
            for i, analysis in enumerate(analyses):
                analysis_id = f"{repeat_id}-analysis-{i}"
                branch = copy.deepcopy(analysis)
                branch["id"] = analysis_id
                branch["position"]["y"] += 170 * index
                branch["data"]["label"] = analysis["data"]["label"][:100 - len(suffix)] + suffix
                nodes[analysis_id] = branch
                edges.append(_edge(f"{analysis_id}-input", repeat_id, analysis_id))
                edges.extend({**edge, "id": f"{analysis_id}-out-{j}", "source": analysis_id}
                             for j, edge in enumerate(analysis_outputs[analysis["id"]]))
    return {**graph, "nodes": list(nodes.values()), "edges": edges}
