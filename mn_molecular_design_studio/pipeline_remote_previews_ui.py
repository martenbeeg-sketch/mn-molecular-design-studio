"""Request connected MolView models through the authorized Results catalog."""
from __future__ import annotations

import hashlib
import json
from time import monotonic
from urllib.parse import urlsplit

import streamlit as st

from mn_molecular_design_studio.cluster import config, transport
from mn_molecular_design_studio.pipeline_preview_transfer import ACTION, portable_lineage


def _request(path, payload=None, *, raw=False):
    return transport.request(
        "/api/v1/cluster" + path, payload, method="POST" if payload is not None else "GET",
        token=st.session_state.get("studio-session-token") or "", raw=raw, timeout=5,
    )


def _operation(state, job_id, query):
    """Poll a read-only command once per rerun and cache its bounded response."""
    key = hashlib.sha256(json.dumps([job_id, query], sort_keys=True).encode()).hexdigest()
    commands = state.setdefault("commands", {})
    command = commands.setdefault(key, {})
    if "result" in command:
        return command["result"], False
    try:
        if "id" not in command:
            command["id"] = _request(f"/jobs/{job_id}/actions", {"action": ACTION, "parameters": query})["command_id"]
            command["started"] = monotonic()
        last_poll = command.get("poll", 0)
        if monotonic() - last_poll < 0.75:
            return None, True
        command["poll"] = monotonic()
        response = _request("/commands/" + command["id"])
        status = response["status"]
        if status == "completed":
            command["result"] = response.get("response") or {}
        elif status in {"queued", "claimed"} and monotonic() - command["started"] < 45:
            return None, True
        else:
            command["result"] = {}
    except (OSError, ValueError, LookupError, transport.ClusterUnavailable):
        command["result"] = {}
    return command["result"], False


def _owning_job(search, project_id, uri):
    parsed = urlsplit(uri)
    parts = parsed.path.strip("/").split("/")
    if parsed.scheme != "cluster" or len(parts) != 2 or parsed.netloc == config.identity():
        return None
    reference = "/".join(parts)
    jobs = search(project_id=project_id, node_id=parsed.netloc, task_group=parts[0], query=parts[1], limit=50)
    return next((row for row in jobs["items"] if row.get("local_reference") == reference), None)


def _saved_jobs(connection, project_id, owner_id, search):
    kind, params = connection.source["kind"], connection.source["params"]
    if kind == "run_source" and params.get("run_reference"):
        from mn_molecular_design_studio.auth import is_development_mode
        from mn_molecular_design_studio.run_graph import load_source

        output = load_source(
            params["run_reference"], owner_id=owner_id, project_id=project_id,
            selected_docking_poses=params.get("selected_docking_poses"),
            allow_development=is_development_mode(), token=st.session_state.get("studio-session-token") or "",
        )
        for row in output["run_sources"][:12]:
            if row.get("node_id") != config.identity():
                uri = config.artifact_uri(row["node_id"], row["task_group"], row["run_id"])
                job = row if row.get("cluster_job_id") else _owning_job(search, project_id, uri)
                if job:
                    yield job, {"kind": "collection", "pose_ids": row.get("selected_pose_ids") or []}
    if kind == "md_source":
        from mn_molecular_design_studio.md_pipeline import source_selections

        for selection in source_selections(params)[:12]:
            if job := _owning_job(search, project_id, selection["source_run_dir"]):
                yield job, {"kind": "md", "option_id": selection["option_id"], "topology": selection["topology_relative_path"]}


def _discover(graph, inputs, project_id, owner_id, search):
    from mn_molecular_design_studio.dataset_structure_input import readable_input_path
    from mn_molecular_design_studio.pipeline_preview_transfer import PreviewQuery

    current = portable_lineage(graph, allow_file=lambda path: readable_input_path(path, (path.suffix.lower().lstrip("."),)))
    edges = {edge["id"]: edge for edge in graph["edges"]}
    requested = {}
    for item in inputs:
        edge = edges[item.edge_id]
        step, port = edge["source"], edge.get("sourceHandle", "out")
        requested[item.edge_id] = (step, port, current(step))

    # The catalog publishes the graph ID. Query a bounded legacy fallback as
    # well, and let the owner confirm both graph identity and source lineage.
    runs = []
    offset = 0
    legacy = []
    while True:
        page = search(project_id=project_id, task_group="campaign", tools=["visual_pipeline"], limit=100, offset=offset)
        for job in page["items"]:
            if not job.get("local_reference") or job.get("node_id") == config.identity():
                continue
            if job.get("pipeline_graph_id") == graph["id"]:
                runs.append(job)
            elif not job.get("pipeline_graph_id") and len(legacy) < 8:
                legacy.append(job)
        offset += len(page["items"])
        if offset >= page.get("total", offset) or not page["items"] or len(runs) >= 20:
            break
    query = PreviewQuery(pipeline=graph["id"], outputs=[
        {"step": step, "port": port, "lineage": lineage}
        for step, port, lineage in dict.fromkeys(requested.values())
    ]).model_dump(exclude_none=True)
    jobs = sorted(runs[:20] + legacy, key=lambda job: job.get("created_at") or "", reverse=True)
    saved = {}
    for item in inputs:
        if item.source["kind"] not in {"run_source", "md_source"}:
            continue
        try:
            saved[item.edge_id] = list(_saved_jobs(item, project_id, owner_id, search))
        except (OSError, ValueError, LookupError, transport.ClusterUnavailable):
            continue
    return requested, jobs, query, saved


def remote_choices(graph, inputs, local, *, key, owner_id, project_id, search):
    state = st.session_state.setdefault(key + "-remote-molview", {})
    if "catalog" not in state:
        try:
            state["catalog"] = _discover(graph, inputs, project_id, owner_id, search)
        except (OSError, ValueError, KeyError, transport.ClusterUnavailable):
            return state, {}, False
    requested, jobs, query, saved = state["catalog"]
    unresolved = set(requested)
    previews = {}
    pending = False
    by_id = {item.edge_id: item for item in inputs}
    for job in jobs:
        created = job.get("created_at") or ""
        candidates = {edge for edge in unresolved if edge not in local or by_id[edge].run_created_at <= created}
        if not candidates or job.get("availability") not in {None, "online"}:
            continue
        receipt, pending = _operation(state, job["cluster_job_id"], query)
        if pending:
            break
        for source in (receipt or {}).get("outputs", []):
            if not source.get("choices"):
                continue
            for edge in list(candidates & unresolved):
                step, port, lineage = requested[edge]
                if (step, port) == (source["step"], source["port"]):
                    selected_query = {**query, "outputs": [{"step": step, "port": port, "lineage": lineage}]}
                    previews[edge] = [(job, selected_query, choice) for choice in source["choices"]]
                    unresolved.remove(edge)
        if not unresolved:
            break
    for edge in unresolved - set(local):
        for job, saved_query in saved.get(edge, []):
            if job.get("availability") not in {None, "online"}:
                continue
            receipt, waiting = _operation(state, job["cluster_job_id"], saved_query)
            pending |= waiting
            options = (receipt or {}).get("outputs") or []
            if options and options[0].get("choices"):
                previews.setdefault(edge, []).extend((job, saved_query, choice) for choice in options[0]["choices"])
    return state, previews, pending


def remote_model(state, item):
    from mn_molecular_design_studio.pipeline_input_previews import PREVIEW_BYTES

    job, query, choice = item
    query = {**query, "selection": choice["id"]}
    receipt, pending = _operation(state, job["cluster_job_id"], query)
    if pending or not receipt:
        return None, pending
    checksum = receipt.get("blob_id")
    size = receipt.get("size_bytes")
    if not isinstance(checksum, str) or type(size) is not int or not 0 < size <= 2 * PREVIEW_BYTES:
        return None, False
    key = hashlib.sha256(json.dumps([job["cluster_job_id"], query], sort_keys=True).encode()).hexdigest()
    # Keep only the selected structure's bytes in this dialog.
    if state.get("model_digest") != checksum:
        try:
            raw = _request(f"/commands/{state['commands'][key]['id']}/file", raw=True)
            if len(raw) != size or hashlib.sha256(raw).hexdigest() != checksum:
                return None, False
            state["model"] = json.loads(raw)
            state["model_digest"] = checksum
        except (OSError, ValueError, KeyError, transport.ClusterUnavailable):
            return None, False
    return state.get("model"), False
