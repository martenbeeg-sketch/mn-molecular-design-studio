"""Recovery controls use synthetic scheduler records and never start a real worker."""
import copy
import json

import pytest

from mn_molecular_design_studio import candidate_execution as ce, pipeline_recovery as recovery
from mn_molecular_design_studio.engine.workflow_engine.core import jobs
from mn_molecular_design_studio.engine.workflow_engine.workflows import graph_pipeline as runner


def failed_run(tmp_path):
    parent = tmp_path / "campaign" / "test"
    child = tmp_path / "analysis" / "child"
    graph = {"id": "graph", "nodes": [{"id": name, "data": {"label": name.title()}}
                                      for name in ("source", "score", "results")],
             "edges": [{"source": "source", "target": "score"}, {"source": "score", "target": "results"}]}
    state = {"graph_id": "graph", "status": "failed", "nodes": {
        "source": {"status": "completed", "output": {"sequence_set": [{"name": "item"}]}},
        "score": {"status": "failed", "job_run_dir": str(child), "job_code": "OLD", "error": "Stopped",
                  "resolved_seed": 123},
        "results": {"status": "blocked"}}}
    jobs.write_json(child / "metadata.json", {"status": "failed", "parent_run_id": "test", "graph_node_id": "score"})
    jobs.write_json(parent / "metadata.json", {"status": "failed", "tool": "visual_pipeline"})
    jobs.write_json(parent / "graph_execution.json", state)
    jobs.write_json(parent / "graph_snapshot.json", graph)
    jobs.write_json(parent / "worker_request.json", {"module": runner.__name__, "kind": "workflow_call",
                    "function": "run_graph_pipeline", "kwargs": {"graph": graph, "owner_id": "me", "project_id": "p"}})
    return parent, graph, jobs.read_json_raw(parent / "graph_execution.json")


def test_recovery_api_authorizes_versioned_request_once(tmp_path, monkeypatch):
    from fastapi import FastAPI
    from fastapi.testclient import TestClient
    from mn_molecular_design_studio import job_control_api, project_lifecycle
    from mn_molecular_design_studio.api import _call
    from mn_molecular_design_studio.cluster import workstation_access

    folder, graph, state = failed_run(tmp_path)
    row = dict(task_group="campaign", owner_id="me", run_dir=str(folder), project_id="p")
    monkeypatch.setattr(project_lifecycle, "require_mutable_project", lambda _: None)
    monkeypatch.setattr(workstation_access, "require_local", lambda _: None)
    queued = []
    monkeypatch.setattr(jobs, "resume_job", queued.append)
    app = FastAPI()
    user = {"id": "other"}
    job_control_api.install(app, lambda: user, resolve_job=lambda *args: row, call=_call)
    client = TestClient(app)
    url = "/api/v1/executions/local:campaign:test/pipeline-recovery"
    payload = {"version": recovery.recovery_plan(graph, state)["version"]}
    assert client.post(url, json=payload).status_code == 403
    user["id"] = "me"
    assert client.post(url, json={**payload, "path": "another"}).status_code == 422
    assert client.post(url, json={"version": "0"*64}).status_code != 202
    assert not queued
    response = client.post(url, json=payload)
    assert response.status_code == 202, response.text
    assert response.json() == {"status": "accepted", "steps": 1, "batches": 0}
    assert client.post(url, json=payload).status_code != 202
    assert queued == [folder]
    saved = jobs.read_json(folder / "graph_execution.json")
    assert saved["nodes"]["source"] == state["nodes"]["source"]
    assert saved["nodes"]["score"] == {"status": "pending", "resolved_seed": 123}
    assert saved["nodes"]["results"] == {"status": "pending"}
    assert saved["recovery_history"][0]["previous"]["score"]["job_code"] == "OLD"


def test_recovery_never_relaunches_a_live_or_unverified_child(tmp_path, monkeypatch):
    folder, graph, state = failed_run(tmp_path)
    plan = recovery.recovery_plan(graph, state)
    monkeypatch.setattr("mn_molecular_design_studio.engine.workflow_engine.core.scheduler._pid_alive", lambda _: True)
    with pytest.raises(ValueError, match="stopped"):
        recovery._prepare(folder, state, plan)
    state["nodes"]["source"]["output"]["content_manifest"] = {str(tmp_path / "gone"): "digest"}
    with pytest.raises(ValueError, match="changed"):
        recovery._prepare(folder, state, plan)
    for status in ("partial", "running", "lost", "cancelled"):
        state["nodes"]["score"]["status"] = status
        with pytest.raises(ValueError):
            recovery.recovery_plan(graph, state)


def test_failed_batch_recovery_preserves_successful_receipts_and_retries_only_missing_work(tmp_path, monkeypatch):
    from mn_molecular_design_studio import runtime

    parent = tmp_path / "runs" / "campaign" / "test"
    parent.mkdir(parents=True)
    monkeypatch.setattr(runtime, "runs_root", lambda: tmp_path / "runs")
    source = runner._local_source(parent, "source", [{"candidate_id": f"c{i}"} for i in range(3)])
    node = {"id": "score", "data": {"kind": "sequence_qc", "label": "Score"}}
    monkeypatch.setattr(runner, "node_request", lambda kind, params, source, name:
        dict(workflow="mock", parameters=dict(source_run_dir=source["run_dir"], candidates_jsonl=source["candidates_jsonl"])))
    calls = []

    def submit(request, folder, worker, **kwargs):
        path = tmp_path / "runs" / "analysis" / worker["id"]
        rows = runner._absolute_candidates({"run_dir": request["parameters"]["source_run_dir"],
                                            "candidates_jsonl": request["parameters"]["candidates_jsonl"]})
        calls.append(rows[0]["candidate_id"])
        failed = len(calls) == 1
        jobs.write_json(path / "metadata.json", {"status": "failed" if failed else "completed",
                        "parent_run_id": parent.name, "candidate_batch_id": worker["id"].split("_")[1],
                        "graph_node_id": worker["id"]})
        jobs.write_json(path / "input.json", {"params": request["parameters"]})
        jobs.write_json(path / "result.json", {"success": not failed})
        if not failed:
            output = path / "artifacts/normalized_candidates"
            output.mkdir(parents=True)
            (output / "candidates.jsonl").write_text(json.dumps(rows[0]) + "\n")
        return path

    monkeypatch.setattr(runner, "_submit", submit)
    settings = ce.policy(dict(mode="sharded", batch_size=1, max_in_flight=3, retries=0))
    current = {}
    def execute():
        for _ in range(10):
            result = ce.tick(parent, node, current, source, {}, "a"*64, settings, graph=runner,
                             owner_id="me", project_id="p", gpu_device="auto", persist=lambda: None)
            if result:
                return result
        pytest.fail("Controller did not reach a terminal state")

    output, status = execute()
    assert status == "failed" and len(calls) == 3
    current.update(output=output, status=status)
    graph = {"id": "graph", "nodes": [node]}
    state = {"status": "failed", "graph_id": "graph", "nodes": {"score": current}}
    before = copy.deepcopy(current["batches"])
    current["batches"][0]["quarantined"] = True
    with pytest.raises(ValueError, match="reconciliation"):
        recovery.recovery_plan(graph, state)
    current["batches"][0].pop("quarantined")
    plan = recovery.recovery_plan(graph, state)
    assert plan["batches"] == [("score", before[0]["batch_id"])]
    recovery._prepare(parent, state, plan)
    assert current["batches"][1:] == before[1:]
    output, status = execute()
    assert status == "completed" and output["candidate_count"] == 3
    assert calls == ["c0", "c1", "c2", "c0"]
    assert current["candidate_progress"]["retry_count"] == 1


def test_recovery_review_respects_admission_and_submits_only_version(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio.cluster import workstation_access

    _, graph, state = failed_run(tmp_path)
    monkeypatch.setattr(workstation_access.config, "load", lambda: {"mode": "disabled", "accept_jobs": False})
    app = AppTest.from_string(f'''
import streamlit as st
from mn_molecular_design_studio.pipeline_run_results_ui import recovery_controls

def submit(path, payload):
    st.session_state["sent"] = [path, payload]
    return {{"status": "accepted"}}

row = dict(task_group="campaign", owner_id="me", run_id="test", status="failed")
recovery_controls(row, {graph!r}, {state!r}, "me", submit)
''').run()
    assert not app.exception
    assert app.button(key="pipeline-resume-test").disabled
    assert any("paused" in item.value for item in app.warning)
    assert any("1 blocked step " in item.value for item in app.caption)
    assert "sent" not in app.session_state
    monkeypatch.setattr(workstation_access.config, "load", lambda: {"mode": "disabled", "accept_jobs": True})
    app.run()
    assert not app.button(key="pipeline-resume-test").disabled
    app.button(key="pipeline-resume-test").click().run()
    assert not app.exception
    assert app.session_state["sent"] == ["/api/v1/executions/local:campaign:test/pipeline-recovery",
                                         {"version": recovery.recovery_plan(graph, state)["version"]}]
