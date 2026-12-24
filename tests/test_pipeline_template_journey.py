"""Follow a student template through Datasets, Run, the controller, recovery and Results.

Only dispatch and tool output are simulated. No scheduler, network or GPU is needed.
"""
import json

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import dataset_picker, pipeline_recovery, pipeline_run_results as results
from mn_molecular_design_studio.engine.workflow_engine.core import jobs, local_worker, workflow_queue
from mn_molecular_design_studio.engine.workflow_engine.workflows import graph_pipeline as runner
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from mn_molecular_design_studio.pipeline_display import prediction_label
from mn_molecular_design_studio.pipeline_monitor import monitor_graph
from test_api_integrations import api_data, headers


def _student_draft(data):
    student, project = data["student"], data["project"]["id"]
    response = data["client"].post("/api/v1/pipelines/shared-templates/sequence_compound_pairs/use",
                                   headers=headers(data, "student"))
    assert response.status_code == 200, response.text
    graph = response.json()["graph"]
    db = MolecularDatabase()
    db.import_records(student, [{"name": name, "components": [{"chain": "A", "type": "protein", "sequence": seq}]}
                                for name, seq in (("First", "ACDE"), ("Second", "GHIK"))], name="Examples")
    sequences = dataset_picker.options(db, student, project, "protein")
    saved = db.import_records(student, [
        {"name": name, "components": [{"chain": "L", "type": "small_molecule", "smiles": value}]}
        for name, value in (("Red", "CCO"), ("Blue", "CC"))], name="Samples")
    members = [(saved["group_id"], key) for key in saved["molecule_ids"]]
    snapshot = db.compound_member_snapshot(student, members, project_id=project)
    params = {node["data"]["kind"]: node["data"]["params"] for node in graph["nodes"]}
    params["sequence_set_input"]["sequences"] = dataset_picker.sequence_text(sequences.values())
    params["compound_set_input"]["compound_set_file"] = snapshot["path"]
    return graph


def _run_setup(data, graph, queued, expected):
    endpoints = []

    def submit(url, payload):
        endpoints.append(url)
        reply = data["client"].post(url, json=payload, headers=headers(data, "student"))
        assert reply.is_success, reply.text
        return reply.json()

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_run_setup
if st.session_state.get("test-view") != "runs":
    _render_pipeline_run_setup("test", st.session_state.project, st.session_state.graph, st.session_state.submit, True)
""", default_timeout=15)
    app.session_state.graph = graph
    app.session_state["_molecular_database_user"] = data["student"]
    app.session_state.project = data["project"]["id"]
    app.session_state.submit = submit
    app.run()
    assert not app.exception and not endpoints
    app.toggle(key=f"test-all-steps-{graph['id']}").set_value(True).run()
    assert any(set(item.value.split(" · ")) == expected for item in app.caption)
    app.button(key="test-preflight").click().run()
    assert not app.exception and not queued
    assert endpoints == ["/api/v1/pipelines/validate"]
    app.button(key="test-submit-run").click().run()
    assert not app.exception and app.session_state["test-view"] == "runs"
    assert endpoints == ["/api/v1/pipelines/validate", "/api/v1/pipelines/run"]
    folder, = queued
    assert app.session_state.last_submitted_job["run_id"] == folder.name
    return queued.pop()


@pytest.mark.parametrize("fail_first", [False, True])
def test_student_template_to_collected_results(api_data, monkeypatch, fail_first):
    queued, calls = [], []
    monkeypatch.setattr(workflow_queue, "spawn_worker_for_run", queued.append)
    monkeypatch.setattr(local_worker, "spawn_worker_for_run", queued.append)
    graph = _student_draft(api_data)
    ids = {n["data"]["kind"]: n["id"] for n in graph["nodes"]}
    predict, final = ids["boltz2"], ids["results"]
    expected = {f"{seq} + {compound}" for seq in ("First", "Second") for compound in ("Red", "Blue")}
    folder = _run_setup(api_data, graph, queued, expected)

    def simulate(request, parent, node, **kwargs):
        assert parent == folder and node["id"] == predict
        tasks = request["parameters"]["tasks"]
        calls.append([prediction_label(task) for task in tasks])
        assert len(tasks) == 4 and set(calls[-1]) == expected
        child = folder.parent.parent / "refolding" / f"attempt-{len(calls)}"
        failed = fail_first and len(calls) == 1
        jobs.write_json(child / "metadata.json", {"status": "failed" if failed else "completed",
                                                  "parent_run_id": folder.name, "graph_node_id": predict})
        jobs.write_json(child / "result.json", {"success": not failed})
        if not failed:
            rows = [{"candidate_id": task["name"], "stage": "complex_refolding", "source_tool": "boltz2",
                     "parents": [], "metrics": {"rank": 1}} for task in tasks]
            normalized = child / "artifacts/normalized_candidates"
            normalized.mkdir(parents=True)
            (normalized / "candidates.jsonl").write_text("".join(json.dumps(row) + "\n" for row in rows))
        return child

    monkeypatch.setattr(runner, "_submit", simulate)

    def execute():
        request = jobs.read_json(folder / "worker_request.json")
        assert request["function"] == "run_graph_pipeline"
        assert workflow_queue.run_workflow_call(folder, request) == folder
        return jobs.read_json_raw(folder / "graph_execution.json")

    state = execute()
    snapshot = jobs.read_json_raw(folder / "graph_snapshot.json")
    reference = "local:campaign:" + folder.name
    if fail_first:
        plan = pipeline_recovery.recovery_plan(snapshot, state)
        assert plan["failed"] == [predict] and plan["blocked"] == [final]
        kept = {key: state["nodes"][key] for key in plan["keep"]}
        assert len(kept) == 3
        url = f"/api/v1/executions/{reference}/pipeline-recovery"
        payload = {"version": plan["version"]}
        client = api_data["client"]
        assert client.post(url, json=payload, headers=headers(api_data, "other")).status_code in (403, 404)
        assert not queued
        accepted = client.post(url, json=payload, headers=headers(api_data, "student"))
        assert accepted.status_code == 202, accepted.text
        assert client.post(url, json=payload, headers=headers(api_data, "student")).status_code != 202
        assert queued == [folder]
        queued.clear()
        state = execute()
        assert {key: state["nodes"][key] for key in kept} == kept
        assert jobs.read_json_raw(folder / "graph_snapshot.json") == snapshot
    assert len(calls) == 1 + fail_first and not queued
    assert state["status"] == "completed", state["nodes"][predict].get("error")
    parent = jobs.read_json_raw(folder / "metadata.json")
    cards = {card["id"]: card for card in monitor_graph(reference, parent, snapshot, state)["cards"]}
    assert cards[predict]["detail"] == "4 sequence–compound pairs · 4 outputs"
    assert cards[final]["detail"] == "4 outputs"
    saved = results.saved_input_rows(folder, state, ids["compound_set_input"])
    assert {row["Name"] for row in saved} == {"Red", "Blue"}
    preview = results.candidate_preview(folder, state, final, include_sources=True)
    assert len(preview["rows"]) == 4
    assert {row["candidate_id"].split(":")[-1] for row in preview["rows"]} == {
        pair.replace(" + ", "_") for pair in expected}
    assert {row["source_node"] for row in preview["rows"]} == {predict}
