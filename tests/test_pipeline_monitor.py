"""Run monitoring uses the submitted graph and recorded identities."""
from mn_molecular_design_studio.pipeline_run_results import group_controllers


def test_pipeline_runs_group_only_recorded_children_within_scope():
    parent = dict(run_id="one", node_id="local", owner_id="me", project_id="project")
    child = dict(parent, run_id="two", parent_run_id="one")
    records = [child, dict(parent, run_id="three", parent_run_id="two"), parent,
               dict(parent, run_id="other"), dict(child, owner_id="someone"), dict(child, project_id="other"),
               dict(parent, node_id="peer"), dict(child, node_id="peer")]
    roots = group_controllers(records, "local")
    assert len(roots) == 5
    assert [row["run_id"] for row in roots[0]["children"]] == ["two", "three"]
    assert roots[-1]["children"][0]["node_id"] == "peer"
    assert all(not row["children"] for row in roots[1:-1])
    assert all("children" not in row for row in records)
    cyclic = [dict(parent, parent_run_id="two"), child]
    assert len(group_controllers(cyclic, "local")) == 2


def test_monitor_uses_counted_progress_and_preserves_input_output_units():
    from mn_molecular_design_studio.pipeline_monitor import monitor_graph

    graph = {"nodes": [{"id": key, "data": {"label": key}} for key in ("first", "second", "third")]}
    first = {"status": "running", "candidate_progress": {"completed_units": 75, "total_units": 103},
             "candidate_count": 350, "job_run_dir": "/private/job"}
    second = {"status": "completed", "execution_specification": {"effective_parameters": {
        "tasks": [{"private": "payload"}] * 4}}, "candidate_count": 20}
    third = {"status": "running", "compound_count": 10103, "scored_count": 10000}
    execution = {"nodes": {"first": first, "second": second, "third": third}}
    result = monitor_graph("campaign/demo", {"status": "running"}, graph, execution)
    cards = result["cards"]
    assert cards[0]["fraction"] == 75/103
    assert cards[0]["detail"] == "75 / 103 inputs"
    assert cards[1]["detail"] == "4 inputs · 20 outputs" and cards[1]["fraction"] is None
    assert cards[2]["detail"] == "10,000 / 10,103 scored"
    assert "private" not in str(result) and "payload" not in str(result)
    first["candidate_progress"].update(completed_units=103)
    first["status"] = "completed"
    updated = monitor_graph("campaign/demo", {"status": "running"}, graph, execution)
    assert updated["cards"][0]["fraction"] == 1
    assert updated["cards"][0]["tone"] == "done"


def test_monitor_distinguishes_skips_and_missing_steps_from_errors():
    from mn_molecular_design_studio.pipeline_monitor import monitor_graph, step_reason

    graph = {"nodes": [{"id": "a", "data": {"label": "Filter"}}, {"id": "b"}, {"id": "later"}],
             "edges": [{"source": "a", "target": "b"}]}
    execution = {"nodes": {"a": {"status": "completed", "output": {
        "candidate_count": 0, "candidates_jsonl": "empty.jsonl"}}, "b": {"status": "skipped"}}}
    step = {"id": "b", "status": "skipped"}
    assert "Filter supplied no eligible" in step_reason(graph, execution, step)
    graph["nodes"][1]["data"] = {"enabled": False}
    assert "disabled" in step_reason(graph, execution, step)
    execution["nodes"]["b"]["stop_reason"] = "Objective reached"
    assert step_reason(graph, execution, step) == "Objective reached"
    execution["nodes"]["b"].update(reason="screening_library_exhausted")
    assert step_reason(graph, execution, step) == "No compounds remained in the library."
    result = monitor_graph("campaign/demo", {"status": "failed"}, graph, execution)
    assert next(card for card in result["cards"] if card["id"] == "later")["status"] == "Not reached"


def test_batch_details_keep_recorded_progress_and_last_assignment():
    from mn_molecular_design_studio.pipeline_run_results import project_steps

    batch = {"status": "failed", "batch_id": "job-b", "unit_count": 50, "completed_units": 15,
             "candidate_count": 45, "attempts": [{"worker": "first"}, {
                 "worker": "second", "allocation": {"gpu_device": "1", "cpu_cores": 4}, "error": "Stopped"}]}
    execution = {"nodes": {"step": {"status": "failed", "batches": [batch]}}}
    row, = project_steps("campaign/run", {}, {}, execution, step_id="step")["step"]["batches"]
    assert row["input_count"] == 50 and row["completed_count"] == 15 and row["output_count"] == 45
    assert row["attempt_count"] == 2 and row["workstation_id"] == "second" and row["detail"] == "Stopped"
    assert row["cpu_cores"] == 4 and row["gpu_device"] == "1"


def test_results_step_opens_summary_before_child_job_and_shows_allocation():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_run_results_ui import _select_step, render_pipeline_steps
key = "pipeline-run-step-campaign/test"
st.session_state["selection"] = {"row": 1}
_select_step("selection", key, ["input", "score"])
graph = {"nodes": [{"id": "input", "data": {"label": "Files"}}, {"id": "score"}],
         "edges": [{"source": "input", "target": "score"}]}
states = {"input": {"status": "completed", "output": {"structure_paths": ["/private/one.pdb", "/private/two.cif"]}},
          "score": {"status": "completed", "candidate_count": 20, "job_code": "ABC",
                    "native_execution": {"allocation_receipts": [{"cpu_cores": 4, "gpu_device": "1"}]}}}
render_pipeline_steps("campaign/test", {}, graph, {"nodes": states}, [])
""").run()
    assert not app.exception
    assert "Files · one.pdb · two.cif" in [item.value for item in app.text]
    assert "Job ABC · 4 CPU cores · GPU 1" in [item.value for item in app.caption]
    assert "2 structures · 20 outputs" in app.dataframe[0].value.Progress.tolist()


def test_monitor_picks_up_late_graph_and_status_transitions_with_stale_catalog(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui as ui
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import write_json

    # Simulate the controller publishing between the page render and a fragment tick.
    snapshots = []
    transitions = iter(["snapshot", "running", "completed"])

    def component():
        event = next(transitions, None)
        if event == "snapshot":
            write_json(tmp_path / "graph_snapshot.json", {"nodes": [{"id": "test", "data": {"label": "Saved label"}}]})
        elif event:
            write_json(tmp_path / "metadata.json", {"status": event})
            write_json(tmp_path / "graph_execution.json", {"nodes": {"test": {"status": event}}})
        return lambda monitor, **kwargs: snapshots.append(monitor)

    monkeypatch.setattr(ui, "_component", component)
    app = AppTest.from_string(f'''
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_runs
local = dict(task_group="campaign", run_id="submission", run_dir={str(tmp_path)!r}, status="queued")
_render_pipeline_runs("test", "project", lambda **kwargs: {{"items": [local]}}, None)
''').run()
    assert not app.exception
    assert len(snapshots) == 1
    assert snapshots[0]["cards"][0]["label"] == "Saved label"
    assert snapshots[0]["cards"][0]["status"] == "Completed"
    assert any("Completed" in item.value for item in app.markdown)


def test_repeated_steps_keep_canvas_order_in_results_block_reasons_and_recovery():
    from mn_molecular_design_studio.pipeline_monitor import monitor_graph, step_reason
    from mn_molecular_design_studio.pipeline_recovery import recovery_plan
    from mn_molecular_design_studio.pipeline_run_preview import step_labels

    graph = {"id": "test", "nodes": [{"id": key, "data": {"label": label}} for key, label in (
        ("late", "Search"), ("early", "Search"), ("results", "Results"))],
        "edges": [{"source": "early", "target": "late"}, {"source": "late", "target": "results"}]}
    execution = {"graph_id": "test", "status": "failed", "nodes": {
        "early": {"status": "completed", "output": {"structure_paths": ["a.pdb"]}},
        "late": {"status": "failed", "job_run_dir": "child"},
        "results": {"status": "blocked", "error": "An upstream step failed."}}}
    cards = monitor_graph("campaign/test", {}, graph, execution)["cards"]
    labels = {card["id"]: card["label"] for card in cards}
    assert [card["label"] for card in cards] == ["Search · 2", "Search · 1", "Results"]
    assert labels == step_labels(graph) == recovery_plan(graph, execution)["labels"]
    assert "Search · 1" in step_reason(graph, execution, {"id": "results", "status": "blocked"})


def test_terminal_run_without_snapshot_stops_waiting(tmp_path):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string(f"""
from mn_molecular_design_studio.pipeline_run_results_ui import render_monitor
row = dict(task_group="campaign", run_id="empty", run_dir={str(tmp_path)!r}, status="completed")
render_monitor(row, {{}}, None, None, "student")
""").run()
    assert not app.exception
    assert "No steps were recorded" in app.info[0].value


def test_prediction_inputs_only_show_saved_names_in_paged_details():
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio.pipeline_monitor import monitor_graph

    graph = {"nodes": [{"id": "input", "data": {"label": "Inputs"}}, {"id": "predict"}],
             "edges": [{"source": "input", "target": "predict"}]}
    tasks = [{"name": f"Entry {i}_Example", "compound_name": "Example", "protein_sequences": "private"}
             for i in range(13)] + [{"name": "/private/file"}, None]
    execution = {"nodes": {
        "input": {"status": "completed", "output": {"molecule_task": {"compound_set_file": "/private/data"}}},
        "predict": {"status": "completed", "candidate_count": 75,
                    "execution_specification": {"effective_parameters": {"tasks": tasks}}}}}
    monitor = monitor_graph("campaign/run", {}, graph, execution)
    assert monitor["cards"][-1]["detail"] == "15 sequence–compound pairs · 75 outputs"
    assert "Example" not in str(monitor) and "private" not in str(monitor)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_run_results_ui import render_pipeline_steps
st.session_state["pipeline-run-step-campaign/run"] = "predict"
render_pipeline_steps("campaign/run", {}, st.session_state.graph, st.session_state.execution, [])
""")
    app.session_state.graph = graph
    app.session_state.execution = execution
    app.run()
    assert not app.exception
    assert "Entry 0 + Example" in app.text[-1].value and "Entry 12" not in app.text[-1].value
    app.number_input[0].set_value(2).run()
    assert not app.exception
    assert app.text[-1].value == "Entry 12 + Example · Input 14 · Input 15"
