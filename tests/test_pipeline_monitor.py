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
