"""Only display evidence belonging to this specific run, even on a peer."""
import json
import sqlite3

import pytest

from mn_molecular_design_studio import job_catalog, pipeline_history as history
from mn_molecular_design_studio.pipeline_monitor import campaign_progress


@pytest.fixture
def saved(tmp_path, monkeypatch):
    root = tmp_path / "runs"
    directory = root / "campaign" / "parent"
    directory.mkdir(parents=True)
    catalog = tmp_path / "jobs.db"
    monkeypatch.setattr(job_catalog, "catalog_path", lambda: catalog)
    monkeypatch.setattr(job_catalog, "_results_root", lambda: root)
    monkeypatch.setattr(history.config, "home", lambda: tmp_path)
    (tmp_path / "node-id").write_text("here")
    with sqlite3.connect(catalog) as db:
        db.execute("""CREATE TABLE jobs (storage_root_id, task_group, run_id, run_relative_path,
                   tool, owner_id, project_id, campaign_id, hidden, pipeline_parent_node_id, status)""")
        db.execute("""INSERT INTO jobs VALUES (?, 'task', 'job', 'task/job', 'example', 'owner',
                   'project', 'parent', 0, 'here', 'completed')""", (job_catalog._root_id(root),))
    report = root / "task/job/artifacts/distributed_campaign/summary.json"
    report.parent.mkdir(parents=True)
    report.write_text(json.dumps(dict(accepted_target=10, termination_reason="target_reached",
        acceptance_level="validated", counters=dict(validated_accepted_candidates=13, rejected_candidates=2,
        designs_authorized=20, private_field="sensitive"), attempts=["sensitive"])))
    parent = dict(owner_id="owner", project_id="project", status="completed", run_id="parent")
    execution = {"nodes": {
        "work": {"job_run_dir": "runs:///task/job", "status": "completed"},
        "end": {"status": "completed", "campaign_stop": dict(generator_node="work", generator_tool="example",
                passing_design_target=10, unique_accepted=False, campaign_summary={})},
    }}
    return parent, execution, directory, report


def test_recover_exact_report_for_display_only(saved):
    parent, execution, directory, report = saved
    original = report.read_bytes()
    receipt = history.read_history(parent, execution, directory)
    assert "sensitive" not in json.dumps(receipt) and "task/job" not in json.dumps(receipt)
    # A peer receives just the aggregate counts and reason.
    projected = history.with_history(execution, json.loads(json.dumps(receipt)))
    card = campaign_progress(projected, parent["status"])
    assert card["linked"] and card["badge"] == "Goal reached"
    assert card["heading"] == "Passed validation 13 / 10" and card["fraction"] == 1
    assert card["details"] == ["Rejected 2"]
    assert report.read_bytes() == original and campaign_progress(execution, "completed") is None
    stop = execution["nodes"]["end"]["campaign_stop"]
    stop["unique_accepted"] = True
    assert campaign_progress(history.with_history(execution, receipt), "completed")["fraction"] is None
    stop["campaign_summary"] = {"termination_reason": "budget_exhausted"}
    assert not history.read_history(parent, execution, directory)
    assert campaign_progress(history.with_history(execution, receipt), "completed")["badge"] == "Attempt limit reached"


@pytest.mark.parametrize("change", ["owner_id='other'", "project_id='other'", "campaign_id='other'", "hidden=1",
                                    "pipeline_parent_node_id='peer'", "tool='other'", "storage_root_id='other'"])
def test_unrelated_or_hidden_reports_are_ignored(saved, change):
    parent, execution, directory, _ = saved
    with sqlite3.connect(job_catalog.catalog_path()) as db:
        db.execute("UPDATE jobs SET " + change)
    assert not history.read_history(parent, execution, directory)


def test_wrong_goal_untrusted_paths_and_bad_reports_are_ignored(saved):
    parent, execution, directory, report = saved
    for bad in ["runs:///../job", "runs:///other/job", "https://example.org/task/job", "/tmp/task/job"]:
        execution["nodes"]["work"]["job_run_dir"] = bad
        assert not history.read_history(parent, execution, directory)
    execution["nodes"]["work"]["job_run_dir"] = "runs:///task/job"
    actual = report.rename(report.with_suffix(".original"))
    report.symlink_to(actual)
    assert not history.read_history(parent, execution, directory)
    report.unlink()
    for data in ['{"accepted_target": 11}', '{', '[]', ' ' * (1024 * 1024 + 1)]:
        report.write_text(data)
        assert not history.read_history(parent, execution, directory)


def test_stale_worker_statuses_use_only_final_scoped_receipts(saved):
    from mn_molecular_design_studio.pipeline_run_results import project_steps

    parent, execution, directory, _ = saved
    parent["status"] = "cancelled"
    with sqlite3.connect(history.config.home() / "coordinator.sqlite3") as db:
        db.execute("CREATE TABLE jobs (id PRIMARY KEY, owner_id, project_id, data_state, payload)")
        db.executemany("INSERT INTO jobs VALUES (?, ?, ?, ?, ?)", [
            ("retry", "owner", "project", "present", '{"status":"failed"}'),
            ("other", "other", "project", "present", '{"status":"cancelled"}'),
            ("wrong", "owner", "another", "present", '{"status":"completed"}'),
            ("missing", "owner", "project", "not_found", '{"status":"completed"}'),
            ("first", "owner", "project", "present", '{"status":"completed"}'),
        ])
    jobs = [{"status": "queued", "attempts": [{"run_dir": "runs:///task/job"}]},
            {"status": "running", "attempts": [{"cluster_job_id": "first"}, {"cluster_job_id": "retry"}]},
            {"status": "collecting", "cluster_job_id": "first"},
            {"status": "queued"},
            {"status": "partial", "cluster_job_id": "first"},
            {"status": "queued", "cluster_job_id": "first", "attempts": [{"cluster_job_id": "retry"}]}]
    jobs += [dict(status="waiting_for_workstation", cluster_job_id=key) for key in ("other", "wrong", "missing")]
    execution["nodes"]["work"].update(status="running", batches=jobs)
    receipts = history.read_history(parent, execution, directory)
    assert receipts["batches"] == {"work": {"0": "completed", "1": "failed", "2": "completed"}}
    shown = history.with_history(execution, json.loads(json.dumps(receipts)))
    linked = [dict(parent, cluster_job_id="first", status="completed")]
    step = project_steps("campaign/parent", parent, {}, shown, step_id="work")["step"]
    assert step["status"] == "interrupted"
    assert step["worker_batch_statuses"] == dict(completed=2, failed=1, not_submitted=1, partial=1, unconfirmed=4)
    assert "Last recorded as waiting for workstation" in step["batches"][-1]["detail"]
    assert jobs[0]["status"] == "queued"
    refreshed = project_steps("campaign/parent", parent, {}, shown, linked, step_id="work")["step"]
    assert refreshed["batches"][4]["status"] == "partial"
    assert refreshed["batches"][5]["status"] == "unconfirmed"


def test_live_batches_stay_live_and_disconnected_history_is_honest(saved):
    from mn_molecular_design_studio.pipeline_run_results import project_steps

    parent, _, directory, _ = saved
    execution = {"nodes": {"step": {"status": "running", "batches": [
        {"status": "running", "cluster_job_id": "absent"}]}}}
    for state, expected in (("running", "running"), ("failed", "unconfirmed")):
        row = dict(parent, status=state)
        assert not history.read_history(row, execution, directory)
        view = project_steps("campaign/parent", row, {}, execution)
        assert view["steps"][0]["worker_batch_statuses"] == {expected: 1}
    assert not (history.config.home() / "coordinator.sqlite3").exists()


def test_peer_inspection_carries_the_linked_report_without_editing_results(saved, monkeypatch):
    from mn_molecular_design_studio.cluster.agent import Agent
    from mn_molecular_design_studio.engine.workflow_engine.services import local_automation

    parent, execution, directory, _ = saved
    parent.update(tool="visual_pipeline", task_group="campaign", run_dir=str(directory))
    monkeypatch.setattr(history.config, "identity", lambda: "here")
    outputs = {"pipeline_nodes": execution["nodes"], "comparison_status": "partial"}
    monkeypatch.setattr(local_automation, "inspect_job", lambda *a, **kw: {
        "job": parent, "metadata": {}, "input": {}, "result": {"outputs": outputs},
        "candidates": [], "candidate_count": 0, "campaign_result_path": None,
    })
    command = dict(kind="inspect", job_id="job", id="inspect", owner_id="owner",
                   payload={"local_reference": "campaign/parent"})
    response, error = Agent().execute(command)
    assert not error
    receipt = response["pipeline_history"]
    assert "sensitive" not in json.dumps(receipt)
    recorded = {"nodes": response["result"]["outputs"]["pipeline_nodes"]}
    assert campaign_progress(recorded, "completed") is None
    assert campaign_progress(history.with_history(recorded, receipt), "completed")["linked"]
