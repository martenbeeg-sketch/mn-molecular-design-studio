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
