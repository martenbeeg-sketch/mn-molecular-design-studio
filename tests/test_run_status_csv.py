"""Status and CSV export behavior for local jobs and grouped runs."""
import csv
import io
import json

from mn_molecular_design_studio import job_catalog
from mn_molecular_design_studio.cluster.ui import _run_summary_csv

def test_catalog_status_totals_use_same_permissions_filters_and_hidden_rows_as_page(tmp_path, monkeypatch):
    for setting in ("HOME", "APP_HOME", "RUN_DIR"):
        monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_" + setting, str(tmp_path / ("runs" if setting == "RUN_DIR" else "workspace")))
    for index, (owner, state) in enumerate([("me", "completed"), ("me", "failed"), ("other", "failed"),
                                             ("me", "failed"), ("me", "running")]):
        run = tmp_path / "runs" / "analysis" / f"test-{index}"
        run.mkdir(parents=True)
        (run / "metadata.json").write_text(json.dumps({"tool": "sample", "campaign_name": "Sample",
            "status": state, "task_group": "analysis", "run_id": run.name, "hidden": index == 4}))
        (run / "molecular_design_studio.json").write_text(json.dumps({"studio_owner_id": owner}))
        job_catalog.update_job_project(run)
    filters = dict(query="Sample", limit=1, access_owner_id="me")
    page = job_catalog.search_jobs(**filters, include_status_counts=True)
    assert page["total"] == 3 and len(page["items"]) == 1
    assert page["status_counts"] == {"completed": 1, "failed": 2}
    assert job_catalog.search_jobs(**filters, statuses=["failed"], include_status_counts=True)["status_counts"] == {"failed": 2}
    assert "status_counts" not in job_catalog.search_jobs(**filters)
    filtered = job_catalog.search_jobs(**filters, statuses=["Failed", "Lost"], include_status_counts=True,
                                       count_before_status_filter=True)
    assert filtered["total"] == 2 and filtered["next_cursor"] == "1"
    assert filtered["status_counts"] == page["status_counts"]
    assert [r["status"] for r in filtered["items"]] == ["failed"]


def test_campaign_export_preserves_member_identity_and_escapes_spreadsheet_text():
    jobs = [{"cluster_job_id": "first", "status": "completed", "node_id": "a"},
            {"cluster_job_id": "second", "status": "failed", "node_id": "b"}]
    exported = _run_summary_csv([{"root": jobs[0], "members": jobs, "label": "=1+2", "kind": "campaign"}], {}, stale=True)
    row, = csv.DictReader(io.StringIO(exported.decode("utf-8-sig")))
    assert row["Status"] == "Partial" and row["Jobs"] == "2"
    assert row["Run"] == "'=1+2" and row["Job references"] == "first | second"
    assert row["Snapshot"] == "Last synchronized"


def test_export_reads_one_snapshot_while_job_visibility_changes(tmp_path, monkeypatch):
    for setting in ("HOME", "APP_HOME", "RUN_DIR"):
        monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_" + setting, str(tmp_path / ("runs" if setting == "RUN_DIR" else "workspace")))
    for index in range(5):
        run = tmp_path / "runs" / "analysis" / f"test-{index}"
        run.mkdir(parents=True)
        (run / "metadata.json").write_text(json.dumps({"tool": "sample", "campaign_name": f"Sample {index}",
            "status": "completed", "task_group": "analysis", "run_id": run.name}))
        (run / "molecular_design_studio.json").write_text(json.dumps({"studio_owner_id": "other" if index == 1 else "me"}))
        job_catalog.update_job_project(run)
    filters = dict(query="Sample", statuses=["completed"], sort_by="name_asc", access_owner_id="me")
    expected = [item["run_id"] for item in job_catalog.search_jobs(**filters)["items"]]
    records = job_catalog.iter_jobs_for_export(**filters)
    assert next(records)["run_id"] == expected[0] == "test-0"
    job_catalog.set_job_hidden("analysis", "test-2")
    assert [row["run_id"] for row in records] == expected[1:] == ["test-2", "test-3", "test-4"]
    assert [row["run_id"] for row in job_catalog.iter_jobs_for_export(**filters)] == ["test-0", "test-3", "test-4"]
