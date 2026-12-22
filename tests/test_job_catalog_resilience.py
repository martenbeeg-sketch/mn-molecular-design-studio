from __future__ import annotations

import json
import os
import sqlite3
import threading
import time
from contextlib import closing
from pathlib import Path

import pytest

from mn_molecular_design_studio import job_catalog


def _write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload), encoding="utf-8")


def test_reconcile_does_not_block_when_another_scan_is_running(tmp_path, monkeypatch):
    lock = threading.Lock()
    lock.acquire()
    monkeypatch.setattr(job_catalog, "_RECONCILE_LOCK", lock)
    monkeypatch.setattr(
        job_catalog,
        "_reconcile_locked",
        lambda _root: (_ for _ in ()).throw(AssertionError("redundant scan ran")),
    )

    job_catalog.reconcile(tmp_path / "runs")

    lock.release()


def test_job_path_lookup_applies_owner_and_project_access(tmp_path, monkeypatch):
    root = tmp_path / "runs"
    run = root / "ligand-md" / "run-1"
    _write_json(run / "metadata.json", {"status": "completed"})
    _write_json(run / "molecular_design_studio.json", {"studio_owner_id": "owner", "project_id": "project"})
    artifact = run / "artifacts" / "production.xtc"
    artifact.parent.mkdir()
    artifact.write_bytes(b"trajectory")
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(root))
    monkeypatch.setattr(job_catalog, "catalog_path", lambda: tmp_path / "catalog.sqlite3")
    monkeypatch.setattr(job_catalog, "_SCHEMA_READY_PATH", None)
    job_catalog._upsert(root, run, refresh_artifacts=False)

    assert not job_catalog.path_is_within_accessible_job(artifact, access_owner_id="owner")
    assert job_catalog.path_is_within_accessible_job(
        artifact, access_owner_id="owner", accessible_project_ids=["project"]
    )
    assert job_catalog.path_is_within_accessible_job(artifact, access_owner_id="member", accessible_project_ids=["project"])
    assert not job_catalog.path_is_within_accessible_job(artifact, access_owner_id="outsider", accessible_project_ids=["other"])


def test_metadata_refresh_reuses_success_when_result_file_is_unchanged(tmp_path, monkeypatch):
    root = tmp_path / "runs"
    run = root / "design" / "run-1"
    run.mkdir(parents=True)
    _write_json(run / "metadata.json", {"task_group": "design", "status": "completed"})
    _write_json(run / "input.json", {"tool": "rfd4_proteina", "params": {}})
    _write_json(run / "result.json", {"success": True, "metrics": {"large": [1, 2, 3]}})
    monkeypatch.setattr(job_catalog, "catalog_path", lambda: tmp_path / "catalog.sqlite3")
    monkeypatch.setattr(job_catalog, "_SCHEMA_READY_PATH", None)

    job_catalog._upsert(root, run, refresh_artifacts=False)
    result_mtime = (run / "result.json").stat().st_mtime_ns
    metadata_path = run / "metadata.json"
    _write_json(metadata_path, {"task_group": "design", "status": "completed", "current_phase": "done"})
    os.utime(metadata_path, ns=(metadata_path.stat().st_atime_ns, metadata_path.stat().st_mtime_ns + 1_000_000_000))

    read_json = job_catalog._read_json

    def reject_unchanged_result_read(path):
        if Path(path).name == "result.json":
            raise AssertionError("unchanged result.json was parsed again")
        return read_json(path)

    monkeypatch.setattr(job_catalog, "_read_json", reject_unchanged_result_read)
    job_catalog._upsert(root, run, refresh_artifacts=False)

    with job_catalog._connection() as connection:
        row = connection.execute(
            "SELECT success, result_mtime_ns, current_phase FROM jobs WHERE task_group='design' AND run_id='run-1'"
        ).fetchone()
    assert row["success"] == 1
    assert row["result_mtime_ns"] == result_mtime
    assert row["current_phase"] == "done"


def test_large_result_indexes_root_success_without_loading_candidate_payload(tmp_path, monkeypatch):
    result_path = tmp_path / "result.json"
    monkeypatch.setattr(job_catalog, "_RESULT_INLINE_READ_LIMIT", 128)
    monkeypatch.setattr(job_catalog, "_RESULT_TAIL_READ_BYTES", 256)
    result_path.write_text(
        json.dumps(
            {
                "outputs": {"candidate": {"success": False, "structure": "x" * 2_000_000}},
                "success": True,
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    success, workers = job_catalog._read_result_index_fields(result_path)

    assert success is True
    assert workers == []


def test_large_result_without_root_success_does_not_use_nested_success(tmp_path, monkeypatch):
    result_path = tmp_path / "result.json"
    monkeypatch.setattr(job_catalog, "_RESULT_INLINE_READ_LIMIT", 1)
    monkeypatch.setattr(job_catalog, "_RESULT_TAIL_READ_BYTES", 128)
    result_path.write_text(
        json.dumps({"outputs": {"candidate": {"success": True, "structure": "x" * 1_000}}, "status": "done"}, indent=2),
        encoding="utf-8",
    )

    success, workers = job_catalog._read_result_index_fields(result_path)

    assert success is None
    assert workers == []


def test_indexed_search_returns_while_catalog_refresh_runs_in_background(tmp_path, monkeypatch):
    root = tmp_path / "runs"
    run = root / "design" / "run-1"
    run.mkdir(parents=True)
    _write_json(run / "metadata.json", {"task_group": "design", "status": "completed"})
    _write_json(run / "input.json", {"tool": "rfd4_proteina", "params": {}})
    _write_json(run / "result.json", {"success": True})
    monkeypatch.setattr(job_catalog, "catalog_path", lambda: tmp_path / "catalog.sqlite3")
    monkeypatch.setattr(job_catalog, "_results_root", lambda: root)
    monkeypatch.setattr(job_catalog, "_SCHEMA_READY_PATH", None)
    job_catalog._upsert(root, run, refresh_artifacts=False)

    started = threading.Event()
    finish = threading.Event()

    def slow_scan(_root, _catalog):
        started.set()
        finish.wait(timeout=3)

    monkeypatch.setattr(job_catalog, "_reconcile_locked", slow_scan)
    root_key = (root.resolve(), job_catalog.catalog_path())
    with job_catalog._RECONCILE_SCHEDULE_LOCK:
        job_catalog._RECONCILE_SCHEDULED.discard(root_key)

    before = time.monotonic()
    page = job_catalog.search_jobs(access_admin=True, limit=10)
    elapsed = time.monotonic() - before
    try:
        assert page["total"] == 1
        assert elapsed < 0.5
        assert started.wait(timeout=1)
    finally:
        finish.set()
        deadline = time.monotonic() + 1
        while time.monotonic() < deadline:
            with job_catalog._RECONCILE_SCHEDULE_LOCK:
                if root_key not in job_catalog._RECONCILE_SCHEDULED:
                    break
            time.sleep(0.01)


def test_worker_transitions_visible_before_scan_without_hiding_new_artifacts(tmp_path, monkeypatch):
    from mn_molecular_design_studio.engine.workflow_engine.core import jobs

    root = tmp_path / "runs"
    run = root / "campaign" / "sample"
    _write_json(run / "metadata.json", {"status": "queued", "task_group": "campaign"})
    _write_json(run / "molecular_design_studio.json", {"studio_owner_id": "owner"})
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(root))
    monkeypatch.setattr(job_catalog, "catalog_path", lambda: tmp_path / "catalog.sqlite3")
    monkeypatch.setattr(job_catalog, "_SCHEMA_READY_PATH", None)
    monkeypatch.setattr(job_catalog, "_reconcile_for_read", lambda root: None)
    job_catalog._upsert(root, run, refresh_artifacts=True)

    def state():
        page = job_catalog.search_jobs(access_owner_id="owner", include_status_counts=True)
        assert page["status_counts"] == {page["items"][0]["status"]: 1}
        return page["items"][0]["status"]

    assert state() == "queued"
    jobs.update_status(run, "running")
    assert state() == "running"
    _write_json(run / "result.json", {"success": False})
    jobs.update_status(run, "failed")
    assert state() == "failed"
    # A worker reporting completion cannot override a failed result.
    jobs.update_status(run, "completed", artifact_validation={"status": "complete"})
    assert state() == "failed"
    jobs.prepare_job_for_resume(run)
    assert state() == "queued"
    _write_json(run / "artifacts" / "saved.json", {"rows": [0]})
    _write_json(run / "result.json", {"success": True})
    jobs.update_status(run, "completed", artifact_validation={"status": "complete"})
    assert state() == "completed"
    assert job_catalog.search_jobs(access_owner_id="outsider")["total"] == 0
    assert "saved.json" in {item["name"] for item in job_catalog.job_artifacts("campaign", run.name)}


def test_publishing_status_is_optional_and_cannot_update_a_different_root(tmp_path, monkeypatch):
    run = tmp_path / "runs" / "sample" / "local"
    _write_json(run / "metadata.json", {"status": "queued"})
    _write_json(run / "molecular_design_studio.json", {})
    monkeypatch.setattr(job_catalog, "_results_root", lambda: tmp_path / "runs")
    path = tmp_path / "catalog.sqlite3"
    monkeypatch.setattr(job_catalog, "catalog_path", lambda: path)
    monkeypatch.setattr(job_catalog, "_SCHEMA_READY_PATH", None)
    job_catalog.publish_job_status(run, {"status": "failed"})
    assert not path.exists()
    job_catalog._upsert(tmp_path / "runs", run, refresh_artifacts=False)
    other = tmp_path / "other" / "sample" / "local"
    _write_json(other / "molecular_design_studio.json", {})
    job_catalog.publish_job_status(other, {"status": "failed"})
    with job_catalog._connection() as db:
        assert db.execute("SELECT status FROM jobs").fetchone()[0] == "queued"
        db.execute("BEGIN IMMEDIATE")
        job_catalog.publish_job_status(run, {"status": "failed"})
        assert db.execute("SELECT status FROM jobs").fetchone()[0] == "queued"


def test_project_assignment_after_completion_does_not_hide_final_repair(tmp_path, monkeypatch):
    root = tmp_path / "runs"
    run = root / "ligand-preparation" / "sample"
    _write_json(run / "metadata.json", {"status": "running", "task_group": "ligand-preparation"})
    _write_json(run / "artifacts/worker/result.json", {"success": True})
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(root))
    monkeypatch.setattr(job_catalog, "catalog_path", lambda: tmp_path / "catalog.sqlite3")
    monkeypatch.setattr(job_catalog, "_SCHEMA_READY_PATH", None)
    monkeypatch.setattr(job_catalog, "_reconcile_for_read", lambda root: None)
    job_catalog._upsert(root, run, refresh_artifacts=True)
    _write_json(run / "artifacts/prepared/repair_report.json", {"verified": True})
    _write_json(run / "result.json", {"success": True})
    _write_json(run / "molecular_design_studio.json", {"studio_owner_id": "owner"})
    job_catalog.update_job_project(run)
    rows = job_catalog.job_artifacts("ligand-preparation", run.name)
    assert "repair_report.json" in {row["name"] for row in rows}
    assert [row["name"] for row in rows].count("result.json") == 2


def test_catalog_defaults_are_isolated_per_test(tmp_path):
    assert job_catalog.catalog_path().is_relative_to(tmp_path)
    assert job_catalog._results_root().is_relative_to(tmp_path)


def test_delayed_scan_keeps_original_catalog_across_workspace_changes(tmp_path, monkeypatch):
    # Simulate a scan starting after fixture teardown and changing workspace
    # again between inspecting metadata and committing the artifact index.
    original, second, third = (tmp_path / name for name in ("fixture", "second", "third"))
    root = original / "runs"
    run = root / "analysis" / "sample"
    _write_json(run / "metadata.json", {"status": "completed", "tool": "example"})
    _write_json(run / "result.json", {"success": True})
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(original))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(root))
    path = job_catalog.catalog_path()
    pending = []
    monkeypatch.setattr(threading.Thread, "start", lambda thread: pending.append(thread))
    payload = job_catalog._job_payload

    def change_workspace(*args, **kwargs):
        monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(third))
        return payload(*args, **kwargs)

    monkeypatch.setattr(job_catalog, "_job_payload", change_workspace)
    job_catalog.reconcile(wait=False)
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(second))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(second / "runs"))
    worker, = pending
    worker.run()
    assert not (second / "database").exists()
    assert not (third / "database").exists()
    with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)) as db:
        assert db.execute("SELECT path FROM storage_roots").fetchall() == [(str(root),)]
        assert db.execute("SELECT run_id FROM jobs").fetchall() == [("sample",)]
        assert db.execute("SELECT count(*) FROM job_artifacts").fetchone()[0] == 2


def test_foreign_pytest_tree_cannot_register_in_another_catalog(tmp_path, monkeypatch):
    workspace = tmp_path / "studio"
    root = tmp_path / "pytest-of-user" / "pytest-1810" / "test_example0" / "runs"
    run = root / "analysis" / "sample"
    _write_json(run / "metadata.json", {"status": "completed"})
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(workspace))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(root))
    for action in (lambda: job_catalog.reconcile(root), lambda: job_catalog.reconcile(root, wait=False),
                   lambda: job_catalog.update_job_project(run), lambda: job_catalog.search_jobs(access_admin=True)):
        with pytest.raises(ValueError, match="pytest"):
            action()
        assert not job_catalog.catalog_path().exists()

    # Real external Results folders, including names with "test", stay supported.
    external = tmp_path / "external-test-results"
    _write_json(external / "analysis" / "sample" / "metadata.json", {"status": "completed"})
    job_catalog.reconcile(external)
    with job_catalog._connection() as db:
        assert [row["path"] for row in db.execute("SELECT path FROM storage_roots")] == [str(external)]
