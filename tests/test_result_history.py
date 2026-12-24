"""Historical Results are evidence-backed, reversible and access scoped."""
import json

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio.cluster import config, result_history as history, ui


@pytest.fixture
def isolated(tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(tmp_path / "runs"))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(tmp_path / "home"))
    monkeypatch.delenv("MDS_READ_ONLY_PREVIEW", raising=False)
    monkeypatch.delenv("MDS_API_BASE_URL", raising=False)
    return tmp_path / "runs"


def job(run="old", **changes):
    return dict({"node_id": "owner", "node_name": "Archive", "cluster_job_id": "job-" + run,
                 "task_group": "analysis", "run_id": run, "local_reference": "analysis/" + run,
                 "status": "completed", "data_state": "not_found", "availability": "files_unavailable",
                 "campaign_name": "Test retired sample", "tool": "analysis"}, **changes)


def test_labels_require_explicit_evidence_and_never_rename_or_remove_jobs(isolated, monkeypatch):
    admin = {"role": "admin"}
    row = job()
    assert history.category(row, {}) == "Unavailable"
    with pytest.raises(PermissionError):
        history.set_label({"role": "user"}, row, "Test")
    for label in ("Test", "Retired"):
        history.set_label(admin, row, label)
        labels = history.load_labels()
        assert history.category(row, labels) == label
        assert history.category(job(node_id="other"), labels) == "Unavailable"
        assert history.category(job(task_group="other"), labels) == "Unavailable"
        assert history.category(job(status="paused"), labels) == "Current"
        assert history.category(job(data_state="present", availability="offline"), labels) == "Current"
        assert history.category(job(migration_target="prerequisite"), labels) == "Migrated"
    history.set_label(admin, row, "Unavailable")
    assert history.load_labels() == {}
    monkeypatch.setattr(history, "_AUDITED_TESTS", {history.identity(row)})
    assert history.category(row, {}) == "Test"
    with pytest.raises(ValueError):
        history.set_label(admin, row, "Retired")
    monkeypatch.setenv("MDS_READ_ONLY_PREVIEW", "1")
    with pytest.raises(PermissionError):
        history.set_label(admin, job("another"), "Retired")
    assert row == job()


def test_unconfirmed_requires_old_status_and_recent_empty_scheduler_report(isolated):
    import time
    from mn_molecular_design_studio.cluster.store import Store

    now = time.time()
    node = dict(availability="online", name="Here", last_seen_at="", snapshot={"scheduler_idle_at": now})
    for status in ("paused", "queued", "running"):
        row = job(status=status, updated_at="2025-01-01T10:00:00+00:00")
        assert history.category(row) == "Current"
        shown = Store._present_job(dict(row), node)
        assert history.category(shown) == "Unconfirmed" and shown["status"] == status
        assert history.category(dict(shown, data_state="present")) == "Unconfirmed"
        assert history.category(dict(shown, updated_at="invalid")) == "Current"
        assert history.category(dict(shown, task_group="pending")) == "Current"
        assert history.category(Store._present_job(dict(shown), dict(node, availability="offline"))) == "Current"
        assert history.category(Store._present_job(dict(row), dict(node, snapshot={"scheduler_idle_at": now-120}))) == "Current"


def test_empty_scheduler_signal_is_bounded_and_fails_closed(isolated, monkeypatch):
    from unittest.mock import Mock
    from mn_molecular_design_studio.cluster.agent import Agent
    from mn_molecular_design_studio.engine.workflow_engine.core import central_scheduler

    client = Mock()
    monkeypatch.setattr(central_scheduler, "_client", lambda **k: client)
    instance = Agent()
    client.status.return_value = {"status": "ok", "job_counts": {"completed": 12}}
    stamp = instance._idle_report()
    assert stamp and instance._idle_report() == stamp and client.status.call_count == 1
    for counts in ({"queued": 1}, {"running": 1}, {"paused": 1}, {"unknown": 1}, None):
        instance._queue_checked = 0
        client.status.return_value = {"status": "ok", "job_counts": counts}
        assert instance._idle_report() is None


def test_unconfirmed_history_keeps_files_and_rechecks_scope(isolated, monkeypatch):
    import time
    details = dict(status="queued", updated_at="2025-01-01T10:00:00+00:00", scheduler_idle_at=time.time())
    rows = [job("gone", **details), job("hidden", hidden=True, **details),
            job("available", availability="online", data_state="present", **details)]
    monkeypatch.setattr(ui, "catalog", lambda *a, **k: ({"items": list(rows)}, False))
    opened = []
    monkeypatch.setattr(ui, "_navigate_to_job_details", opened.append)
    app = AppTest.from_string(
        'from mn_molecular_design_studio.cluster import ui\n'
        'ui.render_runs({"id":"reader"}, "token", lambda **kw: {"items":[], "total":0})'
    ).run()
    control = app.segmented_control(key="cluster-results-records")
    assert control.options[-1] == "Unconfirmed · 2"
    assert not app.session_state["cluster-results-has-active-jobs"]
    control.set_value("Unconfirmed").run()
    assert not app.exception and any("Original folder unavailable" in c.value for c in app.caption)
    button, = [b for b in app.button if b.label == "Open record"]
    button.click().run()
    assert opened == ["cluster:job-available"]
    rows.pop()
    app.button(key=button.key).click().run()
    assert not app.exception and len(opened) == 1
    assert any("no longer available" in message.value for message in app.warning)


def test_index_requires_owner_files_and_consistent_ids(isolated, tmp_path):
    base = isolated / "_mn_ligand_migration"
    group = "structure-jobs"
    source = f"{group}/abc"
    folder = base / "dependencies" / source
    folder.mkdir(parents=True)
    marker = dict(source_application="MN-Ligand", role="dependency", source_run_id="abc", source_task_group=group)
    (folder / "mn_ligand_migration.json").write_text(json.dumps(marker))
    (folder / "metadata.json").write_text(json.dumps(dict(legacy_migration=marker)))
    (folder / "artifacts.json").write_text("{}")
    entry = dict(run_id="abc", task_group=group, path=folder.relative_to(isolated).as_posix())
    index = dict(schema_version=1, dependencies=[entry], source_run_to_job={})
    path = base / "aggregate_index.json"

    def check():
        history._scan.cache_clear()
        return history.migration_targets("owner")

    path.write_text("{")
    assert check() == {}
    path.write_text(json.dumps(index))
    assert check() == {}
    (tmp_path / "outside.pdb").write_text("END")
    coordinate = folder / "target.pdb"
    coordinate.symlink_to(tmp_path / "outside.pdb")
    assert check() == {}
    coordinate.unlink()
    coordinate.write_text("END")
    assert check() == {source: "prerequisite"}
    path.write_text(json.dumps(dict(index, dependencies=[entry, entry])))
    assert check() == {}
    path.write_text(json.dumps(dict(index, source_run_to_job={"abc": {"path": "../bad"}})))
    assert check() == {}
    path.write_text(json.dumps(index))
    (folder / "mn_ligand_migration.json").write_text(json.dumps(dict(marker, source_run_id="other")))
    assert check() == {}


def test_migration_links_are_scoped_to_current_visible_owner_jobs():
    target = job("new", availability="online", data_state="present")
    row = job(migration_target=history.identity(target))
    assert history.replacement(row, history.replacements([target])) == target
    for changes in ({"hidden": True}, {"node_id": "other"}, {"task_group": "other"},
                    {"local_reference": "analysis/other"}, {"data_state": "not_found"},
                    {"availability": "offline"}, {"status": "running"}):
        assert history.replacement(row, history.replacements([dict(target, **changes)])) is None
    assert history.replacement(job(migration_target="prerequisite"), history.replacements([target])) is None


def test_returning_local_files_override_old_history(isolated, monkeypatch):
    row = job(node_id=config.identity(), migration_target="prerequisite")
    monkeypatch.setattr(ui, "catalog", lambda *a, **kw: ({"items": [row]}, False))
    snapshot = ui._refresh_results_snapshot({"id": "reader"}, "token", lambda **kw: {
        "items": [{"task_group": "analysis", "run_id": "old"}], "total": 1})
    fresh, = snapshot["items"]
    assert fresh["data_state"] == "present" and "migration_target" not in fresh
    assert history.category(fresh, {}) == "Current"


def test_history_view_checks_access_again_when_opening_replacement(isolated, monkeypatch):
    target = job("mnligand-abc", availability="online", data_state="present", campaign_name="Combined result")
    original = job(migration_target=history.identity(target))
    rows = [original, target, job("prereq", migration_target="prerequisite"), job("hidden", hidden=True)]
    monkeypatch.setattr(ui, "catalog", lambda *a, **kw: ({"items": list(rows), "total": len(rows)}, False))
    opened = []
    monkeypatch.setattr(ui, "_navigate_to_job_details", opened.append)
    app = AppTest.from_string(
        'from mn_molecular_design_studio.cluster import ui\n'
        'ui.render_runs({"id":"reader"}, "token", lambda **kw: {"items":[], "total":0})'
    ).run()
    assert not app.exception
    app.segmented_control(key="cluster-results-view").set_value("Table").run()
    assert not app.exception
    assert len(app.dataframe[0].value) == 1
    control = app.segmented_control(key="cluster-results-records")
    assert control.options == ["Current · 1", "Migrated · 2", "Retired · 0", "Test · 0", "Unavailable · 0"]
    control.set_value("Migrated").run()
    assert not app.exception and not app.dataframe
    assert not any(b.label in {"Change label", "Mark as retired"} for b in app.button)
    assert any("Retained prerequisite in Studio" in c.value for c in app.caption)
    button, = [b for b in app.button if b.label == "Open replacement"]
    button.click().run()
    assert opened == ["cluster:job-mnligand-abc"]
    rows.remove(target)
    app.button(key=button.key).click().run()
    assert not app.exception and len(opened) == 1
    assert any("no longer available" in message.value for message in app.warning)
    app.run()
    assert not any(b.label == "Open replacement" for b in app.button)


def test_worker_reports_migrations_only_for_complete_storage_checks(isolated, monkeypatch):
    from mn_molecular_design_studio.cluster import agent
    from mn_molecular_design_studio.cluster.store import Store

    worker = agent.Agent()
    store = Store()
    node = worker.node_id
    store.enroll("Owner", node)
    store.heartbeat(node, {}, [job()])
    report = {"analysis/old": "prerequisite"}
    monkeypatch.setattr(agent, "migration_targets", lambda owner: report)
    monkeypatch.setattr(worker, "storage_online", lambda: True)
    monkeypatch.setattr(worker, "snapshot", lambda: {"storage_available": worker.storage_online()})
    monkeypatch.setattr(worker, "catalog", lambda: [])
    monkeypatch.setattr(worker, "_schedule_library_transfers", lambda: None)

    def send(path, body, **kwargs):
        assert path == "/heartbeat" and "migration_targets" not in body["snapshot"]
        assert ("migration_targets" in body) == worker.storage_online()
        store.heartbeat(node, **body)
        return {"node_id": node}

    monkeypatch.setattr(agent.transport, "node_request", send)
    worker.heartbeat()
    admin = {"role": "admin"}
    assert store.job("job-old", admin)["migration_target"] == "prerequisite"
    # An older agent or a disconnected disk cannot erase the last report.
    store.heartbeat(node, {}, [], known_references=[])
    report.clear()
    monkeypatch.setattr(worker, "storage_online", lambda: False)
    worker.heartbeat()
    assert store.job("job-old", admin)["migration_target"] == "prerequisite"
    monkeypatch.setattr(worker, "storage_online", lambda: True)
    worker.heartbeat()
    assert history.category(store.job("job-old", admin), {}) == "Unavailable"


def test_legacy_label_import_is_once_and_stale_clients_cannot_overwrite_edits(isolated):
    from mn_molecular_design_studio.cluster.replication import Replica

    row = job()
    admin = {"role": "admin"}
    key = history.identity(row)
    path = config.home() / "result-labels.json"
    original = json.dumps({key: "Test", "invalid": "Test", "0" * 64: "Unknown"})
    path.write_text(original)
    assert history.load_labels() == {key: "Test"}
    history.set_label(admin, row, "Retired", expected="Test")
    with pytest.raises(ValueError, match="changed"):
        history.set_label(admin, row, "Unavailable", expected="Test")
    history.set_label(admin, row, "Unavailable", expected="Retired")
    assert history.load_labels() == {}
    record, = Replica().export()["records"]
    assert record["key"] == f"result_label:{key}" and record["value"] is None
    assert path.read_text() == original
    # Neither a restart nor re-running migration may undo the admin's clear.
    history.migrate_local_labels(Replica())
    assert history.load_labels() == {}
    with pytest.raises(PermissionError):
        history.set_label(dict(admin, mcp_session=True), row, "Test")


def test_only_valid_labels_are_presented_for_unresolved_jobs(isolated):
    from mn_molecular_design_studio.cluster.replication import Replica

    key = "result_label:" + history.identity(job())
    for bad_key, bad_value in ((key, {"label": "Migrated"}), (key, {"label": "Test", "job": "private"}),
                               ("result_label:invalid", None), (key, "Test")):
        with pytest.raises(ValueError):
            history.validate_label_record(bad_key, bad_value)
    history.set_label({"role": "admin"}, job(), "Test")
    jobs = [job(), job(data_state="present"), job(migration_target="prerequisite"),
            job(node_id="unrelated", history_label="Test")]
    history.attach_labels(jobs)
    assert [history.category(row) for row in jobs] == ["Test", "Current", "Migrated", "Unavailable"]
    assert [row.get("history_label") for row in jobs] == ["Test", None, None, None]
    assert Replica().export(include_result_labels=False)["records"] == []
