import json
from pathlib import Path
import sqlite3

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import job_catalog, settings_storage as storage, settings_health, workspace
from mn_molecular_design_studio.cluster import config, result_history
from mn_molecular_design_studio.cluster.replication import Replica
from mn_molecular_design_studio.cluster.store import Store


@pytest.fixture
def folders(tmp_path, monkeypatch):
    home = tmp_path / "studio"
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(home))
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(home / "cluster"))
    settings = {"results_directory": str(tmp_path / "runs"), "reference_directory": str(home / "reference_files")}
    workspace.save_settings(dict(settings, parallel_cpu_workers=7), home)
    return home, settings


def index(saved):
    root = Path(saved["results_directory"])
    run = root / "example" / "first"
    run.mkdir(parents=True)
    (run / "metadata.json").write_text(json.dumps({"status": "completed", "studio_owner_id": "test"}))
    job_catalog._upsert(root, run, refresh_artifacts=False)
    return run


def test_known_locations_are_reusable_but_files_never_move(folders):
    home, saved = folders
    run = index(saved)
    snapshot = (run / "metadata.json").read_bytes()
    target = home / "second"
    proposal = dict(saved, results_directory=str(target))
    reviewed = storage.review_folders(home, saved, proposal)
    assert not target.exists() and "1 indexed" in reviewed[1][-1]
    storage.save_folders(home, saved, proposal, reviewed)
    assert workspace.load_settings(home)["parallel_cpu_workers"] == 7
    assert target.is_dir() and not list(target.iterdir())
    assert (run / "metadata.json").read_bytes() == snapshot
    with pytest.raises(ValueError, match="Reload"):
        storage.save_folders(home, saved, proposal, reviewed)
    previous = storage.review_folders(home, proposal, saved)
    storage.save_folders(home, proposal, saved, previous)
    assert workspace.load_settings(home)["results_directory"] == str(run.parent.parent)
    assert not (target / "database").exists()


def test_volume_report_counts_shared_space_once_and_never_uses_missing_parent(tmp_path, monkeypatch):
    from types import SimpleNamespace

    calls = []

    def usage(path):
        calls.append(path)
        return SimpleNamespace(total=1100 * 2**30, free=50 * 2**30, used=950 * 2**30)

    monkeypatch.setattr(storage.shutil, "disk_usage", usage)
    volumes = storage.volume_report(tmp_path, tmp_path / "absent", system=tmp_path)
    assert calls == [tmp_path]
    assert volumes == [dict(locations=["System", "Studio"], free=50 * 2**30, available_percent=5, low=True),
                       dict(locations=["Results"], free=None)]
    assert str(tmp_path) not in str(volumes) and not (tmp_path / "absent").exists()
    assert storage.free_space(None) == "Unavailable" and storage.free_space(2**40) == "1.0 TiB"


def test_folder_validation_and_late_changes(folders):
    home, saved = folders
    folder = home / "other"
    folder.mkdir()
    link = home / "linked"
    link.symlink_to(config.home(), target_is_directory=True)
    for path in ("", "relative", "/", home, link, home / "database/foo", home / "backups",
                 home / "reference_files/sub", Path(saved["results_directory"]) / "inside"):
        with pytest.raises(ValueError):
            storage.review_folders(home, saved, dict(saved, results_directory=str(path)))
    proposal = dict(saved, results_directory=str(folder))
    reviewed = storage.review_folders(home, saved, proposal)
    (folder / "other-project").touch()
    with pytest.raises(ValueError, match="not registered"):
        storage.save_folders(home, saved, proposal, reviewed)
    assert workspace.load_settings(home)["results_directory"] == saved["results_directory"]
    index(saved)
    with sqlite3.connect(job_catalog.catalog_path()) as db:
        db.execute("UPDATE jobs SET status='running'")
    with pytest.raises(ValueError, match="unfinished"):
        storage.review_folders(home, saved, dict(saved, results_directory=str(home / "new")))


def test_diagnostics_do_not_reconcile_missing_or_linked_jobs(folders):
    home, saved = folders
    run = index(saved)
    catalog = job_catalog.catalog_path()
    root = run.parent.parent
    assert storage.check_runs(catalog, root) == (1, [])
    run.rename(home / "outside")
    run.symlink_to(home / "outside", target_is_directory=True)
    assert "link" in storage.check_runs(catalog, root)[1][0]["Finding"]
    assert storage.catalog_roots(catalog)[str(root)]["records"] == 1
    assert storage.check_runs(catalog, root, offset=1) == (0, [])
    missing = home / "never-created.sqlite3"
    with pytest.raises(sqlite3.Error):
        storage.catalog_roots(missing)
    assert not missing.exists()


def test_shared_history_uses_my_results_categories_without_read_side_effects(folders):
    store = Store()
    node = store.enroll("Local")["node_id"]
    store.heartbeat(node, {}, [dict(task_group="task", run_id=str(i), status="completed") for i in range(5)])
    store.heartbeat(node, {}, [], known_references=["task/0"], migration_targets={"task/1": "prerequisite"})
    replica = Replica()
    with replica.db() as db:
        for i, label in ((2, "Retired"), (3, "Test")):
            key = "result_label:" + result_history.fingerprint(node, f"task/{i}")
            db.execute("INSERT INTO records VALUES (?,?,?,?,?,?)",
                       (key, "result_label", "fixture", i, json.dumps({"label": label}), i))
    total, indexed, counts = storage.history_counts(config.home() / "coordinator.sqlite3", replica.path)
    assert total == indexed == 5
    assert counts == {"Migrated": 1, "Retired": 1, "Test": 1, "Unavailable": 1}
    with replica.db() as db:
        assert db.execute("SELECT count(*) FROM records").fetchone()[0] == 2


def test_local_status_matches_only_owning_node_and_never_creates_a_missing_index(folders):
    home, saved = folders
    run = index(saved)
    root = run.parent.parent
    catalog = job_catalog.catalog_path()
    with sqlite3.connect(catalog) as db:
        db.execute("UPDATE jobs SET status='running',hidden=1,owner_id=NULL")
    cluster = config.home()
    row, = storage.local_activity(catalog, root, cluster=cluster)
    assert row["Shared record"] == "Unchecked" and row["Hidden"] == row["No owner ID"] == 1
    assert not (cluster / "node-id").exists()
    local = config.identity()
    assert storage.local_activity(catalog, root, cluster=cluster) == [row]
    assert not (cluster / "coordinator.sqlite3").exists()
    store = Store()
    job = dict(task_group=run.parent.name, run_id=run.name, status="running")
    store.heartbeat(store.enroll("Other")["node_id"], {}, [job])
    assert storage.local_activity(catalog, root, cluster=cluster) == [row | {"Shared record": "No match"}]
    store.enroll("Local", local)
    store.heartbeat(local, {}, [job])
    assert storage.local_activity(catalog, root, cluster=cluster) == [row | {"Shared record": "Found"}]
    assert storage.local_activity(catalog, home, cluster=cluster) == []


def test_recorded_status_includes_hidden_and_separates_folder_state(folders):
    store = Store()
    node = store.enroll("Local")["node_id"]
    jobs = [dict(task_group="task", run_id=str(i), status=status, hidden=i == 0)
            for i, status in enumerate(("paused", "queued", "completed"))]
    store.heartbeat(node, {}, jobs)
    store.heartbeat(node, {}, jobs[1:], known_references=["task/1", "task/2"])
    rows = storage.recorded_activity(config.home() / "coordinator.sqlite3")
    assert [(r["Last status"], r["Folder"], r["Hidden"]) for r in rows] == [
        ("Paused", "Missing", 1), ("Queued", "Present", 0)]


def test_snapshot_sets_exclude_links_and_require_readable_schema(tmp_path):
    sample = tmp_path / "sample-job_catalog.sqlite3"
    with sqlite3.connect(sample) as db:
        db.execute("CREATE TABLE storage_roots(id)")
    db.close()
    (tmp_path / "linked-job_catalog.sqlite3").symlink_to(sample)
    (tmp_path / "unknown.sqlite3").touch()
    bad = tmp_path / "sample-coordinator.sqlite3"
    bad.write_bytes(b"corrupt" * 100)
    assert storage.backup_sets(tmp_path) == {"sample": {"job_catalog": sample, "coordinator": bad}}
    before = sample.read_bytes()
    assert storage.check_backup(sample, "job_catalog") == "Quick check passed"
    assert storage.check_backup(sample, "coordinator") == "Unexpected database"
    assert storage.check_backup(bad, "coordinator") == "Cannot verify"
    Path(str(sample) + "-wal").touch()
    assert storage.check_backup(sample, "job_catalog").startswith("Sidecar")
    assert before == sample.read_bytes()


def test_storage_ui_is_admin_only_and_counts_conflicts(folders, monkeypatch):
    home, saved = folders
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.settings_storage_ui import render
render(st.session_state["actor"], None, {}, "")
""")
    for actor in ({"role": "user"}, {"role": "admin", "disabled": True}, {"role": "admin", "mcp_session": True}):
        app.session_state["actor"] = actor
        app.run()
        assert not app.exception and not app.button and not app.subheader
    config.save({"mode": "peer", "coordinator_url": "http://localhost:8766"})
    with Replica().db() as db:
        db.execute("INSERT INTO conflicts VALUES ('private','{}','hidden')")
    monkeypatch.setattr(settings_health, "_workers", lambda: None)
    report = settings_health.local_report()
    assert report["conflicts"] == 1 and "private" not in str(report)
    card = settings_health.summarize([report], report, peer_mode=True)["Storage & synchronisation"]
    assert card[2] and "conflicts" in card[1]
