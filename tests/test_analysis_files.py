"""End-to-end retention, access and offline behavior for registered evidence."""
import json
import shutil
import sqlite3
import time
import zipfile

import pytest

from mn_molecular_design_studio import analysis_files as files, analysis_sync as sync
from mn_molecular_design_studio import screening_index as screening, job_catalog
from mn_molecular_design_studio.cluster import config
from mn_molecular_design_studio.md_browser import MDArtifactReader, matching_study
from mn_molecular_design_studio.md_database import ingest_md_studies
from test_md_database import OWNER, _identity, _observations, _run, _study, _write_json
from test_screening_index import NODE, POSE, USER, _campaign, _job, database


def test_screen_survives_removal_and_checks_current_access(database):
    folder = _campaign()
    child = _job("child", "ligand-docking")
    (child / "artifacts").mkdir(parents=True)
    for cid in "AB":
        (child / f"artifacts/{cid}.pdb").write_bytes(POSE)
    assert screening.register_campaign(folder)
    ready = screening.campaigns(database.root, USER, {})[0]
    assert not screening.pending_poses(database.root, *ready[0])
    row = screening.comparison(ready, ("A", "CO"))[0]
    args = (row["run"], row["candidate"], row["pose"])
    shutil.rmtree(child)
    shutil.rmtree(folder)
    assert screening.registered_pose(USER, *args) == POSE
    assert len(screening.campaigns(database.root, USER, {})[0]) == 1
    with pytest.raises(PermissionError):
        screening.registered_pose(dict(USER, _cluster_project_ids=[]), *args)
    with pytest.raises(PermissionError):
        screening.registered_pose(USER, *args[:2], dict(row["pose"], sha256="f"*64))
    with sqlite3.connect(job_catalog.catalog_path()) as conn:
        conn.execute("UPDATE jobs SET project_id='changed' WHERE run_id='r2'")
    with pytest.raises(PermissionError):
        screening.registered_pose(USER, *args)


def test_failed_retention_stays_pending_and_retries_without_adding_rows(database):
    folder = _campaign()
    child = _job("child", "ligand-docking")
    (child / "artifacts").mkdir(parents=True)
    (child / "artifacts/A.pdb").write_bytes(b"corrupt")
    screening.register_campaign(folder)
    ready = screening.campaigns(database.root, USER, {})[0]
    assert screening.pending_poses(database.root, *ready[0]) == {NODE}
    assert not list((database.root / "analysis_files").rglob("*.zip"))
    for cid in "AB":
        (child / f"artifacts/{cid}.pdb").write_bytes(POSE)
    screening.register_campaign(folder)
    assert not screening.pending_poses(database.root, *ready[0])
    assert len(screening.comparison(ready, ("A", "CO"))) == 2


def test_md_snapshots_and_reports_offline_without_trajectory(database, tmp_path):
    study = _study(*_identity(database))
    run = _run(tmp_path, study)
    report = {"success": True, "replicas": [{"replica": 1, "run_id": "prod-1",
              "status": "completed", "backbone_rmsd_tail_mean_angstrom": 1.3}]}
    _write_json(run / "artifacts/md/prod.json", {"success": True, "md_result": {}})
    _write_json(run / "artifacts/md/analysis.json", report)
    for name in ("snapshot.pdb", "contact.csv", "run.xtc", "run.dcd", "run.trr", "prod.nc", "force.frc"):
        (run / "artifacts/md" / name).write_text(name)
    ingest_md_studies(run, database=database)
    observation = next(row for row in _observations(database) if row["namespace"] == "md.analysis")
    observation["context"] = json.loads(observation["context"])
    path, = list((database.root / "analysis_files").rglob("*.zip"))
    files.verify(path)
    with zipfile.ZipFile(path) as archive:
        assert not any(name.endswith((".xtc", ".dcd", ".trr", ".nc", ".frc")) for name in archive.namelist())
    source = dict(node=NODE, task_group=run.parent.name, run_id=run.name)
    shutil.rmtree(run)
    reader = MDArtifactReader(database, OWNER, observation, source, fetch_text=lambda *a: pytest.fail())
    assert reader.report() == report
    assert matching_study(reader, {})["study_id"] == study["study_id"]
    assert reader.text("artifacts/md/snapshot.pdb") == "snapshot.pdb"
    assert reader.text("artifacts/md/contact.csv") == "contact.csv"
    with pytest.raises(ValueError):
        reader.text("artifacts/md/run.xtc")
    with pytest.raises(ValueError):
        reader.text("artifacts/md/contact.csv", expected="1"*64)
    with pytest.raises(PermissionError):
        MDArtifactReader(database, dict(OWNER, id="stranger"), observation, source).report()


def test_peer_bundle_verified_before_visibility_and_bound_to_node(database, tmp_path, monkeypatch):
    identifier = files.key("test")
    path = files.location(database.root, NODE, identifier)
    data = tmp_path / "report.csv"
    data.write_bytes(b"saved report")
    files.write(path, [("report.csv", data, files.sha(data.read_bytes()))])
    monkeypatch.setattr(config, "load", lambda: dict(mode="peer", peers=[{"id": "receiver"}]))
    info, = sync.inventory("receiver")["items"]
    with pytest.raises(PermissionError):
        sync.chunk("other", identifier, info["sha256"], 0)
    with pytest.raises(ValueError):
        sync.chunk("receiver", "../../private", info["sha256"], 0)
    monkeypatch.setattr(sync, "CHUNK", 48)
    receiver = tmp_path / "receiver"
    local = files.location(receiver, NODE, identifier)
    offsets = []

    def fetch(url):
        offset = int(url.split("/")[-1])
        offsets.append(offset)
        if len(offsets) == 2:
            raise OSError("interrupted")
        return sync.chunk("receiver", identifier, info["sha256"], offset)

    with pytest.raises(OSError):
        sync.pull(receiver, NODE, info, fetch, time.monotonic()+10)
    assert not local.exists()
    assert sync.pull(receiver, NODE, info, fetch, time.monotonic()+10)
    assert offsets[:3] == [0, 48, 48]
    assert files.verify(local) == info
    assert files.read(local, "report.csv") == data.read_bytes()
    assert files.read(files.location(receiver, "different", identifier), "report.csv") is None
    with pytest.raises(ValueError, match="digest"):
        sync.pull(receiver, NODE, dict(info, sha256="a"*64), fetch, time.monotonic()+10)
    assert files.verify(local) == info


def test_legacy_repair_preserves_id_and_requires_backup(database, tmp_path):
    from scripts.retain_library_structures import retain

    group, molecule = _identity(database)
    path = tmp_path / "original.sdf"
    path.write_bytes(POSE)
    identity = database.attach_structure(group, molecule, {"path": str(path)})
    with database.connection() as conn:
        conn.execute("UPDATE molecule_structures SET path=?,context=? WHERE id=?",
                     (str(path), json.dumps({"content_sha256": files.sha(POSE)}), identity))
    folder = database.root
    before = retain(folder)
    assert before["structures"] == 1
    with pytest.raises(ValueError):
        retain(folder, apply_digest=before["digest"])
    with database.connection() as conn, sqlite3.connect(tmp_path / "backup") as dest:
        conn.backup(dest)
    assert retain(folder, backup=tmp_path / "backup", apply_digest=before["digest"])["retained"] == 1
    assert retain(folder)["structures"] == 0
    path.unlink()
    assert database.structure_file(OWNER, identity).read_bytes() == POSE
