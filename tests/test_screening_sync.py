"""Owner publication, independent peer storage and current project permissions."""
from __future__ import annotations

import json
import shutil
from pathlib import Path
import sqlite3

import pytest

from mn_molecular_design_studio import screening_index as index, screening_sync as sync
from mn_molecular_design_studio.cluster import config, transport
from test_screening_index import ADMIN, NODE, USER, _campaign, database as isolated_database

database = isolated_database

RECEIVER = "00000000-0000-0000-0000-000000000002"
PEER = {"id": NODE, "url": "http://isolated"}


@pytest.fixture
def publication(database, monkeypatch):
    monkeypatch.setattr(sync, "_PAGE", 2)
    monkeypatch.setattr(config, "load", lambda: dict(mode="peer", peers=[{"id": RECEIVER}]))
    assert index.register_campaign(_campaign())
    assert index.register_campaign(_campaign("r1", kind="tile_hybrid_pose_assessment"))
    payload = sync.inventory(RECEIVER)
    assert len(payload["items"]) == 2
    responses = {"/peer/screening": payload}
    for entry in payload["items"]:
        run, sig = entry["run"], entry["signature"]
        for page in range(len(entry["facts"]["pages"])):
            key = f"/peer/screening/{run}/{sig}/{page}"
            responses[key] = sync.read_page(RECEIVER, run, sig, page)
    with pytest.raises(PermissionError):
        sync.inventory("not enrolled")
    monkeypatch.setattr(config, "load", lambda: dict(mode="peer", peers=[{"id": RECEIVER}], share_molecular_database=False))
    assert sync.inventory(RECEIVER)["items"] == []
    with pytest.raises(PermissionError):
        sync.read_page(RECEIVER, run, sig, 0)
    return responses


@pytest.fixture
def receiver(publication, tmp_path, monkeypatch):
    settings = dict(mode="peer", peers=[PEER])
    monkeypatch.setattr(config, "load", lambda: settings)
    base = tmp_path / "independent"
    root = base / "database"
    root.mkdir(parents=True)
    for name in ("APP_HOME", "HOME"):
        monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_" + name, str(base))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(base / "no-results"))
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(base / "cluster"))
    (config.home() / "node-id").write_text(RECEIVER)
    with sqlite3.connect(config.home() / "coordinator.sqlite3") as db:
        db.execute("CREATE TABLE jobs (node_id,local_ref,owner_id,project_id,payload,data_state)")
        for run in ("r1", "r2"):
            db.execute("INSERT INTO jobs VALUES (?,?,?,?,?,?)",
                       (NODE, "campaign/" + run, USER["id"], "one", '{"status":"completed"}', "present"))
    monkeypatch.setattr(transport, "node_request", lambda path, **kwargs: publication[path])
    return root, settings


def test_replica_works_offline_and_honours_access(receiver, publication):
    root, settings = receiver
    sync.sync_peer(PEER)
    assert not index.runs_root().exists()
    ready, pending, evidence = index.campaigns(root, USER, {})
    assert not pending and len(ready) == len(evidence) == 1
    item, info = ready[0]
    assert info["expected"] == 4 and item.peer == NODE
    assert len(index.comparison(ready, ("A", "CO"))) == 2
    assert len(index.earlier_interactions(item, evidence, ("A", "CO"))) == 2
    stamp = item.index.stat().st_ino
    sync.sync_peer(PEER)
    assert item.index.stat().st_ino == stamp
    assert not index.campaigns(root, dict(USER, _cluster_project_ids=[]), {})[0]
    assert not index.campaigns(root, USER, {"project_id": "wrong"})[0]
    assert not index.campaigns(root, ADMIN, {"scope": "mine"})[0]
    settings["share_molecular_database"] = False
    assert not index.campaigns(root, ADMIN, {})[0]
    settings["share_molecular_database"] = True
    with sqlite3.connect(config.home() / "coordinator.sqlite3") as db:
        db.execute("UPDATE jobs SET project_id='changed'")
    assert not index.campaigns(root, ADMIN, {})[0]
    publication["/peer/screening"]["items"].clear()
    sync.sync_peer(PEER)
    assert not item.index.exists()


def test_interrupted_transfer_resumes_without_exposing_partial_results(receiver, publication, monkeypatch):
    root, _ = receiver
    calls = []

    def interrupted(path, **kwargs):
        calls.append(path)
        if path.endswith("/1"):
            raise transport.ClusterUnavailable("offline")
        return publication[path]

    monkeypatch.setattr(transport, "node_request", interrupted)
    with pytest.raises(transport.ClusterUnavailable):
        sync.sync_peer(PEER)
    assert not index.campaigns(root, USER, {})[0]
    first = calls[1]
    monkeypatch.setattr(transport, "node_request", lambda path, **kw: publication[path] if path != first else pytest.fail())
    sync.sync_peer(PEER)
    assert index.campaigns(root, USER, {})[0]


def test_corrupt_page_is_not_published(receiver, publication):
    root, _ = receiver
    for key, page in publication.items():
        if key.endswith("/0"):
            page["rows"][0][6] = json.dumps({"score": "tampered"})
    sync.sync_peer(PEER)
    assert index.campaigns(root, ADMIN, {}) == ([], [], [])
    assert not list(Path(root).rglob("*.partial"))


def test_automatic_pose_sync_only_accepts_registered_bundles(receiver, publication, tmp_path, monkeypatch):
    from mn_molecular_design_studio import analysis_files as files, analysis_sync
    from test_screening_index import POSE, DIGEST

    root, _ = receiver
    sync.sync_peer(PEER)
    item, facts = index.campaigns(root, USER, {})[0][0]
    assert index.pending_poses(root, item, facts) == {NODE}
    original = tmp_path / "verified.pdb"
    original.write_bytes(POSE)
    producer = files.location(tmp_path / "producer", NODE, files.screen_key(item, facts))
    files.write(producer, [(DIGEST, original, DIGEST)])
    info = files.verify(producer)
    requests = []

    def node_request(path, **kwargs):
        requests.append(path)
        if path == "/peer/analysis-files":
            return {"node": NODE, "items": [dict(info, id="f" * 64), info]}
        assert info["id"] in path and kwargs["raw"]
        return producer.read_bytes()

    monkeypatch.setattr(transport, "node_request", node_request)
    analysis_sync.sync_peer(PEER)
    assert len(requests) == 2
    assert not index.pending_poses(root, item, facts)
    shutil.rmtree(producer.parent)
    monkeypatch.setattr(transport, "node_request", lambda *a, **kw: pytest.fail("Unexpected remote read"))
    row = index.comparison([(item, facts)], ("A", "CO"))[0]
    args = item.run, row["candidate"], row["pose"]
    assert index.registered_pose(USER, *args) == POSE
    with pytest.raises(PermissionError):
        index.registered_pose(dict(USER, _cluster_project_ids=[]), *args)
