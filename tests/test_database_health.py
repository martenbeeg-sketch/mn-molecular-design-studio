import json
from pathlib import Path
import sqlite3

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import analysis_files as files, database_health as health
from test_molecular_database import A, ADMIN, database, imports


def _seed(db):
    result = db.import_records(A, imports.parse_sequences(">input\nACDEFG"), name="Study")
    group, molecule = result["group_id"], result["molecule_ids"][0]
    for i, name in enumerate(("a.pdb", "b.pdb", "c.cif", "d.cif")):
        db.attach_structure(group, molecule, {"name": name, "content": b"data" if i < 3 else b"other"},
                            context={"model_id": str(i)})
    return group, molecule


@pytest.mark.parametrize("actor", [A, dict(ADMIN, disabled=True), dict(ADMIN, mcp_session=True)])
def test_access_checked_before_opening(actor, tmp_path):
    with pytest.raises(PermissionError):
        health.scan(actor, tmp_path / "none", tmp_path)


def test_checks_duplicates_missing_corruption_and_peer_state(database, tmp_path):
    group, mol = _seed(database)
    cluster = tmp_path / "cluster"
    cluster.mkdir()
    (cluster / "node-id").write_text("lab")
    with sqlite3.connect(cluster / "replication.sqlite3") as db:
        db.executescript("CREATE TABLE conflicts(id); INSERT INTO conflicts VALUES(1);")
    key = files.key("first")
    path = files.location(database.root, "lab", key)
    files.write(path, [("report.json", b"{}", None), ("model.pdb", b"data", None)])
    historical = database._store_file("previous.pdb", b"earlier version")
    database.add_observation(group, mol, "native_ligand_interactions", "job", {},
                             context={"native_report": key, "structure_digest": historical.stem})
    with database.connection() as conn:
        targets = {Path(p).name: Path(p) for p, in conn.execute("SELECT path FROM molecule_structures")}
    report = health.scan(ADMIN, database.root, cluster)
    assert not report.issues
    assert report.counts["records"] == 4 and report.counts["structures"] == 3
    assert report.counts["observation_matches"] == report.counts["unlinked"] == 1
    assert report.counts["duplicates"] == report.counts["copies"] == report.counts["shared"] == 1
    assert report.counts["conflicts"] == 1 and report.counts["archives"] == 1
    targets[files.sha(b"data") + ".cif"].write_bytes(b"bad")
    targets[files.sha(b"data") + ".pdb"].unlink()
    with database.connection() as conn:
        conn.execute("UPDATE molecule_structures SET path='cluster-library://peer/missing' WHERE path=?",
                     (str(targets[files.sha(b"other") + ".cif"]),))
        conn.execute("UPDATE molecule_groups SET origin=json_set(origin,'$._replica_imports',json(?))",
                     (json.dumps({"new": "receipt"}),))
    path.write_bytes(b"bad")
    path.with_suffix(".partial").write_bytes(b"transfer")
    before = files.checksum(database.path)
    result = health.scan(ADMIN, database.root, cluster)
    assert result.issues == {"Structure awaiting sync": 1, "Missing file": 1, "File checksum mismatch": 1,
                             "Import history awaiting sync": 1, "Invalid or incomplete analysis archive": 1}
    assert result.counts["partial"] == 1 and before == files.checksum(database.path)
    path.unlink()
    assert health.scan(ADMIN, database.root, cluster).issues["Missing analysis archive"] == 1


def test_admin_starts_check_manually(database, tmp_path, monkeypatch):
    _seed(database)
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.settings_storage_ui import render
render(st.session_state.actor, st.session_state.home, {}, "")
""")
    app.session_state.home = database.root.parent
    app.session_state.actor = ADMIN
    app.session_state["storage-view"] = "Database"
    app.run(timeout=12)
    assert not app.exception and not app.success
    app.button(key="check-library").click().run(timeout=12)
    assert not app.exception and app.success and any("4 structure records" in m.value for m in app.markdown)
    app.session_state.actor = A
    app.run()
    assert not app.button and not app.success


def test_peer_checks_selected_replica_files_and_linked_reports(database, tmp_path, monkeypatch):
    """The observation and its report must survive ID remapping and separate file transfers."""
    import time
    import zipfile
    from mn_molecular_design_studio import analysis_sync, campaign_evidence, molecular_database_peer as peer
    from mn_molecular_design_studio.cluster import transport
    from mn_molecular_design_studio.docking_storage import selected_file
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from scripts.recover_legacy_campaigns import Plan
    from test_molecular_database_peer import Replica, _sync_all

    node = "bf476657-206a-48a7-8370-49cd229c9ac3"
    cluster = tmp_path / "cluster"
    cluster.mkdir()
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(cluster))
    (cluster / "node-id").write_text(node)
    imported = database.import_records(ADMIN, imports.parse_smiles("CCO sample"), name="Example")
    group, mol = imported["group_id"], imported["molecule_ids"][0]
    plan = Plan(database, node, "", ADMIN["id"])
    coordinates, details = {}, {}
    for i in (1, 2, 3):
        data = f"MODEL 1\nREMARK pose {i}\nENDMDL\n".encode()
        raw = data + b"MODEL 2\nREMARK extra\nENDMDL\n"
        item, receipt = selected_file(dict(name="pose.pdb", content=raw), dict(pose_index=1))
        sid = database.attach_structure(group, mol, item, context=dict(replicate=i))
        coordinates[sid] = data
        context = dict(representation_id=sid, structure_digest=files.sha(data), replicate=i, **receipt)
        database.add_observation(group, mol, "tool", "mnligand-example", {}, context=context, source_key=str(i))
    with database.connection() as conn:
        for obs in conn.execute("SELECT * FROM molecule_observations"):
            context = json.loads(obs["context"])
            plan.observations[obs["id"]] = tuple(obs)
            details[obs["id"]] = [dict(coordinate=context["structure_digest"] + ".pdb", method="PLIP",
                                       matched=True, summary=dict(replicate=context["replicate"]))]
        plan.attach(details, conn, dict(plan.observations))
        plan.store()
        for oid, obs in plan.observations.items():
            conn.execute("UPDATE molecule_observations SET context=? WHERE id=?", (obs[6], oid))
    target = MolecularDatabase(tmp_path / "remote")
    _sync_all(Replica(), database, target, author=node)
    pending = health.scan(ADMIN, target.root, cluster)
    assert pending.issues["Structure awaiting sync"] == 3 and pending.issues["Missing analysis archive"] == 1
    monkeypatch.setattr(transport, "node_request", lambda url, *a, **k: coordinates[url.split("/")[-1]])
    assert peer.materialize_portable_structures(database=target, peer={"id": node, "url": "isolated"}) == 3
    key, = plan.bundles
    assert key in analysis_sync._registered(target.root, node, [])
    archive = files.location(database.root, node, key)
    with zipfile.ZipFile(archive) as z:
        assert len(z.namelist()) == 3 and all(n.endswith(".json") for n in z.namelist())
    assert analysis_sync.pull(target.root, node, files.receipt(archive), lambda *_: archive.read_bytes(),
                              time.monotonic() + 10)
    with target.connection() as conn:
        saved = list(conn.execute("SELECT id,context FROM molecule_observations"))
    assert len(saved) == 3
    for oid, raw in saved:
        path, reports = campaign_evidence.load(target, ADMIN, oid)
        assert files.sha(campaign_evidence.coordinate(path, reports[0])) == json.loads(raw)["structure_digest"]
        assert reports[0]["summary"]["replicate"] == json.loads(raw)["replicate"]
        with pytest.raises(PermissionError):
            campaign_evidence.load(target, A, oid)
    assert not health.scan(ADMIN, target.root, cluster).issues
