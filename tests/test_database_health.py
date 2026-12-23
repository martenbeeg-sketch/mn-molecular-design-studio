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
    database.add_observation(group, mol, "native_ligand_interactions", "job", {},
                             context={"native_report": key})
    with database.connection() as conn:
        targets = {Path(p).name: Path(p) for p, in conn.execute("SELECT path FROM molecule_structures")}
    report = health.scan(ADMIN, database.root, cluster)
    assert not report.issues
    assert report.counts["records"] == 4 and report.counts["structures"] == 3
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
