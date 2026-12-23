import json

import pytest

from mn_molecular_design_studio import datasets, import_history_sync as history, molecule_imports
from mn_molecular_design_studio.molecular_database import MolecularDatabase, _id
from mn_molecular_design_studio.molecular_database_peer import apply_record
from mn_molecular_design_studio.cluster.replication import Replica
from test_molecular_database_peer import roots, _sync_all, OWNER, OUTSIDER, SOURCE

PEER = {"id": SOURCE, "url": "isolated"}
CONTENT = b"ID,SMILES\nv1,CCO\nv2,broken\nv3,CCO\n"


@pytest.fixture
def pair(roots, monkeypatch):
    sender, recipient = MolecularDatabase(roots / "sender"), MolecularDatabase(roots / "receiver")
    audit = molecule_imports.analyze_small_molecule_table(CONTENT, "table.csv", smiles_column="SMILES", id_column="ID")
    origin = datasets.input_origin(OWNER, [])
    origin["dataset_registration"]["sharing"] = {"version": 1, "visibility": "lab", "projects": []}
    imported = sender.import_records(OWNER, datasets.input_records(audit["records"]), name="Library", origin=origin,
                                     import_audit=audit, source_content=CONTENT)
    batch_id = imported["import_batch_id"]
    replica = Replica()
    _sync_all(replica, sender, recipient)
    group = _id("peer-", SOURCE + ":" + imported["group_id"])
    monkeypatch.setattr(history, "_allowed", lambda actor: actor in ("lab", SOURCE))
    monkeypatch.setattr(history, "_PAGE", 1)
    monkeypatch.setattr(history, "_CHUNK", 8)

    def transfer(path, *, raw, **kwargs):
        key, kind, number = path.split("/")[-3:]
        assert raw == (kind == "source")
        return history.page("lab", key, kind, int(number), database=sender)

    monkeypatch.setattr(history.transport, "node_request", transfer)
    return sender, recipient, replica, group, batch_id, imported["group_id"]


def test_source_rows_and_owner_only_download_follow_the_group(pair, monkeypatch):
    sender, db, replica, group, batch, original = pair
    history.sync_peer(PEER, database=db)
    assert db.import_batch_rows(OWNER, batch) == sender.import_batch_rows(OWNER, batch)
    path, content = db.verified_import_source(OWNER, batch)
    assert content == CONTENT and path.is_relative_to(db.root)
    assert db.import_batch_page(OWNER, batch, view="issues")["total"] == 1
    assert db.group(group, OUTSIDER)["shared_reader"]
    assert db.import_batches(OUTSIDER, group) == []
    with pytest.raises(PermissionError):
        db.verified_import_source(OUTSIDER, batch)
    with pytest.raises(ValueError):
        history.page("lab", batch, "rows", 0, database=db)
    path.unlink()
    history.sync_peer(PEER, database=db)
    assert path.read_bytes() == CONTENT
    monkeypatch.setattr(history.transport, "node_request", lambda *a, **k: pytest.fail("unnecessary transfer"))
    history.sync_peer(PEER, database=db)
    apply_record("molecule_group", f"molecule_group:{SOURCE}:{original}", None, SOURCE, database=db)
    with db.connection() as conn:
        assert not conn.execute("SELECT id FROM molecule_import_batches").fetchall()
        assert not conn.execute("SELECT 1 FROM molecule_import_rows").fetchall()


@pytest.mark.parametrize("bad", ["file", "row", "owner", "interrupt"])
def test_corrupt_or_unrelated_sources_cannot_be_published(pair, monkeypatch, bad):
    sender, db, replica, group, batch, original = pair
    fetch = history.transport.node_request

    def corrupt(path, **kw):
        value = fetch(path, **kw)
        if kw["raw"]:
            if bad == "interrupt":
                raise OSError("interrupted")
            return b"x" if bad == "file" else value
        if bad == "row":
            value["rows"][0]["raw_smiles"] = "changed"
        if bad == "owner":
            value["header"]["group_id"] = "foreign"
        return value

    monkeypatch.setattr(history.transport, "node_request", corrupt)
    history.sync_peer(PEER, database=db)
    assert db.import_batches(OWNER, group) == []
    with pytest.raises(PermissionError):
        history.page("untrusted", batch, "rows", 0, database=sender)
    monkeypatch.setattr(history.transport, "node_request", fetch)
    history.sync_peer(PEER, database=db)
    assert db.verified_import_source(OWNER, batch)[1] == CONTENT


def test_review_changes_replace_the_exact_peer_revision(pair):
    sender, db, replica, group, batch, original = pair
    history.sync_peer(PEER, database=db)
    with sender.connection() as conn:
        conn.execute("UPDATE molecule_import_rows SET warnings_json=? WHERE row_number=1", (json.dumps(["rechecked"]),))
        conn.execute("UPDATE molecule_groups SET updated_at='later' WHERE id=?", (original,))
    _sync_all(replica, sender, db)
    assert db.import_batches(OWNER, group) == []
    history.sync_peer(PEER, database=db)
    assert db.import_batch_rows(OWNER, batch)[0]["warnings"] == ["rechecked"]
