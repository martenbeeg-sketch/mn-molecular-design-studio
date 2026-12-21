"""Saved Data Browser lists travel between authenticated peers, with local access checks."""
from dataclasses import replace

import pytest

from mn_molecular_design_studio import browser_shortlist as lists, browser_shortlist_sync as sync
from mn_molecular_design_studio import auth, molecular_database_peer
from mn_molecular_design_studio.browser_home_index import DEFAULT_FILTERS, open_home
from mn_molecular_design_studio.browser_selection import model_reference
from mn_molecular_design_studio.cluster import config, transport
from mn_molecular_design_studio.cluster.replication import Replica, capture_identity, sync_peer
from mn_molecular_design_studio.database_browser_cache import BrowserCache
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from mn_molecular_design_studio.small_molecule_scope import library_rows
from test_database_browser import OTHER, USER
from test_data_browser_shortlist_reuse import _picks, _items
from test_md_browser import _add_md
from test_peer_workstations import peers, account, network, transfer, SNAPSHOT


@pytest.fixture(autouse=True)
def private_library(monkeypatch):
    for key in ("MDS_API_BASE_URL", "MDS_DATA_BROWSER_DATABASE_ROOT", "MDS_READ_ONLY_PREVIEW"):
        monkeypatch.delenv(key, raising=False)


def test_exact_replicas_and_relay_back_to_owner(peers):
    nodes, on = peers
    with on(0):
        db = MolecularDatabase()
        assert sync.enabled(db)
        models, poses = _picks(db)
        _add_md(db, node=nodes[0]["id"])
        study, = [lists.result(key[7:]) for key, i in _items(db).items() if i.evidence.kind == "Dynamics"]
        picks = models + poses + [study]
        lists.save(db, USER, "Review", picks)
        molecular_database_peer.capture(Replica())
    transfer(on, 0, 1)
    with on(1):
        db = MolecularDatabase()
        assert lists.load(db, OTHER) == ({}, 0)
        links = lists.load(db, USER)[0]["Review"]
        assert links != picks
        items = _items(db)
        assert list(lists.resolve(links, items, {}, db, USER, {})) == links
        assert not lists.resolve(links, {}, {}, db, OTHER, {})
        cache = BrowserCache(db.path)
        index = cache.get_index(db, USER, **DEFAULT_FILTERS)
        assert len(lists.comparison_models(links[:2], items, cache, db, index)) == 2
        cache.close()
        lists.save(db, USER, "Back", links[::-1])
    transfer(on, 1, 2)
    with on(2):
        db = MolecularDatabase()
        assert lists.load(db, USER)[0]["Back"] == links[::-1]
    transfer(on, 2, 0)
    with on(0):
        assert lists.load(MolecularDatabase(), USER)[0]["Back"] == picks[::-1]


def test_model_imported_from_third_machine_needs_unique_visible_match(peers):
    nodes, on = peers
    with on(0):
        db = MolecularDatabase()
        _picks(db)
        with db.connection() as conn:
            for table, field in [("molecule_groups", "origin"), ("molecule_observations", "context"),
                                 ("molecule_sources", "provenance")]:
                conn.execute(f"UPDATE {table} SET {field}=json_set({field},'$.source_node',?)", (nodes[2]["id"],))
        items = _items(db)
        key, = [k for k, i in items.items() if i.evidence.kind == "Cofolding"]
        cache = BrowserCache(db.path)
        index = cache.get_index(db, USER, **DEFAULT_FILTERS)
        _, versions = lists.selection_entries([lists.result(key[7:])], items, cache, db, index)
        cache.close()
        models = [lists.result(key[7:], model_reference(v, v["structure_id"])) for v in versions.values()]
        lists.save(db, USER, "Imported", models)
        molecular_database_peer.capture(Replica())
    transfer(on, 0, 1)
    with on(1):
        db = MolecularDatabase()
        items = _items(db)
        links = lists.load(db, USER)[0]["Imported"]
        assert links[0].key not in items
        assert sync.local_models(links, {}) == links
        localized = sync.local_models(links, items)
        other = replace(items[localized[0].key], key="result:another")
        assert sync.local_models(links, {**items, other.key: other}) == links
        cache = BrowserCache(db.path)
        index = cache.get_index(db, USER, **DEFAULT_FILTERS)
        assert len(lists.comparison_models(localized, items, cache, db, index)) == 2
        cache.close()


def test_offline_same_name_delete_and_stale_tabs(peers, monkeypatch):
    nodes, on = peers
    user, _ = account(on)
    network(peers, monkeypatch, set())
    transfer(on, 0, 1)
    for i in [0, 1]:
        with on(i):
            db = MolecularDatabase()
            lists.save(db, user, "Review", [lists.result(str(i))])
            with pytest.raises(FileExistsError):
                lists.save(db, user, "review", [lists.result("different")])
            sync_peer(nodes[2], SNAPSHOT)
    with on(2):
        db = MolecularDatabase()
        saved, invalid, ids = lists.snapshots(db, user)
        assert not invalid and set(saved) == {"Review", "Review (2)"}
        assert {p.key for picks in saved.values() for p in picks} == {"result:0", "result:1"}
        assert lists.load(db, dict(user, id="another-admin")) == ({}, 0)
        lists.delete(db, user, "Review", expected=ids["Review"])
        with pytest.raises(ValueError):
            lists.delete(db, user, "Review", expected=ids["Review"])
    for i in [0, 1]:
        with on(i):
            sync_peer(nodes[2], SNAPSHOT)
            assert lists.load(MolecularDatabase(), user) == ({"Review": saved["Review (2)"]}, 0)


def test_legacy_migration_and_tombstone(peers, monkeypatch):
    _, on = peers
    with on(0):
        db = MolecularDatabase()
        picks = [lists.result("older")]
        with monkeypatch.context() as mp:
            mp.setattr(sync, "enabled", lambda database: False)
            lists.save(db, USER, "Earlier", picks)
        assert lists.load(db, USER) == ({"Earlier": picks}, 0)
        assert lists.load(db, USER) == ({"Earlier": picks}, 0)
    transfer(on, 0, 1)
    with on(1):
        db = MolecularDatabase()
        assert lists.load(db, USER) == ({"Earlier": picks}, 0)
        lists.delete(db, USER, "Earlier")
    transfer(on, 1, 0)
    with on(0):
        db = MolecularDatabase()
        assert lists._file(db, USER, "Earlier").exists()
        assert lists.load(db, USER) == ({}, 0)
        lists.save(db, USER, "Earlier", [lists.result("replacement")])
        assert lists.load(db, USER) == ({"Earlier": [lists.result("replacement")]}, 0)
        monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(db.root))
        assert not sync.enabled(db)


def test_project_revocation_hides_content_without_losing_private_links(peers):
    _, on = peers
    admin, project = account(on)
    with on(0):
        student = auth.create_user("student", "Student", "temporary-test-password", actor=admin)
        db = MolecularDatabase()
        _picks(db)
        with db.connection() as conn:
            conn.execute("UPDATE molecule_groups SET project_id=?", (project["id"],))
        auth.grant_project_access(project["id"], student["id"], actor=admin)
        capture_identity()
        molecular_database_peer.capture(Replica())
    transfer(on, 0, 1)
    with on(1):
        db = MolecularDatabase()
        cache = BrowserCache(db.path)
        items = open_home(cache, db, student, [project])[0]
        protein, = [i for i in items.values() if i.evidence.kind == "Cofolding"]
        picks = [lists.result(protein.key[7:], protein.evidence.reference)]
        picks.extend(lists.pose(row) for row in library_rows(db, student, {}))
        assert len(picks) == 3
        lists.save(db, student, "Private", picks)
    transfer(on, 1, 0)
    with on(0):
        db = MolecularDatabase()
        assert not lists.load(db, admin)[0]
        assert len(lists.load(db, student)[0]["Private"]) == 3
        auth.revoke_project_access(project["id"], student["id"], actor=admin)
        capture_identity()
    transfer(on, 0, 1)
    with on(1):
        db = MolecularDatabase()
        assert lists.load(db, student)[0]["Private"] == picks
        items = open_home(cache, db, student, [])[0]
        assert not lists.resolve(picks, items, {}, db, student, {})
        cache.close()


def test_legacy_lists_arrive_before_owner_reopens_studio(peers, monkeypatch):
    nodes, on = peers
    network(peers, monkeypatch, set())
    user, _ = account(on)
    with on(0):
        db = MolecularDatabase()
        with monkeypatch.context() as mp:
            mp.setattr(sync, "enabled", lambda database: False)
            lists.save(db, user, "Before", [lists.result("study")])
            lists.save(db, OTHER, "Unknown owner", [lists.result("another")])
        sync_peer(nodes[1], SNAPSHOT)
    with on(1):
        assert lists.load(MolecularDatabase(), user) == ({"Before": [lists.result("study")]}, 0)
        assert lists.load(MolecularDatabase(), OTHER) == ({}, 0)


@pytest.mark.parametrize("pause", ["old_peer", "local", "remote"])
def test_sync_waits_for_peer_support_and_both_sharing_settings(peers, monkeypatch, pause):
    nodes, on = peers
    network(peers, monkeypatch, set())
    user, _ = account(on)
    for i, side in enumerate(["local", "remote"]):
        with on(i):
            config.save({"share_molecular_database": pause != side})
            lists.save(MolecularDatabase(), user, side, [lists.result(side)])
    request = transport.request

    def legacy(*args, **kwargs):
        response = request(*args, **kwargs)
        if args[0].endswith("/peer/hello"):
            response["replication_features"].remove(sync.FEATURE)
        return response

    with on(0):
        with monkeypatch.context() as mp:
            if pause == "old_peer":
                mp.setattr(transport, "request", legacy)
            sync_peer(nodes[1], SNAPSHOT)
        assert set(lists.load(MolecularDatabase(), user)[0]) == {"local"}
        config.save({"share_molecular_database": True})
    with on(1):
        assert set(lists.load(MolecularDatabase(), user)[0]) == {"remote"}
        config.save({"share_molecular_database": True})
    with on(0):
        sync_peer(nodes[1], SNAPSHOT)
    for i in [0, 1]:
        with on(i):
            assert set(lists.load(MolecularDatabase(), user)[0]) == {"local", "remote"}


def test_only_valid_link_metadata_and_private_accounts(peers, monkeypatch):
    _, on = peers
    with on(0):
        db = MolecularDatabase()
        row = dict(identity=("My compound", "CCO"), owner=USER["id"], project="",
                   candidate="0004", run="screen-123", checksum="a" * 64)
        pick = lists.pose(row)
        lists.save(db, USER, "Screens", [pick, pick])
        assert lists.load(db, USER) == ({"Screens": [pick]}, 0)
        replica = Replica()
        record, = [r for r in replica.export()["records"] if r["kind"] == sync.KIND]
        assert record["value"] == {"name": "Screens", "items": [["screen", pick.key, *pick.ref]]}
        assert all(r["kind"] != sync.KIND for r in replica.export(include_molecular=False)["records"])
        for invalid in [[], ["result", "/home/path"], ["model", "key"], ["wrong", "value"],
                        ["pose", ["unknown", "value"], "m", "group", None, None]]:
            with pytest.raises(ValueError):
                sync.validate(record["key"], {"name": "Bad", "items": [invalid]})
        with pytest.raises(PermissionError):
            lists.load(db, dict(USER, disabled=True))
        with pytest.raises(ValueError):
            sync.validate(record["key"], {**record["value"], "coordinates": "unexpected"})
        with pytest.raises(ValueError):
            sync.validate("browser_shortlist:other", None)
        monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_AUTH_MODE", "development")
        assert not sync.enabled(db)
        assert not lists.load(db, USER)[0]
