"""Derived Home entries must be identical to a fresh authorized projection."""
from __future__ import annotations

import sqlite3

import pytest

from mn_molecular_design_studio import browser_home, browser_home_index as fast, browser_home_refresh
from mn_molecular_design_studio import database_browser_cache as cache_module
from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
from mn_molecular_design_studio.database_browser_cache import BrowserCache
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from mn_molecular_design_studio.scientific_browser_tree import scientific_scopes
from test_database_browser import _import, _record, database, USER, OTHER
from test_data_browser_connections import _demo
from test_molecular_database_peer import _sync_all, Replica, OWNER


@pytest.fixture(autouse=True)
def workspace(tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    monkeypatch.setattr(cache_module, "_SHARED_INDEXES", cache_module.OrderedDict())


def _open(database, user=USER, projects=()):
    cache_module._SHARED_INDEXES.clear()
    cache = BrowserCache(database.path)
    try:
        return fast.open_home(cache, ReadOnlyLibrary(database.root), user, projects)
    finally:
        cache.close()


def _baseline(database, *, batch_size=2000):
    cache_module._SHARED_INDEXES.clear()
    cache = BrowserCache(database.path)
    try:
        index = cache.get_index(database, USER, **fast.DEFAULT_FILTERS)
        index["project_names"] = {}
        scopes = scientific_scopes(index, [], expand_projects=False)
        return browser_home.snapshot(database, cache, index, scopes, batch_size=batch_size)
    finally:
        cache.close()


def test_fresh_home_needs_no_tree_or_result_reads(database, monkeypatch):
    _demo(database)
    before = _open(database)
    assert before[:2] == _baseline(database)
    path = fast._path(database, USER)
    assert path.is_file() and not path.stat().st_mode & 0o077
    monkeypatch.setattr(BrowserCache, "get_index", lambda *a, **k: pytest.fail("rebuilt the whole library"))
    assert _open(database) == before


def test_rechecks_access_before_reading_any_private_entries(database, monkeypatch):
    user = {**USER, "_cluster_project_ids": ["one"]}
    _import(database, user=user, project_id="one", name="Private", kind="curated", method="user_uploads")
    assert any("Private" in r.label for r in _open(database, user)[0].values())
    with monkeypatch.context() as m:
        m.setattr(fast, "_decode", lambda *_: pytest.fail("read an expired grant"))
        for viewer in (USER, OTHER, {**user, "disabled": True}):
            assert not any("Private" in r.label for r in _open(database, viewer)[0].values())
    assert any("Private" in r.label for r in _open(database, user)[0].values())


def test_deleted_renamed_and_replaced_entries_cannot_leak(database, tmp_path):
    imported = _import(database, name="Before", kind="curated", method="user_uploads")
    _open(database)
    with database.connection() as conn:
        conn.execute("UPDATE molecule_groups SET name='After'")
    assert any(r.label == "After" for r in _open(database)[0].values())
    database.remove_from_group(USER, imported["group_id"], imported["molecule_ids"])
    assert _open(database)[:2] == _baseline(database)
    replacement = MolecularDatabase(tmp_path / "other")
    _import(replacement, name="Elsewhere", kind="curated", method="user_uploads")
    replacement.path.replace(database.path)
    assert any(r.label == "Elsewhere" for r in _open(database)[0].values())


def test_changed_project_alias_refreshes_search_without_library_edits(database):
    user = {**USER, "_cluster_project_ids": ["one"]}
    _import(database, user=user, project_id="one", name="Collection", kind="curated", method="user_uploads")
    cache = BrowserCache(database.path)
    try:
        for alias in ("old-name", "new-name"):
            projects = [{"id": "one", "name": "Study", "name_aliases": [alias]}]
            items, _, _ = fast.open_home(cache, database, user, projects)
            assert alias in items["project:one"].search
        assert "old-name" not in _open(database, user, projects)[0]["project:one"].search
    finally:
        cache.close()


def test_early_insertion_preserves_batches_but_never_splits_merged_families(database):
    with database.connection() as conn:
        batches = fast.Blocks(conn, {"groups": {}, "molecules": {}}, None)
        batches.remember({"b", "c"}, {}, [])
        batches.remember({"d", "e"}, {}, [])
        batches.prior = batches.saved
        families = {mid: frozenset([mid]) for mid in "abcde"}
        assert list(batches.batches(families, 2)) == [{"b", "c"}, {"d", "e"}, {"a"}]
        families["a"] = families["b"] = frozenset("ab")
        assert list(batches.batches(families, 2)) == [{"d", "e"}, {"a", "b"}, {"c"}]


def test_corrupt_or_unwritable_index_falls_back_to_live_projection(database, monkeypatch):
    _demo(database)
    expected = _open(database)
    fast._path(database, USER).write_bytes(b"partial")
    monkeypatch.setattr(fast, "_store", lambda *a: (_ for _ in ()).throw(PermissionError()))
    assert _open(database) == expected


def test_reprojects_only_the_changed_batch_and_recounts_folders(database, monkeypatch):
    _demo(database)
    _import(database, name="Independent", run_id="", kind="curated", method="user_uploads",
            records=[_record("VVV")])
    original = browser_home.snapshot
    query = browser_home.subject_results
    scanned = []

    def tracked(db, index, scope):
        scanned.append(scope["molecule_ids"])
        return query(db, index, scope)

    with monkeypatch.context() as patch:
        patch.setattr(browser_home, "subject_results", tracked)
        patch.setattr(browser_home, "snapshot", lambda *args, **kw: original(*args, batch_size=1, **kw))
        before = _open(database)
        assert len(scanned) > 1
        scanned.clear()
        with database.connection() as conn:
            mid, sid = conn.execute("SELECT molecule_id,id FROM molecule_structures LIMIT 1").fetchone()
            conn.execute("UPDATE molecule_structures SET label='New model title' WHERE id=?", (sid,))
        refreshed = _open(database)
        assert len(scanned) == 1 and mid in scanned[0]
        assert before != refreshed
        scanned.clear()
        _import(database, name="Imported", run_id="", kind="curated", method="user_uploads",
                records=[_record("HHHHH")])
        after_import = _open(database)
        assert len(scanned) == 1
    assert after_import[:2] == _baseline(database, batch_size=1)


def test_peer_replay_refreshes_private_home_in_background(database, tmp_path, monkeypatch):
    source, peer = MolecularDatabase(tmp_path / "source"), MolecularDatabase(tmp_path / "peer")
    _import(source, user=OWNER, name="First", run_id="first", kind="curated", method="user_uploads")
    replica = Replica()
    _sync_all(replica, source, peer)
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(peer.root))
    for title in ("First", "Second"):
        if title == "Second":
            _import(source, user=OWNER, name=title, run_id="second", records=[_record("VVV")], kind="curated", method="user_uploads")
            _sync_all(replica, source, peer)
        worker = browser_home_refresh.schedule(OWNER, [])
        worker.join(timeout=10)
        assert not worker.is_alive()
        with monkeypatch.context() as patch:
            patch.setattr(BrowserCache, "get_index", lambda *a, **k: pytest.fail("no background index"))
            assert any(title in r.label for r in _open(peer, OWNER)[0].values())


def test_concurrent_commit_does_not_publish_stale_results(database, monkeypatch):
    _import(database, name="Before", kind="curated", method="user_uploads")
    original = browser_home.snapshot

    def change(*args, **kwargs):
        result = original(*args, **kwargs)
        with sqlite3.connect(database.path) as conn:
            conn.execute("UPDATE molecule_groups SET name='After'")
        return result

    monkeypatch.setattr(browser_home, "snapshot", change)
    assert any(row.label == "After" for row in _open(database)[0].values())
    assert not any(row.label == "Before" for row in _open(database)[0].values())
