"""Cross-workstation checks for the Datasets library and permission changes."""
from contextlib import closing

import pytest

from mn_molecular_design_studio import dataset_preparations as versions, datasets, data_browser_ui
from mn_molecular_design_studio.cluster import transport
from mn_molecular_design_studio.cluster.replication import Replica
from mn_molecular_design_studio.database_browser_cache import BrowserCache
from mn_molecular_design_studio.dataset_duplicates import matches
from mn_molecular_design_studio.dataset_result_import_ui import _runs
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from mn_molecular_design_studio.molecular_database_peer import materialize_portable_structures
from mn_molecular_design_studio.saved_selection_ui import _live_sources
from test_database_browser import USER, OTHER, database
from test_database_design_evaluations import design
from test_database_outcomes import _pass_design
from test_dataset_access import ADMIN, _share
from test_dataset_preparations import _decide, _prepared
from test_datasets import projects
from test_molecular_database_peer import _sync_all

SOURCE = "98a64a94-a1c9-4606-8812-8bdfb2851a43"


@pytest.fixture
def pair(tmp_path, monkeypatch):
    folder = tmp_path / "cluster"
    folder.mkdir(exist_ok=True)
    (folder / "node-id").write_text(SOURCE)
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(folder))
    return Replica(), MolecularDatabase(tmp_path / "peer" / "database")


def test_reviewed_snapshot_on_peer_with_offline_file_and_withdrawal(database, pair, monkeypatch):
    replica, peer = pair
    gid, mid, sid = _prepared(database)
    content = database.structure_file(USER, sid).read_bytes()
    pending = versions.save_version(database, USER, gid, mid, sid, "Shared preparation", submit=True)
    _sync_all(replica, database, peer, author=SOURCE)
    assert matches(peer, OTHER, [mid], by_id=True) == (0, [])
    approved = _decide(database, pending, "approved")
    _sync_all(replica, database, peer, author=SOURCE)
    group, = datasets.catalog(peer, OTHER)
    assert versions.release(group)["state"] == "approved" and group["read_only"]
    with pytest.raises(PermissionError, match="source workstation"):
        _decide(peer, group, "withdrawn")
    with monkeypatch.context() as patch:
        patch.setattr(transport, "node_request", lambda *args, **kwargs: content)
        assert materialize_portable_structures(database=peer, peer={"id": SOURCE, "url": "https://source"}) > 0
    view = datasets.DatasetView(peer, group["id"])
    row, = view.list_molecules(OTHER)["items"]
    file, = row["structures"]
    assert peer.structure_file(OTHER, file["id"]).read_bytes() == content
    copy = versions.save_version(peer, OTHER, group["id"], mid, file["id"], "My copy")
    _decide(database, approved, "withdrawn", user=USER)
    _sync_all(replica, database, peer, author=SOURCE)
    with pytest.raises(PermissionError):
        view.list_molecules(OTHER)
    with pytest.raises(PermissionError):
        peer.structure_file(OTHER, file["id"])
    only, = datasets.catalog(peer, OTHER)
    assert only["id"] == copy["id"] and only["visibility"] == "personal"
    assert matches(peer, dict(OTHER, id="f" * 32), [mid], by_id=True) == (0, [])


def test_result_link_opens_local_replica_and_disappears_on_loss_of_project(database, pair, design, monkeypatch):
    replica, peer = pair
    project, _ = projects()
    owner = dict(USER, _cluster_project_ids=[project])
    reader = dict(OTHER, _cluster_project_ids=[project])
    labels = [{"id": project, "name": "Docking screen"}]
    _pass_design(database, design)
    with database.connection() as conn:
        conn.execute("UPDATE molecule_groups SET project_id=?", (project,))
    with closing(BrowserCache(database.path)) as cache:
        monkeypatch.setattr(data_browser_ui, "_cache", lambda db: cache)
        outcomes, _ = _runs(database, owner, labels)
        source = outcomes[0]["originals"][0]
    mid, gid = source["molecule_id"], source["group_id"]
    saved = datasets.create_dataset(database, owner, "Selected", molecule_ids=[mid], source_groups={mid: gid},
                                    result_sources=[(source["run_key"], gid)])
    _share(database, saved, "lab", actor=ADMIN)
    _sync_all(replica, database, peer, author=SOURCE)
    summary = {}
    shared, = datasets.catalog(peer, reader, project_id=project, source="results", summary_cache=summary)
    assert shared["source_projects"] == [project]
    keys = set(datasets.registration(shared)["result_sources"])
    with closing(BrowserCache(peer.path)) as cache:
        monkeypatch.setattr(data_browser_ui, "_cache", lambda db: cache)
        links = _live_sources(peer, reader, labels, keys)
        assert set(links) == keys
        target, = links.values()
        assert peer.group(target["group_id"], reader)["origin"]["_replica_group"] == gid
        assert not _live_sources(peer, OTHER, [], keys)
        local = datasets.create_dataset(peer, reader, "Second selection", molecule_ids=[mid],
            source_groups={mid: target["group_id"]}, **datasets.result_provenance([{"result": target}]))
        assert set(datasets.registration(local)["result_sources"]) == keys
    assert not datasets.catalog(peer, OTHER, project_id=project, source="results", summary_cache=summary)
    assert datasets.catalog(peer, OTHER, source="results", summary_cache=summary)[0]["source_projects"] == []


def test_existing_result_and_coordinates_survive_import_reuse_and_sharing(database, design):
    """Treat the original result, scores and files as read-only throughout the Datasets workflow."""
    _pass_design(database, design)
    mid, gid, sid = design["molecule_id"], design["source_group_id"], design["structure"]

    def snapshot():
        with database.connection() as conn:
            group = tuple(conn.execute("SELECT * FROM molecule_groups WHERE id=?", (gid,)).fetchone())
            tables = ("molecule_members", "molecule_structures", "molecule_observations", "molecule_sources")
            evidence = {table: [tuple(row) for row in conn.execute(
                f"SELECT * FROM {table} WHERE group_id=? ORDER BY rowid", (gid,))] for table in tables}
        return group, evidence, database.structure_file(USER, sid).read_bytes()

    before = snapshot()
    assert before[1]["molecule_observations"] and before[2]
    saved = datasets.create_dataset(database, USER, "Private selection", molecule_ids=[mid],
        source_groups={mid: gid}, source_structures=[(gid, mid, sid)], result_sources=[("run-key", gid)])
    published = _share(database, saved, "lab", actor=ADMIN)
    assert matches(database, OTHER, [mid], by_id=True)[0] == 1
    selected, = datasets.DatasetView(database, published["id"], saved_results=True).list_molecules(OTHER)["items"]
    copy = versions.save_version(database, OTHER, published["id"], mid, selected["structures"][0]["id"], "My version")
    _share(database, published, "personal", actor=USER)
    assert database.group(copy["id"], OTHER)["visibility"] == "personal"
    assert snapshot() == before
