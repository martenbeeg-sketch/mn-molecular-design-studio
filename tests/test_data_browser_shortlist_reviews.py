"""Private decisions follow exact records across list copies and authorized peers."""
import pytest

from mn_molecular_design_studio import browser_reviews as reviews, browser_shortlist as lists
from mn_molecular_design_studio.cluster.replication import Replica, sync_peer
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from test_database_browser import USER, OTHER, database
from test_data_browser_shortlist_reuse import _picks, _items
from test_data_browser_shortlist_sync import private_library
from test_peer_workstations import peers, network, transfer, SNAPSHOT


def test_private_notes_are_searchable_only_for_the_exact_version(database, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(database.root.parent / "cluster"))
    models, poses = _picks(database)
    rows = lists.resolve(models + poses, _items(database), {}, database, USER, {})
    first = reviews.review("Uncertain", "Confirm the source", "study, pilot, pilot", "Inspect status")
    assert first["tags"] == ["study", "pilot"]
    reviews.change(database, USER, models[0], first, expected=None)
    history = reviews.histories(database, USER, rows)
    assert list(history) == [models[0]]
    assert list(lists.matching(rows, "all", "PILOT status", histories=history)) == [models[0]]
    assert set(lists.matching(rows, "all", "", histories=history, decision="Unrated")) == set(models[1:] + poses)
    assert not reviews.histories(database, OTHER, rows)
    assert not reviews.histories(database, USER, {})
    assert not reviews.histories(database, USER, [models[0]._replace(ref=(*models[0].ref[:-1], "different"))])
    with pytest.raises(ValueError):
        reviews.change(database, USER, models[0], first, expected=None)
    token = history[models[0]][0][0]
    reviews.change(database, USER, models[0], None, expected=token)
    assert not reviews.histories(database, USER, rows)


def test_reviews_sync_per_user_and_preserve_both_offline_edits(peers, monkeypatch):
    nodes, on = peers
    network(peers, monkeypatch, set())
    with on(0):
        db = MolecularDatabase()
        models, poses = _picks(db)
        picks = [models[0], poses[0]]
        lists.save(db, USER, "Full", picks)
        reviews.change(db, USER, picks[0], reviews.review("Uncertain", "Check A"), expected=None)
        for kwargs in ({"include_molecular": False}, {"include_shortlists": False}):
            assert not any(r["kind"] == reviews.KIND for r in Replica().export(**kwargs)["records"])
        sync_peer(nodes[1], SNAPSHOT)
    for i, decision in enumerate(("Rejected", "Promising")):
        with on(i):
            db = MolecularDatabase()
            current = lists.load(db, USER)[0]["Full"]
            previous = reviews.histories(db, USER, current)
            assert not reviews.histories(db, OTHER, current)
            assert list(previous) == [current[0]]
            token, content = previous[current[0]][0]
            assert content["note"] == "Check A"
            reviews.change(db, USER, current[0], reviews.review(decision), expected=token)
    transfer(on, 1, 0)
    transfer(on, 0, 1)
    for i in [0, 1]:
        with on(i):
            db = MolecularDatabase()
            pick = lists.load(db, USER)[0]["Full"][0]
            entries = reviews.histories(db, USER, [pick])[pick]
            assert {v["decision"] for _, v in entries} == set(reviews.DECISIONS[1:])
            if not i:
                first = entries
            else:
                assert first == entries
                reviews.change(db, USER, pick, None, expected=entries[0][0])
    transfer(on, 1, 0)
    with on(0):
        assert not reviews.histories(MolecularDatabase(), USER, picks)


def test_malformed_and_empty_reviews_are_rejected():
    with pytest.raises(ValueError):
        reviews.review("Unrated", "  ")
    key = f'{reviews.KIND}:{"a"*64}:{"b"*64}:{"c"*32}'
    valid = reviews.review("Promising")
    for extra in (dict(note="a"*2001), dict(decision="unknown"), dict(raw_source="no"), dict(tags=["x"]*13)):
        with pytest.raises(ValueError):
            reviews.validate(key, {**valid, **extra})
