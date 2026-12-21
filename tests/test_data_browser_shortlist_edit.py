"""Private list changes retain exact references and never modify a source."""
import pytest

from mn_molecular_design_studio import browser_shortlist as lists, browser_shortlist_cards as cards
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from test_database_browser import USER, OTHER, database
from test_data_browser_shortlist_reuse import _picks, _items
from test_data_browser_shortlist_sync import private_library
from test_peer_workstations import peers, transfer


def _version(database, name):
    metadata = {}
    saved, invalid, _ = lists.snapshots(database, USER, metadata=metadata)
    assert not invalid
    return saved[name], metadata[name]


@pytest.mark.parametrize("peer", [False, True])
def test_private_edits_copy_rename_replace_and_stale_tabs(peers, monkeypatch, peer):
    _, on = peers
    with on(0):
        db = MolecularDatabase()
        if not peer:
            monkeypatch.setattr(lists.sync, "enabled", lambda database: False)
        picks = [lists.result("first"), lists.result("second")]
        lists.save(db, USER, "Full", picks)
        _, meta = _version(db, "Full")
        lists.save(db, USER, "Copy", None, original="Full", duplicate=True, expected=meta["revision"],
                   project="project-id", question="Which series?")
        assert _version(db, "Full")[0] == picks
        copied, copy_meta = _version(db, "Copy")
        assert copied == picks and copy_meta["question"] == "Which series?"
        with pytest.raises(FileExistsError):
            lists.save(db, USER, "full", None, original="Copy", expected=copy_meta["revision"])
        lists.save(db, USER, "Renamed", None, original="Copy", expected=copy_meta["revision"])
        _, old = _version(db, "Renamed")
        lists.save(db, USER, "Renamed", picks[:1], original="Renamed", expected=old["revision"])
        with pytest.raises(ValueError):
            lists.save(db, USER, "Lost", None, original="Renamed", expected=old["revision"])
        with pytest.raises(ValueError):
            lists.delete(db, USER, "Renamed", expected=old["revision"])
        assert lists.load(db, USER) == ({"Full": picks, "Renamed": picks[:1]}, 0)
        assert not lists.load(db, OTHER)[0]


def test_simultaneous_offline_changes_retain_both_questions(peers):
    _, on = peers
    with on(0):
        lists.save(MolecularDatabase(), USER, "Original", [lists.result("study")])
    transfer(on, 0, 1)
    for i in [0, 1]:
        with on(i):
            db = MolecularDatabase()
            _, meta = _version(db, "Original")
            lists.save(db, USER, "Original", [lists.result(str(i))], original="Original",
                       expected=meta["revision"], question=f"Question {i}", project="study")
    transfer(on, 0, 1)
    transfer(on, 1, 0)
    for i in [0, 1]:
        with on(i):
            db = MolecularDatabase()
            versions = [_version(db, k) for k in ("Original", "Original (2)")]
            assert {meta["question"] for _, meta in versions} == {"Question 0", "Question 1"}
            assert all(meta["project"] == "study" and meta["question"].endswith(p[0].key[-1])
                       for p, meta in versions)


def test_card_reads_only_recorded_metrics_and_authorized_files(database):
    models, poses = _picks(database)
    items = _items(database)
    previews = cards.previews([*models, *poses], database, USER, {}, {}, items)
    assert all(previews[p][0] for p in models + poses)
    assert all(any(v.startswith("Confidence ") for v in previews[p][1]) for p in models)
    assert all("REU" in previews[p][1][0] for p in poses)
    assert not cards.previews([*models, *poses], database, OTHER, {}, {}, {})
    wrong = models[0]._replace(ref=(*models[0].ref[:-1], "0" * 64))
    assert not cards.previews([wrong], database, USER, {}, {}, items)[wrong][0]
