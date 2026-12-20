"""Only authorized, exact Data Browser selections may be reopened."""
import pytest

from mn_molecular_design_studio import browser_shortlist as lists
from mn_molecular_design_studio import small_molecule_scope as scope
from test_database_browser import USER, OTHER
from test_data_browser_connections import _demo, _items
from test_data_browser_home import _app
import test_database_browser

database = test_database_browser.database


def test_private_snapshots_contain_links_only(database, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(database.root.parent / "cluster"))
    _demo(database)
    items = _items(database)
    protein, = [item for item in items.values() if "protein" in item.views]
    pick = lists.result(protein.key[7:], protein.evidence.reference)
    lists.save(database, USER, "First pass", [pick, pick])
    assert lists.load(database, USER) == ({"First pass": [pick]}, 0)
    assert lists.load(database, OTHER) == ({}, 0)
    with pytest.raises(FileExistsError):
        lists.save(database, USER, " FIRST pass ", [pick])
    path = lists._file(database, USER, "First pass")
    assert "Example ligand" not in path.read_text()
    assert path.stat().st_mode & 0o077 == 0
    assert lists.resolve([pick], items, {}, database, USER, {})[pick].view == "protein"
    assert not lists.resolve([pick], {}, {}, database, OTHER, {})
    path.write_text("invalid")
    assert lists.load(database, USER) == ({}, 1)
    lists.delete(database, USER, "First pass")
    assert lists.load(database, USER) == ({}, 0)


def test_docking_links_recheck_visibility_and_pose_identity(database):
    _demo(database)
    picks = [lists.pose(row) for row in scope.library_rows(database, USER, {})]
    assert len(set(picks)) == 2
    assert list(lists.resolve(picks, {}, {}, database, USER, {})) == picks
    assert not lists.resolve(picks, {}, {}, database, OTHER, {})
    pick = picks[0]
    assert not lists.resolve([pick._replace(ref=(*pick.ref[:3], "changed"))], {}, {}, database, USER, {})


def test_shortlist_restores_specific_model_and_nonprimary_pose(database, monkeypatch):
    _demo(database)
    app = _app(database, monkeypatch)
    items = app.session_state["data-browser-home-catalogue"][1]
    cofold, = [i for i in items.values() if i.evidence.kind == "Cofolding"]
    dock, = [i for i in items.values() if i.evidence.kind == "Binding/docking"]
    sid = next(iter(cofold.evidence.structures))
    app.text_input(key="home-search").set_value(sid).run()
    app.button(key="home-open-" + cofold.key).click().run()
    app.button(key="scope-shortlist").click().run()
    app.button(key="scope-links-result").click().run()
    app.button(key="link-open-" + dock.key).click().run()
    pose = next(w for w in app.selectbox if w.label == "Pose")
    other, = [o for o in dock.evidence.observations if o != pose.value[1]]
    pose.set_value((pose.value[0], other)).run()
    app.button(key="scope-shortlist").click().run()
    app.button(key="browser-shortlist-open").click().run()
    app.text_input(key="browser-shortlist-new").set_value("Review")
    app.button(key="browser-shortlist-save").click().run()
    assert not app.exception
    app = _app(database, monkeypatch)
    app.button(key="browser-shortlist-open").click().run()
    app.button(key="browser-shortlist-load").click().run()
    assert len(app.session_state["browser-shortlist"]) == 2
    app.button(key="shortlist-view-0").click().run()
    assert app.session_state["data-browser-page-selection"]["preview_model"][1][1] == sid
    app.button(key="data-browser-back").click().run()
    app.button(key="shortlist-view-1").click().run()
    assert next(w for w in app.selectbox if w.label == "Pose").value[1] == other
    app.button(key="data-browser-back").click().run()
    app.button(key="shortlist-remove-1").click().run()
    assert len(app.session_state["browser-shortlist"]) == 1
    assert len(lists.load(database, USER)[0]["Review"]) == 2
    assert not app.exception


def test_home_exits_connections_without_losing_the_shortlist(database, monkeypatch):
    _demo(database)
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    app.button(key="scope-shortlist").click().run()
    app.button(key="scope-links-result").click().run()
    key = app.session_state["data-browser-home"]["connections"][-1]["key"]
    app.button(key="link-open-" + key).click().run()
    app.segmented_control(key="data-browser-view").set_value("Home").run()
    assert app.button(key="home-card-protein")
    assert len(app.session_state["browser-shortlist"]) == 1
    assert not app.exception
