"""Regression coverage for the working list across views and projects."""
from mn_molecular_design_studio import browser_shortlist as lists
from mn_molecular_design_studio import small_molecule_scope as scope
from test_database_browser import USER, database
from test_data_browser_connections import _demo
from test_data_browser_home import _app
from test_md_browser import _add_md
from test_small_molecule_scope import row


def test_table_selection_keeps_only_matching_focus_poses():
    rows = [row(candidate="1", checksum="a", PoseBusters="Fail"),
            row(candidate="2", checksum="b", PoseBusters="Pass"),
            row(candidate="3", checksum="c", PoseBusters="Pass"),
            row(candidate="4", checksum=None, PoseBusters="Pass"),
            row(candidate="5", run="another", checksum="e", PoseBusters="Pass"),
            row(candidate="6", identity=("B", "CC"), checksum="f", PoseBusters="Pass")]
    args = scope.by_compound(rows), [("A", "CO")], ("vina", "one")
    assert list(lists.table_poses(*args)) == [lists.pose(r) for r in rows[:3]]
    assert list(lists.table_poses(*args, contacts={("one", "1"), ("one", "2")},
                                  checks=["PoseBusters Pass"])) == [lists.pose(rows[1])]
    assert not list(lists.table_poses(*args, contacts=set()))


def test_filter_and_save_a_subset_preserves_original_and_skips_duplicate_picks(database, monkeypatch):
    from mn_molecular_design_studio import browser_shortlist_ui
    from mn_molecular_design_studio.database_browser_cache import BrowserCache

    _demo(database)
    _add_md(database)
    monkeypatch.setattr(browser_shortlist_ui, "_PAGE", 1)
    app = _app(database, monkeypatch)
    items = app.session_state["data-browser-home-catalogue"][1]
    study, = [lists.result(i.key[7:]) for i in items.values() if "ensemble" in i.views]
    poses = [lists.pose(r) for r in scope.library_rows(database, USER, {})]
    assert len(poses) == 2
    lists.save(database, USER, "Full", [study, *poses])
    def no_tree(*args, **kwargs):
        raise AssertionError("Opening the shortlist should reuse the Home index")
    monkeypatch.setattr(BrowserCache, "get_index", no_tree)
    app.button(key="browser-shortlist-open").click().run()
    app.button(key="browser-shortlist-load").click().run()
    assert not app.exception
    assert app.button(key="browser-shortlist-load").disabled
    app.segmented_control(key="browser-shortlist-scope").set_value("small").run()
    assert app.button(key="shortlist-view-0").label == "Small Molecule Scope"
    app.checkbox(key="browser-shortlist-check-0").check().run()
    app.button(key="shortlist-Next").click().run()
    assert not app.checkbox(key="browser-shortlist-check-1").value
    app.checkbox(key="browser-shortlist-check-1").check().run()
    app.button(key="shortlist-Previous").click().run()
    assert app.checkbox(key="browser-shortlist-check-0").value
    app.text_input(key="browser-shortlist-query").set_value("REPLICATE 2").run()
    assert not app.session_state["browser-shortlist-checked"]
    app.checkbox(key="browser-shortlist-check-0").check().run()
    app.text_input(key="browser-shortlist-new").set_value("One pose")
    app.button(key="browser-shortlist-save").click().run()
    assert not app.exception
    saved, _ = lists.load(database, USER)
    assert saved["Full"] == [study, *poses]
    assert saved["One pose"] == [lists.pose(r) for r in scope.library_rows(database, USER, {}) if r["replicate"] == 2]
    app.button(key="browser-shortlist-clear").click().run()
    app.selectbox(key="browser-shortlist-name").set_value("One pose").run()
    app.button(key="browser-shortlist-load").click().run()
    assert app.session_state["browser-shortlist"] == saved["One pose"]
    app.selectbox(key="browser-shortlist-name").set_value("Full").run()
    app.button(key="browser-shortlist-load").click().run()
    assert not app.exception
    assert len(app.session_state["browser-shortlist"]) == 3
    assert set(app.session_state["browser-shortlist"]) == set(saved["Full"])
