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


def _compare(app, picks):
    app.session_state["browser-shortlist"] = picks
    app.button(key="browser-shortlist-open").click().run()
    for i in range(len(picks)):
        app.checkbox(key=f"browser-shortlist-check-{i}").check().run()
    assert not app.exception
    app.button(key="browser-shortlist-compare").click().run()
    assert not app.exception


def test_compare_studies_and_return_with_selection_intact(database, monkeypatch):
    _demo(database)
    _add_md(database)
    _add_md(database, study="second", run="alternate", pdb="3GWS")
    app = _app(database, monkeypatch)
    items = app.session_state["data-browser-home-catalogue"][1]
    studies = [lists.result(i.key[7:]) for i in items.values() if "ensemble" in i.views]
    assert len(studies) == 2
    app.button(key="home-card-protein").click().run()
    app.button(key="data-browser-back").click().run()
    _compare(app, studies)
    assert app.segmented_control(key="ensemble-compare-mode").value == "Duration"
    assert app.session_state["data-browser-ensemble"]["checked"] == [p.key[7:] for p in studies]
    for mode in ("Interactions", "Energy", "Duration"):
        app.segmented_control(key="ensemble-compare-mode").set_value(mode).run()
        assert not app.exception
        assert app.segmented_control(key="ensemble-compare-mode").value == mode
    assert app.button(key="data-browser-back").label == "Back to shortlist"
    next(b for b in app.button if (b.key or "").startswith("ensemble-detail-")).click().run()
    assert app.button(key="data-browser-back").label == "Back to comparison"
    app.button(key="data-browser-back").click().run()
    app.button(key="data-browser-back").click().run()
    assert not app.exception
    assert app.button(key="browser-shortlist-compare").label == "Compare studies"
    assert app.session_state["browser-shortlist-checked"] == studies


def test_compare_two_versions_and_reject_replaced_evaluation(database, monkeypatch):
    from mn_molecular_design_studio import protein_comparison
    from test_data_browser_proteins import _cofold

    _cofold(database)
    captured = []
    original = protein_comparison.comparison_data

    def compared(db, user, index, entries):
        captured.append([e["structure_id"] for e in entries])
        return original(db, user, index, entries)

    monkeypatch.setattr(protein_comparison, "comparison_data", compared)
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    app.button(key="scope-shortlist").click().run()
    choice = next(s for s in app.selectbox if s.label == "Saved structure")
    versions, = [item.evidence.versions for item in app.session_state["data-browser-home-catalogue"][1].values()
                 if item.evidence.kind == "Cofolding"]
    choice.set_value(next(sid for sid in versions if sid != choice.value)).run()
    app.button(key="scope-shortlist").click().run()
    picks = app.session_state["browser-shortlist"]
    assert len(picks) == 2 and picks[0].ref[1] != picks[1].ref[1]
    _compare(app, picks)
    assert captured == [[p.ref[1] for p in picks]]
    assert app.segmented_control(key="protein-comparison-mode").value == "Side by side"
    old = picks[0]._replace(ref=(*picks[0].ref[:4], "stale-evaluation", *picks[0].ref[5:]))
    app = _app(database, monkeypatch)
    _compare(app, [old, picks[1]])
    assert len(captured) == 1
    assert any("evaluation changed" in w.value for w in app.warning)


def test_pose_table_keeps_score_units_and_missing_values_separate(database, monkeypatch):
    from mn_molecular_design_studio.browser_shortlist_compare import _measurements

    sample = [scope.measures({"iptm": 0.6}), scope.measures({"estimated_dg_reu": 0}), scope.measures({})]
    assert _measurements(sample)[0] == {"Measurement": "Score", "A": "0.6 ipTM", "B": "0 REU", "C": "—"}
    _demo(database)
    app = _app(database, monkeypatch)
    poses = list(scope.library_rows(database, USER, {}))
    picks = [lists.pose(r) for r in poses]
    _compare(app, picks)
    assert app.dataframe[-1].value.to_dict("records") == _measurements(poses)
    assert not lists.comparison_kind(picks + picks, {}, {})
    assert not lists.resolve_poses(picks, {}, database, USER, {"project_id": "other"}, measurements=True)
