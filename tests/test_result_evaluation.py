"""Shared evaluation behavior across result adapters."""
import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio.result_evaluation import Criterion, evaluate


def test_independent_counts_and_explicit_gaps():
    rows = [{"score": v, "name": label} for v, label in
            [(0, "Alpha"), ("0.1", "beta"), (None, "beta"), (False, "x"), ("NaN", "beta"), (float("inf"), "—")]]
    rules = [Criterion("score", "≤", 0), Criterion("name", "contains", "BETA")]
    both = evaluate(rows, rules, {"score"})
    assert both.matches == []
    assert both.counts == [1, 3] and both.missing == [4, 1]
    assert evaluate(rows, rules, {"score"}, match_any=True).matches == [0, 1, 2, 4]
    assert evaluate(rows, [Criterion("score", "is missing")], {"score"}).matches == [2, 3, 4, 5]
    assert evaluate(rows, [Criterion("name", "does not contain", "alpha")], set()).matches == [1, 2, 3, 4]


@pytest.mark.parametrize("rule", [Criterion("x", "≥", False), Criterion("nope", "is missing"),
                                    Criterion("x", "contains", "1"), Criterion("x", "≤", float("inf")),
                                    Criterion("name", "is", "  "), Criterion("name", "≥", 0)])
def test_invalid_or_unavailable_criteria_cannot_silently_change_selection(rule):
    with pytest.raises(ValueError):
        evaluate([{"x": 1, "name": "a"}], [rule], {"x"})


def _records():
    import streamlit as st
    from mn_molecular_design_studio.specialist_results_ui import select_record
    labels = [str(n % 5) for n in range(220)]
    rows = [{"Name": x, "Value": n, "Other": n % 2} for n, x in enumerate(labels)]
    st.session_state["picked"] = select_record("Record", labels, rows, key="records", measures=("Value", "Other"))


def app_with_filter():
    app = AppTest.from_function(_records, default_timeout=10).run()
    app.toggle[0].set_value(True).run()
    app.selectbox[0].select("Value").run()
    assert not app.exception
    app.number_input[0].set_value(105).run()
    assert app.session_state["picked"] == 105
    return app


def test_filter_before_pagination_no_unrelated_record_on_empty_search_or_filter():
    app = app_with_filter()
    assert list(app.dataframe[0].value.Value) == list(range(105, 205))
    app.selectbox(key="records-page").select(1).run()
    assert app.session_state["picked"] == 205
    app.text_input(key="records-find").set_value("row 1").run()
    assert app.session_state["picked"] == 105
    app.text_input(key="records-find").set_value("no rows").run()
    assert app.session_state["picked"] is None
    app.text_input(key="records-find").set_value("").run()
    app.number_input[0].set_value(300).run()
    assert not app.exception
    assert app.session_state["picked"] is None and not app.dataframe
    next(b for b in app.button if b.label == "Clear filters").click().run()
    assert not app.exception and app.session_state["picked"] is not None


def test_multiple_criteria_remove_and_restore_view():
    app = app_with_filter()
    app.selectbox[0].select("Other").run()
    app.number_input[1].set_value(1).run()
    assert not app.exception
    assert list(app.dataframe[0].value.Value) == list(range(105, 220, 2))
    app.segmented_control[0].set_value("Any").run()
    assert app.dataframe[0].value.Value.iloc[0] == 1
    next(b for b in app.button if b.label == "Remove").click().run()
    assert list(app.dataframe[0].value.Value) == list(range(1, 201, 2))
    app.toggle[0].set_value(False).run()
    assert app.dataframe[0].value.Value.iloc[0] == 100
    assert app.session_state["picked"] == 105
    app.toggle[0].set_value(True).run()
    assert not app.exception
    assert app.dataframe[0].value.Value.iloc[0] == 1


def button(app, name):
    return next(b for b in app.button if b.label == name)


def test_review_does_not_conflate_matches_shortlist_or_tool_acceptance():
    app = app_with_filter()
    button(app, "Exclude").click().run()
    button(app, "Shortlist matches").click().run()
    app.segmented_control[0].set_value("Shortlist").run()
    assert app.session_state["picked"] == 106
    app.selectbox(key="records-page").select(1).run()
    assert list(app.dataframe[0].value.Value) == list(range(206, 220))
    app.number_input[0].set_value(219).run()
    assert list(app.dataframe[0].value.Value) == list(range(206, 220))
    app.segmented_control[0].set_value("Excluded").run()
    assert app.session_state["picked"] == 105
    button(app, "Undo exclusion").click().run()
    assert not app.exception and app.session_state["picked"] is None
    app.segmented_control[0].set_value("Matches").run()
    assert app.session_state["picked"] == 219


def test_plot_box_adds_only_plotted_ids_and_checks_update_only_the_current_page(monkeypatch):
    from mn_molecular_design_studio import result_evaluation_ui as ui
    state = {"decisions": {9: "Shortlist", 20: "Exclude"},
             "box": {"selection": {"points": [{"point_index": 0}, {"point_number": 2}]}}}
    monkeypatch.setattr(ui.st, "session_state", state)
    review = ui.Review("decisions", state["decisions"], True)
    ui.pick_records("box", [20, 42, 70], review, "viewer", plot=True)
    assert state["decisions"] == {9: "Shortlist", 20: "Exclude", 70: "Shortlist"}
    assert state["viewer"] == 70
    state["checks"] = {"selection": {"rows": [1]}}
    review = ui.Review("decisions", state["decisions"], True)
    ui.pick_records("checks", [20, 42, 70], review, "viewer")
    assert state["decisions"] == {9: "Shortlist", 20: "Exclude", 42: "Shortlist"}
    assert state["viewer"] == 42
    state["checks"] = {"selection": {"rows": [-1]}}
    ui.pick_records("checks", [20, 42, 70], review, "viewer")
    assert state["decisions"] == {9: "Shortlist", 20: "Exclude", 42: "Shortlist"}


@pytest.fixture
def store(tmp_path, monkeypatch):
    from mn_molecular_design_studio import result_evaluation_store
    monkeypatch.setattr(result_evaluation_store, "app_home", lambda: tmp_path)
    return result_evaluation_store


def test_private_snapshot_exact_scope_preset_compatibility_and_comparison(store, tmp_path):
    column = "Value (units)"
    args = ([Criterion(column, "≥", 0)], False, [column], [column])
    a = store.save("first", "run-a", "One", *args, size=6, matches=[0, 1, 2, 4], decisions={1: "Exclude"})
    b = store.save("first", "run-a", "Two", *args, size=6, matches=[0, 1, 2], choice="Shortlist",
                   decisions={1: "Exclude", 2: "Shortlist", 5: "Shortlist"})
    assert store.comparison(a, b) == {"Both": [2], "Only A": [0, 4], "Only B": [5], "Either": [0, 2, 4, 5]}
    assert store.available("first", "run-a", *args[2:], size=6) == [b, a]
    assert not store.available("second", "run-a", *args[2:], size=6)
    assert not store.available("first", "run-b", *args[2:], size=6)
    assert not store.available("first", None, *args[2:])
    with pytest.raises(ValueError, match="already saved"):
        store.save("first", "run-a", " ONE ", *args, size=6)
    preset = store.save("first", None, "Threshold", *args)
    assert store.available("first", None, *args[2:]) == [preset]
    assert not store.available("first", None, [column], [])
    assert not store.available("first", None, ["Value"], ["Value"])
    assert not store.available("second", None, *args[2:])
    assert all(not path.stat().st_mode & 0o077 for path in tmp_path.rglob("*.json"))


def test_corrupt_and_stale_selection_cannot_choose_another_record(store, tmp_path):
    args = ("user", "view", "Test", [], False, [], [])
    for values in ([-1], [True], [0, 3], [0, 0], ["2"]):
        with pytest.raises(ValueError):
            store.save(*args, size=3, matches=values)
    store.save(*args, size=3, matches=[0, 2])
    assert not store.available("user", "view", [], [], size=2)
    next(tmp_path.rglob("*.json")).write_text("{")
    assert not store.available("user", "view", [], [], size=3)
    with pytest.raises(ValueError):
        store.save("", *args[1:], size=2)


def test_review_csv_only_uses_selected_positions_and_escapes_spreadsheet_content():
    import csv
    import io
    from mn_molecular_design_studio.result_evaluation_ui import _csv
    content = _csv([{"=field": "skip"}, {"=field": "@item", "v": -1, "_source": "private"}],
                   ["a", "+b"], [1])
    rows = list(csv.reader(io.StringIO(content.decode("utf-8-sig"))))
    assert rows == [["View row", "Result label", "'=field", "v"], ["2", "'+b", "'@item", "-1"]]


def test_loaded_evaluation_sets_viewer_by_source_and_duplicate_edit_keeps_original(store):
    labels = [str(n % 5) + f" · row {n + 1}" for n in range(220)]
    rows = [{"Name": str(n % 5), "Value": n, "Other": n % 2} for n in range(220)]
    source = store.digest(["records", rows, labels])
    args = ([Criterion("Value", "≥", 218)], False, ["Value"], ["Value"])
    store.save("first", source, "A", *args, size=220, matches=[218, 219])
    store.save("first", source, "B", *args, size=220, matches=[218, 219],
               decisions={219: "Shortlist"}, choice="Shortlist")
    app = AppTest.from_function(_records)
    app.session_state["_molecular_database_user"] = {"id": "first"}
    app.run().toggle[0].set_value(True).run()
    app.segmented_control[0].set_value("Compare").run()
    assert not app.exception
    assert app.session_state["picked"] == 219
    app.segmented_control[1].set_value("Only B").run()
    assert app.session_state["picked"] == 218
    app.segmented_control[0].set_value("Saved").run()
    button(app, "Edit a copy").click().run()
    assert not app.exception
    assert app.number_input[0].value == 218 and app.session_state["picked"] == 219
    button(app, "Remove from shortlist").click().run()
    assert app.session_state["picked"] is None
    app.segmented_control[0].set_value("Saved").run()
    assert app.session_state["picked"] == 219
    app.session_state["_molecular_database_user"] = {"id": "other"}
    app.run().toggle[0].set_value(True).run()
    assert not app.exception
    assert all(c.label != "Evaluations" for c in app.segmented_control)


def test_md_filter_across_measures_keeps_original_frame_and_no_empty_fallback():
    def viewer():
        import streamlit as st
        from mn_molecular_design_studio.md_trajectory_plots import render_trajectory_plots
        summary = {"interaction_frames": {"directory": "frames", "count": 5, "frames_per_chunk": 5},
                   "selected_frame_count": 5}
        samples = [{"frame_index_after_stride": i, "time_ns": i / 2, "ligand_rmsd_angstrom": i,
                    "protein_rg_angstrom": 6 + i, "ligand_rg_angstrom": 2 + i} for i in range(5)]
        st.session_state["frame"] = render_trajectory_plots(
            st, summary, {}, "native_ligand_interactions", samples, [],
            load_text=lambda *_: None, run_root=None, key_prefix="md")

    app = AppTest.from_function(viewer).run()
    app.toggle[0].set_value(True).run()
    next(s for s in app.selectbox if s.label == "Add filter").select("RMSD (Å) · Ligand").run()
    app.number_input[0].set_value(2).run()
    assert app.session_state["frame"] == 3
    app.selectbox(key="md-trajectory-plot").select("Radius of gyration").run()
    assert not app.exception
    assert app.session_state["frame"] == 3
    assert app.selectbox(key="md-evaluated-samples-measure").value == "Radius of gyration (Å) · Protein"
    app.number_input[0].set_value(50).run()
    assert not app.exception and app.session_state["frame"] == 0


def test_md_frame_empty_or_out_of_range_never_requests_files():
    from mn_molecular_design_studio.md_results_ui import _render_trajectory_frame_view
    for value in (0, 3):
        _render_trajectory_frame_view(None, {"interaction_frames": {"count": 2, "frames_per_chunk": 2}}, None,
                                      text_loader=lambda *_: pytest.fail("unexpected read"), key_prefix="tests",
                                      timeseries=[{}, {}], evaluated_frame=value)


def test_remote_ranking_is_explicit_about_partial_rows_and_unit_scope():
    def viewer():
        from mn_molecular_design_studio.screening_results_ui import review_ranking
        review_ranking({"rows": [{"compound_id": "01", "score": -1, "score_units": "kcal/mol"},
                                 {"compound_id": "01", "score": 0, "score_units": "REU"}],
                        "compound_count": 42000}, "scope")

    app = AppTest.from_function(viewer).run()
    app.toggle[0].set_value(True).run()
    assert not app.exception
    assert "only rows 1–2 of 42,000" in app.info[0].value
    assert list(app.dataframe[0].value["Compound"]) == ["01", "01"]
    assert app.dataframe[0].value["Score (REU)"].isna().tolist() == [True, False]
    app.selectbox[0].select("Score (kcal/mol)").run()
    assert list(app.dataframe[0].value["Rank"]) == [1]


def test_ranked_pose_review_preserves_compound_ids_and_filters_contact_evidence(tmp_path):
    path = tmp_path / "shortlist.csv"
    path.write_text("compound_id,shortlist_rank,vina_score,target_contact_residue,target_side_chain_hydrogen_bond\n"
                    "001,1,0,A:50,True\n002,2,-1,A:51,False\n")
    app = AppTest.from_string(f"""
from pathlib import Path
from mn_molecular_design_studio.pipeline_run_results_ui import render_docked_pose_shortlist
render_docked_pose_shortlist(Path({str(path)!r}), 'shortlist-test')
""").run()
    app.toggle[0].set_value(True).run()
    app.selectbox[0].select("Author residue").run()
    app.text_input[0].set_value("A:51").run()
    assert not app.exception
    assert list(app.dataframe[0].value["Compound"]) == ["002"]


def test_extreme_scores_do_not_flatten_the_chart_or_disappear_from_counts():
    import numpy as np
    from mn_molecular_design_studio.result_evaluation_ui import _chart_range
    values = np.asarray([-1e6, *range(-12, 0), *range(-12, 0), 1e7])
    lo, hi = _chart_range(values)
    assert -1e6 < lo <= -12 and -1 < hi < 1e7
    rows = [{"score": value} for value in values]
    assert evaluate(rows, [Criterion("score", "≤", -12)], ["score"]).matches == [0, 1, 13]
    assert _chart_range(np.ones(100)) == (1, 1)
    assert _chart_range(np.arange(100)) == (0, 99)


def test_clear_list_only_resets_draft_shortlist():
    app = app_with_filter()
    button(app, "Exclude").click().run()
    button(app, "Shortlist matches").click().run()
    app.segmented_control[0].set_value("Shortlist").run()
    button(app, "Clear shortlist").click().run()
    assert not app.exception and app.session_state["picked"] is None
    app.segmented_control[0].set_value("Excluded").run()
    assert app.session_state["picked"] == 105
