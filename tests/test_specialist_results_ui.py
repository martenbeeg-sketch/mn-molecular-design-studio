"""Cross-view selections must never change which saved artifact a row represents."""
import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import specialist_results_ui as ui


def test_plot_keeps_original_position_across_missing_values():
    rows = [{"v": 0}, {"v": None}, {"v": "NaN"}, {"v": "5.5"}, {"v": True}]
    figure, ids = ui._figure(rows, range(5), ["a", "b", "c", "d", "e"], 3, None, "v")
    assert ids == [0, 3]
    assert list(figure.data[0].y) == [0, 5.5]
    assert ui.source_index({"selection": {"points": [{"point_index": 1}]}}, ids, plot=True) == 3
    assert ui.source_index({"selection": {"rows": [1]}}, [4, 2, 1]) == 2


@pytest.mark.parametrize("index", [-1, 4, "0", None, True])
def test_bad_event_does_not_redirect_the_viewer(index):
    assert ui.source_index({"selection": {"rows": [index]}}, [0, 1]) is None
    assert ui.source_index({"selection": {"points": [{"point_number": index}]}}, [0, 1], plot=True) is None


def test_pose_selection_preserves_units_default_and_original_rows():
    def viewer():
        import streamlit as st
        from mn_molecular_design_studio.specialist_results_ui import select_pose

        rows = [{"compound_id": "a", "_pose_label": "a", "estimated_dg_reu": "-1.0", "_score_row_index": 3},
                {"compound_id": "b", "_pose_label": "b", "best_score_kcal_mol": "0", "_score_row_index": 7}]
        chosen = select_pose(rows, {"metrics": {"best_compound_id": "b"}}, key="pose")
        st.session_state["file"] = rows[chosen]["_score_row_index"]

    app = AppTest.from_function(viewer, default_timeout=10).run()
    assert not app.exception
    assert app.session_state["file"] == 7
    assert app.selectbox(key="pose-measure").options == ["Score (kcal/mol)", "Score (REU)"]
    app.selectbox(key="pose").select(0).run()
    assert app.session_state["file"] == 3
    app.segmented_control(key="pose-display").set_value("Focus").run()
    assert not app.dataframe and not app.get("plotly_chart")
    assert app.session_state["file"] == 3


def test_search_large_tables_keeps_the_source_index():
    def viewer():
        import streamlit as st
        from mn_molecular_design_studio.specialist_results_ui import select_record

        labels = [f"sample-{i}" for i in range(220)]
        index = select_record("Record", labels, [{"Name": s} for s in labels], key="item", default=172)
        st.session_state["selected"] = index

    app = AppTest.from_function(viewer).run()
    assert not app.exception
    assert app.session_state["selected"] == 172
    assert len(app.dataframe[0].value) == 100
    app.text_input(key="item-find").set_value("sample-217").run()
    assert not app.exception
    assert app.session_state["selected"] == 217
    assert len(app.dataframe[0].value) == 1
    app.text_input(key="item-find").set_value("").run()
    assert app.session_state["selected"] == 217
    app.selectbox(key="item-page").select(1).run()
    assert app.session_state["selected"] == 100


def test_prediction_browsing_preserves_input_identity_and_model_labels():
    def viewer():
        import streamlit as st
        from mn_molecular_design_studio.cofolding_results_ui import select_models
        records = [{"candidate_id": str(i), "raw_metadata": {"input_name": "same", "batch_item_id": group},
                    "metrics": {"plddt_mean": i / 10}} for i, group in enumerate(["first", "second", "first"])]
        models, labels, selected = select_models(records, key="pred", scores_available=st.session_state["verified"])
        st.session_state["current"] = models[selected]["candidate_id"], len(models), labels[selected]

    app = AppTest.from_function(viewer)
    app.session_state["verified"] = True
    app.run()
    assert not app.exception
    assert list(app.dataframe[0].value["Mean pLDDT (%)"]) == [0, 20, 10]
    app.selectbox(key="pred-model-0").select(1).run()
    assert app.session_state["current"][:2] == ("2", 2)
    app.selectbox(key="pred-input").select(2).run()
    assert app.session_state["current"][:2] == ("1", 1)
    app.session_state["verified"] = False
    app.selectbox(key="pred-input").select(0).run()
    assert not app.exception
    assert "Mean pLDDT (%)" not in app.dataframe[0].value
    assert not app.get("plotly_chart")


def test_design_table_retains_missing_measurements_and_selected_record():
    def viewer():
        import streamlit as st
        from mn_molecular_design_studio.specialist_results_ui import select_design
        items = [{"candidate_id": "same"}, {"candidate_id": "same"}]
        rows = [{"Design": "a", "Sequence": "—", "Length": 4},
                {"Design": "b", "Sequence": "—", "Length": 4, "Measured": 0.3}]
        selected = select_design("Design", items, rows, key="design", default=1)
        st.session_state["current_row"] = rows[selected]["Design"]

    app = AppTest.from_function(viewer).run()
    assert not app.exception
    assert app.session_state["current_row"] == "b"
    assert app.selectbox(key="design").options == ["same · row 1", "same · row 2"]
    assert list(app.dataframe[0].value) == ["Design", "Measured", "Sequence", "Length"]
    assert app.dataframe[0].value["Measured"].isna().tolist() == [True, False]


def test_candidate_match_uses_only_the_visible_structure_paths(tmp_path):
    a, b = tmp_path / "a.cif", tmp_path / "b.cif"
    for path in (a, b):
        path.write_text("test")
    assert ui.matching_structure(tmp_path, {"complex_pdb": str(a)}, {a: 1, b: 0}) == 1
    assert ui.matching_structure(tmp_path, {"complex_pdb": str(a)}, {b: 0}) is None
    assert ui.matching_structure(tmp_path, {"candidate_id": "b"}, {b: 0}) is None


def test_candidate_selection_does_not_cross_filtered_design_sets():
    def viewer():
        import streamlit as st
        from mn_molecular_design_studio.specialist_results_ui import select_candidate
        rows = [{"Candidate": "same", "Design Status": v, "score": i}
                for i, v in enumerate(["Accepted", "Not accepted", "Accepted"])]
        st.session_state["picked"] = select_candidate(rows, rows, "Accepted", key="pick")

    app = AppTest.from_function(viewer).run()
    assert not app.exception
    app.selectbox(key="pick").select(1).run()
    assert app.session_state["picked"] == 2


def test_frame_links_use_analyzed_positions_and_keep_missing_rows():
    from mn_molecular_design_studio.md_trajectory_plots import _linked_samples, _pick_frame

    archive = {"directory": "frames", "count": 3, "frames_per_chunk": 2}
    rows = [{"frame_index_after_stride": i, "time_ns": i * 0.02, "distance": d}
            for i, d in enumerate([0, "", 2])]
    samples = _linked_samples(rows, archive, {"Distance": ("distance",)}, 3)
    assert [s["Distance"] for s in samples] == [0, None, 2]
    state = {"event": {"selection": {"points": [{"curve_number": 1, "point_index": 2}]}}}
    _pick_frame(state, "event", "test", 3, plot=True)
    assert state["test-frame-number"] == 3 and state["test-inspect-frame"] is True
    assert not _linked_samples(rows[::-1], archive, {}, 3)
    assert not _linked_samples(rows[:2], archive, {}, 3)
    assert not _linked_samples(rows, archive, {}, 4)


def test_wrong_frame_time_cannot_show_a_different_structure():
    def viewer():
        import streamlit as st
        from mn_molecular_design_studio.md_results_ui import _render_trajectory_frame_view
        archive = {"directory": "frames", "count": 2, "frames_per_chunk": 2}
        _render_trajectory_frame_view(
            st, {"interaction_frames": archive}, None, key_prefix="test",
            text_loader=lambda path, description: '[{"time_ns": 10}]' if path.endswith(".json") else "test",
            timeseries=[{"time_ns": 0.02}],
        )

    app = AppTest.from_function(viewer).run()
    app.toggle(key="test-inspect-frame").set_value(True).run()
    assert not app.exception
    assert any("frame time does not match" in item.value for item in app.warning)
    assert not app.get("component_instance")


def test_focus_and_selection_survive_a_visit_to_files():
    def viewer():
        import streamlit as st
        from mn_molecular_design_studio.specialist_results_ui import select_record
        if st.toggle("Files", key="files"):
            return
        rows = [{"Item": i, "Value": 2 * i} for i in range(4)]
        st.session_state["picked"] = select_record("Record", list("abcd"), rows, key="browse",
                                                   measures=("Item", "Value"))

    app = AppTest.from_function(viewer).run()
    app.selectbox(key="browse").select(2).run()
    app.segmented_control(key="browse-display").set_value("Focus").run()
    app.toggle(key="files").set_value(True).run()
    app.toggle(key="files").set_value(False).run()
    assert not app.exception
    assert app.session_state["picked"] == 2
    assert app.segmented_control(key="browse-display").value == "Focus"


def test_pair_plot_skips_only_points_missing_one_of_the_axes():
    rows = [{"x": 1, "y": None}, {"x": 0, "y": -3}, {"y": 2}, {"x": 2, "y": 0}]
    plot, ids = ui._figure(rows, range(4), list("abcd"), 1, "x", "y")
    assert ids == [1, 3]
    assert list(plot.data[0].x) == [0, 2]
    assert list(plot.data[0].y) == [-3, 0]


def test_table_sync_keeps_widget_state_until_an_external_selection_changes():
    original = {"selection": {"rows": [5], "columns": []}}
    state = {"table": original}
    ui.sync_table(state, "table", 5)
    assert state["table"] is original
    ui.sync_table(state, "table", 0)
    assert state["table"]["selection"]["rows"] == [0]
    ui.sync_table(state, "table", None)
    assert state["table"]["selection"]["rows"] == []
