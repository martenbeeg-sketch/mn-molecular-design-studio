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
