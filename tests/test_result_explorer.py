import csv
import io
from copy import deepcopy

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import result_explorer as explorer
from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
from test_data_browser_table import entries
from test_database_browser import OTHER, database


def test_numeric_inspection_is_stable_and_distinguishes_zero_from_missing(monkeypatch):
    rows = [{"Result · score": value, "Name": 42, "Input · size": 10, "Analysis · Test · measured": False}
            for value in (None, 0, float("nan"), -2, False, "0.5", float("inf"), 0)]
    monkeypatch.setattr(explorer, "CHUNK_SIZE", 3)
    monkeypatch.setattr(explorer, "result_table", lambda db, index, entries, **kw: [rows[i] for i in entries])
    items = list(range(len(rows)))
    columns = explorer.measurement_columns(None, None, items)
    assert columns == {"Result · score": {1: 0, 3: -2, 5: 0.5, 7: 0}}
    values = columns["Result · score"]
    assert explorer.matching_entries(items, values, order="Highest first") == [5, 1, 7, 3, 0, 2, 4, 6]
    assert explorer.matching_entries(items, values, mode="Missing value") == [0, 2, 4, 6]
    assert explorer.matching_entries(items, values, mode="Within range", lower=-2, upper=0) == [1, 3, 7]
    with pytest.raises(ValueError, match="minimum exceeds"):
        explorer.matching_entries(items, values, mode="Within range", lower=1, upper=0)
    monkeypatch.setattr(explorer, "MAX_VALUES", 2)
    with pytest.raises(ValueError, match="Refine"):
        explorer.measurement_columns(None, None, items)


def test_explorer_is_lazy_and_exports_only_visible_method_and_filtered_ids(database, monkeypatch):
    index, selected = entries(database, count=3)
    _, private = entries(database, user=OTHER)
    other_version = deepcopy(selected[0])
    other_version["result"]["evaluation"] = {"engine_version": "other"}
    calls = []
    original = explorer.measurement_columns

    def counted(*args, **kwargs):
        calls.append(len(args[2]))
        return original(*args, **kwargs)

    monkeypatch.setattr(explorer, "measurement_columns", counted)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.result_explorer import explore_measurements
from mn_molecular_design_studio.data_browser_ui import _table_controls
db, index, entries = st.session_state["fixture"]
filtered, field = explore_measurements(db, index, entries, "snapshot", "scope", cache=None)
st.session_state["matching"] = [entry["id"] for entry in filtered]
if field:
    _table_controls(db, index, filtered, filtered[:1], "snapshot", str(st.session_state["matching"]), 1)
""", default_timeout=20)
    app.session_state["fixture"] = ReadOnlyLibrary(database.root), index, [*selected, other_version, *private]
    app.run()
    assert not app.exception and not calls
    app.toggle[0].set_value(True).run()
    assert not app.exception and calls == [3]
    assert len(app.session_state["matching"]) == 3
    assert next(item for item in app.selectbox if item.label == "Measurement").value == "Result · best_score_kcal_mol"
    next(item for item in app.selectbox if item.label == "Show").set_value("Within range").run()
    next(item for item in app.number_input if item.label == "Minimum (inclusive)").set_value(-9.5).run()
    next(item for item in app.selectbox if item.label == "Order").set_value("Lowest first").run()
    assert not app.exception and calls == [3]
    assert len(app.session_state["matching"]) == 2
    app.button(key="data-browser-prepare-csv").click().run()
    assert not app.exception
    data = app.session_state["data-browser-prepared-csv"][1].decode("utf-8-sig")
    exported = list(csv.DictReader(io.StringIO(data)))
    assert [float(row["Result · best_score_kcal_mol"]) for row in exported] == [-9.5, -8.5]
    assert [row["Result ID"] for row in exported] == app.session_state["matching"]
    app.toggle[0].set_value(False).run()
    assert not app.exception and "data-browser-measurements" not in app.session_state


def test_histogram_preserves_close_measurements_and_handles_extreme_finite_values():
    summary, labels, counts = explorer._histogram([1.00000000001 + i * 1e-14 for i in range(100)])
    assert len(set(summary)) == 3
    assert len(set(labels)) == len(counts) == 10
    assert sum(counts) == 100
    summary, labels, counts = explorer._histogram([-1.7e308, 0, 1.7e308, 1.7e308])
    assert summary == ("-1.7e+308", "8.5e+307", "1.7e+308")
    assert counts == [1, 3]
    assert explorer._histogram([1.7e308, 1.7e308])[0] == ("1.7e+308",) * 3
    assert explorer._histogram([0])[1] == []
