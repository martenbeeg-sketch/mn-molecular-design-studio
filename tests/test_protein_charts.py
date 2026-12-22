"""Chart selections are positions in a particular plot of accessible model rows."""
import csv
import io
import json
from types import SimpleNamespace

import streamlit as st

from mn_molecular_design_studio.protein_charts import histogram_groups, measurement_groups, point_rows
from test_protein_comparison import _payload
from mn_molecular_design_studio import result_explorer
from test_data_browser_home import _app
import test_database_browser
from test_database_browser import OTHER, USER
from test_protein_filters import _reports

database = test_database_browser.database


def test_scope_charts_share_selection_controls_and_keep_recorded_values():
    import plotly.graph_objects as go
    from mn_molecular_design_studio import browser_charts

    for chart in (go.Bar, go.Scattergl):
        fig = browser_charts.selection_plot(chart(x=[0, 1], y=[-1, 0]), "Test <A>", "Unit")
        assert fig.layout.dragmode == "pan" and fig.layout.clickmode == "event+select"
        assert fig.layout.xaxis.title.text == "Test &lt;A&gt;"
        assert fig.layout.height == browser_charts.line_style()["height"]
        assert fig.data[0].marker.color != fig.data[0].selected.marker.color
        assert tuple(fig.data[0].y) == (-1, 0)


def test_distribution_membership_keeps_ties_zero_and_inclusive_maximum():
    summary, labels, groups = histogram_groups({0: 1, 2: 0, 3: 2, 4: 1}, [0, 2, 3, 4])
    assert summary == ("0", "1", "2") and len(labels) == 2
    assert groups == [[2], [0, 4, 3]]
    assert point_rows([1, 1, -1, True, 2, "0"], groups) == {0, 4, 3}
    _, labels, groups = histogram_groups({0: 0, 1: 0}, [1, 0])
    assert labels == ["0"] and groups == [[1, 0]]


def test_source_shortcuts_keep_all_fields_separate():
    fields = ["Result · iptm", "Result · ptm", "Admission evidence · score", "Analysis · BinderScope · Result · score",
              "Analysis · other · Result · score", *(f"Result · value_{i}" for i in range(60))]
    sources = measurement_groups(fields)
    assert sources.pop("Key measurements") == fields[:2]
    assert sources["BinderScope"] == fields[3:4]
    assert sources["other"] == fields[4:5]
    assert sorted(field for group in sources.values() for field in group) == sorted(fields)


def _chart(database, monkeypatch):
    _, _, _, first, second = _reports(database)
    plots = {}

    def plot(figure, *, key, **kwargs):
        assert kwargs["on_select"] == "rerun"
        plots["key"] = key
        plots["figure"] = figure
        return SimpleNamespace(selection=SimpleNamespace(point_indices=plots.get(key, [])))

    monkeypatch.setattr(st, "plotly_chart", plot)
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    app.button(key="protein-filter").click().run()
    app.multiselect(key="protein-runs").set_value(["one", "two"])
    app.button(key="protein-filter").click().run()
    app.button(key="protein-apply").click()
    app.button(key="protein-filter").click().run()
    app.toggle(key="data-browser-protein-charts").set_value(True).run()
    assert not app.exception
    return app, plots, [first, second]


def _export(app):
    app.button(key="data-browser-prepare-csv").click().run()
    assert not app.exception
    _, data, count = app.session_state["data-browser-prepared-csv"]
    rows = list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))
    assert len(rows) == count
    return rows


def _button(app, label):
    return next(b for b in app.button if b.label == label)


def test_select_model_check_export_clear_without_losing_runs(database, monkeypatch):
    read_columns = result_explorer.measurement_columns

    def paired(*args, **kwargs):
        return {**read_columns(*args, **kwargs), "Result · iptm": {0: 0.6, 1: 0.6}}

    monkeypatch.setattr(result_explorer, "measurement_columns", paired)
    app, plots, ids = _chart(database, monkeypatch)
    assert [r["Structure ID"] for r in _export(app)] == ids
    series = plots["figure"].data[0]
    assert series.type == "scatter" and "Foldseek A" in series.text[0]
    original = plots["key"]
    plots[original] = [1]
    app.run()
    _button(app, "Check 1 row").click().run()
    row, = _export(app)
    assert row["Structure ID"] == ids[1] and row["Foldseek B · Representative"] == "True"
    assert len(app.session_state["data-browser-page-selection"]["selected"]) == 1
    assert not any(key.startswith("protein-check-") for key in app.session_state["data-browser-current-view"])
    _button(app, "Clear plot selection").click().run()
    assert original != plots["key"]
    assert [r["Structure ID"] for r in _export(app)] == ids
    assert len(app.session_state["data-browser-page-selection"]["selected"]) == 1


def test_save_selected_models_privately_with_exact_source_files(database, monkeypatch):
    app, plots, ids = _chart(database, monkeypatch)
    assert plots["figure"].data[0].type == "bar"
    _, columns = app.session_state["data-browser-measurements"]
    confidence = columns["Result · confidence"]
    chosen = min(confidence, key=confidence.get)
    plots[plots["key"]] = [0]
    app.run()

    def dialog():
        # AppTest runs the whole script for each dialog interaction.
        _button(app, "Save as dataset").click().run()
        assert not app.exception

    dialog()
    app.text_input(key="chart-selection-name").set_value("My chart sample")
    dialog()
    app.button(key="chart-selection-confirm").click()
    dialog()
    assert any("Shortlists & datasets" in message.value for message in app.success)
    saved, = [g for g in database.groups(USER) if g["name"] == "My chart sample"]
    assert saved["molecule_count"] == 1 and saved["visibility"] == "personal"
    assert not database.groups(OTHER)
    with database.connection() as conn:
        files = conn.execute("SELECT context FROM molecule_structures WHERE group_id=?", (saved["id"],))
        assert [json.loads(row[0])["source_structure_id"] for row in files] == [ids[chosen]]
    row, = _export(app)
    assert row["Structure ID"] == ids[chosen] and row["Foldseek A · Run"] == "one"


def test_missing_axis_and_inclusive_ranges_cover_the_same_rows_as_the_table(database, monkeypatch):
    monkeypatch.setattr(result_explorer, "measurement_columns",
        lambda *args, **kwargs: {"Result · iptm": {0: 0.6, 1: 0.7}, "Result · confidence": {1: 0.0}})
    app, plots, ids = _chart(database, monkeypatch)
    assert list(plots["figure"].data[0].x) == [0.7]
    assert [r["Structure ID"] for r in _export(app)] == ids

    def show(mode):
        next(widget for widget in app.selectbox if widget.label == "Show").select(mode).run()
        assert not app.exception

    show("Missing value")
    assert _button(app, "Check 1 row") and _button(app, "Save as dataset")
    assert [r["Structure ID"] for r in _export(app)] == ids[:1]
    show("Within range")
    low, high, y_low, y_high = [v for v in app.number_input if v.label in ("Minimum", "Maximum")]
    low.set_value(0.7)
    high.set_value(0.7)
    y_low.set_value(0.0)
    y_high.set_value(0.0).run()
    assert [r["Structure ID"] for r in _export(app)] == ids[1:]
    app.number_input(key=y_low.key).set_value(0.1).run()
    assert any("minimum exceeds" in w.value for w in app.warning)
    assert not any(b.label == "Save as dataset" for b in app.button)
    app.toggle(key="data-browser-protein-charts").set_value(False).run()
    assert [r["Structure ID"] for r in _export(app)] == ids


def test_compare_plot_directly_with_independent_sources_and_check_state(database, monkeypatch):
    fields = {"Result · iptm": {0: 0.6, 1: 0.7}, "Result · confidence": {0: 0.1, 1: 0.2},
              "Analysis · BinderScope · Result · score": {0: 0.5},
              **{f"Result · field_{i}": {1: i} for i in range(18)}}
    monkeypatch.setattr(result_explorer, "measurement_columns", lambda *args, **kwargs: fields)
    app, plots, ids = _chart(database, monkeypatch)

    def control(label):
        return next(v for v in app.selectbox if v.label == label)

    assert control("X axis source").value == "Key measurements"
    control("Y axis source").set_value("BinderScope").run()
    assert not app.exception and "1/2" in control("Y axis").options[0]
    assert list(plots["figure"].data[0].y) == [0.5]
    control("Y axis source").set_value("Native results").run()
    plots[plots["key"]] = [0]
    app.run()
    _button(app, "Check 1 row").click().run()
    checked = list(app.session_state["data-browser-page-selection"]["selected"])
    assert len(checked) == 1
    plots[plots["key"]] = [0, 1]
    app.run()
    _button(app, "Compare 2").click().run()
    assert not app.exception
    frame, = app.get("iframe")
    assert [row["id"] for row in _payload(frame.proto.srcdoc)["models"]] == ids
    assert app.session_state["data-browser-page-selection"]["selected"] == checked
