"""Keep ProteinScope display titles, focused models and cross-page checks consistent."""
from copy import deepcopy

from mn_molecular_design_studio.browser_selection import reconcile, set_page_checks
from mn_molecular_design_studio.protein_scope import distinguish_rows, row_title
from test_data_browser_home import _app
from test_data_browser_proteins import _cofold
from test_protein_filters import _models
import test_database_browser

database = test_database_browser.database


def test_repeated_names_use_method_and_candidate_before_falling_back_to_row_id():
    entries = [{"label": "Same", "id": f"entry-{i}", "structure_id": "s" + str(i),
                "result": {"model": 0, "replicate": 0, "tool": method, "candidate": candidate}}
               for i, (method, candidate) in enumerate((
                   ("a", "sample-1"), ("a", "sample-2"), ("b", "shared"), ("b", "shared")))]
    original = deepcopy(entries)
    distinguish_rows(entries)
    assert len(set(map(row_title, entries))) == len(entries)
    assert row_title(entries[0]) == "Model 0 · Rep 0 · a · sample-1 · Same"
    assert [row["result"] for row in entries] == [row["result"] for row in original]
    assert all(row["label"] == "Same" for row in entries)
    grouped = [{**row, "structure_id": ""} for row in original]
    distinguish_rows(grouped)
    assert len(set(map(row_title, grouped))) == len(entries)
    assert all("Model" not in row_title(row) for row in grouped)


def test_checks_across_unseen_pages_survive_and_stale_rows_are_still_removed():
    rows = [{"id": str(i), "structure_id": f"s{i}", "result": {"evaluation_id": str(i)}} for i in range(64)]
    state, _ = reconcile(None, "models", rows[:50], rows)
    set_page_checks(state, rows, [row["id"] for row in rows])
    state, removed = reconcile(state, "models", rows[50:], rows)
    assert not removed and len(state["selected"]) == 64
    rows[-1]["result"]["evaluation_id"] = "changed"
    state, removed = reconcile(state, "models", rows[:50], rows)
    assert removed == 1 and "63" not in state["selected"]


def test_switch_grouping_returns_to_the_same_model_and_evaluation(database, monkeypatch):
    _cofold(database)
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()

    def switch(mode):
        control = next(w for w in app.get("button_group") if w.key == "data-browser-listing")
        control.set_value(mode).run()
        assert not app.exception

    def displayed():
        return app.session_state["data-browser-page-table"][1]

    def model():
        return next(e for e in app.selectbox if e.label == "Saved structure")

    _, models = _models(database)
    sid = next(e["structure_id"] for e in models if e["structure_id"] != model().value)
    model().set_value(sid).run()
    row, = displayed()
    assert sid == row["Structure ID"]
    app.toggle(key="data-browser-protein-charts").set_value(True).run()
    switch("All saved structures")
    assert len(displayed()) == 2
    assert app.session_state["data-browser-page-selection"]["preview_model"][1][1] == sid
    table = next(df.value for df in app.dataframe if "Inspect" in df.value)
    assert table["Name"].nunique() == 2
    app.button(key="data-browser-select-page").click().run()
    switch("Saved results")
    assert model().value == sid
    assert not app.session_state["data-browser-page-selection"]["selected"]
    assert displayed()[0]["Evaluation ID"] == row["Evaluation ID"]
    _, columns = app.session_state["data-browser-measurements"]
    assert columns["Result · confidence"] == {0: row["Result · confidence"]}
    app.button(key="data-browser-back").click().run()
    assert not app.exception and len(app.session_state["data-browser-page-selection"]["selected"]) == 2
