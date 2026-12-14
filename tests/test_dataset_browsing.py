"""Regression checks for the manual dataset browser."""
from mn_molecular_design_studio import datasets, dataset_inventory
from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
from test_database_browser import USER, OTHER, database
from test_database_workspace import _app, _library, _select_rows


def test_summary_cache_refreshes_on_edit_and_checks_access_every_time(database, monkeypatch):
    saved = _library(database)
    reader = ReadOnlyLibrary(database.root)
    cache = {}
    calls = []
    original = dataset_inventory.summarize

    def counted(db, groups, **kwargs):
        if groups:
            calls.append(groups)
        return original(db, groups, **kwargs)

    monkeypatch.setattr(dataset_inventory, "summarize", counted)
    for _ in range(2):
        group, = datasets.catalog(reader, USER, summary_cache=cache)
        assert group["molecule_count"] == 2
    assert len(calls) == 1
    database.remove_from_group(USER, saved["group_id"], saved["molecule_ids"][:1])
    assert datasets.catalog(reader, USER, summary_cache=cache)[0]["molecule_count"] == 1
    assert len(calls) == 2
    assert not datasets.catalog(reader, OTHER, summary_cache=cache)


def test_literal_member_search_and_empty_view_recovery(database, monkeypatch):
    saved = database.import_records(USER, [
        {"name": name, "components": [{"chain": "L", "type": "small_molecule", "smiles": smiles}],
         "metadata": {"compound_id": name}}
        for name, smiles in [("A_1", "CCO"), ("AB1", "CO"), ("5%", "CCC")]], name="Research")
    view = datasets.DatasetView(database, saved["group_id"])
    for query, names in [("a_1", ["A_1"]), ("%", ["5%"]), ("compound_id", []), ("CCO", ["A_1"])]:
        assert [row["name"] for row in view.list_molecules(USER, query=query)["items"]] == names
    app = _app(database, monkeypatch, inputs=True)
    app.text_input(key="datasets-member-query").set_value("does not exist").run()
    assert not app.exception
    assert not any("datasets-members-" in frame.proto.id for frame in app.dataframe)
    app.button(key="datasets-clear-member-search").click().run()
    assert not app.exception and app.text_input(key="datasets-member-query").value == ""


def test_paging_selection_and_removal_do_not_retarget_rows(database, monkeypatch):
    saved = database.import_records(USER, [{"name": str(i), "components": [
        {"chain": "A", "type": "protein", "sequence": "A" * i}]} for i in range(1, 103)],
        name="Page test", origin=datasets.input_origin(USER))
    app = _app(database, monkeypatch, inputs=True)
    app.button(key="datasets-member-next").click().run()
    assert not app.exception and app.button(key="datasets-member-next").disabled
    app.button(key="datasets-select-page").click().run()
    assert len(app.session_state["datasets-page-selection"]["ids"]) == 2
    app.button(key="datasets-clear-selection").click().run()
    assert not app.session_state["datasets-page-selection"]["ids"]
    _select_rows(app, "datasets-members-", [0])
    selected = app.session_state["datasets-page-selection"]["ids"]
    database.remove_from_group(USER, saved["group_id"], selected)
    app.run()
    assert not app.exception and not app.session_state["datasets-page-selection"]["ids"]
    view = datasets.DatasetView(database, saved["group_id"])
    last, = view.list_molecules(USER, offset=100)["items"]
    database.remove_from_group(USER, saved["group_id"], [last["id"]])
    app.run()
    assert not app.exception
    assert len(next(frame for frame in app.dataframe if "datasets-members-" in frame.proto.id).value) == 100
