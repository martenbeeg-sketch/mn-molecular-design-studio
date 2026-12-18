"""Regression checks for the manual dataset browser."""
from mn_molecular_design_studio import datasets, dataset_inventory
from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
from test_database_browser import USER, OTHER, database
from test_database_workspace import _app, _library, _saved_selector, _select_rows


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


def _many(database):
    return database.import_records(USER, [{"name": f"Sample {i:03d}", "components": [
        {"chain": "A", "type": "protein", "sequence": "A" * i}]} for i in range(1, 106)],
        name="Paged sequences", origin=datasets.input_origin(USER))


def test_preview_is_independent_and_checked_members_follow_pages(database, monkeypatch):
    imported = _many(database)
    app = _app(database, monkeypatch, inputs=True)
    table = "datasets-members-"
    preview = next(box for box in app.selectbox if box.label == "Preview member")
    preview.select_index(2).run()
    assert not app.session_state["datasets-page-selection"]["ids"]
    _select_rows(app, table, [1])
    preview = next(box for box in app.selectbox if box.label == "Preview member")
    assert preview.value == 1
    first = app.session_state["datasets-page-selection"]["ids"][0]
    app.button(key="datasets-member-next").click().run()
    assert app.button(key="data-browser-selection-actions").label == "Use selection (1)"
    assert any("1 on other pages" in m.value for m in app.caption)
    _select_rows(app, table, [0])
    first_again, second = app.session_state["datasets-page-selection"]["ids"]
    assert first_again == first and second != first
    app.button(key="datasets-member-prev").click().run()
    assert app.button(key="data-browser-selection-actions").label == "Use selection (2)"
    app.button(key="data-browser-selection-actions").click().run()
    assert not app.exception and not app.error
    names = {m["name"] for m in datasets.DatasetView(database, imported["group_id"]).molecules_by_ids(USER, [first, second])}
    assert any(all(name in line.value for name in names) for line in app.text)


def test_checks_deleted_on_another_page_are_pruned_and_clear_is_global(database, monkeypatch):
    imported = _many(database)
    app = _app(database, monkeypatch, inputs=True)
    _select_rows(app, "datasets-members-", [0, 1])
    first, second = app.session_state["datasets-page-selection"]["ids"]
    app.button(key="datasets-member-next").click().run()
    app.button(key="datasets-select-page").click().run()
    assert len(app.session_state["datasets-page-selection"]["ids"]) == 7
    database.remove_from_group(USER, imported["group_id"], [first])
    app.run()
    assert not app.exception and any("no longer available" in m.value for m in app.warning)
    selected = app.session_state["datasets-page-selection"]["ids"]
    assert first not in selected and second in selected and len(selected) == 6
    app.button(key="datasets-clear-selection").click().run()
    app.button(key="datasets-member-prev").click().run()
    assert not app.session_state["datasets-page-selection"]["ids"]


def test_results_paging_preserves_result_actions(database, monkeypatch):
    imported = _many(database)
    saved = datasets.create_dataset(database, USER, "Saved", molecule_ids=imported["molecule_ids"])
    app = _app(database, monkeypatch, inputs=True, state={"datasets-open-group": saved["id"]})
    _select_rows(app, "saved-selection-table-", [0])
    app.button(key="datasets-member-next").click().run()
    _select_rows(app, "saved-selection-table-", [0])
    app.button(key="data-browser-selection-actions").click().run()
    assert not app.exception and not app.error
    assert any("2 molecules" in line.value for line in app.caption)
    assert app.button(key="data-browser-collect-selection").label == "Save result selection"


def test_checked_model_remains_exact_when_preview_moves_and_returns(database, monkeypatch):
    from test_dataset_selection_integrity import _versions
    from mn_molecular_design_studio import molecule_imports
    group, molecule, versions = _versions(database)
    database.import_records(USER, molecule_imports.parse_sequences(">Other\nGGLL"), group_id=group)
    app = _app(database, monkeypatch, inputs=True)
    table = next(frame.value for frame in app.dataframe if "datasets-members-" in frame.proto.id)
    pos = table["Name"].tolist().index("first")
    _select_rows(app, "datasets-members-", [pos])
    next(s for s in app.selectbox if s.label == "Saved structure").select(versions["Second file"]).run()
    next(s for s in app.selectbox if s.label == "Preview member").select_index(1 - pos).run()
    assert app.session_state["datasets-page-selection"]["entries"][molecule]["structure_id"] == versions["Second file"]
    app.text_input(key="datasets-member-query").set_value("Other").run()
    assert app.session_state["datasets-page-selection"]["entries"][molecule]["structure_id"] == versions["Second file"]
    app.button(key="datasets-show-all-members").click().run()
    next(s for s in app.selectbox if s.label == "Preview member").select_index(pos).run()
    assert next(s for s in app.selectbox if s.label == "Saved structure").value == versions["Second file"]
    app.button(key="data-browser-selection-actions").click().run()
    assert any("Selected structure · Second file" in item.value for item in app.caption)


def test_saved_search_across_collections_and_coordinate_filter(database, monkeypatch):
    from test_dataset_selection_integrity import _versions

    compounds = _library(database)
    group, molecule, versions = _versions(database)
    first = datasets.create_dataset(database, USER, "Saved pair", molecule_ids=compounds["molecule_ids"])
    second = datasets.create_dataset(database, USER, "Versioned input", molecule_ids=[molecule],
        source_groups={molecule: group}, source_structures=[(group, molecule, versions["Second file"])])
    app = _app(database, monkeypatch, inputs=True)
    app.segmented_control(key="datasets-view").set_value("Data from results").run()
    app.text_input(key="saved-selection-query").set_value("CCO").run()
    assert _saved_selector(app).value == first["id"]
    assert app.dataframe[0].value["Name"].tolist() == ["Ethanol"]
    app.button(key="datasets-show-all-members").click().run()
    assert len(app.dataframe[0].value) == 2
    app.selectbox(key="saved-selection-coordinates").select("With coordinates").run()
    assert _saved_selector(app).value == second["id"]
    assert app.dataframe[0].value["Name"].tolist() == ["first"]
    app.text_input(key="saved-selection-query").set_value("CCO").run()
    assert not app.dataframe
    app.button(key="saved-selection-reset").click().run()
    assert len(_saved_selector(app).options) == 2
    assert not app.exception


def test_saved_project_link_editor_and_project_search(database, monkeypatch):
    from mn_molecular_design_studio import workspace
    project = workspace.create_project("Crystal study", owner_id=USER["id"])
    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda user: [project["id"]])
    imported = _library(database)
    saved = datasets.create_dataset(database, USER, "Saved", molecule_ids=imported["molecule_ids"])
    app = _app(database, monkeypatch, inputs=True, projects=[project])
    app.segmented_control(key="datasets-view").set_value("Data from results").run()
    app.button(key="datasets-quick-links").click().run()
    next(m for m in app.multiselect if m.label == "Used by projects").set_value([project["id"]]).run()
    app.button(key="datasets-save-project-links").click().run()
    app.text_input(key="saved-selection-query").set_value("Crystal").run()
    assert not app.exception and not app.error
    assert _saved_selector(app).value == saved["id"]
    assert app.button(key="datasets-quick-links").label == project["name"]
    assert len(app.dataframe[0].value) == 2


def test_dataset_name_search_preserves_checks_in_both_views(database, monkeypatch):
    imported = _library(database)
    datasets.create_dataset(database, USER, "Saved pair", molecule_ids=imported["molecule_ids"])
    app = _app(database, monkeypatch, inputs=True)
    for grid, field, query in [("datasets-members-", "datasets-member-query", "Research"),
                               ("saved-selection-table-", "saved-selection-query", "Saved")]:
        if field == "saved-selection-query":
            app.segmented_control(key="datasets-view").set_value("Data from results").run()
        _select_rows(app, grid, [0])
        original, = app.session_state["datasets-page-selection"]["ids"]
        app.text_input(key=field).set_value(query).run()
        assert len(app.dataframe[0].value) == 2
        assert app.session_state["datasets-page-selection"]["ids"] == [original]
        app.text_input(key=field).set_value("no such sample").run()
        assert not app.exception
        assert not any(b.key == "data-browser-selection-actions" for b in app.button)
        assert any("1 selected outside this view" in c.value for c in app.caption)
        app.text_input(key=field).set_value("").run()
        assert app.session_state["datasets-page-selection"]["ids"] == [original]
        app.button(key="datasets-clear-selection").click().run()
        assert not app.session_state["datasets-page-selection"]["ids"]


def test_collect_across_searches_prunes_removed_members_and_clears_all(database, monkeypatch):
    imported = _library(database)
    app = _app(database, monkeypatch, inputs=True)
    for name in ("CCO", "Methanol"):
        app.text_input(key="datasets-member-query").set_value(name).run()
        app.button(key="datasets-select-page").click().run()
    first, second = app.session_state["datasets-page-selection"]["ids"]
    assert app.button(key="data-browser-selection-actions").label == "Use selection (2)"
    assert any("1 outside this view" in c.value for c in app.caption)
    database.remove_from_group(USER, imported["group_id"], [first])
    app.run()
    assert any("no longer available" in m.value for m in app.warning)
    assert app.session_state["datasets-page-selection"]["ids"] == [second]
    app.button(key="datasets-clear-selection").click().run()
    app.text_input(key="datasets-member-query").set_value("").run()
    assert not app.exception and not app.session_state["datasets-page-selection"]["ids"]


def test_pins_are_local_to_account_and_database_and_never_grant_access(database, tmp_path, monkeypatch):
    import pytest
    from mn_molecular_design_studio import dataset_pins

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    gid = _library(database)["group_id"]
    original = database.group(gid, USER)
    dataset_pins.set_pinned(database, USER, gid, True)
    groups = datasets.catalog(database, USER)
    assert dataset_pins.with_pins(database, USER, groups)[0]["pinned"]
    assert not dataset_pins.with_pins(database, OTHER, groups)[0]["pinned"]
    assert not dataset_pins.with_pins(ReadOnlyLibrary(tmp_path / "another"), USER, groups)[0]["pinned"]
    assert dataset_pins.with_pins(database, USER, []) == []
    with pytest.raises(PermissionError):
        dataset_pins.set_pinned(database, OTHER, gid, True)
    assert database.group(gid, USER) == original
    dataset_pins.set_pinned(database, USER, gid, False)
    assert not dataset_pins.with_pins(database, USER, groups)[0]["pinned"]


def test_pinned_input_survives_reopen_without_changing_project_or_checks(database, tmp_path, monkeypatch):
    from mn_molecular_design_studio import dataset_pins, datasets_ui

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    _library(database, name="A collection")
    gid = _library(database, name="Z collection")["group_id"]
    app = _app(database, monkeypatch, inputs=True)
    app.text_input(key="datasets-member-query").set_value("Z collection").run()
    app.button(key="datasets-select-page").click().run()
    app.button(key="datasets-pin-" + gid).click().run()
    assert not app.exception and app.button(key="data-browser-selection-actions").label == "Use selection (2)"
    groups = dataset_pins.with_pins(database, USER, datasets.catalog(database, USER))
    nodes, choices = datasets_ui.dataset_tree(groups)
    assert len(choices) == 2 and nodes[0]["label"] == "Pinned"
    assert choices[nodes[0]["children"][0]["id"]] == gid
    projects, choices = datasets_ui.dataset_tree(groups, by_project=True)
    assert len(choices) == 2 and [node["label"] for node in projects] == ["Independent libraries"]
    reopened = _app(database, monkeypatch, inputs=True)
    assert reopened.session_state["datasets-selected"] == gid
    assert reopened.button(key="datasets-pin-" + gid).label == "Unpin"
    reopened.button(key="datasets-pin-" + gid).click().run()
    assert reopened.session_state["datasets-selected"] == gid
    assert reopened.button(key="datasets-pin-" + gid).label == "Pin"
    monkeypatch.setenv("MDS_READ_ONLY_PREVIEW", "1")
    reopened.run()
    assert not reopened.exception and not any(b.key and b.key.startswith("datasets-pin-") for b in reopened.button)


def test_pinned_results_stay_selected_and_respect_filters(database, tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    imported = _library(database)
    a, z = [datasets.create_dataset(database, USER, name, molecule_ids=imported["molecule_ids"])
            for name in ("Apple", "Zebra")]
    app = _app(database, monkeypatch, inputs=True)
    app.segmented_control(key="datasets-view").set_value("Data from results").run()
    _saved_selector(app).set_value(z["id"]).run()
    old_widget = _saved_selector(app).key
    app.button(key="datasets-pin-" + z["id"]).click().run()
    assert _saved_selector(app).key != old_widget
    assert not app.exception and _saved_selector(app).value == z["id"]
    assert _saved_selector(app).options == ["★ Zebra", "Apple"]
    app.text_input(key="saved-selection-query").set_value("Apple").run()
    assert _saved_selector(app).value == a["id"]
    assert _saved_selector(app).options == ["Apple"]
    app.text_input(key="saved-selection-query").set_value("").run()
    assert _saved_selector(app).value == a["id"]
    _saved_selector(app).set_value(z["id"]).run()
    app.button(key="datasets-pin-" + z["id"]).click().run()
    assert _saved_selector(app).value == z["id"]
    assert _saved_selector(app).options == ["Apple", "Zebra"]
