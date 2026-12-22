"""User-facing navigation and selection in the Datasets workspace."""

from test_database_browser import USER, database
from test_database_workspace import _app, _library


def _menu(app, label):
    return next(menu for menu in app.get("popover") if menu.proto.popover.label == label)


def test_one_import_menu_and_secondary_settings(database, monkeypatch):
    _library(database)
    app = _app(database, monkeypatch, inputs=True)
    assert not app.exception
    assert app.button(key="datasets-import").label == "Import"
    assert any(item.key == "datasets-reset-widths" for item in _menu(app, "Manage").get("button"))
    assert any(item.key == "datasets-project-references" for item in _menu(app, "Details").get("button"))
    app.button(key="datasets-import").click().run()
    assert app.segmented_control(key="molecular-import-source").options == [
        "Upload files", "Paste data", "From identifier", "From Results"]
    app.button(key="molecular-import-cancel-0").click().run()
    assert not app.exception
    assert len(database.groups(USER)) == 1


def test_results_source_offers_a_direct_route_and_import(database, monkeypatch):
    _library(database)
    app = _app(database, monkeypatch, inputs=True)
    app.segmented_control(key="datasets-view").set_value("Data from results").run()
    app.button(key="datasets-browse-results").click().run()
    assert app.session_state["page"] == "Data Browser"
    assert app.session_state["data-browser-view"] == "Results"
    app.button(key="datasets-import").click().run()
    assert not app.exception
    assert app.segmented_control(key="datasets-view").value == "Imported data"
    assert app.segmented_control(key="molecular-import-source").value == "From Results"


def _table(app):
    assert not app.exception
    return next(frame.value for frame in app.dataframe if "datasets-members-" in frame.proto.id)


def test_one_search_finds_folders_and_matching_members_across_the_library(database, monkeypatch):
    from mn_molecular_design_studio import datasets, molecule_imports
    from test_database_browser import OTHER
    from test_molecular_database_policy import _pdb_acd

    compounds = _library(database)
    _library(database, user=OTHER, name="Restricted collection")
    record, = molecule_imports.parse_structure(_pdb_acd().encode(), "source.pdb")
    record["files"][0]["pdb_id"] = "1ABC"
    database.import_records(USER, [record], name="Example structures", origin=datasets.input_origin(USER))
    sequences = database.import_records(USER, molecule_imports.parse_sequences(">First\nALDF\n>Second\nVGLY"),
                                        name="Protein collection", origin=datasets.input_origin(USER))
    app = _app(database, monkeypatch, inputs=True)
    assert app.selectbox(key="datasets-folder-order").value == "Input type"
    assert len([item for item in app.text_input if item.key.startswith("datasets-")]) == 1
    app.button(key="datasets-select-page").click().run()
    for query, expected in [("1abc", ["source"]), ("vGlY", ["Second"]), ("CCO", ["Ethanol"]),
                            ("Research compounds", ["Ethanol", "Methanol"])]:
        app.text_input(key="datasets-member-query").set_value(query).run()
        assert sorted(_table(app)["Name"]) == expected
        assert not app.session_state["datasets-page-selection"]["ids"]
    assert app.session_state["datasets-selected"] == compounds["group_id"]
    app.selectbox(key="datasets-folder-order").select("PDB ID").run()
    app.text_input(key="datasets-member-query").set_value("ALDF").run()
    assert _table(app)["Name"].tolist() == ["First"]
    assert app.session_state["datasets-selected"] == sequences["group_id"]
    app.text_input(key="datasets-member-query").set_value("Restricted collection").run()
    assert app.button(key="datasets-clear-member-search")
    assert app.session_state["datasets-selected"] == ""


def test_filters_keep_the_search_and_respect_literal_compound_ids(database, monkeypatch):
    from mn_molecular_design_studio import molecule_imports

    database.import_records(USER, molecule_imports.parse_sequences(">Sample_1\nACD"), name="Sequence library")
    database.import_records(USER, [
        {"name": name, "metadata": {"compound_id": code},
         "components": [{"chain": "L", "type": "small_molecule", "smiles": smiles}]}
        for name, code, smiles in [("One", "Sample_1", "C"), ("Two", "SampleX1", "CC")]], name="Compound library")
    app = _app(database, monkeypatch, inputs=True)
    app.text_input(key="datasets-member-query").set_value("Sample_1").run()
    app.selectbox(key="datasets-molecule-type").select("Small molecules").run()
    assert _table(app)["Name"].tolist() == ["One"]
    app.selectbox(key="datasets-molecule-type").select("Single proteins").run()
    assert _table(app)["Name"].tolist() == ["Sample_1"]
    app.button(key="datasets-reset-filters").click().run()
    assert app.text_input(key="datasets-member-query").value == "Sample_1"
    assert next(box for box in app.selectbox if box.label == "Molecule type").value == "All molecules"


def test_selection_controls_follow_the_current_rows_and_compatible_formats(database, monkeypatch):
    from test_database_workspace import _select_rows

    _library(database)
    app = _app(database, monkeypatch, inputs=True)
    assert not any(b.key in {"datasets-clear-selection", "data-browser-selection-actions"} for b in app.button)
    _select_rows(app, "datasets-members-", [0])
    assert app.button(key="data-browser-selection-actions").label == "Use selection (1)"
    app.button(key="datasets-select-page").click().run()
    assert app.button(key="data-browser-selection-actions").label == "Use selection (2)"
    app.button(key="datasets-clear-selection").click().run()
    assert not any(b.key == "data-browser-selection-actions" for b in app.button)
    app.button(key="datasets-select-page").click().run()
    app.button(key="data-browser-selection-actions").click().run()
    assert not app.exception
    assert app.selectbox(key="data-browser-molecule-export-format").options == ["CSV", "SMILES", "SDF"]
    assert any("Ethanol" in item.value and "Methanol" in item.value for item in app.text)


def test_structure_exports_use_only_the_chosen_versions(database, monkeypatch):
    import io
    import zipfile
    import pytest
    from mn_molecular_design_studio import datasets
    from mn_molecular_design_studio.molecule_exports import export_molecules
    from test_dataset_selection_integrity import _versions
    from test_molecular_database_policy import _pdb_acd

    group, molecule, versions = _versions(database)
    view = datasets.DatasetView(database, group)
    app = _app(database, monkeypatch, inputs=True)
    app.button(key="datasets-select-page").click().run()
    app.button(key="data-browser-selection-actions").click().run()
    assert app.selectbox(key="data-browser-molecule-export-format").options == ["CSV", "FASTA", "Structures ZIP"]
    expected = {_pdb_acd().encode() + b"\n"}
    for chosen in ([versions["Second file"]], list(versions.values())):
        content, _, _ = export_molecules(view, USER, [molecule], "Structures ZIP", structure_ids=chosen)
        with zipfile.ZipFile(io.BytesIO(content)) as archive:
            assert {archive.read(name) for name in archive.namelist()} == expected
        expected.add(_pdb_acd().encode())
    with pytest.raises(ValueError, match="unavailable"):
        export_molecules(view, USER, [molecule], "Structures ZIP", structure_ids=["missing"])


def _view(app):
    return next(box for box in app.selectbox if box.label == "View")


def test_workspace_uses_the_studio_view_without_losing_the_selection(database, monkeypatch, tmp_path):
    from mn_molecular_design_studio import tool_levels as levels
    from mn_molecular_design_studio.cluster import tool_presets

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    imported = _library(database)
    app = _app(database, monkeypatch, inputs=True)
    assert _view(app).options == ["Compact", "Full"]
    assert _view(app).value == levels.BASIC
    assert "Sequence / SMILES" not in _table(app)
    assert any(box.key == "datasets-folder-order" for box in _menu(app, "Filters").get("selectbox"))
    assert app.image and app.code
    assert any(label.value == "2 compounds on this page" for label in app.caption)
    assert any(label.value == "SMILES" for label in app.caption)
    assert not any(item.label == "Components & sequences" for item in app.expander)
    app.button(key="datasets-select-page").click().run()
    _view(app).set_value(levels.ADVANCED).run()
    assert set(_table(app)["Sequence / SMILES"]) == {"CCO", "CO"}
    grid = next(frame for frame in app.dataframe if "datasets-members-" in frame.proto.id)
    assert list(grid.proto.column_order) == ["Name", "Sequence / SMILES"]
    assert any(item.label == "Components & sequences" for item in app.expander)
    assert app.session_state["studio-current-level"] == levels.ADVANCED
    assert set(app.session_state["datasets-page-selection"]["ids"]) == set(imported["molecule_ids"])
    assert not any(box.key == "datasets-folder-order" for box in _menu(app, "Filters").get("selectbox"))
    doc = tool_presets.initial()
    preference = levels.preference_key(USER, doc["default"], tool_presets.assignment_for(doc, USER))
    assert levels.load_level(preference, levels.BASIC) == levels.ADVANCED
    assert _view(_app(database, monkeypatch, inputs=True)).value == levels.ADVANCED


def test_saved_selections_share_member_previews_and_actions(database, monkeypatch):
    from mn_molecular_design_studio import datasets

    imported = _library(database)
    datasets.create_dataset(database, USER, "Saved pair", molecule_ids=imported["molecule_ids"])
    app = _app(database, monkeypatch, inputs=True)
    app.segmented_control(key="datasets-view").set_value("Data from results").run()
    assert app.image and any(code.value in {"CCO", "CO"} for code in app.code)
    app.button(key="datasets-select-page").click().run()
    assert app.button(key="data-browser-selection-actions").label == "Use selection (2)"
    app.text_input(key="saved-selection-query").set_value("CCO").run()
    assert not app.exception
    assert len(app.session_state["datasets-page-selection"]["ids"]) == 2
    assert app.button(key="data-browser-selection-actions").label == "Use selection (2)"
    assert any("1 outside this view" in c.value for c in app.caption)
    app.button(key="datasets-clear-selection").click().run()
    app.button(key="datasets-show-all-members").click().run()
    assert not app.session_state["datasets-page-selection"]["ids"]


def test_structure_filter_uses_member_coordinates_and_show_full_clears_search(database, monkeypatch):
    from mn_molecular_design_studio import datasets, molecule_imports
    from test_molecular_database_policy import _pdb_acd

    first, = molecule_imports.parse_structure(_pdb_acd().encode(), "known.pdb")
    sequence, = molecule_imports.parse_sequences(">Sequence only\nVGLY")
    saved = database.import_records(USER, [first, sequence], name="Mixed set", origin=datasets.input_origin(USER))
    app = _app(database, monkeypatch, inputs=True)
    app.selectbox(key="datasets-coordinates").select("Without coordinates").run()
    assert _table(app)["Name"].tolist() == [sequence["name"]]
    assert any("Showing 1 of 2" in c.value for c in app.caption)
    app.text_input(key="datasets-member-query").set_value("known").run()
    assert not app.session_state["datasets-selected"]
    app.selectbox(key="datasets-coordinates").select("With coordinates").run()
    assert _table(app)["Name"].tolist() == ["known"]
    app.button(key="datasets-show-all-members").click().run()
    assert app.session_state["datasets-selected"] == saved["group_id"]
    assert app.text_input(key="datasets-member-query").value == ""
    control = next(box for box in app.selectbox if box.label == "Structure files")
    assert control.key != "datasets-coordinates" and control.value == "Any"
    assert len(_table(app)) == 2
    app.button(key="datasets-select-page").click().run()
    assert len(app.session_state["datasets-page-selection"]["ids"]) == 2
    next(box for box in app.selectbox if box.label == "Structure files").select("Without coordinates").run()
    assert _table(app)["Name"].tolist() == [sequence["name"]]
    assert len(app.session_state["datasets-page-selection"]["ids"]) == 2
    app.button(key="datasets-clear-filters").click().run()
    assert len(_table(app)) == 2
    assert len(app.session_state["datasets-page-selection"]["ids"]) == 2


def test_project_search_and_unlinked_filter_do_not_preselect_a_fake_project(database, monkeypatch):
    from mn_molecular_design_studio import datasets, workspace

    project = workspace.create_project("Project Indigo", owner_id=USER["id"])
    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda user: [project["id"]])
    independent = _library(database)
    linked = datasets.create_dataset(database, USER, "Targets", molecule_ids=independent["molecule_ids"],
                                     project_ids=[project["id"]], from_results=False)
    app = _app(database, monkeypatch, inputs=True, projects=[project])
    app.text_input(key="datasets-member-query").set_value("indigo").run()
    assert app.session_state["datasets-selected"] == linked["id"] and len(_table(app)) == 2
    app.text_input(key="datasets-member-query").set_value("").run()
    from mn_molecular_design_studio.datasets_ui import _UNLINKED
    assert "No project reference" in app.selectbox(key="datasets-project").options
    app.selectbox(key="datasets-project").set_value(_UNLINKED).run()
    assert app.session_state["datasets-selected"] == independent["group_id"]
    app.button(key="datasets-new").click().run()
    assert not app.exception and not app.session_state["data-browser-management"]["project_id"]


def test_folder_sort_and_identical_project_names():
    from mn_molecular_design_studio.datasets_ui import _sort_datasets, _project_names

    first = {"name": "First", "updated_at": "2026-01-03", "molecule_count": 2}
    second = {"name": "Second", "updated_at": "2026-01-04", "molecule_count": 1}
    assert _sort_datasets([first, second], "Recently updated") == [second, first]
    assert _sort_datasets([second, first], "Most members") == [first, second]
    names = _project_names([{"id": "p1", "name": "A"}, {"id": "p2", "name": "A"}])
    assert names["p1"] != names["p2"]


def test_organise_current_dataset_and_find_it_by_tag_or_previous_name(database, monkeypatch):
    first = _library(database, name="First")
    second = _library(database, name="Second")
    app = _app(database, monkeypatch, inputs=True, state={"datasets-open-group": second["group_id"]})
    app.button(key="data-browser-manage-collections").click().run()
    assert app.selectbox(key="data-browser-manage-group").value == second["group_id"]
    assert not any(b.key == "data-browser-manage-remove" for b in app.button)
    assert not any(b.key == "data-browser-manage-history" for b in app.checkbox)
    app.button(key="datasets-manage-name").click().run()
    assert not app.exception
    next(field for field in app.text_input if field.label == "Name").set_value("Renamed")
    next(field for field in app.text_input if field.label == "Tags").set_value("reviewed")
    next(button for button in app.button if button.label == "Save changes").click().run()
    assert not app.exception and not app.error
    assert database.group(first["group_id"], USER)["name"] == "First"
    assert database.group(second["group_id"], USER)["name"] == "Renamed"
    for query in ["reviewed", "Second"]:
        app.text_input(key="datasets-member-query").set_value(query).run()
        assert app.session_state["datasets-selected"] == second["group_id"]
        assert len(_table(app)) == 2


def test_manager_and_inline_project_controls_target_same_dataset(database, monkeypatch):
    from mn_molecular_design_studio import datasets, workspace

    saved = _library(database)
    project = workspace.create_project("Shared study", owner_id=USER["id"])
    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda user: [project["id"]])
    app = _app(database, monkeypatch, inputs=True, projects=[project])
    app.button(key="data-browser-manage-collections").click().run()
    app.button(key="datasets-manage-links").click().run()
    assert not app.exception
    assert app.button(key="datasets-save-project-links").disabled
    next(m for m in app.multiselect if m.label == "Used by projects").set_value([project["id"]]).run()
    app.button(key="datasets-save-project-links").click().run()
    assert not app.exception and not app.error
    assert app.button(key="datasets-quick-links").label == "Shared study"
    app.button(key="datasets-quick-links").click().run()
    next(m for m in app.multiselect if m.label == "Used by projects").set_value([]).run()
    assert any("Unlink on save" in c.value for c in app.caption)
    app.button(key="datasets-cancel-project-links").click().run()
    assert datasets.project_references(database.group(saved["group_id"], USER)) == [project["id"]]


def test_organise_read_only_disables_changes_and_hides_removal(database, monkeypatch):
    _library(database)
    monkeypatch.setenv("MDS_READ_ONLY_PREVIEW", "1")
    app = _app(database, monkeypatch, inputs=True)
    app.button(key="data-browser-manage-collections").click().run()
    assert not app.exception
    assert app.button(key="datasets-manage-name").disabled
    assert app.button(key="datasets-manage-links").disabled
    assert app.button(key="data-browser-manage-column").disabled
    assert not any(item.label == "Remove members" for item in app.expander)


def test_width_controls_default_to_visible_panes_and_reset_after_reopening(database, monkeypatch):
    _library(database)
    app = _app(database, monkeypatch, inputs=True)
    slider = next(s for s in app.slider if s.label == "Browse datasets")
    assert list(slider.proto.default) == [23]
    slider.set_value(30).run()
    app.text_input(key="datasets-member-query").set_value("ethanol").run()
    assert app.session_state["datasets-column-widths"]["datasets-folders-width"] == 30
    app.button(key="datasets-reset-widths").click().run()
    assert next(s for s in app.slider if s.label == "Browse datasets").value == 23
    assert not app.exception


def test_project_navigation_clears_old_filters_and_scopes_both_dataset_sources(database, monkeypatch):
    from mn_molecular_design_studio import datasets, navigation, workspace

    project = workspace.create_project("Indigo", owner_id=USER["id"])
    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda user: [project["id"]])
    independent = _library(database)
    linked = datasets.create_dataset(database, USER, "Targets", molecule_ids=independent["molecule_ids"],
                                     project_ids=[project["id"]], from_results=False)
    app = _app(database, monkeypatch, inputs=True, projects=[project])
    app.selectbox(key="datasets-molecule-type").set_value("Single proteins").run()
    app.session_state["saved-selection-query"] = "unrelated"
    route = {}
    navigation.open_project_datasets(route, project["id"])
    for key, value in route.items():
        app.session_state[key] = value
    app.run()
    assert not app.exception
    assert app.session_state["datasets-selected"] == linked["id"]
    assert app.session_state["datasets-molecule-type"] == "All molecules"
    assert app.session_state["datasets-project"] == app.session_state["saved-selection-project"] == project["id"]
    assert app.session_state["saved-selection-query"] == ""
    app.text_input(key="datasets-member-query").set_value("ethanol").run()
    assert app.session_state["datasets-member-query"] == "ethanol"
