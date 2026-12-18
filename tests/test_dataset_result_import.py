"""Saved outputs can be inspected and reused without changing their evidence."""
from mn_molecular_design_studio import datasets
from dataset_wizard import destination, source
from test_database_browser import USER, database
from test_database_design_evaluations import design
from test_database_outcomes import _pass_design
from test_database_workspace import _app, _library, _saved_selector, _select_rows


def _picker(app):
    return next(field for field in app.selectbox if field.label == "Run or pipeline")


def _inspect(database, monkeypatch, design):
    _pass_design(database, design)
    app = _app(database, monkeypatch, inputs=True)
    source(app, "From Results")
    assert not app.error, [item.value for item in app.error]
    assert len(_picker(app).options) == 1
    app.button(key="molecular-import-inspect").click().run()
    assert not app.exception and not app.error
    assert app.button(key="molecular-import-review").disabled
    table = next(frame.value for frame in app.dataframe if "molecular-import-result-table-" in frame.proto.id)
    assert table["Name"][0] == design["record"]["name"]
    assert "Run" not in table.columns
    _select_rows(app, "molecular-import-result-table-", [0])
    assert not app.error, [item.value for item in app.error]
    app.button(key="molecular-import-review").click().run()
    assert not app.exception
    return app


def test_results_import_exact_structure_and_back(database, monkeypatch, design):
    app = _inspect(database, monkeypatch, design)
    selected = app.session_state["molecular-import-result-ids"]
    assert selected[0][-1] == design["structure"]
    app.button(key="molecular-import-back").click().run()
    assert app.session_state["molecular-import-result-ids"] == selected
    app.button(key="molecular-import-review").click().run()
    destination(app)
    assert app.button(key="molecular-import-commit").disabled
    assert not datasets.catalog(database, USER, source="results")
    app.text_input(key="molecular-import-result-name").set_value("My results").run()
    app.button(key="molecular-import-commit").click().run()
    assert not app.error and not app.exception
    assert app.segmented_control(key="datasets-view").value == "Data from results"
    saved, = datasets.catalog(database, USER, source="results")
    assert saved["name"] == "My results"
    assert app.dataframe[0].value["Origin"].tolist() == ["Design"]
    view = datasets.DatasetView(database, saved["id"], saved_results=True)
    member, = view.list_molecules(USER)["items"]
    file, = member["structures"]
    assert file["context"]["source_structure_id"] == design["structure"]
    assert "source_run_id" not in file["context"]
    with database.connection() as connection:
        assert not connection.execute("SELECT 1 FROM molecule_observations WHERE group_id=?", (saved["id"],)).fetchone()


def test_imported_inputs_are_not_run_outputs(database, monkeypatch):
    _library(database)
    app = _app(database, monkeypatch, inputs=True)
    source(app, "From Results")
    assert any("No saved run outputs" in item.value for item in app.info)
    app.button(key="molecular-import-results").click().run()
    assert app.session_state["page"] == "Data Browser"
    assert app.session_state["data-browser-view"] == "Results"
    assert "molecular-import-open" not in app.session_state


def test_results_source_rechecked_before_save(database, monkeypatch, design):
    app = _inspect(database, monkeypatch, design)
    destination(app)
    app.text_input(key="molecular-import-result-name").set_value("Changed selection").run()
    _pass_design(database, design, status="failed")
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception
    assert app.error and "no longer available" in app.error[0].value
    assert not datasets.catalog(database, USER, source="results")
    app.button(key="molecular-import-back").click().run()
    assert not app.exception


def _second_member(database, design, **kwargs):
    from test_database_browser import _import, _record
    return _import(database, name="Final design", records=[_record("ACF", name="Second entry",
        components=[{"type": "protein", "chain": "B", "sequence": "ACF", "role": "binder"}],
        metadata={"design_target_molecule_id": design["target_id"], "validation_acceptance": {"status": "passed"}})],
        **kwargs)


def test_several_members_with_and_without_coordinates(database, monkeypatch, design):
    second = _second_member(database, design)
    app = _inspect(database, monkeypatch, design)
    app.button(key="molecular-import-back").click().run()
    _select_rows(app, "molecular-import-result-table-", [0, 1])
    app.button(key="molecular-import-review").click().run()
    assert any("2 molecules · 1 structure · 1 without coordinates" in item.value for item in app.markdown)
    destination(app)
    app.text_input(key="molecular-import-result-name").set_value("Combined results").run()
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    saved, = datasets.catalog(database, USER, source="results")
    items = datasets.DatasetView(database, saved["id"], saved_results=True).list_molecules(USER)["items"]
    assert {row["id"]: len(row["structures"]) for row in items} == {
        design["molecule_id"]: 1, second["molecule_ids"][0]: 0}


def test_other_users_results_and_unreviewed_outputs_are_excluded(database, monkeypatch, design):
    from test_database_browser import OTHER

    _second_member(database, design, user=OTHER, run_id="private")
    app = _app(database, monkeypatch, inputs=True)
    source(app, "From Results")
    assert not app.exception and not app.error
    assert any("No saved run outputs" in item.value for item in app.info)


def test_same_named_runs_keep_members_and_selections_separate(database, monkeypatch, design):
    _pass_design(database, design)
    _second_member(database, design, run_id="run-2")
    app = _app(database, monkeypatch, inputs=True)
    source(app, "From Results")
    picker = _picker(app)
    assert len(picker.options) == len(set(picker.options)) == 2
    first = picker.value
    app.button(key="molecular-import-inspect").click().run()
    _select_rows(app, "molecular-import-result-table-", [0])
    rows = app.session_state["molecular-import-result-ids"]
    assert len(rows) == 1
    app.button(key="molecular-import-back").click().run()
    picker = _picker(app)
    assert picker.value == first
    picker.select_index(1).run()
    assert _picker(app).value != first
    app.button(key="molecular-import-inspect").click().run()
    assert app.button(key="molecular-import-review").disabled
    _select_rows(app, "molecular-import-result-table-", [0])
    assert app.session_state["molecular-import-result-ids"][0][3] != rows[0][3]


def test_find_run_by_id_and_tool_and_clear_no_matches(database, monkeypatch, design):
    _pass_design(database, design)
    other = _second_member(database, design, run_id="second-output", origin={"tool": "Other tool"})
    app = _app(database, monkeypatch, inputs=True)
    source(app, "From Results")
    search = "molecular-import-result-search"
    app.text_input(key=search).set_value("Other second-output").run()
    assert not app.exception
    assert len(_picker(app).options) == 1
    assert any("1 molecule · 0 structures" in item.value for item in app.markdown)
    app.button(key="molecular-import-inspect").click().run()
    _select_rows(app, "molecular-import-result-table-", [0])
    assert app.session_state["molecular-import-result-ids"][0][3] == other["molecule_ids"][0]
    app.button(key="molecular-import-back").click().run()
    assert app.text_input(key=search).value == "Other second-output"
    app.text_input(key=search).set_value("missing").run()
    assert app.button(key="molecular-import-inspect").disabled
    app.text_input(key=search).set_value("").run()
    assert len(_picker(app).options) == 2


def test_empty_picker_opens_job_history_without_a_draft(database, monkeypatch):
    _library(database)
    app = _app(database, monkeypatch, inputs=True)
    source(app, "From Results")
    app.button(key="molecular-import-jobs").click().run()
    assert not app.exception and app.session_state["page"] == "My runs"
    assert "molecular-import-open" not in app.session_state


def _open_outputs(database, monkeypatch, design):
    _pass_design(database, design)
    _second_member(database, design)
    app = _app(database, monkeypatch, inputs=True)
    source(app, "From Results")
    app.button(key="molecular-import-inspect").click().run()
    assert not app.exception and not app.error
    return app


def test_preview_is_independent_and_filtering_preserves_exact_checks(database, monkeypatch, design):
    app = _open_outputs(database, monkeypatch, design)
    key = "molecular-import-result-"
    preview = next(field for field in app.selectbox if field.label == "Preview")
    preview.select_index(1).run()
    assert app.button(key="molecular-import-review").disabled
    app.button(key=key+"add").click().run()
    selected, = app.session_state[key+"ids"]
    assert not selected[-1]
    app.selectbox(key=key+"filter").select("With coordinates").run()
    assert any("1 outside this page" in m.value for m in app.markdown)
    app.button(key=key+"all").click().run()
    selected, other = app.session_state[key+"ids"]
    assert other[-1] == design["structure"]
    app.selectbox(key=key+"filter").select("Selected only").run()
    _select_rows(app, key+"table-", [0])
    assert app.session_state[key+"ids"] == [other]
    app.text_input(key=key+"query").set_value("unmatched").run()
    assert not app.button(key="molecular-import-review").disabled
    app.button(key="molecular-import-review").click().run()
    assert any("1 molecule · 1 structure" in m.value for m in app.markdown)
    app.button(key="molecular-import-back").click().run()
    app.button(key=key+"clear").click().run()
    assert app.button(key="molecular-import-review").disabled


def test_checking_across_pages_and_removing_a_preview(database, monkeypatch, design):
    from mn_molecular_design_studio import dataset_result_import_ui
    monkeypatch.setattr(dataset_result_import_ui, "_PAGE_SIZE", 1)
    app = _open_outputs(database, monkeypatch, design)
    key = "molecular-import-result-"
    app.button(key=key+"select-page").click().run()
    app.selectbox(key=key+"page").select_index(1).run()
    _select_rows(app, key+"table-", [0])
    first, second = app.session_state[key+"ids"]
    assert first[-1] == design["structure"] and not second[-1]
    app.button(key=key+"remove").click().run()
    assert app.session_state[key+"ids"] == [first]
    app.text_input(key=key+"query").set_value("Second").run()
    app.button(key=key+"all").click().run()
    assert app.session_state[key+"ids"] == [first, second]
    app.text_input(key=key+"query").set_value("").run()
    assert app.selectbox(key=key+"page").value == 0
    app.button(key=key+"clear").click().run()
    app.button(key=key+"all").click().run()
    assert app.session_state[key+"ids"] == [first, second]
    assert not app.exception


def test_review_can_keep_molecules_without_reading_or_copying_files(database, monkeypatch, design):
    app = _inspect(database, monkeypatch, design)
    app.checkbox(key="molecular-import-result-include").uncheck().run()
    table = next(f.value for f in app.dataframe if "Models to save" in f.value.columns)
    assert table["Models to save"].tolist() == ["No coordinates"]
    destination(app)
    app.button(key="molecular-import-back").click().run()
    assert not app.checkbox(key="molecular-import-result-include").value
    destination(app)
    app.text_input(key="molecular-import-result-name").set_value("Identities only").run()
    def no_reads(*args, **kwargs):
        raise AssertionError("Saving identities should not fetch structures")
    monkeypatch.setattr(type(database), "_read_authorized_structure", no_reads)
    app.button(key="molecular-import-commit").click().run()
    assert not app.error and not app.exception
    saved, = datasets.catalog(database, USER, source="results")
    record, = datasets.DatasetView(database, saved["id"], saved_results=True).list_molecules(USER)["items"]
    assert record["id"] == design["molecule_id"] and not record["structures"]


def test_changed_structure_requires_another_review(database, monkeypatch, design):
    app = _inspect(database, monkeypatch, design)
    destination(app)
    app.text_input(key="molecular-import-result-name").set_value("Checked models").run()
    with database.connection() as connection:
        connection.execute("UPDATE molecule_structures SET label='Replacement' WHERE id=?", (design["structure"],))
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and "changed since review" in app.error[0].value
    assert not datasets.catalog(database, USER, source="results")
    app.button(key="molecular-import-back").click().run()
    destination(app)
    assert app.text_input(key="molecular-import-result-name").value == "Checked models"
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error


def test_review_groups_multiple_models_and_never_infers_unselected_files():
    from mn_molecular_design_studio.dataset_result_import_ui import _members
    def output(label, model):
        return {"result": {"molecule_id": "m", "name": label, "tool": "test", "model": model},
                "outcome": {"outcome_kind": "Design"}, "structure_id": "s" + model}
    outputs = [output("First", "1"), output("Alternate", "2"), output("Duplicate", "2")]
    row, = _members(outputs, [("group", "m", "s1"), ("group", "m", "s2")])
    assert row == {"Molecule": "First", "Structures": 2, "Models to save": "Model 1, Model 2", "Source tool": "test"}
    assert _members(outputs, [("group", "m", "s2")])[0]["Models to save"] == "Model 2"


def _open_origin(app, saved):
    app.session_state["saved-selection-sources-" + saved["id"]] = True
    app.run()
    assert not app.exception


def test_suggested_name_duplicate_warning_and_source_link(database, monkeypatch, design):
    app = _inspect(database, monkeypatch, design)
    destination(app)
    app.button(key="molecular-import-result-suggest").click().run()
    name = app.text_input(key="molecular-import-result-name").value
    assert name.endswith(" · Selected outputs")
    assert not app.button(key="molecular-import-commit").disabled
    duplicate = datasets.create_dataset(database, USER, name, molecule_ids=[design["molecule_id"]])
    app.run()
    assert any("separate dataset" in m.value for m in app.warning)
    app.button(key="molecular-import-commit").click().run()
    assert not app.error and not app.exception
    saved, = [g for g in datasets.catalog(database, USER, source="results") if g["id"] != duplicate["id"]]
    assert _saved_selector(app).value == saved["id"]
    key, = datasets.registration(saved)["result_sources"]
    assert len(key) == 64 and "run-1" not in key
    _open_origin(app, saved)
    assert any("run-1" in m.value for m in app.text)
    app.button(key="saved-selection-open-source").click().run()
    assert app.session_state["page"] == "Data Browser"
    assert app.session_state["molecular-preselect-group"] == design["source_group_id"]


def test_origin_is_resolved_again_and_cancel_returns_to_saved_selection(database, monkeypatch, design):
    app = _inspect(database, monkeypatch, design)
    app.checkbox(key="molecular-import-result-include").uncheck().run()
    destination(app)
    app.text_input(key="molecular-import-result-name").set_value("Source check").run()
    app.button(key="molecular-import-commit").click().run()
    saved, = datasets.catalog(database, USER, source="results")
    app.button(key="datasets-import").click().run()
    assert app.segmented_control(key="molecular-import-source").value == "From Results"
    app.button(key="molecular-import-cancel-0").click().run()
    assert app.segmented_control(key="datasets-view").value == "Data from results"
    _pass_design(database, design, status="failed")
    _open_origin(app, saved)
    assert any("no longer available" in m.value for m in app.caption)
    assert not any(b.key == "saved-selection-open-source" for b in app.button)
    assert not any("run-1" in m.value for m in app.text)
