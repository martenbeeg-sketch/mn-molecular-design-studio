"""SMILES import from the Datasets dialog, including correction and audit."""
import pytest

from dataset_wizard import paste
from mn_molecular_design_studio import molecule_imports as imports, smiles_lines
from mn_molecular_design_studio.compound_import_history import apply_reviews
import test_database_browser
from test_database_browser import USER
from test_database_workspace import _app

database = test_database_browser.database


@pytest.mark.parametrize("separator", [" ", ",", "\t", ";"])
def test_name_first_smi_layout_and_corrections_keep_file_lines(separator):
    text = "# Comment\nname,SMILES\n\n001,CCO\nsecond sample,C(\n".replace(",", separator)
    sep, header, label_first, pairs = smiles_lines.layout_hint(text)
    assert header and label_first and pairs
    layout = dict(separator=sep, header=header, label_first=label_first)
    report = imports.analyze_smiles_text(text, layout=layout)
    assert [(r["source_line"], r["name"], r["raw_smiles"]) for r in report["rows"]] == [
        (4, "001", "CCO"), (5, "second sample", "C(")]
    revised = apply_reviews(text.encode(), report, {}, manual={5: "OCC"}, pasted=True)
    assert revised["rows"][1]["duplicate_of_row"] == 4
    assert revised["mapping"]["line_layout"] == layout


def test_smi_empty_fields_and_quoted_labels_are_not_shifted():
    text = 'CCO,"one, two"\n,blank\nCO,\n'
    report = imports.analyze_smiles_text(text, layout={"separator": ","})
    assert report["rows"][0]["name"] == "one, two"
    assert report["rows"][1]["status"] == "empty" and report["rows"][1]["name"] == "blank"
    assert report["rows"][2]["canonical_smiles"] == "CO"
    with pytest.raises(ValueError, match="table with headers"):
        smiles_lines.layout_hint("CCO,name,42")


def test_smi_upload_suggests_layout_and_respects_override(database, monkeypatch):
    app = _app(database, monkeypatch, inputs=True)
    app.button(key="datasets-import").click().run()
    app.file_uploader(key="molecular-import-upload").set_value([
        ("list.smi", b"sample one CCO\nsample two OCC", "application/octet-stream")]).run()
    app.button(key="molecular-import-inspect").click().run()
    order = next(field for field in app.radio if field.label == "Line order")
    assert order.value == "Name first"
    assert list(app.dataframe[-1].value.Name) == ["sample one", "sample two"]
    order.set_value("SMILES first").run()
    assert list(app.dataframe[-1].value.SMILES) == ["sample", "sample"]
    app.button(key="molecular-import-review").click().run()
    app.button(key="molecular-import-back").click().run()
    assert list(app.dataframe[-1].value.Status) == ["invalid", "invalid"]
    assert not app.exception


@pytest.mark.parametrize("value, clue", [
    ("C1CC", "ring 1"), ("[13CH3]C%10CC", "ring %10"), ("C(O", "parenthesis"), ("C[O-", "square bracket"),
    ("C(F)(F)(F)(F)F", "atom 1 (C)"), ("c1cccc1", "aromaticity"), ("*", "Placeholder"),
    ("CCO CC", "Extra text"), ("CCO\nCC", "line break"), ("CCO. C", "Extra text"),
    ("CO>>CC", "reaction"), ("InChI=1S", "identifier"), ("CC☃O", "Unexpected character"),
])
def test_explain_invalid_smiles_without_guessing_a_structure(value, clue):
    from mn_molecular_design_studio.smiles_validation import cleanup_candidate

    with pytest.raises(ValueError) as error:
        imports.validated_compound_smiles(value)
    assert clue in str(error.value)
    assert not cleanup_candidate(value)[0]


def test_cleanup_suggestions_are_optional_and_revalidated():
    data = "id,smiles\nA,CCO.[Z].[Na+]\nB,CC\u200bO\nC,‘CCO’\nD,C(.[Z]\nE,CCO CC\nF,CO\n".encode()
    report = imports.analyze_small_molecule_table(data, "test.csv", smiles_column="smiles", id_column="id")
    assert [r.get("suggested_smiles") for r in report["rows"]] == ["CCO.[Na+]", "CCO", "CCO", None, None, None]
    assert report["summary"]["invalid_rows"] == 5 and len(report["records"]) == 1
    assert report["rows"][4]["raw_smiles"] == "CCO CC"
    assert imports.validated_compound_smiles("CCO |$a;b;c$|").GetNumAtoms() == 3
    with pytest.raises(ValueError, match="null characters"):
        imports.analyze_small_molecule_table(b"smiles\nCCO\x00CC", "test.csv", smiles_column="smiles")


def _field(widgets, label):
    return next(field for field in widgets if field.label == label)


def _click(app, label):
    _field(app.button, label).click().run()
    assert not app.exception


def _confirm(app):
    next(widget for widget in app.checkbox if widget.label.startswith("I reviewed")).check().run()
    assert not app.button(key="molecular-import-next").disabled


def test_suggestion_duplicate_undo_skip_and_saved_decisions(database, monkeypatch):
    from dataset_wizard import destination

    app = _app(database, monkeypatch, inputs=True)
    paste(app, "CCO original\nOCC.[Z] extra\nC1CC ring")
    assert _field(app.selectbox, "Review row").value == 2
    assert _field(app.radio, "Replacement source").value == "Suggestion"
    assert any("duplicate of row 1" in item.value for item in app.markdown)
    assert app.image
    _confirm(app)
    _click(app, "Accept suggestion")
    assert app.button(key="molecular-import-next").disabled
    assert _field(app.selectbox, "Review row").value == 3
    assert [field.value for field in app.metric] == ["3", "1", "1", "1"]
    _click(app, "Undo row 2")
    assert [field.value for field in app.metric] == ["3", "1", "0", "2"]
    _field(app.selectbox, "Review row").set_value(2).run()
    _click(app, "Accept suggestion")
    _click(app, "Keep in report only")
    assert any("Review complete" in item.value for item in app.success)
    _field(app.selectbox, "Show rows").select("Report only").run()
    assert _field(app.selectbox, "Review row").value == 3
    _click(app, "Restore original")
    _field(app.selectbox, "Show rows").select("Rows to correct").run()
    assert _field(app.text_input, "Replacement SMILES").value == "C1CC"
    _click(app, "Keep in report only")
    _confirm(app)
    destination(app, "Reviewed source")
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    batch, = database.import_batches(USER, database.groups(USER)[0]["id"])
    a, b, c = database.import_batch_rows(USER, batch["id"])
    assert a["molecule_id"] == b["molecule_id"] and b["duplicate_of_row"] == 1
    assert b["review"]["method"] == "Cleanup suggestion" and b["raw_smiles"] == "OCC.[Z]"
    assert c["report_only"] and not c["molecule_id"] and c["raw_smiles"] == "C1CC"


def test_select_cell_and_validate_manual_correction(database, monkeypatch):
    from test_database_workspace import _select_rows

    app = _app(database, monkeypatch, inputs=True)
    paste(app, "ring C1CC\nother C(\nfirst CCO")
    _select_rows(app, "-review-table-", [], cells=[(1, "Original SMILES")])
    assert _field(app.selectbox, "Review row").value == 2
    assert _field(app.text_input, "Replacement SMILES").value == "C("
    _field(app.text_input, "Replacement SMILES").set_value("CCO CC").run()
    assert _field(app.button, "Apply correction").disabled
    assert any("Extra text" in item.value for item in app.warning)
    _field(app.text_input, "Replacement SMILES").set_value("OCC").run()
    assert any("Row 3 will be a duplicate of row 2" in item.value for item in app.markdown)
    _click(app, "Apply correction")
    assert _field(app.selectbox, "Review row").value == 1
    _field(app.selectbox, "Show rows").select("Reviewed").run()
    assert any("Manual replacement" in item.value for item in app.caption)
    _click(app, "Restore original")
    assert [field.value for field in app.metric] == ["3", "1", "0", "2"]


def test_correct_only_excluded_rows_from_history(database, monkeypatch):
    from dataset_wizard import destination

    app = _app(database, monkeypatch, inputs=True)
    table = "id,name,smiles,score\n001,first,CCO,1\n001,second,C1CC,8\n003,third,,3"
    paste(app, table, method="Table")
    _click(app, "Keep in report only")
    _confirm(app)
    destination(app, "Try again")
    assert any("2 in the report only" in item.value for item in app.caption)
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception
    group = database.groups(USER)[0]["id"]
    batch, = database.import_batches(USER, group)
    _field(app.toggle, "Show import history").set_value(True).run()
    _click(app, "Correct excluded rows")
    assert not app.error
    assert [field.value for field in app.metric] == ["2", "0", "0", "2"]
    assert _field(app.selectbox, "Review row").value == 2
    assert not any(b.label == "Back" for b in app.button)
    _field(app.text_input, "Replacement SMILES").set_value("C1CC1").run()
    _click(app, "Apply correction")
    _confirm(app)
    destination(app)
    assert app.selectbox(key="molecular-import-group").value == group
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    batches = database.import_batches(USER, group)
    assert len(batches) == 2
    latest, = [b for b in batches if b["id"] != batch["id"]]
    assert latest["summary"]["retry_of"] == batch["id"]
    assert _field(app.selectbox, "Import batch").value == latest["id"]
    assert latest["summary"]["numeric_columns"][0]["minimum"] == 3
    assert latest["source_sha256"] == batch["source_sha256"]
    assert [r["status"] for r in database.import_batch_rows(USER, batch["id"])] == ["valid", "invalid", "empty"]
    fixed, empty = database.import_batch_rows(USER, latest["id"])
    assert fixed["compound_id"] == "001__2" and fixed["source_line"] == 3
    assert fixed["row_number"] == 2 and empty["row_number"] == 3
    assert database.import_batch_page(USER, latest["id"], query="C1CC1")["total"] == 1
    assert len(database.list_molecules(USER)["items"]) == 2


def test_reopen_saved_smi_checks_original_bytes_and_layout(database):
    from mn_molecular_design_studio.compound_import_history import reopen_excluded
    from test_database_browser import OTHER

    source = b"name SMILES\nfirst CCO\n# source\nsecond C(\n"
    report = imports.analyze_smiles_text(source.decode(), layout={"label_first": True, "header": True})
    result = database.import_records(USER, report.pop("records"), name="Original SMI", import_audit=report,
                                     source_content=source)
    batch, = database.import_batches(USER, result["group_id"])
    with pytest.raises(PermissionError):
        reopen_excluded(database, OTHER, batch)
    records, report, data, _, _, method = reopen_excluded(database, USER, batch)
    assert not records and method == "SMILES" and report["rows"][0]["name"] == "second"
    revised = apply_reviews(data, report, {}, manual={4: "CO"}, pasted=True)
    assert revised["summary"]["rows"] == 1 and revised["records"][0]["source_row_number"] == 4
    database.import_source_file(USER, batch["id"]).write_bytes(b"other")
    with pytest.raises(ValueError, match="checksum"):
        reopen_excluded(database, USER, batch)


def test_unique_export_reimports_only_accepted_molecules_and_escapes_names():
    from mn_molecular_design_studio.database_ui import _report_csv

    data = b"id,name,smiles\n001,=test,CCO\n002,copy,OCC\n003,ring,C1CC\n004,mystery,bad"
    original = imports.analyze_small_molecule_table(data, "example.csv", id_column="id", smiles_column="smiles",
                                                     name_column="name")
    revised = apply_reviews(data, original, {}, manual={3: "C1CC1"})
    exported = _report_csv(iter(revised["rows"]), unique=True)
    parsed = imports.analyze_small_molecule_table(exported, "unique.csv", id_column="compound_id",
                                                  name_column="name", smiles_column="smiles")
    assert [(r["source_id"], r["name"], r["raw_smiles"]) for r in parsed["rows"]] == [
        ("001", "'=test", "CCO"), ("003", "ring", "C1CC1")]


def test_existing_structure_is_not_announced_as_new(database, monkeypatch):
    from dataset_wizard import destination
    from mn_molecular_design_studio import datasets

    group = database.import_records(USER, imports.parse_smiles("CCO first"), name="Stock",
                                    origin=datasets.input_origin(USER))
    app = _app(database, monkeypatch, inputs=True)
    paste(app, "OCC already-there")
    _confirm(app)
    destination(app, group=group["group_id"])
    app.button(key="molecular-import-commit").click().run()
    assert any("Added 0 new molecules · 1 already in this dataset" in note.value for note in app.success)
    assert len(database.list_molecules(USER)["items"]) == 1


def test_correction_reuses_unchanged_chemistry_but_recomputes_all_row_decisions(monkeypatch):
    data = b"id,smiles\nA,C(\nA,CCO\nB,CCO\nC,[Na+].[Cl-]\nD,C[C@H](F)Cl\nE,C[C@@H](F)Cl"
    chemistry = {}
    original = imports.analyze_small_molecule_table(data, "example.csv", id_column="id",
                                                     smiles_column="smiles", _chemistry=chemistry)
    reference = apply_reviews(data, original, {}, manual={1: "CCO"})
    called = []
    validate = imports.validated_compound_smiles

    def counted(value):
        called.append(value)
        return validate(value)

    monkeypatch.setattr(imports, "validated_compound_smiles", counted)
    reviewed = apply_reviews(data, original, {}, manual={1: "CCO"}, _chemistry=chemistry)
    assert called == ["CCO"]  # Even a replacement matching a known SMILES must be revalidated.
    assert reference == reviewed
    assert reviewed["summary"]["charged_component_rows"] == 1
    assert reviewed["summary"]["stereo_variants"] == 1
    assert reviewed["rows"][2]["duplicate_of_row"] == 1
    assert not reviewed["rows"][2]["warnings"]
    assert original["rows"][2]["duplicate_of_row"] == 2


def test_large_pasted_list_reuses_original_validations_and_pages_remaining_issues(database, monkeypatch):
    app = _app(database, monkeypatch, inputs=True)
    paste(app, "CCO first\nOCC second\n" + "C( incomplete\n" * 102)
    called = []
    validate = imports.validated_compound_smiles

    def counted(value):
        called.append(value)
        return validate(value)

    monkeypatch.setattr(imports, "validated_compound_smiles", counted)
    _field(app.text_input, "Replacement SMILES").set_value("CC").run()
    called.clear()
    _click(app, "Apply correction")
    assert "CCO" not in called and "OCC" not in called
    assert called.count("CC") == 2  # Preview on the button click and independent import validation.
    assert _field(app.selectbox, "Review row").value == 4
    page = next(field for field in app.number_input if field.label.startswith("Validation page"))
    page.set_value(2).run()
    assert _field(app.selectbox, "Review row").value == 104
    _click(app, "Keep in report only")
    assert not any(field.label.startswith("Validation page") for field in app.number_input)


def test_extended_smiles_separate_names_only_in_lists():
    from mn_molecular_design_studio.dataset_import_formats import text_format

    cx = 'CCO |$a;b;c$|'
    assert text_format(cx + " ethanol") == "SMILES"
    assert smiles_lines.layout_hint(cx + " ethanol")[0] == ""
    report = imports.analyze_smiles_text(cx + " ethanol")
    row, = report["rows"]
    assert (row["name"], row["raw_smiles"], row["canonical_smiles"]) == ("ethanol", cx, "CCO")
    reversed_report = imports.analyze_smiles_text("sample one " + cx, layout={"label_first": True})
    assert reversed_report["rows"][0]["raw_smiles"] == cx
    assert reversed_report["rows"][0]["name"] == "sample one"
    table = f"id,smiles\n001,{cx}\n002,{cx} CO\n".encode()
    accepted, extra = imports.analyze_small_molecule_table(table, "import.csv", smiles_column="smiles")["rows"]
    assert accepted["canonical_smiles"] == "CCO"
    assert extra["status"] == "invalid" and "CXSMILES" in extra["errors"][0]
    assert not extra.get("suggested_smiles")
