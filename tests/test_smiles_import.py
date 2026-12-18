"""SMILES import from the Datasets dialog, including correction and audit."""
import pytest

from dataset_wizard import paste, source
from mn_molecular_design_studio import molecule_imports as imports, smiles_lines
from mn_molecular_design_studio.compound_import_history import apply_reviews
from test_database_browser import USER, database
from test_database_workspace import _app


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


def test_cleanup_suggestions_are_optional_and_revalidated(database):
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
