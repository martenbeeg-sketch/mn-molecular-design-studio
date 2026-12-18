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
