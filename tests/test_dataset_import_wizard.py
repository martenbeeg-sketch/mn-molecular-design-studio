"""Recognize inputs conservatively and recover from source errors without writes."""
import io

import pytest

from mn_molecular_design_studio import dataset_import_formats as formats, molecule_imports
from dataset_wizard import destination, source
from test_database_browser import USER, database
from test_database_workspace import _app


@pytest.mark.parametrize(("text", "method"), [
    (">entry\nCCO", "Paste sequences"), ("ACDEFG\nGHE", "Paste sequences"),
    ("CCO", None), ("CCO\nCCN", None), ("", None), ("CCO ethanol\nOCC other", "SMILES"),
    ("C1CC1", "SMILES"), ("# comment\nCC(=O)O", "SMILES"),
    ("SMILES\nCCO", "Table"), ("compound id;isomeric smiles\n001;CO", "Table"),
    ("name\tsequence\none\tA", "Table"), ("id,smiles,name\nA,CO,first", "Table"),
    ("CCO\tethanol\nCC\tethane", None),
])
def test_text_format_hints(text, method):
    assert formats.text_format(text) == method


def _pick(app, label):
    assert not app.exception
    return next(field for field in app.selectbox if field.label == label)


def _upload(app, *files):
    app.file_uploader(key="molecular-import-upload").set_value([
        (name, data, "application/octet-stream") for name, data in files]).run()
    assert not app.exception


def _inspect(app):
    assert not app.button(key="molecular-import-inspect").disabled
    app.button(key="molecular-import-inspect").click().run()
    assert not app.exception


def test_ambiguous_paste_waits_for_format_and_unused_choices_do_not_leak(database, monkeypatch):
    app = _app(database, monkeypatch, inputs=True)
    source(app, "Paste data")
    app.text_area(key="molecular-import-paste").set_value("CCO").run()
    assert _pick(app, "Read as").value is None and app.button(key="molecular-import-inspect").disabled
    _pick(app, "Read as").select("SMILES").run()
    _inspect(app)
    assert app.image
    app.button(key="molecular-import-back").click().run()
    app.text_area(key="molecular-import-paste").set_value(">letters\nACGT").run()
    assert _pick(app, "Read as").value == "Paste sequences"
    _inspect(app)
    assert _pick(app, "Sequence type").value is None and app.button(key="molecular-import-review").disabled
    _pick(app, "Sequence type").select("dna").run()
    destination(app, "Letters", inspect=True)
    app.button(key="molecular-import-commit").click().run()
    assert database.list_molecules(USER)["items"][0]["components"][0]["type"] == "dna"


@pytest.mark.parametrize("separator", ["\t", ",", ";"])
def test_pasted_table_maps_columns_and_preserves_ids_and_reports(database, monkeypatch, separator):
    app = _app(database, monkeypatch, inputs=True)
    source(app, "Paste data")
    table = "id,name,smiles\n001,one,CCO\n002,two,OCC\n003,invalid,C(".replace(",", separator)
    app.text_area(key="molecular-import-paste").set_value(table).run()
    assert _pick(app, "Read as").value == "Table"
    _inspect(app)
    assert _pick(app, "Molecule ID / compound ID column").value == "id"
    assert _pick(app, "Display name column").value == "name"
    assert _pick(app, "Type").value == "small_molecule"
    app.button(key="molecular-import-review").click().run()
    assert [item.value for item in app.metric] == ["3", "1", "1", "1"]
    assert app.button(key="molecular-import-next").disabled
    next(field for field in app.checkbox if field.label.startswith("I reviewed")).check().run()
    destination(app, "Saved table")
    app.button(key="molecular-import-back").click().run()
    assert not app.button(key="molecular-import-next").disabled
    destination(app)
    assert app.text_input(key="molecular-import-group-name").value == "Saved table"
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    assert any("Imported 2 valid rows as 1 unique molecule. The report includes 1 invalid or blank row." in item.value
               for item in app.success)
    row, = database.list_molecules(USER)["items"]
    assert row["metadata"]["compound_id"] == "001"
    batch, = database.import_batches(USER, database.groups(USER)[0]["id"])
    assert database.import_source_file(USER, batch["id"]).read_bytes() == table.encode()


def test_upload_switch_sheet_and_keep_edited_mapping_after_back(database, monkeypatch):
    import openpyxl

    book = openpyxl.Workbook()
    book.active.append(["smiles", "canonical_smiles"])
    book.active.append(["CO", "OC"])
    sheet = book.create_sheet("Second")
    sheet.append(["Code", "name", "smiles"])
    sheet.append(["001", "New", "CO"])
    buffer = io.BytesIO()
    book.save(buffer)
    app = _app(database, monkeypatch, inputs=True)
    app.button(key="datasets-import").click().run()
    _upload(app, ("example.xlsx", buffer.getvalue()))
    _inspect(app)
    assert app.button(key="molecular-import-review").disabled
    _pick(app, "Worksheet").select("Second").run()
    _pick(app, "Molecule ID / compound ID column").select("Code").run()
    app.button(key="molecular-import-review").click().run()
    assert app.metric[0].value == "1"
    app.button(key="molecular-import-back").click().run()
    assert _pick(app, "Worksheet").value == "Second"
    assert _pick(app, "Molecule ID / compound ID column").value == "Code"
    app.button(key="molecular-import-back").click().run()
    assert app.button(key="molecular-import-replace")
    app.button(key="molecular-import-replace").click().run()
    _upload(app, ("bad.xlsx", b"invalid"))
    _inspect(app)
    assert any("Excel workbook" in error.value for error in app.error)
    assert app.button(key="molecular-import-back")
    assert not database.groups(USER)


def test_identifier_only_fetches_on_request_and_network_failure_is_retryable(database, monkeypatch):
    calls = []

    def fetch(identifier, provider, **kwargs):
        calls.append((identifier, provider))
        if len(calls) == 1:
            raise OSError("Temporary network failure")
        return "example.fasta", b">Example\nAAAA"

    monkeypatch.setattr(molecule_imports, "fetch_identifier", fetch)
    app = _app(database, monkeypatch, inputs=True)
    source(app, "From identifier")
    app.text_input(key="molecular-import-identifier").set_value("1CRN").run()
    assert app.button(key="molecular-import-inspect").label == "Fetch from PDB"
    app.text_input(key="molecular-import-identifier").set_value("invalid!").run()
    assert app.button(key="molecular-import-inspect").disabled
    app.text_input(key="molecular-import-identifier").set_value("P04637").run()
    assert not calls
    assert app.button(key="molecular-import-inspect").label == "Fetch from UniProt"
    _inspect(app)
    assert app.error and app.text_input(key="molecular-import-identifier").value == "P04637"
    _inspect(app)
    assert _pick(app, "Sequence type").value == "protein"
    destination(app, "Test", inspect=True)
    assert calls == [("P04637", "UniProt")] * 2
    assert not database.groups(USER)


def test_multi_file_upload_keeps_good_file_and_requires_explicit_skip(database, monkeypatch):
    from test_molecular_database_policy import _pdb_acd

    app = _app(database, monkeypatch, inputs=True)
    app.button(key="datasets-import").click().run()
    _upload(app, ("good.pdb", _pdb_acd().encode()), ("bad.pdb", b"END\n"))
    _inspect(app)
    app.button(key="molecular-import-review").click().run()
    assert app.button(key="molecular-import-next").disabled
    assert any("bad.pdb" in str(frame.value) for frame in app.dataframe)
    next(field for field in app.checkbox if field.label.startswith("Skip the listed")).check().run()
    destination(app, "Partial")
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    assert len(database.list_molecules(USER)["items"]) == 1


def test_report_only_save_is_explicit_and_does_not_create_members(database, monkeypatch):
    from dataset_wizard import paste

    app = _app(database, monkeypatch, inputs=True)
    paste(app, "C( broken")
    assert app.button(key="molecular-import-next").disabled
    next(field for field in app.checkbox if field.label.startswith("I reviewed")).check().run()
    destination(app, "Failed entries")
    assert app.button(key="molecular-import-commit").label == "Save validation report"
    assert any("No molecules will be added" in item.value for item in app.markdown)
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    assert any("No molecules were imported" in item.value for item in app.success)
    assert not database.list_molecules(USER)["items"]
    group, = database.groups(USER)
    assert len(database.import_batches(USER, group["id"])) == 1
