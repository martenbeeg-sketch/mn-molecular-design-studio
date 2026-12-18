"""Round trips for dataset import, independent of production workspaces."""
import gzip
import io
from zipfile import ZipFile

import pytest

from mn_molecular_design_studio import dataset_imports, molecule_imports
from mn_molecular_design_studio.preparation_history import extend_history, portable_bundle, sha256
from dataset_wizard import destination, edit_source, identify, paste
from test_database_browser import USER, database
from test_database_workspace import _app
from test_molecular_database_policy import _pdb_acd_with_generic_ligand


def _ensemble():
    original = _pdb_acd_with_generic_ligand().split("END")[0].strip()
    other = original.replace(" A   ", " C   ")
    return f"MODEL        7\n{original}\nENDMDL\nMODEL       12\n{other}\nENDMDL\nEND\n".encode()


def _zip(**entries):
    buffer = io.BytesIO()
    with ZipFile(buffer, "w") as archive:
        for name, data in entries.items():
            archive.writestr(name, data)
    return buffer.getvalue()


@pytest.mark.parametrize("as_cif", [False, True])
def test_model_choice_and_component_round_trip(as_cif):
    from Bio.PDB import MMCIFIO

    data, filename = _ensemble(), "two.pdb"
    if as_cif:
        writer, buffer = MMCIFIO(), io.StringIO()
        writer.set_structure(molecule_imports.read_coordinate_structure(data, filename))
        writer.save(buffer)
        data, filename = buffer.getvalue().encode(), "two.cif"
    for number in (None, 0, 3):
        with pytest.raises(ValueError, match="(?i)model"):
            dataset_imports.structure_records(data, filename, model_number=number)
    record, = dataset_imports.structure_records(data, filename, model_number=2, include_ligands=False)
    assert [row["chain"] for row in record["components"]] == ["C"]
    file, = record["files"]
    assert file["source_model_number"] == 2 and file["source_model_id"] == 12
    assert file["source_sha256"] == sha256(data)
    assert "coordinate_partner_type" not in file
    check, = molecule_imports.parse_structure(file["content"], file["name"], require_model_selection=True)
    assert check["components"] == record["components"]


def test_file_archive_and_bundle_share_component_selection():
    data = _pdb_acd_with_generic_ligand().encode()
    original, = dataset_imports.structure_records(data, "ref.pdb")
    assert original["files"][0]["content"] == data
    bundle = portable_bundle("ref.pdb", data, extend_history(None, None, sha256(data), [{"label": "Earlier"}]))
    archive = _zip(**{"dir/ref.pdb": data})
    for rows in (dataset_imports.structure_records(gzip.compress(data), "ref.pdb.gz", include_ligands=False),
                 molecule_imports.parse_archive(archive, include_ligands=False),
                 molecule_imports.parse_archive(bundle, include_ligands=False)):
        file = rows[0]["files"][0]
        assert b"HETATM" not in file["content"]
        assert file["preparation_history"]["structure_sha256"] == sha256(file["content"])
    assert file["preparation_history"]["steps"][0]["label"] == "Earlier"


def test_identifier_requires_explicit_model_before_import(database, monkeypatch):
    monkeypatch.setattr(molecule_imports, "fetch_identifier", lambda *a, **k: ("two.pdb", _ensemble()))
    app = _app(database, monkeypatch, inputs=True)
    identify(app, "1CRN")
    assert not any(button.key == "molecular-import-commit" for button in app.button)
    assert app.button(key="molecular-import-review").disabled
    assert any("Choose a model" in issue for frame in app.dataframe if "Issue" in frame.value for issue in frame.value.Issue)
    assert app.checkbox(key="molecular-import-include-ligands-Structure files").value
    next(field for field in app.selectbox if field.label == "Model for two.pdb").select(2).run()
    assert not app.exception and not app.error
    app.checkbox(key="molecular-import-include-ligands-Structure files").uncheck().run()
    destination(app, "Review", inspect=True)
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    record, = database.list_molecules(USER)["items"]
    assert [row["chain"] for row in record["components"]] == ["C"]
    assert record["structures"][0]["context"]["source_model_number"] == 2


def test_mixed_zip_preserves_successes_and_filenames(database):
    data = _pdb_acd_with_generic_ligand().encode()
    archive = _zip(**{"one/one.pdb": data, "two/bad.pdb": b"END\n", "three/one.pdb": data})
    issues = []
    records = dataset_imports.review_uploads([("example.zip", archive), ("bad.gz", b"broken"), ("last.pdb", data)],
                        include_ligands=False, protein=False, choose_model=None, issues=issues)
    assert [issue["Source"] for issue in issues] == ["example.zip / two/bad.pdb", "bad.gz"]
    assert len(records) == 3
    assert all(b"HETATM" not in row["files"][0]["content"] for row in records)
    saved = database.import_records(USER, records)
    from mn_molecular_design_studio.datasets import DatasetView
    member, = DatasetView(database, saved["group_id"]).list_molecules(USER)["items"]
    assert {s.get("archive_member") for s in member["sources"]} == {"one/one.pdb", "three/one.pdb", None}
    with pytest.raises(ValueError, match="bad.pdb"):
        molecule_imports.parse_archive(archive)


def test_pasted_line_numbers_survive_correction_and_history(database):
    from mn_molecular_design_studio.compound_import_history import apply_reviews
    source = b"# comment\nCCO first\n\nC( broken\nOCC second\n"
    report = molecule_imports.analyze_smiles_text(source.decode())
    assert [row["row_number"] for row in report["rows"]] == [2, 4, 5]
    assert report["rows"][-1]["duplicate_of_row"] == 2
    revised = apply_reviews(source, report, {}, manual={4: "CO"}, pasted=True)
    records = revised.pop("records")
    result = database.import_records(USER, records, import_audit=revised, source_content=source)
    history = database.import_batch_page(USER, result["import_batch_id"], query="#4")
    row, = history["items"]
    assert row["source_line"] == 4 and row["raw_smiles"] == "C(" and row["canonical_smiles"] == "CO"


def test_original_csv_locations_with_quoted_newlines():
    table = b'id,smiles,title\n0001,CC,"line\ncontinued"\n\n0002,CO,last\n'
    rows = molecule_imports.analyze_small_molecule_table(table, "ids.csv", id_column="id", smiles_column="smiles")["rows"]
    assert [(r["source_id"], r["source_line"]) for r in rows] == [("0001", 2), ("0002", 5)]


def test_partial_sequence_import_is_opt_in_and_resets_after_edit(database, monkeypatch):
    app = _app(database, monkeypatch, inputs=True)
    source = ">good\nAA\n\n>problem\n?\n"
    paste(app, source, "Paste sequences")
    assert app.button(key="molecular-import-next").disabled
    assert any("Line 4 · problem" in str(table.value) for table in app.dataframe)
    next(field for field in app.checkbox if field.label.startswith("Skip the listed")).check().run()
    assert not app.button(key="molecular-import-next").disabled
    edit_source(app)
    assert app.text_area(key="molecular-import-paste").value == source
    paste(app, source.replace("AA", "CC"), "Paste sequences", opening=False)
    assert app.button(key="molecular-import-next").disabled
    assert not database.groups(USER)
    next(field for field in app.checkbox if field.label.startswith("Skip the listed")).check().run()
    destination(app, "Partial")
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    row, = database.list_molecules(USER)["items"]
    assert row["name"] == "good"


def test_database_retry_and_changed_destination_are_atomic(database, monkeypatch):
    from mn_molecular_design_studio import datasets

    inputs = dataset_imports.structure_records(_pdb_acd_with_generic_ligand().encode(), "ref.pdb")
    params = dict(name="Check retry", origin=datasets.input_origin(USER), request_id="one-dialog", expected_matches=set())
    with monkeypatch.context() as context:
        def fail(*args):
            raise OSError("Simulated unavailable file storage")

        context.setattr(database, "_store_file", fail)
        with pytest.raises(OSError):
            database.import_records(USER, inputs, **params)
    assert not database.groups(USER)
    saved = database.import_records(USER, inputs, **params)
    with pytest.raises(ValueError, match="already saved"):
        database.import_records(USER, inputs, **params)
    assert len(database.groups(USER)) == 1
    append = {"request_id": "append", "group_id": saved["group_id"]}
    with pytest.raises(ValueError, match="destination changed"):
        database.import_records(USER, inputs, expected_matches=set(), **append)
    result = database.import_records(USER, inputs, expected_matches=saved["molecule_ids"], **append)
    assert result["molecule_ids"] == saved["molecule_ids"]
    assert len(database.list_molecules(USER)["items"][0]["structures"]) == 1


def test_append_and_cancel_show_duplicates_and_clear_staged_content(database, monkeypatch):
    from mn_molecular_design_studio import datasets

    saved = database.import_records(USER, molecule_imports.parse_sequences(">Original\nAA"), name="Stock",
                                    origin=datasets.input_origin(USER))
    app = _app(database, monkeypatch, inputs=True)
    paste(app, ">Old\nAA\n>New\nCC\n>Repeat\nCC", "Paste sequences")
    destination(app, group=saved["group_id"])
    preview = next(frame.value for frame in app.dataframe if "Status" in frame.value)
    assert list(preview.Status) == ["Already saved · Original", "New to destination", "Same molecule as entry 2"]
    app.button(key="molecular-import-cancel-3").click().run()
    assert not app.exception
    assert "molecular-import-destination" not in app.session_state
    assert "molecular-import-paste" not in app.session_state
    assert "molecular-import-reviewed-data" not in app.session_state
    assert database.groups(USER)[0]["molecule_count"] == 1
    paste(app, ">New\nCC", "Paste sequences")
    destination(app)
    assert app.selectbox(key="molecular-import-group").value == ""


def test_zip_and_file_are_two_sources_of_one_version(database):
    from mn_molecular_design_studio import datasets

    data = _pdb_acd_with_generic_ligand().encode()
    records = dataset_imports.review_uploads([("archive.zip", _zip(**{"folder/input.pdb": data})), ("input.pdb", data)],
        include_ligands=True, protein=False, choose_model=None, issues=[])
    saved = database.import_records(USER, records, name="Same file", origin=datasets.input_origin(USER))
    item, = datasets.DatasetView(database, saved["group_id"]).list_molecules(USER)["items"]
    assert len(item["structures"]) == 1
    assert {s["source_name"] for s in item["sources"]} == {"archive.zip", "input.pdb"}


def test_wizard_retries_a_failed_save_without_reentering_data(database, monkeypatch):
    from mn_molecular_design_studio.molecular_database import MolecularDatabase

    app = _app(database, monkeypatch, inputs=True)
    paste(app, ">One\nACDE\n>Two\nEFGH", "Paste sequences")
    assert not database.groups(USER)
    destination(app, "Draft")
    request_id = app.session_state["molecular-import-instance"]
    with monkeypatch.context() as patch:
        def fail(*args, **kwargs):
            raise OSError("Temporary storage failure")

        patch.setattr(MolecularDatabase, "import_records", fail)
        app.button(key="molecular-import-commit").click().run()
    assert not app.exception and any("Temporary storage failure" in e.value for e in app.error)
    assert app.session_state["molecular-import-instance"] == request_id
    assert app.text_input(key="molecular-import-group-name").value == "Draft"
    assert not database.groups(USER)
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    assert database.groups(USER)[0]["molecule_count"] == 2
    assert "molecular-import-preview" not in app.session_state
    assert "molecular-import-source-data" not in app.session_state
