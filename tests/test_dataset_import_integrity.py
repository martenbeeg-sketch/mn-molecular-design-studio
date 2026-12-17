"""Round trips for dataset import, independent of production workspaces."""
import gzip
import io
from zipfile import ZipFile

import pytest

from mn_molecular_design_studio import dataset_imports, molecule_imports
from mn_molecular_design_studio.preparation_history import extend_history, portable_bundle, sha256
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
    app.button(key="datasets-import-protein").click().run()
    app.text_input(key="molecular-import-group-name").set_value("Review").run()
    app.button(key="molecular-import-next").click().run()
    app.text_input(key="molecular-import-identifier").set_value("1CRN").run()
    app.button(key="molecular-import-fetch").click().run()
    assert app.button(key="molecular-import-commit").disabled
    assert app.checkbox(key="molecular-import-pdb-ligands").value
    next(field for field in app.selectbox if field.label == "Model for two.pdb").select(2).run()
    assert not app.exception and not app.error
    app.checkbox(key="molecular-import-pdb-ligands").uncheck().run()
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    record, = database.list_molecules(USER)["items"]
    assert [row["chain"] for row in record["components"]] == ["C"]
    assert record["structures"][0]["context"]["source_model_number"] == 2
