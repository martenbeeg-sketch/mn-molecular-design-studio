"""Lossless table mapping and interactive validation in the Datasets wizard."""
from io import BytesIO

import pytest

from mn_molecular_design_studio import molecule_imports as imports
from test_database_browser import USER, database
from test_database_workspace import _app


def test_generated_ids_never_claim_later_literal_ids():
    result = imports.analyze_small_molecule_table(
        b"id,smiles\nA,CCO\nA,CO\nA__2,CC\n,CCC\ncompound_0000004,CCCC\nA,CCO\n",
        "source.csv", id_column="id", smiles_column="smiles",
    )
    assert [row["compound_id"] for row in result["rows"]] == [
        "A", "A__3", "A__2", "compound_0000004__2", "compound_0000004", "A__4",
    ]
    assert result["rows"][-1]["source_id"] == "A"
    assert result["rows"][-1]["duplicate_of_row"] == 1
    assert result["summary"]["duplicate_id_rows"] == 3


@pytest.mark.parametrize("sep", [",", ";", "\t"])
def test_mapping_preserves_zero_and_padded_ids_and_numeric_measurements(sep):
    source = f'id{sep}name{sep}smiles{sep}measurement\n001{sep}0003{sep}CO{sep}1.5\n0{sep}{sep}CC{sep}0\n'
    rows = imports.parse_table(source.encode("utf-8-sig"), "sample.csv", id_column="id", name_column="name",
                               chain_columns={"smiles": {"chain": "L", "type": "small_molecule"}})
    assert [row["name"] for row in rows] == ["0003", "0"]
    assert [row["metadata"] for row in rows] == [
        {"compound_id": "001", "measurement": 1.5}, {"compound_id": "0", "measurement": 0}]


def test_reject_ambiguous_headers_and_shifted_fields():
    import openpyxl

    with pytest.raises(ValueError, match="unique names"):
        imports.read_table(b"id,smiles,smiles\nA,CC,CO\n", "bad.csv")
    with pytest.raises(ValueError, match="more fields"):
        imports.read_table(b"id,smiles\nA,CC,CO\n", "bad.csv")
    book = openpyxl.Workbook()
    book.active.append(["id", "id", "smiles"])
    book.active.append(["1", "other", "CCO"])
    data = BytesIO()
    book.save(data)
    with pytest.raises(ValueError, match="unique names"):
        imports.read_table(data.getvalue(), "bad.xlsx")


def test_review_search_reuses_only_unchanged_source_and_requires_fresh_confirmation(database, monkeypatch):
    calls = []
    original = imports.analyze_smiles_text

    def counted(text):
        calls.append(text)
        return original(text)

    monkeypatch.setattr(imports, "analyze_smiles_text", counted)
    app = _app(database, monkeypatch, inputs=True)
    app.button(key="datasets-import-compound").click().run()
    app.text_input(key="molecular-import-group-name").set_value("Review").run()
    app.button(key="molecular-import-next").click().run()
    app.radio(key="molecular-import-method").set_value("SMILES").run()
    source = "CCO first\nCCO second\nCO third"
    app.text_area(key="molecular-import-smiles").set_value(source).run()
    search = next(item.key for item in app.text_input if item.label == "Find a source row")
    app.text_input(key=search).set_value("#2").run()
    table = next(item for item in app.dataframe if "Original SMILES" in item.value.columns)
    assert list(table.value.Name) == ["second"]
    assert "Duplicate of row 1" in table.value.Issue.iloc[0]
    next(item for item in app.checkbox if item.label.startswith("I reviewed")).set_value(True).run()
    assert not app.button(key="molecular-import-commit").disabled
    assert calls == [source]
    # Even edits which produce the same normalized source table require review.
    revised = "# new revision\n" + source
    app.text_area(key="molecular-import-smiles").set_value(revised).run()
    assert not app.exception
    assert app.button(key="molecular-import-commit").disabled
    assert calls == [source, revised]
    assert not database.groups(USER)


def test_append_preview_reuses_source_fingerprints_and_refreshes_dataset_matches(database, monkeypatch):
    from mn_molecular_design_studio import datasets
    from test_database_browser import OTHER

    group = database.import_records(USER, imports.parse_smiles("CCO first\nC second"),
                                    name="Stock", origin=datasets.input_origin(USER))
    group_id = group["group_id"]
    fingerprint = imports.canonical_components(imports.parse_smiles("CCO")[0]["components"])[1]
    matches = database.group_identity_map(USER, group_id, fingerprints=[fingerprint, "absent"])
    assert list(matches) == [fingerprint] and matches[fingerprint]["name"] == "first"
    assert not database.group_identity_map(USER, group_id, fingerprints=[])
    with pytest.raises(PermissionError):
        database.group_identity_map(OTHER, group_id, fingerprints=[fingerprint])
    app = _app(database, monkeypatch, inputs=True)
    app.button(key="datasets-import-compound").click().run()
    app.selectbox(key="molecular-import-group").select(group_id).run()
    app.button(key="molecular-import-next").click().run()
    app.radio(key="molecular-import-method").set_value("SMILES").run()
    app.text_area(key="molecular-import-smiles").set_value("OCC already-there\nCO new").run()
    assert not app.exception
    assert any("1 unique structure(s) are already" in item.value for item in app.caption)
    database.remove_from_group(USER, group_id, [matches[fingerprint]["id"]])
    app.run()
    assert not app.exception
    assert not any("unique structure(s) are already" in item.value for item in app.caption)
