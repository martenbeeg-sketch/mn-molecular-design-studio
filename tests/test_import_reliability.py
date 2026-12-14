"""Saved import reports must remain accurate, bounded and scoped to the current user."""
import hashlib

import pytest
from streamlit.testing.v1 import AppTest

from test_database_browser import USER, OTHER, database


def _save(database, count=3):
    content = b"id,value\n000,0\n"
    rows = [{"row_number": i, "source_id": f"{i:04d}", "name": f"Sample {i}",
             "status": ("valid", "duplicate", "empty", "invalid")[i % 4],
             "source_data": {"value": i}} for i in range(1, count + 1)]
    rows[0]["corrected_smiles"] = "CC"
    result = database.import_records(USER, [], name="Receipts", source_content=content,
        import_audit={"source_name": "example.csv", "source_sha256": hashlib.sha256(content).hexdigest(),
                      "rows": rows})
    return result["import_batch_id"], result["group_id"], content


def test_failed_import_leaves_no_empty_group_or_partial_rows(database):
    with pytest.raises(ValueError, match="no longer matches"):
        database.import_records(USER, [{"name":"Sample", "components":[{"chain":"L", "type":"small_molecule","smiles":"CO"}]}],
                                source_content=b"changed", import_audit={"source_sha256":"a"*64})
    with database.connection() as db:
        for table in ("molecule_groups", "molecule_members", "molecules", "molecule_import_batches"):
            assert db.execute("SELECT COUNT(*) FROM " + table).fetchone()[0] == 0


def test_history_rechecks_authorization_checksum_and_restores_verified_upload(database, tmp_path):
    batch, _, content = _save(database)
    path = database.import_source_file(USER, batch)
    path.write_bytes(b"x" * len(content))
    with pytest.raises(PermissionError):
        database.verified_import_source(OTHER, batch)
    with pytest.raises(ValueError, match="checksum"):
        database.verified_import_source(USER, batch)
    _save(database)
    assert database.verified_import_source(USER, batch)[1] == content
    outside = tmp_path / "outside.csv"
    path.rename(outside)
    path.symlink_to(outside)
    with pytest.raises(ValueError, match="storage location"):
        database.import_source_file(USER, batch)


def test_history_filters_and_pages_in_sql(database):
    batch, _, _ = _save(database, 203)
    with pytest.raises(PermissionError):
        database.import_batch_page(OTHER, batch)
    page = database.import_batch_page(USER, batch, limit=3, offset=100)
    assert page["total"] == 203 and [r["row_number"] for r in page["items"]] == [101,102,103]
    assert database.import_batch_page(USER, batch, view="duplicates", query="#101")["total"] == 1
    assert database.import_batch_page(USER, batch, view="issues", query="0101")["total"] == 0
    assert database.import_batch_page(USER, batch, query="sample 202")["total"] == 1
    assert database.import_batch_page(USER, batch, view="reviewed")["total"] == 1
    assert database.import_batch_page(USER, batch, query="%")["total"] == 0


def test_saved_history_loads_only_visible_rows_and_checks_original_on_request(database, monkeypatch):
    batch, group, _ = _save(database, 203)
    def reject_full_read(*args):
        raise AssertionError("Full report loaded before download")
    monkeypatch.setattr(database, "iter_import_batch_rows", reject_full_read)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.compound_import_history_ui import render_batch_report
render_batch_report(st.session_state.db, st.session_state.user, st.session_state.batch, prefix="trial")
""")
    app.session_state["db"] = database
    app.session_state["user"] = USER
    app.session_state["batch"] = database.import_batches(USER, group)[0]
    app.run()
    assert not app.exception and len(app.dataframe[0].value) == 100
    key = "trial-history-" + batch
    app.button(key=key+"-next").click().run()
    assert app.dataframe[0].value.iloc[0]["Row"] == 101
    app.text_input[0].set_value("#3").run()
    assert list(app.dataframe[0].value["Row"]) == [3]
    app.button(key=key+"-verify").click().run()
    assert not app.exception and any("Verified SHA-256" in c.value for c in app.caption)


def test_bad_row_leaves_no_upload_and_does_not_change_previous_import(database):
    batch, group, _ = _save(database)
    content = b"another source"
    with pytest.raises(ValueError, match="source row number"):
        database.import_records(USER, [], group_id=group, source_content=content,
            import_audit={"source_name": "bad.csv", "source_sha256": hashlib.sha256(content).hexdigest(),
                          "rows": [{"row_number": 1}, {"row_number": 0}]})
    assert [row["id"] for row in database.import_batches(USER, group)] == [batch]
    assert len(list((database.root / "molecular_import_sources").rglob("*.csv"))) == 1


def test_streamed_report_preserves_numeric_types_and_escapes_text():
    import csv
    import io
    from mn_molecular_design_studio.database_ui import _report_csv
    row = {"row_number": 2, "status": "duplicate", "source_id": "001", "name": "=1+2",
           "descriptors": {"exact_mass": 0, "formal_charge": -2}, "duplicate_of_row": 1}
    records = iter([row, {"row_number": 3, "status": "empty"}])
    first, blank = csv.DictReader(io.StringIO(_report_csv(records).decode("utf-8-sig")))
    assert first["Name"] == "'=1+2" and first["Source ID"] == "001"
    assert first["Exact mass"] == "0" and first["Formal charge"] == "-2"
    assert first["Duplicate of row"] == "1"
    assert blank["Duplicate of row"] == blank["Exact mass"] == ""
