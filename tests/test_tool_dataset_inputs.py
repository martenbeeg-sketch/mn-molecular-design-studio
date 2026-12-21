"""Shared dataset picker behavior across tools, projects and pipeline forms."""
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import dataset_picker as picker
from test_database_browser import database
from test_database_workspace import _select_rows
from test_molecular_database import A
from test_pipeline_saved_inputs import _compound, _open, _pick, _protein, _use


def _sequences(database, monkeypatch):
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    return AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.dataset_picker import choose
st.session_state["picked"] = choose("protein", "Sequences", key="demo", user={A!r},
                                    project_id="project-1", multiple=True)
""", default_timeout=10).run()


def test_selection_counts_and_review_survive_search_and_keep_confirmation_order(database, monkeypatch):
    database.import_records(A, [_protein("First", "ACDE"), _protein("Second", "ASDF"),
                                _protein("Third", "GGGG")], name="One folder")
    app = _sequences(database, monkeypatch)
    _open(app, "demo")
    _pick(app, "demo", 1, 0)
    app.text_input(key="demo-query").set_value("Third")
    _open(app, "demo")
    assert any("2 outside this view" in c.value for c in app.caption)
    _pick(app, "demo")
    app.button(key="demo-review").click()
    _open(app, "demo")
    assert app.dataframe[0].value["Name"].tolist() == ["Second", "First", "Third"]
    app.session_state["demo-datasets"] = True
    _select_rows(app, "demo-review-table-", [1])
    app.button(key="demo-exclude").click()
    _open(app, "demo")
    assert not app.session_state["picked"]
    assert app.dataframe[0].value["Name"].tolist() == ["Second", "Third"]
    _use(app, "demo")
    assert [r["name"] for r in app.session_state["picked"]] == ["Second", "Third"]


def test_preview_matches_only_requested_chains_without_changing_original(database, monkeypatch):
    record = _protein("Complex", "ACDE")
    record["components"].extend([dict(chain="B", type="protein", sequence="GG"),
                                 _compound("Ligand", "1")["components"][0]])
    database.import_records(A, [record], name="Structures")
    app = _sequences(database, monkeypatch)
    _open(app, "demo")
    assert app.dataframe[0].value["Sequence / SMILES"].tolist() == ["ACDE : GG"]
    assert any("4 + 2 aa" in c.value and "excluded" in c.value for c in app.caption)
    assert any("Preview only" in c.value for c in app.caption)
    _pick(app, "demo")
    _use(app, "demo")
    row, = app.session_state["picked"]
    assert row["sequence"] == "ACDE:GG"
    assert len(row["components"]) == 3


def test_picker_hints_distinguish_cardinality_and_accepted_formats():
    assert picker._selection_hint("structure", ("pdb", "ent"), False, ()) == "One structure · PDB"
    assert "PDB or mmCIF" in picker._selection_hint("structure", picker.COORDINATE_FORMATS, True, ())
    assert "SDF" in picker._selection_hint("structure", ("sdf",), False, ())
    assert "RNA" in picker._selection_hint(("protein", "rna"), (), True, ())
