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


def test_limit_checked_before_confirmation_for_rows_and_whole_dataset(database, monkeypatch):
    group = database.import_records(A, [
        _compound("A", "A"),
        dict(name="B", components=[dict(chain="L", type="small_molecule", smiles="CCN")]),
        dict(name="C", components=[dict(chain="L", type="small_molecule", smiles="CCC")]),
    ], name="Three compounds")
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.dataset_picker import pick_members
st.session_state["picked"] = pick_members("small_molecule", "Compounds", key="demo", user={A!r},
                                          project_id="project-1", multiple=True, allow_whole=True, max_items=2)
""").run()
    _open(app, "demo")
    _pick(app, "demo", 0, 1, 2)
    assert app.button(key="demo-use").disabled
    assert any("Remove 1" in w.value for w in app.warning)
    _pick(app, "demo", 0, 1)
    assert not app.button(key="demo-use").disabled
    whole_key = "demo-whole-" + group["group_id"]
    app.checkbox(key=whole_key).check()
    _open(app, "demo")
    assert app.button(key="demo-use").disabled
    assert any("limit of 2" in w.value for w in app.warning)
    app.checkbox(key=whole_key).uncheck()
    _open(app, "demo")
    _use(app, "demo")
    records, group_id = app.session_state["picked"]
    assert group_id is None and len(records) == 2


def test_known_failed_structure_stays_blocked_until_retry_or_deselection():
    draft = {}
    ids = ["file-1", "file-2"]
    assert picker._blocked_structures(draft, ids, {"id": "file-1"}, "file-1") == {"file-1"}
    assert picker._blocked_structures(draft, ids, {"id": "file-2"}, None) == {"file-1"}
    assert not picker._blocked_structures(draft, ids, {"id": "file-1"}, None)
    picker._blocked_structures(draft, ids, {"id": "file-1"}, "file-1")
    assert not picker._blocked_structures(draft, ["file-2"], None, None)


def test_confirmed_summary_keeps_record_count_separate_from_chains():
    rows = [dict(group_id="a", sequence="AR:TV", label="First"),
            dict(group_id="b", sequence="CG", label="Second")]
    title, details = picker._selection_summary("protein", rows)
    assert title == "2 sequences selected · 3 chains · 2 datasets"
    assert details == ["First", "Second"]
