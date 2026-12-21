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
    assert any("Every row is included" in c.value for c in app.caption)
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


def _compounds(database, monkeypatch, tmp_path):
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(tmp_path))
    return AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.dataset_picker import choose_compounds
st.session_state.setdefault("_molecular_database_user", {A!r})
st.session_state["picked"] = choose_compounds(key="demo", project_id=st.session_state.get("project", "project-1"),
                                             state_key="saved-selection")
""", default_timeout=10).run()


def test_frozen_selection_reopens_across_datasets_and_only_changes_on_confirm(database, monkeypatch, tmp_path):
    database.import_records(A, [_compound("First", "1")], name="One")
    database.import_records(A, [dict(name="Second", components=[dict(chain="L", type="small_molecule", smiles="CCN")])],
                            name="Two")
    app = _compounds(database, monkeypatch, tmp_path)
    _open(app, "demo")
    _pick(app, "demo", 0, 1)
    _use(app, "demo")
    original = app.session_state["picked"]
    assert original["compound_count"] == 2

    _open(app, "demo")
    assert app.dataframe[0].value["Name"].tolist() == ["First", "Second"]
    assert app.button(key="demo-use").label == "Use selection (2)"
    _pick(app, "demo", 1)
    app.button(key="demo-back").click().run()
    assert app.session_state["picked"] == original
    _open(app, "demo")
    assert app.button(key="demo-use").label == "Use selection (2)"
    _pick(app, "demo", 1)
    _use(app, "demo")
    assert app.session_state["picked"]["molecule_ids"] == original["molecule_ids"][1:]
    app.session_state["project"] = "project-2"
    app.run()
    assert app.session_state["picked"] is None
    assert app.session_state["saved-selection"] is None


def test_reopen_whole_dataset_keeps_snapshot_and_rechecks_access(database, monkeypatch, tmp_path):
    group = database.import_records(A, [_compound("One", "1")], name="One dataset")
    app = _compounds(database, monkeypatch, tmp_path)
    _open(app, "demo")
    whole = "demo-whole-" + group["group_id"]
    app.checkbox(key=whole).check()
    _open(app, "demo")
    _use(app, "demo")
    original = app.session_state["picked"]
    assert original["compound_count"] == 1
    _open(app, "demo")
    assert app.checkbox(key=whole).value
    app.button(key="demo-back").click().run()
    assert app.session_state["picked"] == original
    monkeypatch.setattr(picker.dataset_access, "available_inputs", lambda *args: [])
    app.run()
    assert not app.exception
    assert app.session_state["picked"] is None
    assert any("no longer available" in w.value for w in app.warning)


def test_missing_snapshot_is_not_used_and_can_be_reselected(database, monkeypatch, tmp_path):
    from pathlib import Path

    database.import_records(A, [_compound("First", "1")], name="One")
    app = _compounds(database, monkeypatch, tmp_path)
    _open(app, "demo")
    _pick(app, "demo")
    _use(app, "demo")
    path = Path(app.session_state["picked"]["path"])
    assert path.is_relative_to(tmp_path)
    path.unlink()
    app.run()
    assert app.session_state["picked"] is None
    assert any("unavailable" in w.value for w in app.warning)
    _open(app, "demo")
    assert app.button(key="demo-use").label == "Use selection (1)"
    _use(app, "demo")
    assert path.is_file()


def test_explicit_browser_handoff_replaces_earlier_picker_choice(database, monkeypatch):
    group = database.import_records(A, [_protein("First", "ACDE"), _protein("Second", "ASDF")], name="Two")
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.dataset_picker import library
from mn_molecular_design_studio.database_selections import open_in_tool
from mn_molecular_design_studio.database_ui import render_molecule_picker

prefix = "design-validation-boltz2-project-1-collection"
if st.button("Open from Data Browser"):
    open_in_tool(library(), {A!r}, {group["molecule_ids"]!r}, "boltz2", "project-1")
st.session_state["picked"] = render_molecule_picker({A!r}, key=prefix, project_id="project-1",
                                                     multiple=True, consume=False)
""", default_timeout=10).run()
    prefix = "design-validation-boltz2-project-1-collection"
    key = prefix + "-library"
    _open(app, key)
    _pick(app, key)
    _use(app, key)
    app.run()
    assert len(app.session_state["picked"]) == 1
    app.button[0].click().run()
    assert not app.exception
    assert not app.session_state["picked"]
    assert len(app.session_state[prefix + "-molecules"]) == 2


def test_undo_bulk_actions_and_reset_filters_preserve_draft_order(database, monkeypatch):
    database.import_records(A, [_protein("First", "ACDE"), _protein("Second", "ASDF"),
                                _protein("Third", "GGGG")], name="One folder")
    app = _sequences(database, monkeypatch)
    _open(app, "demo")
    _pick(app, "demo", 1, 0)
    initial = list(app.session_state["demo-dataset-draft"]["ids"])
    assert len(initial) == 2

    def click(suffix):
        app.button(key="demo-" + suffix).click()
        _open(app, "demo")

    click("select-page")
    assert len(app.session_state["demo-dataset-draft"]["ids"]) == 3
    click("undo")
    assert app.session_state["demo-dataset-draft"]["ids"] == initial
    click("clear")
    assert app.button(key="demo-use").disabled
    click("undo")
    app.text_input(key="demo-query").set_value("unmatched")
    _open(app, "demo")
    assert any("2 outside this view" in c.value for c in app.caption)
    click("reset-view")
    assert app.text_input(key="demo-query").value == ""
    assert app.session_state["demo-dataset-draft"]["ids"] == initial
    assert not app.session_state["picked"]
    _use(app, "demo")
    assert [row["name"] for row in app.session_state["picked"]] == ["Second", "First"]


def test_undo_restores_a_known_unavailable_selection_for_revalidation(monkeypatch):
    draft = {"ids": ["a", "missing"], "revision": 0, "unavailable": {"missing"}}
    monkeypatch.setattr(picker.st, "session_state", {"key-dataset-draft": draft})
    picker._exclude("key", "missing")
    assert not picker._blocked_structures(draft, draft["ids"], None, None)
    picker._undo_selection("key")
    assert draft["ids"] == ["a", "missing"]
    assert picker._blocked_structures(draft, draft["ids"], None, None) == {"missing"}
    assert "undo" not in draft
