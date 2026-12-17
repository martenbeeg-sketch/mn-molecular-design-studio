"""Compound choices keep source identities scoped to the selected dataset."""
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import ligand_compounds
from mn_molecular_design_studio.auth import user_input_root
from test_database_browser import database
from test_molecular_database import A, B


def _sample(name, identifier, value):
    return {"name": name, "components": [{"chain": "L", "type": "small_molecule", "smiles": "CCO"}],
            "metadata": {"compound_id": identifier, "measurement": value}}


def test_group_snapshot_keeps_own_identifiers_and_properties(database):
    one = database.import_records(A, [_sample("First", "001", 0)], name="First set")
    two = database.import_records(A, [_sample("Other", "009", 8)], name="Other set")
    assert one["molecule_ids"] == two["molecule_ids"]
    assert {row["name"] for row in database.compound_groups(A)} == {"First set", "Other set"}
    assert not (user_input_root(A["id"]) / "database_selections").exists()
    options = {row["name"]: row for row in database.compound_options(A)}
    for group, identifier, name, measurement in (("First set", "001", "First", 0), ("Other set", "009", "Other", 8)):
        row, = ligand_compounds.load_compound_set(Path(options[group]["path"]))["compounds"]
        assert (row["compound_id"], row["compound_name"], row["properties"]["measurement"]) == (identifier, name, measurement)
    snapshot = database.compound_group_snapshot(A, one["group_id"], project_id="project-1")
    assert snapshot["path"] != options["First set"]["path"]
    assert database.compound_group_snapshot(A, one["group_id"], project_id="project-1") == snapshot
    database.remove_from_group(A, one["group_id"], one["molecule_ids"])
    frozen = ligand_compounds.load_compound_set(Path(snapshot["path"]))
    assert frozen["project_id"] == "project-1"
    assert frozen["compounds"][0]["compound_id"] == "001"


def test_compound_choices_require_access_and_unmixed_members(database):
    record = _sample("First", "001", 0)
    private = database.import_records(A, [record], name="Private")
    mixed = database.import_records(A, [record, {"name": "Second", "components": [
        {"chain": "A", "type": "protein", "sequence": "ACDE"}]}], name="Mixed")
    assert [row["id"] for row in database.compound_groups(A)] == [private["group_id"]]
    assert not database.compound_groups(B)
    with pytest.raises(PermissionError):
        database.compound_group_snapshot(B, private["group_id"])
    with pytest.raises(PermissionError):
        database.compound_group_snapshot(A, private["group_id"], project_id="other-project")
    with pytest.raises(ValueError, match="only compounds"):
        database.compound_group_snapshot(A, mixed["group_id"])


def test_selecting_a_dataset_only_writes_a_snapshot_on_apply(database, monkeypatch):
    group = database.import_records(A, [_sample("First", "001", 0)], name="Input records")
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _compound_set_choice
node = dict(id="input", data=dict(params=dict(compound_set_file="previous.json")))
values, snapshot = _compound_set_choice(node, {A!r}, "project-1", "test")
if st.button("Apply"):
    st.session_state["path"] = snapshot() if snapshot else values["input"]["compound_set_file"]
""").run()
    next(button for button in app.button if button.label == "Apply").click().run()
    assert app.session_state["path"] == "previous.json"
    from test_pipeline_saved_inputs import _open, _use
    _open(app, "test-compounds")
    app.checkbox(key="test-compounds-whole-"+group["group_id"]).check()
    _open(app, "test-compounds")
    _use(app, "test-compounds")
    assert not app.exception
    assert not (user_input_root(A["id"]) / "database_selections").exists()
    next(button for button in app.button if button.label == "Apply").click().run()
    assert not app.exception
    frozen = ligand_compounds.load_compound_set(Path(app.session_state["path"]))
    assert (frozen["project_id"], frozen["name"]) == ("project-1", "Input records")
