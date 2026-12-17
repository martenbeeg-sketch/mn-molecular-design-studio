"""Usability regressions use temporary drafts and no real submissions."""
import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio.pipeline_starters import starter_choices, start_pipeline


def test_starters_check_method_sources_adapter_and_results_in_current_view():
    required = ["sequence_set_input", "compound_set_input", "cofold_input", "boltz2", "results"]
    view = {"nodes": required}
    assert starter_choices(view)["pairs"] == ["boltz2"]
    for missing in required:
        other = {"nodes": [k for k in required if k != missing]}
        assert "pairs" not in starter_choices(other)
        with pytest.raises(ValueError, match="unavailable"):
            start_pipeline(other, "pairs", "boltz2")
    graph = start_pipeline(view, "pairs", "boltz2")
    assert [n["data"]["kind"] for n in graph["nodes"]] == required
    assert graph["nodes"][2]["data"]["params"]["task_type"] == "protein_ligand"
    assert [e["targetHandle"] for e in graph["edges"]] == ["sequences", "compounds", "in", "in"]
    assert graph["edges"][2]["source"] == graph["nodes"][2]["id"]


def test_starters_respect_fixed_target_and_docking_roles():
    view = {"nodes": ["target", "sequence_set_input", "compound_set_input", "cofold_input",
                      "af2", "tile_docking_rosetta_ligand", "results"]}
    choices = starter_choices(view)
    assert "partners" not in choices
    assert choices["partner"] == ["af2"]
    graph = start_pipeline(view, "docking", "tile_docking_rosetta_ligand")
    assert [e["targetHandle"] for e in graph["edges"]] == ["target", "compounds", "in"]


def test_beginner_can_start_a_connected_draft_and_open_the_first_input():
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_blocks import blank_program
from mn_molecular_design_studio.pipeline_graph_ui import _show_guided_pipeline_setup
if "test-graph" not in st.session_state:
    st.session_state["test-graph"] = dict(blank_program(), id="blank")
    st.session_state["test-guided-open"] = "blank"
view = {"level": "Beginner", "nodes": ["structure_set_input", "tile_tmol", "results"]}
_show_guided_pipeline_setup("test", st.session_state["test-graph"], None, None, view)
""").run()
    assert not app.exception
    assert app.selectbox[0].options == ["Saved structures"]
    app.selectbox[0].select("structures").run()
    assert not app.exception
    assert "Results" in app.text[0].value
    app.button(key="test-guided-blank-start").click().run()
    assert not app.exception
    draft = app.session_state["test-graph"]
    assert draft["id"] == "blank" and len(draft["edges"]) == 2
    assert app.session_state["test-editor"]["node_id"] == draft["nodes"][0]["id"]
