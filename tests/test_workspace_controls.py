"""Presentation must follow the chosen view without silently changing work or access."""
from streamlit.testing.v1 import AppTest


def test_switch_to_compact_closes_advanced_library_section_without_touching_graph():
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_library
from mn_molecular_design_studio.tool_levels import BASIC
st.session_state.setdefault("test-graph", {"id":"draft", "name":"New pipeline", "nodes":[]})
_render_pipeline_library("test", "owner", "project", [], [], [], None, None, None,
                         preset={"level": BASIC} if st.session_state["compact"] else None)
""")
    app.session_state["compact"] = True
    app.session_state["test-library-section"] = "Row cleanup"
    app.run()
    assert not app.exception
    library = app.segmented_control(key="test-library-section")
    assert library.options == ["Saved pipelines", "Templates", "Runs", "Trash"]
    assert library.value == "Saved pipelines" and app.session_state["test-graph"]["id"] == "draft"
    app.session_state["compact"] = False
    app.run()
    assert not app.exception
    assert "Capabilities" in app.segmented_control(key="test-library-section").options


def test_compact_keeps_recovery_without_displaying_the_technical_expander():
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.calculation_ui import guide
guide("failed", "The input is unavailable", reference="task/id", compact=st.session_state["compact"])
""")
    for compact in (True, False):
        app.session_state["compact"] = compact
        app.run()
        assert not app.exception and app.error
        assert app.button(key="failure-logs-task/id") and app.button(key="failure-details-task/id")
        assert any(p.label == "Technical details" for p in app.expander) != compact


def test_filtered_history_can_still_be_closed_in_compact(tmp_path, monkeypatch):
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(tmp_path))
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.database_actions_ui import render_library_actions
from mn_molecular_design_studio.molecular_database import MolecularDatabase
render_library_actions(MolecularDatabase(), {"id":"student"}, [], browser_only=True, compact=st.session_state["compact"])
""")
    app.session_state["compact"] = True
    app.run()
    assert not app.exception and not app.checkbox
    app.session_state["compact"] = False
    app.run()
    app.checkbox(key="data-browser-indexed-history").check().run()
    app.session_state["compact"] = True
    app.run()
    assert app.checkbox(key="data-browser-indexed-history").value
    app.checkbox(key="data-browser-indexed-history").uncheck().run()
    assert not app.exception and not app.checkbox
