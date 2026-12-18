from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import workspace


def _app(tmp_path, monkeypatch):
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(tmp_path))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(tmp_path))
    monkeypatch.delenv("MDS_READ_ONLY_PREVIEW", raising=False)
    return AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio import workspace
from mn_molecular_design_studio.dataset_modelling_ui import _preparation_project
projects = workspace.load_organization()["projects"]
st.slider("Keep", 202, 460, (202, 460), key="keep")
selected = _preparation_project({"role": "admin", "id": "test-owner"}, projects, [], "test")
st.session_state["selected"] = selected
st.button("Run preparation", disabled=not selected)
""").run()


def _click(app, label):
    next(b for b in app.button if b.label == label).click().run()
    assert not app.exception


def test_create_first_project_then_choose_another_without_losing_trim(tmp_path, monkeypatch):
    app = _app(tmp_path, monkeypatch)
    assert not app.exception and not app.selectbox
    app.slider[0].set_value((247, 460)).run()
    _click(app, "Create project")
    assert app.error and not app.session_state["selected"]
    app.text_input[0].set_value("My new project")
    _click(app, "Create project")
    first, = workspace.load_organization()["projects"]
    assert first["created_by"] == "test-owner" and app.session_state["selected"] == first["id"]
    _click(app, "New project")
    app.text_input[0].set_value("My new project")
    _click(app, "Create project")
    assert app.error and "already exists" in app.error[0].value
    app.text_input[0].set_value("Second project")
    _click(app, "Create project")
    _, second = workspace.load_organization()["projects"]
    assert app.session_state["selected"] == second["id"]
    _click(app, "New project")
    _click(app, "Cancel")
    assert app.session_state["selected"] == second["id"]
    assert app.slider[0].value == (247, 460)


def test_locked_deleted_and_archived_projects_are_unavailable():
    app = AppTest.from_string("""
from mn_molecular_design_studio.dataset_modelling_ui import _preparation_project
projects = [{"name": "Active", "id": "a"}, {"name": "Archived", "id": "b", "archived_at": "y"},
            {"name": "Deleted", "id": "c", "deleted_at": "y"},
            {"name": "Cleanup", "id": "d", "lifecycle": {"status": "preparing"}}]
_preparation_project({}, projects, ["b", "d"], "test")
""").run()
    assert app.selectbox[0].options == ["Active"] and app.selectbox[0].value is None
