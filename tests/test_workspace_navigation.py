"""Cross-section defaults, deep links and student return paths."""
import streamlit as st
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import navigation, project_context as context


PROJECTS = [{"id": "p", "name": "Alpha"}, {"id": "q", "name": "Beta"}]
USER = {"id": "student", "role": "user"}


def test_project_choice_is_per_viewer_and_all_projects_is_an_explicit_choice():
    state = {}
    archived = dict(PROJECTS[1], archived_at="yesterday")
    assert context.resolve(state, "student", [PROJECTS[0], archived]) == "p"
    context.request(state, "")
    assert context.resolve(state, "student", PROJECTS[:1]) == ""
    assert context.resolve(state, "instructor", PROJECTS) == ""
    context.request(state, "q")
    assert context.resolve(state, "instructor", PROJECTS) == "q"
    assert context.resolve(state, "other", PROJECTS[:1]) == "p"
    assert context.resolve(state, "other", []) == ""
    context.request(state, "p")
    assert context.resolve(state, "other", [dict(PROJECTS[0], lifecycle={"status": "preparing"})]) == ""


def test_recheck_memberships_before_restoring_a_draft_or_selection():
    state = {}
    context.resolve(state, "student", PROJECTS)
    context.request(state, "q")
    context.resolve(state, "student", PROJECTS)
    context.default_project(state, "visual-pipeline-project-id", ["", "p", "q"])
    assert state["visual-pipeline-project-id"] == "q"
    state.update({"datasets-page-selection": {"ids": ["one"]}, "data-browser-page-selection": {"ids": ["two"]},
                  "workspace-return": [("student", "Pipelines", "Datasets")]})
    assert context.resolve(state, "student", PROJECTS[:1]) == ""
    context.default_project(state, "visual-pipeline-project-id", ["", "p"])
    assert state["visual-pipeline-project-id"] == ""
    assert not any(key in state for key in ("datasets-page-selection", "data-browser-page-selection", "workspace-return"))


def test_local_filters_are_not_reapplied_and_specific_source_requests_take_priority(monkeypatch):
    state = {}
    monkeypatch.setattr(st, "session_state", state)
    context.resolve(state, "student", PROJECTS)
    context.request(state, "p")
    context.resolve(state, "student", PROJECTS)
    for page in ("Datasets", "My runs", "Data Browser"):
        context.apply_scope(state, page)
    assert state["datasets-project"] == state["saved-selection-project"] == "p"
    assert state["cluster-results-project"] == state["results-project-filter"] == "p"
    assert state.pop("workspace-browser-filter") == "p"
    state["datasets-project"] = ""
    state["results-project-filter"] = ""
    state["results-search"] = "student run"
    state["results-selected-jobs"] = {"job": {}}
    for page in ("Datasets", "My runs", "Data Browser"):
        context.apply_scope(state, page)
    assert state["datasets-project"] == state["results-project-filter"] == ""
    assert state["results-search"] == "student run" and state["results-selected-jobs"]
    assert "workspace-browser-filter" not in state
    context.request(state, "q")
    context.resolve(state, "student", PROJECTS)
    state["data-browser-open"] = {"group_id": "specific"}
    context.apply_scope(state, "Data Browser")
    assert "workspace-browser-filter" not in state
    context.apply_scope(state, "My runs")
    assert not state["results-selected-jobs"] and state["results-project-filter"] == "q"


def test_selection_handoff_preserves_the_original_library_and_returns_once():
    state = {"page": "Datasets", "datasets-page-selection": {"ids": ["checked"]}}
    context.resolve(state, "student", PROJECTS)
    navigation.track_workspace(state, USER)
    state["page"] = "Workflow setup"
    navigation.track_workspace(state, USER)
    context.request(state, "q")
    context.resolve(state, "student", PROJECTS)
    assert state["datasets-page-selection"]["ids"] == ["checked"]
    assert state["workspace-return"] == [("student", "Workflow setup", "Datasets")]
    state["page"] = "Datasets"
    navigation.track_workspace(state, USER)
    assert not state.get("workspace-return")


def test_sidebar_and_setup_follow_the_same_project_across_page_changes():
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio import project_context as context
s = st.session_state
s.setdefault("page", "Pipelines")
context.render({USER!r}, {PROJECTS!r})
context.default_project(s, "step-project", ["", "p", "q"])
st.selectbox("Project", ["", "p", "q"], key="step-project",
             on_change=lambda: context.request(s, s["step-project"]))
""").run()
    app.selectbox(key="workspace-project-choice").set_value("q").run()
    assert not app.exception and app.selectbox(key="step-project").value == "q"
    app.selectbox(key="step-project").set_value("p").run()
    assert not app.exception and app.selectbox(key="workspace-project-choice").value == "p"


def test_private_input_review_never_calls_it_a_run_or_discloses_inaccessible_names(tmp_path):
    import json
    from mn_molecular_design_studio.pipeline_run_preview import _saved_input
    from mn_molecular_design_studio.selection_inputs import GROUP

    folder = tmp_path / GROUP / ("a" * 32)
    folder.mkdir(parents=True)
    metadata = folder / "selection_snapshot.json"
    metadata.write_text(json.dumps({"molecule_ids": ["one"], "molecules": [{"id": "one", "name": "Example"}]}))
    params = {"source_run_dir": str(folder)}
    _, denied = _saved_input("molecule_source", params, lambda *args: None, {})
    assert denied.unavailable and not denied.labels
    _, allowed = _saved_input("molecule_source", params, lambda *args: metadata, {})
    assert allowed.summary == "1 molecule · Private input" and allowed.labels == ("Example",)
