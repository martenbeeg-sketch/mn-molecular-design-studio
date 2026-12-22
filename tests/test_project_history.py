"""Only verified, visible Data Browser records can extend project history."""

from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import browser_shortlist as lists
from test_database_browser import USER, OTHER, database, _import
from test_database_workspace import _app as browser
from test_datasets import projects


def _app(database, monkeypatch, user, pid, jobs=()):
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.project_history_ui import render
from mn_molecular_design_studio.projects import project_inventory
project = {{"id": {pid!r}, "name": "Research"}}
activity = project_inventory([project], {jobs!r}, [])[project["id"]]["activity"]
render({user!r}, project, [project], activity)
""", default_timeout=20).run()
    assert not app.exception
    return app


def test_results_join_saved_runs_only_for_same_project_station_task_and_owner(database, monkeypatch):
    first, second = projects()
    owner = dict(USER, _cluster_project_ids=[first, second])
    _import(database, user=owner, project_id=first, origin={"source_node": "peer"})
    _import(database, user=owner, project_id=second, run_id="different-project")
    base = dict(run_id="run-1", task_group="design", status="completed", project_id=first, owner_id=USER["id"],
                node_id="peer", tool="generator", job_code="A1", campaign_name="Same name")
    for difference in ({"node_id": "other"}, {"task_group": "analysis"}, {"owner_id": OTHER["id"]}):
        app = _app(database, monkeypatch, owner, first, [{**base, **difference}])
        assert app.selectbox(key="project-history-kind-" + first).options[0] == "All · 2"
    app = _app(database, monkeypatch, owner, first, [base])
    assert app.selectbox(key="project-history-kind-" + first).options[0] == "All · 1"
    next(b for b in app.button if b.label == "Open Data Browser").click().run()
    route = app.session_state["data-browser-open"]
    assert route["project_id"] == first and route["campaign"]
    assert app.session_state["project-origin"] == (USER["id"], first)
    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda u: [first, second])
    result = browser(database, monkeypatch, projects=[dict(id=first, name="Research")], state={"data-browser-open": route})
    assert not result.exception
    assert result.session_state["data-browser-scope"] == "campaign:" + route["campaign"]
    assert result.session_state["data-browser-home"]["project"] == "project:" + first


def test_only_project_tagged_private_lists_and_no_silent_substitution(database, monkeypatch):
    first, second = projects()
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(database.root.parent / "cluster"))
    monkeypatch.setattr(lists.sync, "enabled", lambda db: False)
    _import(database, project_id=first, user=dict(USER, _cluster_project_ids=[first]))
    for who, name, pid in [(USER, "A", second), (USER, "B", first), (OTHER, "C", first)]:
        lists.save(database, who, name, [lists.result("model")], project=pid, question="Private question")
    app = _app(database, monkeypatch, dict(USER, _cluster_project_ids=[first]), first)
    app.selectbox(key="project-history-kind-" + first).set_value("Shortlists").run()
    assert [t.value for t in app.text] == ["B"]
    next(b for b in app.button if b.label == "Review shortlist").click().run()
    route = app.session_state["data-browser-open"]
    args = dict(state={"data-browser-open": route}, projects=[dict(id=first, name="Research")])
    result = browser(database, monkeypatch, **args)
    assert not result.exception
    assert result.selectbox(key="browser-shortlist-name").value == "B"
    assert "browser-shortlist" not in result.session_state
    lists.delete(database, USER, "B", expected=route["shortlist"])
    result = browser(database, monkeypatch, **args)
    assert not result.exception
    assert any("no longer available" in w.value for w in result.warning)


def test_analysis_drilldown_preserves_project_and_excludes_hidden_jobs(database, monkeypatch):
    first, _ = projects()
    job = dict(run_id="p", task_group="campaign", status="completed", project_id=first, tool="visual_pipeline")
    child = dict(job, run_id="c", task_group="analysis", tool="analysis.first", parent_run_id="p")
    app = _app(database, monkeypatch, USER, first, [job, child, dict(child, run_id="h", hidden=True)])
    app.selectbox(key="project-history-kind-" + first).set_value("Analyses").run()
    assert len(next(box for box in app.selectbox if box.label == "Analysis").options) == 1
    next(b for b in app.button if b.label == "View analysis").click().run()
    assert app.session_state["selected-job-reference"] == "analysis/c"
    assert app.session_state["results-project-filter"] == first


def test_captured_tool_inputs_are_not_labeled_as_registered_results(database, monkeypatch):
    first, _ = projects()
    owner = dict(USER, _cluster_project_ids=[first])
    _import(database, project_id=first, user=owner, method="tool_inputs", kind="reference", origin={"type": "job"})
    app = _app(database, monkeypatch, owner, first)
    assert "Data Browser · 0" in app.selectbox(key="project-history-kind-" + first).options
    assert not any(b.label == "Open Data Browser" for b in app.button)
