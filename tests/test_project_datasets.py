"""Project summaries use exactly the viewer's accessible reusable datasets."""
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import datasets, datasets_ui
from test_database_browser import USER, OTHER, database, _import
from test_dataset_access import _library, _share, ADMIN
from test_datasets import projects


def _app(database, monkeypatch, user, project):
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.projects_ui import render_projects
render_projects({user!r}, [{{"id": {project!r}, "name": "Research"}}],
    load_inventory=lambda: {{"jobs": [], "collections": []}}, on_create=lambda: None,
    on_results=lambda p: None, on_database=lambda p: None, read_only=True,
    on_datasets=lambda p: st.session_state.update(opened=p))
""", default_timeout=20)
    app.session_state["projects-focus"] = project
    return app.run()


def test_reference_does_not_grant_access_and_revocation_refreshes_the_project(database, monkeypatch):
    first, second = projects()
    owner = dict(USER, _cluster_project_ids=[first, second])
    reader = dict(OTHER, _cluster_project_ids=[first])
    group = _library(database, owner, [first])
    app = _app(database, monkeypatch, reader, first)
    assert not app.exception
    assert app.button(key="projects-datasets").label == "Datasets · 0"
    assert not app.dataframe
    shared = _share(database, group, "project", [first], owner)
    app.run()
    assert app.button(key="projects-datasets").label == "Datasets · 1"
    assert app.dataframe[0].value.to_dict("records") == [{
        "Dataset": "Reusable", "Members": 1, "Access": "Project", "Connection": "Reference · Shared with project",
    }]
    app.button(key="projects-datasets").click().run()
    assert app.session_state["opened"] == first
    _share(database, shared, "personal", actor=owner)
    app.run()
    assert not app.exception and not app.dataframe
    assert app.button(key="projects-datasets").label == "Datasets · 0"
    own = _app(database, monkeypatch, owner, first)
    assert own.dataframe[0].value["Access"].tolist() == ["Personal"]
    assert own.dataframe[0].value["Connection"].tolist() == ["Reference"]
    assert not own.session_state["projects-inventory"]["data"]["collections"]


def test_source_result_dataset_shows_once_without_exposing_automatic_collections(database, monkeypatch):
    first, second = projects()
    owner = dict(USER, _cluster_project_ids=[first, second])
    result = _import(database, user=owner, project_id=first)
    mid, = result["molecule_ids"]
    gid = result["group_id"]
    provenance = datasets.result_provenance([{
        "result": {"molecule_id": mid, "group_id": gid, "run_key": "selected-run"},
        "outcome": {"outcome_kind": "Design"}}])
    saved = datasets.create_dataset(database, owner, "Selection", molecule_ids=[mid], source_groups={mid: gid},
                                    from_results=True, **provenance)
    _share(database, saved, "lab", actor=ADMIN)
    app = _app(database, monkeypatch, dict(OTHER, _cluster_project_ids=[first]), first)
    assert not app.exception
    assert app.dataframe[0].value.to_dict("records") == [{
        "Dataset": "Selection", "Members": 1, "Access": "Lab", "Connection": "Source of results",
    }]
    assert _app(database, monkeypatch, owner, second).button(key="projects-datasets").label == "Datasets · 0"


def test_failed_dataset_lookup_is_not_a_zero_count(database, monkeypatch):
    def unavailable(*args):
        raise OSError("Offline")

    monkeypatch.setattr(datasets_ui, "project_datasets", unavailable)
    app = _app(database, monkeypatch, USER, "p")
    assert not app.exception
    assert app.button(key="projects-datasets").label == "Datasets"
    assert any("could not be counted" in warning.value for warning in app.warning)
