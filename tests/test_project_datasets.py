"""Project summaries use exactly the viewer's accessible reusable datasets."""
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import datasets, datasets_ui
from test_database_browser import USER, OTHER, database, _import
from test_dataset_access import _library, _share, ADMIN
from test_datasets import projects


def _app(database, monkeypatch, user, project, *, read_only=True):
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.projects_ui import render_projects
render_projects({user!r}, [{{"id": {project!r}, "name": "Research"}}],
    load_inventory=lambda: {{"jobs": [], "collections": []}}, on_create=lambda: None,
    on_results=lambda p: None, on_database=lambda p: None, read_only={read_only!r},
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
    from test_database_workspace import _app as library_app
    from mn_molecular_design_studio import navigation

    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda u: [first])
    route = {}
    navigation.open_project_datasets(route, first, group_id=saved["id"])
    browser = library_app(database, monkeypatch, state=route, inputs=True, projects=[{"id": first, "name": "Research"}])
    assert not browser.exception
    assert browser.session_state["saved-selection-group"] == saved["id"]
    assert browser.session_state["saved-selection-project"] == first


def test_failed_dataset_lookup_is_not_a_zero_count(database, monkeypatch):
    def unavailable(*args):
        raise OSError("Offline")

    monkeypatch.setattr(datasets_ui, "project_datasets", unavailable)
    app = _app(database, monkeypatch, USER, "p")
    assert not app.exception
    assert app.button(key="projects-datasets").label == "Datasets"
    assert any("could not be counted" in warning.value for warning in app.warning)


def test_link_and_unlink_preserve_personal_visibility_members_and_other_projects(database, monkeypatch):
    first, second = projects()
    owner = dict(USER, _cluster_project_ids=[first, second])
    reader = dict(OTHER, _cluster_project_ids=[first])
    group = _library(database, owner, [second])
    app = _app(database, monkeypatch, owner, first, read_only=False)
    app.segmented_control(key="project-section-" + first).set_value("Datasets").run()
    app.selectbox(key="project-link-choice-" + first).set_value(group["id"]).run()
    next(b for b in app.button if b.label == "Link dataset").click().run()
    assert not app.exception
    linked, = datasets.catalog(database, owner, project_id=first)
    assert linked["id"] == group["id"] and linked["visibility"] == "personal" and linked["molecule_count"] == 1
    assert linked["project_references"] == sorted([first, second])
    assert not datasets.catalog(database, reader)
    next(b for b in app.button if b.label == "Remove reference").click().run()
    assert not app.exception
    remaining, = datasets.catalog(database, owner)
    assert remaining["id"] == group["id"] and remaining["project_references"] == [second]
    assert remaining["molecule_count"] == 1 and not datasets.catalog(database, reader)


def test_reader_can_open_shared_collection_without_changing_links(database, monkeypatch):
    first, _ = projects()
    owner = dict(USER, _cluster_project_ids=[first])
    group = _library(database, owner)
    _share(database, group, "project", [first], owner)
    reader = dict(OTHER, _cluster_project_ids=[first])
    app = _app(database, monkeypatch, reader, first, read_only=False)
    app.segmented_control(key="project-section-" + first).set_value("Datasets").run()
    assert not app.exception
    assert not any(b.label in {"Link dataset", "Remove reference"} for b in app.button)
    app.button(key="project-open-dataset").click().run()
    assert app.session_state["datasets-open-group"] == group["id"]
    assert app.session_state["datasets-project"] == first


def test_prepared_input_opens_exact_version_and_never_substitutes_a_missing_one(database, monkeypatch):
    from test_dataset_preparations import _prepared
    from test_database_workspace import _app as library_app

    first, _ = projects()
    owner = dict(USER, _cluster_project_ids=[first])
    gid, mid, sid = _prepared(database, user=owner)
    group = database.group(gid, owner)
    datasets.save_project_references(database, owner, gid, [first], expected_revision=datasets.source_revision(group))
    app = _app(database, monkeypatch, owner, first)
    app.segmented_control(key="project-section-" + first).set_value("Datasets").run()
    assert not app.exception and any("1 with preparation history" in c.value for c in app.caption)
    app.button(key="project-view-version").click().run()
    assert app.session_state["datasets-request-version"] == (gid, mid, sid)
    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda u: [first])
    state = {k: app.session_state[k] for k in ("datasets-request-version", "datasets-open-group", "datasets-open-project")}
    project = {"id": first, "name": "Research"}
    preview = library_app(database, monkeypatch, state=state, inputs=True, projects=[project])
    assert not preview.exception and preview.session_state["datasets-project-model"] == (gid, mid, sid)
    assert any("structure selected in Projects" in c.value for c in preview.caption)
    state["datasets-request-version"] = (gid, mid, "missing")
    missing = library_app(database, monkeypatch, state=state, inputs=True, projects=[project])
    assert not missing.exception
    assert any("no longer available" in w.value for w in missing.warning)
    assert not any("Prepare structure" in b.label for b in missing.button)
