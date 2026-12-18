"""Access filters operate exclusively over authorised datasets."""
import json

from mn_molecular_design_studio import auth, datasets, workspace
from test_database_browser import OTHER, USER, database
from test_database_workspace import _library
from test_dataset_access import _share, ADMIN
from test_dataset_sharing_ui import _app


def _folders(app):
    assert not app.exception
    for component in app.get("component_instance"):
        if "datasets-tree" in component.proto.id:
            return [leaf for node in json.loads(component.proto.json_args)["nodes"] for leaf in node["children"]]
    return []


def _add(database, user, name, visibility="personal", projects=(), *, results=False):
    origin = datasets.input_origin(user, source_kind="results" if results else "imported")
    saved = _library(database, user=user, name=name, origin=origin)
    group = database.group(saved["group_id"], user)
    return _share(database, group, visibility, projects, actor=ADMIN) if visibility != "personal" else group


def test_visibility_counts_are_authorised_and_ownership_is_independent(database, monkeypatch):
    project = workspace.create_project("Team", owner_id=USER["id"])
    pid = project["id"]
    student = dict(OTHER, _cluster_project_ids=[pid])
    monkeypatch.setattr(auth, "list_users", lambda: [{"id": USER["id"], "display_name": "Instructor"}])
    _add(database, USER, "Private")
    _add(database, USER, "Public", "lab")
    _add(database, USER, "Team inputs", "project", [pid])
    _add(database, student, "My inputs", "project", [pid])
    _add(database, student, "My work")
    app = _app(database, student, [project])
    assert app.segmented_control(key="datasets-visibility").options == [
        "All · 4", "Personal · 1", "Project · 2", "Lab · 1"]
    assert {x["label"] for x in _folders(app)} == {"My inputs", "Team inputs", "Public", "My work"}
    app.segmented_control(key="datasets-visibility").set_value("project").run()
    app.toggle(key="datasets-mine").set_value(True).run()
    item, = _folders(app)
    assert (item["owner"], item["access"], item["label"]) == ("You", "project", "My inputs")
    app.text_input(key="datasets-member-query").set_value("Instructor").run()
    assert not _folders(app)
    app.button(key="datasets-clear-filters").click().run()
    assert {x["label"] for x in _folders(app)} == {"Public", "Team inputs"}
    assert app.text_input(key="datasets-member-query").value == "Instructor"
    outside = _app(database, dict(OTHER, id="d" * 32))
    assert outside.segmented_control(key="datasets-visibility").options == [
        "All · 1", "Personal · 0", "Project · 0", "Lab · 1"]
    outside.segmented_control(key="datasets-visibility").set_value("project").run()
    assert not _folders(outside) and not outside.dataframe


def test_admin_can_limit_personal_to_own_and_open_shared_link(database):
    _add(database, ADMIN, "Mine")
    _add(database, OTHER, "Another owner")
    lab = _add(database, OTHER, "Standard", "lab")
    app = _app(database, ADMIN)
    app.segmented_control(key="datasets-visibility").set_value("personal").run()
    assert {x["label"] for x in _folders(app)} == {"Mine", "Another owner"}
    app.toggle(key="datasets-mine").set_value(True).run()
    assert [x["label"] for x in _folders(app)] == ["Mine"]
    app.session_state["datasets-open-group"] = lab["id"]
    app.run()
    assert not app.exception and app.session_state["datasets-selected"] == lab["id"]
    assert not app.toggle(key="datasets-mine").value
    assert app.segmented_control(key="datasets-visibility").value == "all"
