"""Cross-account template tests against an isolated API, project and gallery."""
import copy
import json

import pytest

from mn_molecular_design_studio import auth, pipeline_graph as graphs, pipeline_template_library as library
from test_api_integrations import api_data, headers


BASE = "/api/v1/pipelines/template-library"
SHARED = "/api/v1/pipelines/shared-templates"


@pytest.mark.parametrize("kind,field", [
    ("foundry_mpnn", "pack_side_chains"), ("ligandmpnn", "pack_side_chains"),
    ("boltzgen", "yaml_protocol"), ("boltzgen_generator", "yaml_protocol"),
    ("tile_design_boltzgen_mimosa", "yaml_protocol"), ("tile_design_boltzgen_tasks", "yaml_protocol"),
    ("tile_detection_scannet", "use_msa"), ("tile_bioemu2_cuda", "use_cached_msa"),
    ("tile_design_bindcraft", "max_trajectories"), ("tile_design_freebindcraft", "max_trajectories"),
    ("tile_design_rfantibody", "save_trajectories"), ("tile_design_rfantibody_mimosa", "save_trajectories"),
    ("tile_library_centroids", "source_sample_size"), ("tile_library_centroids", "target_reduction_factor"),
])
def test_method_settings_survive_template_round_trip(kind, field, monkeypatch, tmp_path):
    from mn_molecular_design_studio import pipeline_blocks as blocks, pipeline_tile_workflows as tiles

    monkeypatch.setattr(graphs, "app_home", lambda: tmp_path)
    graph, _ = blocks.add_block(blocks.blank_program(), kind)
    tile = tiles.TILES.get(kind)
    fields = tiles.parameter_descriptors(tile.workflow) if tile else graphs.NODE_CATALOG[kind]["fields"]
    default = next(f["default"] for f in fields if f["name"] == field)
    value = (graphs._BOLTZGEN_PROTOCOLS[1] if field == "yaml_protocol"
             else not default if type(default) is bool else default + 1)

    def settings(draft):
        params = draft["nodes"][0]["data"]["params"]
        return params["workflow_parameters"] if tile else params

    settings(graph)[field] = value
    actor = {"id": "test-owner"}
    original = copy.deepcopy(graph)
    saved = library.save(actor, scope="personal", name="Example", graph=graph)
    assert settings(library.use(actor, "personal", saved["id"]))[field] == value
    shared = graphs.save_shared_pipeline_template(graph, name="Lab example")
    assert settings(graphs.use_shared_pipeline_template(shared["id"]))[field] == value
    assert graph == original


def test_typed_method_exceptions_never_exempt_selections_or_private_payloads():
    fields = [{"name": "workflow_parameters", "type": "object"}]
    workflow = [{"name": k, "type": t} for k, t in (
        ("use_msa", "bool"), ("yaml_protocol", "str"), ("center_x", "float"),
        ("import_to_database", "bool"), ("accept_alphafold3_terms", "bool"))]
    params = {"workflow_parameters": {"use_msa": "/private/file", "yaml_protocol": "private",
              "center_x": 123, "import_to_database": True, "accept_alphafold3_terms": True,
              "options": {"pack_side_chains": "private", "yaml_protocol": "private"}}}
    assert graphs._template_settings(params, fields=fields, workflow_fields=workflow) == {
        "workflow_parameters": {"options": {}}}


def source():
    graph = graphs.use_shared_pipeline_template("sequence_compound_pairs")
    graph["name"] = "PRIVATE source"
    graph["nodes"][0]["data"].update(label="PRIVATE source label", description="PRIVATE note")
    graph["nodes"][0]["data"]["params"]["sequences"] = ">PRIVATE\nACDE"
    graph["nodes"][1]["data"]["params"]["compound_set_file"] = "/PRIVATE/example.smi"
    graph["layout_groups"] = [{"id": "group-1", "name": "PRIVATE group",
                               "members": [node["id"] for node in graph["nodes"][:2]]}]
    graph["task_configuration"] = {"inputs": {"sequence": "PRIVATE"}, "comment": "PRIVATE"}
    graph["nodes"][-2]["data"]["execution"] = {"mode": "sharded", "batch_size": 50}
    return graph


def test_personal_reuse_project_membership_and_withdrawal(api_data):
    client = api_data["client"]
    student, other = (headers(api_data, role) for role in ["student", "other"])
    project = api_data["project"]["id"]
    personal = {"scope": "personal"}
    shared = {"scope": "project", "project_id": project}
    graph = source()
    payload = {"name": "Pairs", "graph": graph}

    def publish(scope, **extra):
        return client.post(BASE + "/save", json={**payload, **scope, **extra}, headers=student)

    def items(scope, actor):
        return client.get(BASE, params=scope, headers=actor).json()["items"]

    assert publish(personal, owner_id=api_data["other"]["id"]).status_code == 422
    assert publish(personal, project_id=project).status_code == 422
    assert publish({"scope": "project"}).status_code == 422
    assert publish({"scope": "lab"}).status_code == 403
    response = publish(personal)
    assert response.status_code == 200, response.text
    private = response.json()
    assert items(personal, student) == [private]
    assert not items(personal, {}) and not items(personal, other)
    assert publish(personal).json() == private
    assert publish(personal, graph=graphs.new_graph("md_analysis")).status_code == 409
    private_path = BASE + "/" + private["id"] + "/use"
    assert client.post(private_path, json=personal).status_code == 404
    assert client.post(private_path, json=shared, headers=student).status_code == 404
    assert client.post(private_path, json=personal, headers=student).status_code == 200
    assert client.get(SHARED + "/" + private["id"]).status_code == 404

    team = publish(shared).json()
    path = BASE + "/" + team["id"] + "/use"
    assert items(shared, student) == [team] and team["mine"]
    assert items(shared, {}) == [dict(team, mine=False)]
    assert client.get(BASE, params=shared, headers=other).status_code == 403
    assert client.post(path, json=shared, headers=other).status_code == 403
    assert client.post(BASE + "/save", headers=other, json={**payload, **shared}).status_code == 403
    assert client.get(SHARED + "/" + team["id"], headers=other).status_code == 404
    first = client.post(path, json=shared).json()["graph"]
    second = client.post(path, json=shared).json()["graph"]
    assert len({first["id"], second["id"], graph["id"]}) == 3
    assert second["edges"] == graph["edges"]
    assert second["nodes"][-2]["data"]["execution"]["batch_size"] == 50
    assert "PRIVATE" not in json.dumps(first)
    for file in (graphs.app_home() / "pipelines" / "template-library").rglob("*.json"):
        assert "PRIVATE" not in file.read_text() and graph["id"] not in file.read_text()

    remove = {**shared, "template_id": team["id"], "expected_revision": team["revision"]}
    assert client.post(BASE + "/remove", json=remove).status_code == 403
    assert client.post(BASE + "/remove", json=dict(remove, expected_revision="old"), headers=student).status_code == 409
    auth.revoke_project_access(project, api_data["student"]["id"], actor=api_data["admin"])
    assert client.post(path, json=shared, headers=student).status_code == 403
    assert client.post(BASE + "/remove", json=remove, headers=student).status_code == 403
    assert items(personal, student) == [private]
    auth.grant_project_access(project, api_data["student"]["id"], actor=api_data["admin"])
    assert client.post(BASE + "/remove", json=remove, headers=student).status_code == 200
    assert not items(shared, {}) and client.post(path, json=shared).status_code == 404
    assert graphs.validate_graph(first, allow_incomplete=True)
    assert items(personal, student) == [private]


def test_lab_copy_uses_instructor_controls_and_preserves_original(api_data):
    client = api_data["client"]
    other = headers(api_data, "other")
    graph = source()
    original = copy.deepcopy(graph)
    published = library.save(api_data["admin"], scope="lab", name="Lab example", graph=graph)
    assert graph == original
    path = SHARED + "/" + published["id"]
    record = client.get(path, headers=other).json()
    assert record["name"] == "Lab example" and "PRIVATE" not in json.dumps(record)
    assert record["graph"]["id"] != original["id"]
    remove = {"scope": "lab", "template_id": published["id"], "expected_revision": published["revision"]}
    assert client.post(BASE + "/remove", json=remove, headers=other).status_code == 403
    assert client.post(BASE + "/remove", json=dict(remove, template_id="md_analysis")).status_code == 422
    assert client.post(BASE + "/remove", json=remove).status_code == 200
    assert client.get(path).status_code == 404
    assert client.get(SHARED + "/md_analysis").status_code == 200


def test_scoped_templates_ignore_bad_records_and_block_archived_projects(api_data, monkeypatch):
    user, project = api_data["student"], api_data["project"]
    root = library._root(user, "project", project["id"])
    root.mkdir(parents=True)
    (root / "broken.json").write_text("{}")
    saved = library.save(user, scope="project", project_id=project["id"], name="Test", graph=source())
    visible, broken = library.entries(user, "project", project["id"])
    assert visible == [saved] and broken == ["broken"]
    from mn_molecular_design_studio import workspace
    monkeypatch.setattr(workspace, "load_organization", lambda *_: {"projects": [dict(project, archived_at="2026")]})
    with pytest.raises(ValueError):
        library.save(user, scope="project", project_id=project["id"], name="Test", graph=source())


def test_gallery_limits_access_and_respects_presets_and_private_legacy_copies(api_data):
    from mn_molecular_design_studio.pipeline_templates import catalog

    project = api_data["project"]["id"]
    student, other = api_data["student"], api_data["other"]
    library.save(student, scope="personal", name="My pairs", graph=source())
    library.save(student, scope="project", project_id=project, name="Team pairs", graph=source())
    library.save(api_data["admin"], scope="lab", name="Lab pairs", graph=source())
    path = graphs.scope_root(student["id"], project) / "templates" / ("b" * 32 + ".json")
    path.parent.mkdir(parents=True)
    path.write_text(json.dumps(dict(id=path.stem, name="Legacy pairs", created_at="2025", graph=source())))

    def shown(user, project_id, preset=None):
        items, _ = catalog(user["id"], project_id, preset, user=user)
        return {item.name: item.origin for item in items if item.origin != "Studio"}

    assert shown(student, None) == {"My pairs": "Personal", "Lab pairs": "Lab"}
    assert shown(student, project) == {"My pairs": "Personal", "Team pairs": "Project",
                                       "Lab pairs": "Lab", "Legacy pairs": "Personal"}
    assert shown(other, project) == {"Lab pairs": "Lab"}
    assert shown(api_data["admin"], project) == {"Team pairs": "Project", "Lab pairs": "Lab"}
    assert not shown(student, project, {"nodes": ["results"]})
    auth.revoke_project_access(project, student["id"], actor=api_data["admin"])
    assert shown(student, project) == {"My pairs": "Personal", "Lab pairs": "Lab"}


def test_student_can_save_personal_template_and_share_separate_project_copy(api_data):
    from streamlit.testing.v1 import AppTest

    user = api_data["student"]
    project = api_data["project"]["id"]
    graphs.save_definition(source(), user["id"], project)
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder
from mn_molecular_design_studio import pipeline_template_library as library
user = {user!r}
def submit(path, payload):
    if path == "/api/v1/pipelines/template-library/save":
        assert "PRIVATE" not in str(payload)
        return library.save(user, **payload)
    assert path == "/api/v1/pipelines/template-library/remove"
    return library.remove(user, **payload)
render_pipeline_builder(owner_id=user["id"], database_user=user, project_selector=lambda _: {project!r},
                        submit_api=submit, search_jobs=lambda **kw: {{"items": []}})
""", default_timeout=10).run()
    prefix = "visual-pipeline-" + project

    def click(label):
        next(button for button in app.button if button.label == label).click().run()
        assert not app.exception and not app.error

    def publish(name):
        # A form sends the typed value and the click together, without a prior blur/Enter.
        next(field for field in app.text_input if field.label == "Template name").set_value(name)
        click("Save template")

    assert not app.exception
    click("Save as template…")
    control = prefix + "-template-source-scope"
    assert app.segmented_control(key=control).value == "Personal"
    assert app.segmented_control(key=control).options == ["Personal", "Project"]
    next(b for b in app.button if b.label == "Save template").click().run()
    assert [e.value for e in app.error] == ["Enter a template name."]
    assert not library.entries(user, "personal")[0]
    publish("My work")
    assert app.selectbox(key=prefix + "-template-origin").value == "Personal"
    click("Copy or share…")
    app.segmented_control(key=control).set_value("Project").run()
    publish("Class example")
    assert app.selectbox(key=prefix + "-template-origin").value == "Project"
    assert library.entries(user, "project", project)[0][0]["name"] == "Class example"
    click("Remove…")
    click("Cancel")
    click("Remove…")
    click("Remove template")
    assert not library.entries(user, "project", project)[0]
    assert len(library.entries(user, "personal")[0]) == 1
    assert len(graphs.list_definitions(user["id"], project)) == 1
    assert app.selectbox(key=prefix + "-template-origin").value == "All sources"
    assert any(t.value == "My work" for t in app.text)


def test_instructor_can_select_lab_in_template_dialog(api_data):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import new_graph
from mn_molecular_design_studio.pipeline_graph_ui import _show_save_pipeline_template
st.session_state["test-template-source"] = new_graph("md_analysis")
_show_save_pipeline_template("test", None, None, True)
""").run()
    assert not app.exception
    audience = app.segmented_control(key="test-template-source-scope")
    assert audience.options == ["Personal", "Lab"] and audience.value == "Personal"
    audience.set_value("Lab").run()
    assert any("Everyone signed in" in c.value for c in app.caption)


def test_preview_is_portable_and_repeatable_across_all_registered_templates():
    keys = list(graphs.SHARED_TEMPLATE_STARTERS)
    keys.extend(r["id"] for point in graphs.PROTEIN_DESIGN_STARTING_POINTS for r in point["routes"])
    for key in keys:
        original = graphs.use_shared_pipeline_template(key)
        clean = library.preview(original)
        assert clean["edges"] == original["edges"]
        assert dict(library.preview(clean), id=clean["id"]) == clean
    source_graph = graphs.use_shared_pipeline_template("compare_docking_cofolding")
    target = source_graph["nodes"][0]["id"]
    source_graph["shared_campaign"] = {"target_node": target, "workstation_selection": "PRIVATE"}
    assert library.preview(source_graph)["shared_campaign"] == {"target_node": target}
