"""Cross-account template tests against an isolated API, project and gallery."""
import copy
import json

import pytest

from mn_molecular_design_studio import auth, pipeline_graph as graphs, pipeline_template_library as library
from test_api_integrations import api_data, headers


BASE = "/api/v1/pipelines/template-library"
SHARED = "/api/v1/pipelines/shared-templates"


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
