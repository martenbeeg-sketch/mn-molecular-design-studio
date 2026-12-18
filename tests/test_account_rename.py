"""Account renames preserve Studio identity and replicate through the existing user record."""
import json

import pytest
from fastapi.testclient import TestClient


@pytest.fixture
def accounts(tmp_path, monkeypatch):
    for key, path in {
        "MN_MOLECULAR_DESIGN_STUDIO_HOME": tmp_path / "studio",
        "MN_MOLECULAR_DESIGN_STUDIO_APP_HOME": tmp_path / "studio",
        "MN_MOLECULAR_DESIGN_STUDIO_RESULTS_PARENT": tmp_path / "results",
        "MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR": tmp_path / "results/runs",
        "MN_MOLECULAR_DESIGN_STUDIO_REFERENCE_DIR": tmp_path / "references",
        "MDS_CLUSTER_HOME": tmp_path / "cluster",
    }.items():
        monkeypatch.setenv(key, str(path))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_AUTH_MODE", "production")
    from mn_molecular_design_studio import api, auth, workspace
    from mn_molecular_design_studio.cluster import config

    workspace.save_settings({"results_directory": str(tmp_path / "results/runs"),
                             "reference_directory": str(tmp_path / "references")})
    admin = auth.create_initial_admin("test-owner", "Owner", "fixture-admin-password")
    member = auth.create_user("test-reader", "Reader", "fixture-reader-temporary", actor=admin)
    auth.change_password(member["id"], "fixture-reader-password", forced=True)
    project = workspace.create_project("Rename fixture", owner_id=admin["id"])
    auth.grant_project_access(project["id"], member["id"], actor=admin)
    admin_token = auth.authenticate("test-owner", "fixture-admin-password")[1]
    member_token = auth.authenticate("test-reader", "fixture-reader-password")[1]
    config.save({"mode": "peer", "coordinator_url": "http://127.0.0.1:19000"})
    client = TestClient(api.app, headers={"Authorization": f"Bearer {admin_token}"})
    yield client, member, {"Authorization": f"Bearer {member_token}"}, project
    client.close()


def test_rename_keeps_identity_password_projects_and_peer_record(accounts):
    from mn_molecular_design_studio.cluster.replication import Replica

    client, member, member_headers, project = accounts
    subject = member["id"]
    path = f"/api/v1/admin/users/{subject}/username"
    data = {"username": "Reader.New", "expected_username": "test-reader"}
    assert client.post(path, headers=member_headers, json=data).status_code == 403
    assert client.post(path, json={**data, "username": "test-owner"}).status_code == 422
    assert client.post(path, json={**data, "expected_username": "old-form"}).status_code == 422
    change = client.post(path, json=data)
    assert change.status_code == 200, change.text
    assert change.json() == {"id": subject, "username": "reader.new"}
    assert client.post(path, json=data).status_code == 422
    account = client.get("/api/v1/auth/me", headers=member_headers).json()
    assert account["id"] == subject and account["username"] == "reader.new"
    assert account["role"] == "user" and account["project_ids"] == [project["id"]]
    assert account["display_name"] == "Reader" and not account["must_change_password"]
    assert client.post("/api/v1/auth/login", json={
        "username": "test-reader", "password": "fixture-reader-password"}).status_code == 401
    login = client.post("/api/v1/auth/login", json={
        "username": "reader.new", "password": "fixture-reader-password"})
    assert login.status_code == 200 and login.json()["user"]["id"] == subject

    with Replica().db() as db:
        raw = db.execute("SELECT value FROM records WHERE key=?", (f"user:{subject}",)).fetchone()
        assert raw is not None
        record = json.loads(raw["value"])
        assert record["id"] == subject and record["username"] == "reader.new"
        keys = [r["key"] for r in db.execute("SELECT key FROM records WHERE kind='membership'")]
        assert f"membership:{project['id']}:{subject}" in keys
