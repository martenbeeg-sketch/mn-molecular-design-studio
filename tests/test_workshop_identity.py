"""Private Workshop authority, existing IDs and peer credentials."""
from contextlib import closing

import pytest

from mn_molecular_design_studio import auth, workshop_identity as wi
from mn_molecular_design_studio.cluster import replication
from test_api_integrations import api_data


def test_project_projection_and_access_survive_cutover(api_data, monkeypatch):
    legacy = auth._database_path()
    people = [dict(p, studio_launch=True) for p in auth.list_users()]
    before = legacy.read_bytes()
    uid = api_data["student"]["id"]
    project = api_data["project"]["id"]
    monkeypatch.setenv(wi.SOCKET, "/missing.sock")
    monkeypatch.setattr(wi, "directory", lambda: people[:-1])
    with pytest.raises(ValueError):
        wi.prepare(legacy)
    assert not auth._database_path().exists()
    monkeypatch.setattr(wi, "directory", lambda: people)
    active = next(p for p in people if p["id"] == uid)
    active["studio_launch"] = False
    for check_only in (True, False):
        with pytest.raises(ValueError, match="Launch"):
            wi.prepare(legacy, check_only=check_only)
    active["studio_launch"] = True
    existing = set(legacy.parent.iterdir())
    assert wi.prepare(legacy, check_only=True) == (3, 1)
    assert set(legacy.parent.iterdir()) == existing
    assert legacy.read_bytes() == before
    assert wi.prepare(legacy) == (3, 1)
    with pytest.raises(FileExistsError):
        wi.prepare(legacy)
    with closing(auth._connect()) as db:
        assert "password_hash" not in {row[1] for row in db.execute("pragma table_info(users)")}
        assert not db.execute("SELECT 1 FROM sqlite_master WHERE name='sessions'").fetchone()
    assert auth.accessible_project_ids(api_data["student"]) == [project]
    assert auth.accessible_project_ids(api_data["other"]) == []
    person = next(p for p in people if p["id"] == uid)
    person.update(username="renamed", display_name="New name")
    assert auth.project_team(api_data["admin"], project) == {uid: "New name"}
    person["disabled"] = True
    assert auth.project_team(api_data["admin"], project) == {}
    assert auth.project_is_member(project, uid)
    with pytest.raises(PermissionError):
        auth.set_user_disabled(uid, False, actor=api_data["admin"])
    auth.revoke_project_access(project, uid, actor=api_data["admin"])
    assert not auth.project_is_member(project, uid)
    assert legacy.read_bytes() == before


def test_no_stale_local_session_or_developer_fallback(api_data, monkeypatch):
    client = api_data["client"]
    assert client.get("/api/v1/auth/me").status_code == 200
    monkeypatch.setenv(wi.SOCKET, str(api_data["root"] / "stopped.sock"))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_AUTH_MODE", "development")
    assert not auth.is_development_mode()
    assert client.get("/api/v1/auth/me").status_code == 503
    assert client.post("/api/v1/auth/login", json=dict(username="student", password="no")).status_code == 503
    with pytest.raises(wi.Unavailable):
        auth.resolve_session(api_data["student_token"])
    with pytest.raises(PermissionError):
        auth.reset_admin_password("research_instructor", "local-override")


def test_workshop_workers_ignore_previous_offline_login_cache(tmp_path, monkeypatch):
    from datetime import datetime, timedelta, timezone
    from mn_molecular_design_studio.cluster import identity_auth, transport

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    expires = (datetime.now(timezone.utc) + timedelta(hours=1)).isoformat()
    user = {"id": "test", "project_ids": ["one"], "session_expires_at": expires}
    monkeypatch.setattr(transport, "request", lambda *args, **kwargs: user.copy())
    assert identity_auth.resolve("previous-session")["id"] == "test"

    def offline(*args, **kwargs):
        raise transport.ClusterUnavailable("offline")

    monkeypatch.setattr(transport, "request", offline)
    assert identity_auth.resolve("previous-session")["coordinator_offline"]
    monkeypatch.setenv(wi.SOCKET, str(tmp_path / "offline.sock"))
    assert identity_auth.resolve("previous-session") is None


def test_managed_peer_never_replays_or_exports_legacy_credentials(api_data, monkeypatch):
    replica = replication.Replica()
    uid = api_data["student"]["id"]
    replica.capture("user", {"user:" + uid: {"password_hash": "old"}})
    legacy = replica.export()
    assert any(r["kind"] == "user" for r in legacy["records"])
    monkeypatch.setenv(wi.SOCKET, "/missing.sock")
    page = replica.export()
    assert page["cursor"] >= legacy["cursor"]
    assert all(r["kind"] != "user" for r in page["records"])
    # The input cursor must advance even if the whole page is legacy-only.
    assert not replica.receive([r for r in legacy["records"] if r["kind"] == "user"])
