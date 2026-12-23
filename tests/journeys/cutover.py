"""Run with tests/journeys/run.sh --workshop /absolute/path/to/Workshop."""
from contextlib import closing
import os
from pathlib import Path
import secrets
import sqlite3
from threading import Thread

from fastapi.testclient import TestClient
import pytest

from mn_molecular_design_studio import auth, api, workspace, workshop_identity as bridge
from test_peer_workstations import peers, transfer


def test_workshop_migration(peers, monkeypatch, tmp_path):
    assert os.environ["STUDIO_JOURNEY_STAGE"] == "isolated"
    from lab import identity
    from lab.identity_service import Server, StudioIdentity
    from lab.migrate_identity import migrate
    from lab.account_store import Store
    from workshop import Access

    _, on = peers
    password = secrets.token_urlsafe(27)
    with on(0):
        admin = auth.create_initial_admin("instructor", "Teacher", password)
        project = workspace.create_project("Visible", owner_id=admin["id"])
        workspace.create_project("Other", owner_id=admin["id"])
        student = auth.create_user("student", "Student", password + "1", actor=admin)
        auth.change_password(student["id"], password, forced=True)
        auth.grant_project_access(project["id"], student["id"], actor=admin)
        blocked = auth.create_user("blocked", "Blocked", password, actor=admin)
        auth.set_user_disabled(blocked["id"], True, actor=admin)
        pending = auth.create_user("pending", "Pending", password, actor=admin)
        _, bearer, _ = auth.authenticate("instructor", password)
        code, _ = auth.create_mcp_pairing(bearer)
        _, paired = auth.redeem_mcp_pairing(code)
        source = auth._database_path()
    for i in (1, 2):
        transfer(on, 0, i)
    original = {}
    for i in range(3):
        with on(i):
            old = auth._database_path()
            original[old] = old.read_bytes()

    grants = Access(tmp_path / "access.sqlite")
    grants.switch("studio", identity.ROUTES["studio"], True)
    grants.switch("aster", identity.ROUTES["aster"], True)
    destination = tmp_path / "workshop.sqlite"
    with pytest.raises(ValueError, match="Launch"):
        migrate(source, grants.path, destination=destination)
    assert not destination.exists()
    for person in (admin, student, pending):
        grants.save(person["id"], {"studio": "launch", "aster": "list"}, 0)
    grants.sharing_name(student)
    before = grants.path.read_bytes()
    report = migrate(source, grants.path)
    assert report == dict(accounts=4, disabled=1, password_changes_required=2,
                          paired_clients=1, grant_records=3, project_memberships=1)
    assert migrate(source, grants.path, destination=destination) == report
    with pytest.raises(FileExistsError):
        migrate(source, grants.path, destination=destination)
    assert destination.stat().st_mode & 0o077 == 0
    monkeypatch.setenv("LAB_WORKSHOP_IDENTITY_DATABASE", str(destination))
    monkeypatch.setattr(identity, "studio", lambda *a, **k: pytest.fail("No Studio login dependency"))
    sessions = identity.Sessions()
    key, logged = sessions.sign_in(dict(username="student", password=password), "browser")
    assert logged["id"] == student["id"]
    student_token = sessions.current(key)[1]
    with pytest.raises(identity.LoginError):
        sessions.sign_in(dict(username="blocked", password=password), "browser")
    # The portal works before Studio or its identity socket starts.
    store = Store(destination)
    path = Path.home() / "cutover.sock"
    monkeypatch.setenv(bridge.SOCKET, str(path))
    with Server(path, StudioIdentity(store, grants.path)) as server:
        Thread(target=server.serve_forever, daemon=True).start()
        try:
            for i in range(3):
                with on(i):
                    legacy = Path(auth._database_path()).with_name("user_access.sqlite3")
                    assert bridge.prepare(legacy, check_only=True) == (4, 1)
                    assert not auth._database_path().exists()
                    assert bridge.prepare(legacy) == (4, 1)
                    assert auth.resolve_session(bearer) is None
                    assert auth.resolve_session(paired)["mcp_session"]
                    assert auth.authenticate("blocked", password) is None
                    assert auth.authenticate("pending", password)[0]["must_change_password"]
                    user = auth.resolve_session(student_token)
                    assert auth.accessible_project_ids(user) == [project["id"]]
                    assert auth.authenticate("instructor", password)[0]["id"] == admin["id"]
                    assert not auth.can_access_job(user, {"project_id": "unassigned"})
                    with closing(auth._connect()) as db:
                        assert "password_hash" not in [r[1] for r in db.execute("PRAGMA table_info(users)")]
                    with TestClient(api.app) as client:
                        client.headers["Authorization"] = "Bearer " + student_token
                        assert client.get("/api/v1/auth/me").json()["id"] == student["id"]
                        assert client.get("/api/v1/admin/users").status_code == 403
                        assert [p["id"] for p in client.get("/api/v1/projects").json()["items"]] == [project["id"]]
            assert grants.path.read_bytes() == before
            # A new account reaches each project directory without a peer credential record.
            adm = store.login("instructor", password)["access_token"]
            new = store.manage(adm, "create-account", None,
                               dict(username="newperson", temporary_password=password))
            with on(0):
                assert auth.authenticate("newperson", password) is None
                auth.grant_project_access(project["id"], new, actor=admin)
            for i in (1, 2):
                pages = transfer(on, 0, i)
                assert not any(row["kind"] == "user" for row in pages)
                with on(i):
                    assert auth.project_is_member(project["id"], new)
            store.manage(adm, "set-account-status", student["id"], {"disabled": True})
            for i in range(3):
                with on(i):
                    assert auth.resolve_session(student_token) is None
                    assert auth.project_is_member(project["id"], student["id"])
            store.manage(adm, "set-account-status", student["id"], {"disabled": False})
            with on(1):
                assert auth.resolve_session(student_token) is None
                restored = auth.authenticate("student", password)[0]
                assert auth.accessible_project_ids(restored) == [project["id"]]
        finally:
            server.shutdown()
    # Service interruption blocks Studio access without bringing down Workshop.
    with on(2), pytest.raises(bridge.Unavailable):
        auth.resolve_session(paired)
    assert sessions.sign_in(dict(username="student", password=password), "browser")[1]["id"] == student["id"]
    assert all(path.read_bytes() == content for path, content in original.items())
