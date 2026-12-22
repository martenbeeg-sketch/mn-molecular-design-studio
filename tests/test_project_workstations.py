"""Exercise Projects with isolated Studio accounts, catalogs, and three replica stores."""

from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import auth, navigation, projects, workspace
from mn_molecular_design_studio.cluster import config, transport, ui
from mn_molecular_design_studio.cluster.replication import Replica
from mn_molecular_design_studio.cluster.store import Store
from test_peer_workstations import PASSWORD, SNAPSHOT, account, peers, transfer


def test_project_view_converges_and_revocation_beats_cached_catalog(peers, monkeypatch):
    nodes, on = peers
    admin, project = account(on)
    pid = project["id"]
    with on(0):
        student = auth.create_user("reader", "Reader", PASSWORD, actor=admin)
        auth.grant_project_access(pid, student["id"], actor=admin)
        private = workspace.create_project("Private", owner_id=admin["id"])
    transfer(on, 0, 1)
    transfer(on, 0, 2)

    # Identical local references on different owners' machines are separate jobs.
    shared = dict(task_group="analysis", run_id="same", status="completed", project_id=pid,
                  owner_id=admin["id"], created_at="2026-10-12T11:00:00Z")
    for idx, node in enumerate(nodes):
        with on(idx):
            hidden = dict(shared, project_id=private["id"], run_id="private")
            Store().heartbeat(node["id"], SNAPSHOT, [shared, hidden])
            Replica().capture_jobs()
    transfer(on, 1, 0)
    transfer(on, 2, 0)
    transfer(on, 0, 1)
    transfer(on, 0, 2)

    offline = False

    def request(path, token):
        if offline:
            raise transport.ClusterUnavailable("isolated")
        user = dict(student, project_ids=auth.accessible_project_ids(student))
        return Store().search(user, include_hidden=True)

    monkeypatch.setattr(ui, "_request", request)

    def inventory():
        return projects.load_project_jobs(
            lambda **_: {"items": [shared], "total": 1},
            remote_catalog=lambda: ui.catalog(student, "test", include_hidden=True),
            local_node_id=config.identity(), local_node_name=config.load()["name"])

    for idx in range(3):
        with on(idx):
            assert Store().search(admin)["total"] == 6
            assert auth.accessible_project_ids(student) == [pid]
            snapshot = inventory()
            assert not snapshot["stale"] and snapshot["synchronized_at"]
            assert len(snapshot["jobs"]) == 3 and all(j["project_id"] == pid for j in snapshot["jobs"])
            activity = projects.project_inventory([project], snapshot["jobs"], [])[pid]["activity"]
            assert len(activity["logical_runs"]) == 3
            for run in activity["logical_runs"]:
                job = run["root"]
                route = {}
                navigation.open_project_job(route, pid, job)
                expected = "analysis/same" if job["node_id"] == config.identity() else "cluster:" + job["cluster_job_id"]
                assert route["selected-job-reference"] == expected

    offline = True
    with on(2):
        snapshot = inventory()
        assert snapshot["stale"] and snapshot["synchronized_at"]
        assert sum(row["availability"] == "cached" for row in snapshot["jobs"]) == 2
        from mn_molecular_design_studio import projects_ui
        monkeypatch.setattr(projects_ui, "_peer_load", inventory, raising=False)
        app = AppTest.from_string(f"""
from mn_molecular_design_studio import auth, projects_ui
user = {{"id": {student["id"]!r}, "role": "user"}}
available = [{{"id": pid, "name": "Shared"}} for pid in auth.accessible_project_ids(user)]
projects_ui.render_projects(user, available, load_inventory=projects_ui._peer_load,
    on_create=lambda: None, on_results=lambda p: None, on_database=lambda p: None, read_only=True)
""", default_timeout=10)
        app.session_state["projects-focus"] = pid
        app.run()
        assert not app.exception and app.metric[1].value == "3" and app.warning
    with on(1):
        auth.revoke_project_access(pid, student["id"], actor=admin)
    transfer(on, 1, 0)
    transfer(on, 0, 2)
    with on(2):
        app.run()
        assert not app.exception and not app.metric and "projects-detail" not in app.session_state
        assert "projects-inventory" not in app.session_state
    for idx in range(3):
        with on(idx):
            assert auth.accessible_project_ids(student) == []
            assert Store().search(dict(student, project_ids=[]))["total"] == 0
            assert Store().search(admin)["total"] == 6
