"""Inert workstation controls. No workers, external hosts, or compute jobs."""
from __future__ import annotations

import copy

import pytest
from fastapi.testclient import TestClient
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio.cluster import config, service, ui, workstation_access as access
from mn_molecular_design_studio.cluster.store import Store

USERS = [
    {"id": "a", "username": "admin", "role": "admin"},
    # Both accounts belong to the project. Their workstation permissions differ.
    {"id": "s", "username": "student", "role": "user", "project_ids": ["project"]},
    {"id": "g", "username": "guest", "role": "user", "project_ids": ["project"]},
    {"id": "d", "username": "disabled", "role": "user", "disabled": True},
]
SNAPSHOT = {"scheduler_online": True, "accept_jobs": True, "resources": {
    "cpu_free": 4, "cpu_total": 4, "reservations": 0, "free_gpus": [], "gpus": []}}
REQUEST = {"kind": "workflow", "payload": {"workflow": "test.idle", "parameters": {}},
           "project_id": "project", "bundle_id": None}
NEEDS = {"gpu_count": 0, "cpu_threads": 1, "images": {}, "references": []}
URL = "/api/v1/cluster/workstation-access"


@pytest.fixture
def lab(tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(tmp_path / "studio"))
    config.save({"mode": "peer", "coordinator_url": "http://localhost:8766"})
    store = Store()
    local = store.enroll("PC A", config.identity())["node_id"]
    remote = store.enroll("PC B")["node_id"]
    for node in (local, remote):
        store.pulse(node, SNAPSHOT)
    payload = {"revision": "0@", "groups": {"Students": ["s"]}, "rules": {
        local: {"enabled": True, "groups": ["Students"]},
        remote: {"enabled": False, "groups": None}}}
    return store, local, remote, payload


@pytest.fixture
def web(lab, monkeypatch):
    from mn_molecular_design_studio import api, auth
    monkeypatch.setattr(auth, "list_users", lambda: USERS)
    actor = dict(USERS[0])
    monkeypatch.setitem(api.app.dependency_overrides, api._current_user, lambda: actor)
    with TestClient(api.app) as client:
        yield client, actor


def test_admin_only_versioned_and_private(lab, web):
    store, local, remote, payload = lab
    client, actor = web
    data = client.get(URL).json()
    assert data["revision"] == payload["revision"]
    assert {c["id"] for c in data["computers"] if c["enabled"]} == {local, remote}
    assert client.put(URL, json=payload).status_code == 200
    assert client.put(URL, json=payload).status_code == 409
    actor.update(USERS[2])
    assert client.get(URL).status_code == client.put(URL, json=payload).status_code == 403
    response = client.get("/api/v1/cluster/nodes")
    assert response.status_code == 200
    assert response.json()["nodes"] == client.get("/api/v1/workstations").json()["nodes"]
    assert "Students" not in response.text and "student" not in response.text
    assert not any(n["permitted"] for n in response.json()["nodes"])
    actor.update(USERS[0], mcp_session=True)
    assert client.put(URL, json=payload).status_code == 403


def test_untrusted_callers_cannot_force_a_target(lab, web, tmp_path):
    store, local, remote, payload = lab
    client, actor = web
    actor.update(USERS[1])
    for destination in (local, "local", remote):
        with pytest.raises(PermissionError, match="automatically"):
            service.submit_from_api({"execution": {"placement": destination}}, actor,
                                    request_dir=tmp_path, token="", authorize_path=lambda _: None)
        assert client.post("/api/v1/cluster/submissions", json={"placement": destination}).status_code == 403
    assert client.post("/api/v1/cluster/submissions", json={"requirements": {"allowed_workstations": [remote]}}).status_code == 403
    assert not list(store.nodes())[0]["disabled"]


def test_invalid_rules_are_atomic(lab, web):
    store, local, remote, payload = lab
    client, _ = web
    for changes in ({"enabled": 1}, {"groups": "Students"}, {"groups": ["Unknown"]}, {"groups": []}):
        body = copy.deepcopy(payload)
        body["rules"][local].update(changes)
        assert client.put(URL, json=body).status_code == 422
    for member in ("missing", "d"):
        body = dict(payload, groups={"Students": [member]})
        assert client.put(URL, json=body).status_code == 422
    assert client.put(URL, json=dict(payload, rules={})).status_code == 409
    assert access.read()["version"] == 0


def test_revalidate_before_claim_and_keep_result_access(lab):
    store, local, remote, payload = lab
    user = USERS[2]
    first = store.submit(REQUEST, NEEDS, user, origin_node=local)["job"]
    assert first["node_id"] == local
    revision = access.save(payload, store.nodes(), USERS, "a")
    assert store.claim(local) is None
    store.dispatch()
    paused = store.job(first["cluster_job_id"], user)
    assert paused["status"] == "waiting_for_workstation" and not paused["node_id"]
    assert "permitted" in paused["wait_reason"]
    assert not store.placement_options(NEEDS, origin_node=local, owner_id="g")
    assert [n["node_id"] for n in store.placement_options(NEEDS, origin_node=local, owner_id="s")] == [local]
    access.require_local("s")
    with pytest.raises(PermissionError):
        access.require_local("g")
    with pytest.raises(PermissionError):
        access.require_workers({"graph": {"items": [{"worker_nodes": [{"node_id": remote}]}]}}, "s")
    # Newly enrolled PCs must wait for an explicit grant.
    other = store.enroll("PC C")["node_id"]
    assert not access.permits(access.read(), other, "g")
    payload["rules"][other] = {"enabled": False, "groups": None}
    payload["revision"] = revision
    payload["groups"]["Students"].append("g")
    payload["revision"] = access.save(payload, store.nodes(), USERS, "a")
    store.dispatch()
    leased = store.claim(local)
    assert leased["job_id"] == first["cluster_job_id"]
    payload["rules"][local]["enabled"] = False
    access.save(payload, store.nodes(), USERS, "a")
    store.dispatch()
    with store.connect() as db:
        assert db.execute("SELECT status FROM commands WHERE id=?", (leased["id"],)).fetchone()[0] == "claimed"
    assert store.job(first["cluster_job_id"], user)["node_id"] == local


def test_stale_peer_has_to_acknowledge_before_placement(lab):
    store, local, remote, payload = lab
    payload["rules"][remote]["enabled"] = True
    rev = access.save(payload, store.nodes(), USERS, "a")
    assert not store.placement_options(NEEDS, origin_node=local, owner_id="g")
    store.pulse(remote, dict(SNAPSHOT, access_revision=rev))
    assert [c["node_id"] for c in store.placement_options(NEEDS, origin_node=local, owner_id="g")] == [remote]
    assert access.sync_response({}) == access.sync_response({"access_revision": rev}) == {}
    assert access.sync_response({"access_revision": "0@"})["workstation_access"]["groups"] == payload["groups"]


def test_broken_settings_do_not_reopen_the_pool(lab):
    (config.home() / "workstation-access.json").write_text('{"rules":')
    with pytest.raises(PermissionError):
        access.require_local("s")
    with pytest.raises(PermissionError):
        lab[0].dispatch()


def test_no_stale_pins_or_mutated_drafts(lab):
    pins = {"placement": "local", "workstation_pool": ["p"], "workstation_batches": {"p": 2}, "cpu_cores": 2}
    graph = {"candidate_execution": pins, "nodes": [{"data": {"execution": dict(pins)}}]}
    normalized = access.automatic_graph(graph)
    assert normalized["candidate_execution"] == normalized["nodes"][0]["data"]["execution"] == {
        "placement": "auto", "cpu_cores": 2}
    assert graph["candidate_execution"]["workstation_batches"] == {"p": 2}


def test_activity_distinguishes_busy_from_absent_or_paused(lab):
    store, local, remote, payload = lab
    row = store.workstation_reports("s")[0]
    assert ui._activity(row) == "Idle"
    for resource in ({"host_load_1m": 7, "host_threads": 8}, {"reservations": 1}, {"cpu_free": 2}, {"gpus": [{"gpu_id": 0}], "free_gpus": []},
                     {"gpus": [{"gpu_id": 0, "utilization_percent": 60}], "free_gpus": [{"gpu_id": 0}]}):
        snapshot = dict(SNAPSHOT, resources={**SNAPSHOT["resources"], **resource})
        assert ui._activity(dict(row, snapshot=snapshot)) == "Busy"
    for status in ("unreachable", "offline", "disabled"):
        assert ui._activity(dict(row, availability=status, active_jobs=1)) == "Unknown"
    assert ui._activity(dict(row, snapshot={})) == "Unknown"
    assert ui._workstation_issue(dict(row, pool_enabled=False)) == "Paused by administrator"
    assert ui._workstation_issue(dict(row, permitted=False)) == "Restricted"


def test_settings_edits_group_and_computers_together(lab, web, monkeypatch):
    store, local, remote, _ = lab
    store.pulse(local, gpu_snapshot())
    client, actor = web
    def request(path, token, payload=None, method="GET", **kwargs):
        response = client.request(method, "/api/v1/cluster" + path, json=payload)
        assert response.status_code == 200, response.text
        return response.json()
    monkeypatch.setattr(ui, "_request", request)
    app = AppTest.from_string(
        'from mn_molecular_design_studio.cluster.ui import settings\n'
        'settings({"id":"a","role":"admin"}, "token")', default_timeout=10)
    app.session_state["workstations-target"] = "Access & GPUs"
    app.run()
    assert not app.exception
    next(w for w in app.text_input if w.label == "New group name").set_value("Students")
    next(w for w in app.button if w.label == "Add group").click().run()
    assert not app.exception
    next(w for w in app.multiselect if w.label == "Members of Students").set_value(["s"])
    next(w for w in app.radio if w.label == "Access to PC A").set_value("Selected groups").run()
    next(w for w in app.multiselect if w.label == "Groups allowed on PC A").set_value(["Students"])
    next(w for w in app.multiselect if w.label == "Pause GPUs on PC A").set_value([1])
    next(w for w in app.toggle if w.label == "Use PC B").set_value(False).run()
    assert access.read()["version"] == 0
    next(w for w in app.button if w.label == "Save workstation access").click().run()
    assert not app.exception
    saved = access.read()
    assert saved["groups"] == {"Students": ["s"]}
    assert access.local_limits() == (1,)
    assert access.permits(saved, local, "s") and not access.permits(saved, local, "g")
    assert not access.permits(saved, remote, "s")
    assert any("Access saved" in w.value for w in app.success)


def gpu_snapshot(revision="0@"):
    devices = [{"gpu_id": i, "name": f"Mock {i}", "free_vram_gb": 12} for i in [0, 1]]
    return dict(SNAPSHOT, access_revision=revision, resources=dict(
        SNAPSHOT["resources"], gpus=devices, free_gpus=devices))


def test_device_pause_reassigns_only_unclaimed_automatic_work(lab):
    store, local, remote, payload = lab
    for node in (local, remote):
        store.pulse(node, gpu_snapshot())
    needs = dict(NEEDS, gpu_count=1, gpu_ids=[0])
    original = store.submit(REQUEST, needs, USERS[1], origin_node=local)["job"]
    assert original["node_id"] == local
    payload["rules"][local]["paused_gpu_ids"] = [0]
    payload["rules"][remote]["enabled"] = True
    payload["revision"] = access.save(payload, store.nodes(), USERS, "a")
    assert store.claim(local) is None
    store.dispatch()
    assert store.job(original["cluster_job_id"], USERS[1])["status"] == "waiting_for_workstation"
    store.pulse(remote, gpu_snapshot(payload["revision"]))
    lease = store.claim(remote)
    assert lease["job_id"] == original["cluster_job_id"]
    assert store.claim(local) is None and store.claim(remote) is None
    assert access.local_limits() == (0,)
    with pytest.raises(PermissionError):
        access.require_workers({"worker_nodes": [{"node_id": local, "gpu_devices": ["0"]}]}, "s")
    choices = store.placement_options(dict(NEEDS, gpu_count=1), origin_node=local, owner_id="s")
    assert [g["gpu_id"] for g in choices[0]["free_gpus"]] == [1]
    assert not store.placement_options(dict(NEEDS, gpu_count=2, all_gpus=True),
                                       origin_node=local, owner_id="s")
    payload["rules"][local]["enabled"] = False
    access.save(payload, store.nodes(), USERS, "a")
    assert access.local_limits() is None


def test_inventory_distinguishes_draining_from_paused_and_stale(lab):
    store, local, remote, payload = lab
    snapshot = gpu_snapshot()
    store.pulse(local, snapshot)
    payload["rules"][local]["paused_gpu_ids"] = [1]
    revision = access.save(payload, store.nodes(), USERS, "a")
    pending = store.workstation_reports("s")[0]
    assert "pending" in ui._gpu_inventory_rows([pending])[1]["Scheduler state"]
    snapshot["access_revision"] = revision
    store.pulse(local, snapshot)
    node = store.workstation_reports("s")[0]
    assert ui._gpu_counts(node) == (2, 1, 0)
    assert ui._gpu_inventory_rows([node])[1]["Scheduler state"] == "Paused · no reservation"
    snapshot["resources"]["free_gpus"] = snapshot["resources"]["gpus"][:1]
    store.pulse(local, snapshot)
    node = store.workstation_reports("s")[0]
    assert ui._gpu_counts(node) == (2, 1, 1)
    assert ui._gpu_inventory_rows([node])[1]["Scheduler state"].startswith("Draining")
    assert "unknown" in ui._gpu_inventory_rows([dict(node, availability="offline")])[1]["Scheduler state"]
    assert "pending" in ui._gpu_inventory_rows([dict(node, access_current=False)])[1]["Scheduler state"]


@pytest.mark.parametrize("ids", [[0, 0], ["0"], [-1], [True], [42], "all"])
def test_cannot_pause_invalid_or_unreported_devices(lab, ids):
    store, local, _, payload = lab
    store.pulse(local, gpu_snapshot())
    payload["rules"][local]["paused_gpu_ids"] = ids
    with pytest.raises(ValueError):
        access.save(payload, store.nodes(), USERS, "a")
    assert access.read()["version"] == 0


def test_worker_applies_and_removes_exclusions_between_claims(lab, monkeypatch, tmp_path):
    from mn_molecular_design_studio.engine.workflow_engine.core import central_scheduler_worker as worker

    seen = []
    class Fake:
        def register_worker(self, **kw):
            self.excluded = kw["labels"].get("exclude_gpu_ids", "")
            return {"excluded_gpu_ids": [int(v) for v in self.excluded.split(",") if v]}
        def heartbeat_worker(self, **kw):
            pass
        def claim_job(self, **kw):
            seen.append(self.excluded)
    class Stop:
        n = 0
        def is_set(self):
            return self.n >= 4
        def wait(self, seconds):
            self.n += 1
    stop = Stop()
    monkeypatch.setattr(worker, "_refresh_workspace_paths", lambda: tmp_path)
    monkeypatch.setattr(worker, "_client", Fake)
    monkeypatch.setattr(access, "local_limits", lambda: [(), (0, 1), None, ()][stop.n])
    worker._worker_loop(0, stop)
    assert seen == ["", "0,1", ""]


def test_incompatible_scheduler_cannot_ignore_device_exclusion(lab, monkeypatch, tmp_path):
    from mn_molecular_design_studio.engine.workflow_engine.core import central_scheduler_worker as worker

    class Legacy:
        def register_worker(self, **kw):
            return kw
        def heartbeat_worker(self, **kw):
            pass
        def claim_job(self, **kw):
            pytest.fail("Legacy scheduler should never receive this claim")
    class Stop:
        stopped = False
        def is_set(self):
            return self.stopped
        def wait(self, seconds):
            self.stopped = True
    monkeypatch.setattr(worker, "_refresh_workspace_paths", lambda: tmp_path)
    monkeypatch.setattr(worker, "_client", Legacy)
    monkeypatch.setattr(access, "local_limits", lambda: (1,))
    worker._worker_loop(0, Stop())


def test_live_utilization_is_separate_from_scheduler_reservations():
    snapshot = gpu_snapshot()
    snapshot["resources"]["gpus"][1]["utilization_percent"] = 52
    node = {"availability": "online", "snapshot": snapshot}
    card = ui._gpu_inventory_rows([node])[1]
    assert card["GPU use"] == "52%" and card["Scheduler state"] == "In use · no reservation"
    assert ui._gpu_inventory_rows([node], snapshot_current=False)[1]["GPU use"] == "—"
    assert ui._gpu_inventory_rows([dict(node, availability="offline")])[1]["GPU use"] == "—"


def test_switching_off_a_computer_reassigns_portable_work_and_holds_its_files(lab):
    store, local, remote, payload = lab
    user = USERS[1]
    portable = store.submit(REQUEST, NEEDS, user, origin_node=local)["job"]
    data_local = store.submit(REQUEST, NEEDS, user, origin_node=local, affinity_node=local)["job"]
    assert portable["node_id"] == local
    payload["rules"][local]["enabled"] = False
    payload["rules"][remote]["enabled"] = True
    payload["revision"] = access.save(payload, store.nodes(), USERS, "a")
    store.dispatch()
    store.pulse(remote, dict(SNAPSHOT, access_revision=payload["revision"]))
    assert store.claim(local) is None
    assert store.claim(remote)["job_id"] == portable["cluster_job_id"]
    assert store.job(data_local["cluster_job_id"], user)["status"] == "waiting_for_workstation"
    assert store.claim(remote) is None
    payload["rules"][local]["enabled"] = True
    access.save(payload, store.nodes(), USERS, "a")
    store.dispatch()
    assert store.claim(local)["job_id"] == data_local["cluster_job_id"]
