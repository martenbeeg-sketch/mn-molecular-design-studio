from pathlib import Path

from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import auth, settings_health as health, workspace
from mn_molecular_design_studio.cluster import config
from mn_molecular_design_studio.cluster.store import Store
from test_api_integrations import api_data


def report(**changes):
    return dict(dict(name="Local", studio_revision="a", code_revision="v", accounts="people",
                     access="permissions", active=3, workers=8, jobs=1100, structures=22,
                     sharing=True, presets="preset"), **changes)


def test_overview_compares_revisions_and_shows_partial_reports():
    cards = health.summarize([report(), report(name="B"), report(name="C")], report(), peer_mode=True)
    assert not any(warning for _, _, warning in cards.values())
    assert cards["Calculation defaults"][0] == "24 Studio workers"
    assert cards["Storage & synchronisation"][0] == "1,100 shared records"
    offline = health.summarize([report(), {"name": "B"}], report(), peer_mode=True)
    assert offline["Workstations"][0] == "1 of 2 online"
    assert all(warning for _, _, warning in offline.values())
    different = report(name="B", accounts="other", jobs=123, presets="old", workers=0, code_revision="old")
    cards = health.summarize([report(), different], report(), peer_mode=True)
    assert all(warning for key, (_, _, warning) in cards.items() if key != "Workstations")
    assert health.summarize([report()], report(studio_revision="b"), peer_mode=False)["Advanced"][2]
    assert health.summarize([report()], {}, peer_mode=False)["Advanced"][2]


def test_health_view_surfaces_low_volume_once_and_handles_partial_reports(tmp_path, monkeypatch):
    from mn_molecular_design_studio.cluster import scheduler_queue_ui
    from unittest.mock import Mock

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path))
    config.save({"mode": "peer", "coordinator_url": "http://127.0.0.1:8766"})
    volumes = [{"locations": ["System", "Studio"], "free": 90 * 2**30, "low": True},
               {"locations": ["Results"], "free": 15 * 2**40}]
    peer = report(name="Second", volumes=volumes, conflicts=1, agent="Stale")
    rows = [report(agent="Recent", conflicts=0), peer, {"name": "Third"}]
    cards = health.summarize(rows[:2], report(), peer_mode=True)
    assert "Low space" in cards["Storage & synchronisation"][1] and cards["Workstations"][2]
    assert health.capacity(dict(volumes=[{}, None, {"locations": ["/private"], "free": 0}])) == []
    monkeypatch.setattr(health, "snapshot", lambda *args: (rows, report()))
    queues = Mock(return_value=[("Local", []), ("Second", []), ("Third", None)])
    monkeypatch.setattr(scheduler_queue_ui, "workstation_queues", queues)
    app = AppTest.from_string(
        'from mn_molecular_design_studio.settings_ui import navigation\nnavigation("", False)'
    ).run()
    assert not app.exception and queues.call_count == 0
    assert len(app.warning) == 1 and "Second · System + Studio · 90.0 GiB" in app.warning[0].value
    data = app.dataframe[0].value
    assert data["Results"].tolist() == ["—", "15.0 TiB", "—"]
    assert data["Agent"].tolist() == ["Recent", "Stale", "No report"]
    assert data["Database sync"].tolist() == ["No conflicts", "1 conflict", "—"]
    app.button(key="settings-check-queues").click().run()
    assert not app.exception and queues.call_count == 1 and all(m.value == "—" for m in app.metric)


def test_admin_reports_reuse_only_recent_matching_checks(monkeypatch):
    from unittest.mock import Mock
    from mn_molecular_design_studio import settings_ui

    snapshot = Mock(return_value=([report()], report()))
    monkeypatch.setattr(health, "snapshot", snapshot)
    state = {"_molecular_database_user": {"id": "a", "role": "admin"}}
    monkeypatch.setattr(settings_ui.st, "session_state", state)
    current = {"name": "Local", "node_token": "private-token"}
    read = settings_ui.workstation_reports
    first = read(current, "url", refresh=False)
    assert read(current, "url", refresh=False) is first
    assert snapshot.call_count == 1 and "private-token" not in repr(state)
    read(current, "url", refresh=True)
    read(current, "second", refresh=False)
    state["_molecular_database_user"]["id"] = "b"
    read(current, "second", refresh=False)
    current["name"] = "Peer"
    read(current, "second", refresh=False)
    key = "settings-recent-reports"
    scope, start, data = state[key]
    state[key] = (scope, start - 16, data)
    read(current, "second", refresh=False)
    assert snapshot.call_count == 6


def test_an_unrelated_peer_cannot_supply_a_report(monkeypatch):
    monkeypatch.setattr(health.transport, "node_request", lambda *a, **k: report(node_id="wrong"))
    assert health._peer({"id": "expected", "url": "http://example.invalid"}) == {}


def test_peer_report_is_restricted_and_does_not_send_account_details(api_data, monkeypatch):
    client = api_data["client"]
    monkeypatch.setattr(health, "_workers", lambda: [{"labels": {"app_home": "/private-worker-path"}}] * 5)
    config.save({"mode": "peer", "coordinator_url": "http://127.0.0.1:8766"})
    enrollment = Store().enroll("B")
    url = "/api/v1/cluster/node/peer/settings-health"
    headers = {"Authorization": "Bearer " + enrollment["node_token"]}
    assert client.get(url, headers=headers).status_code == 403
    config.save({"peers": [{"id": enrollment["node_id"], "url": "http://127.0.0.1:9876"}]})
    assert client.get(url).status_code == 403
    response = client.get(url, headers=headers)
    assert response.status_code == 200
    assert response.json()["workers"] == 5
    assert response.json()["worker_mismatch"] == 5
    assert "private-worker-path" not in response.text
    assert response.json()["active"] == 3
    assert not any(x in response.text for x in ("student", api_data["student"]["id"], "password", "Instructor"))
    auth.grant_project_access(api_data["project"]["id"], api_data["other"]["id"], actor=api_data["admin"])
    assert response.json()["accounts"] != client.get(url, headers=headers).json()["accounts"]


def test_overview_routes_and_settings_are_for_admins_only(api_data, monkeypatch):
    path = str(Path(__file__).parents[1] / "mn_molecular_design_studio/run_app.py")
    calls = []

    def snapshot(*args):
        calls.append(True)
        return [report()], report()

    monkeypatch.setattr(health, "snapshot", snapshot)
    for role in ("student", "admin"):
        app = AppTest.from_file(path, default_timeout=20)
        app.session_state["studio-session-token"] = api_data[role + "_token"]
        app.session_state["page"] = "Settings"
        app.run()
        assert not app.exception
        if role == "student":
            assert not calls and not any(b.key == "nav-settings" for b in app.button)
    assert len(calls) == 1
    assert not app.text_input
    app.button(key="settings-card-tune").click().run()
    before = workspace.load_settings()
    app.number_input(key="settings-parallel-cpu-workers").set_value(7).run()
    assert workspace.load_settings() == before
    app.button(key="settings-save-calculation").click().run()
    assert not app.exception and workspace.load_settings() == dict(before, parallel_cpu_workers=7)
    app.button(key="settings-back").click().run()
    app.button(key="settings-card-database").click().run()
    next(b for b in app.button if b.label == "Open workstation connections").click().run()
    assert not app.exception and app.selectbox(key="settings-section").value == "Workstations"
