import json
import time
import uuid

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import release, settings_advanced as diagnostics, settings_health as health, workspace
from mn_molecular_design_studio.cluster import config
from mn_molecular_design_studio.service_address import service_address
from test_api_integrations import api_data


@pytest.mark.parametrize("value", [
    "", "example.test", "ftp://example.org", "https://@studio.local", "http://user:secret@example.com",
    "http://localhost:0", "http://localhost:65536", "http://localhost:notaport", "https://host:",
    "http://host/q", "http://host?x", "http://host#", "http://st udio", "http://[::1]suffix:4",
    "http://host\\folder", "http://host\n.org", "http://host//", "http://a..b",
])
def test_bad_service_origin_is_rejected_without_echoing_input(value):
    with pytest.raises(ValueError, match="HTTP API address") as error:
        service_address(value)
    assert "secret" not in str(error.value)


def test_api_health_probe_ignores_redirects_and_never_uses_a_session(monkeypatch):
    requests = []
    data = {"app": "mn-molecular-design-studio", "status": "ok", "api_version": "v1"}

    class Probe:
        status = 200

        def __init__(self, host, port, timeout):
            assert host == "::1" and port == 8766 and 0 < timeout <= 2

        def request(self, method, path):
            requests.append((method, path))

        def getresponse(self):
            return self

        def read(self, length):
            return json.dumps(data).encode()[:length]

        def close(self):
            pass

    monkeypatch.setattr(health, "HTTPConnection", Probe)
    endpoint = "http://[::1]:8766/"
    assert health.api_report(endpoint) == data
    Probe.status = 302
    assert not health.api_report(endpoint)
    assert len(requests) == 2 and requests[0] == ("GET", "/api/v1/health")
    Probe.status = 200
    data["padding"] = "x" * 32768
    assert not health.api_report(endpoint)
    assert not health.api_report("http://x:bad")


def test_address_save_rechecks_identity_and_revision_before_writing(tmp_path, monkeypatch):
    previous = workspace.load_settings(tmp_path)["api_base_url"]
    state = release.release_info().copy()
    monkeypatch.setattr(health, "api_report", lambda url: state)
    diagnostics.save_address(tmp_path, previous, "http://LOCALHOST:9000/")
    updated = "http://localhost:9000"
    assert workspace.load_settings(tmp_path)["api_base_url"] == updated
    with pytest.raises(ValueError, match="Reload"):
        diagnostics.save_address(tmp_path, previous, "http://localhost:9001")
    state["code_revision"] = "bad-version"
    with pytest.raises(ValueError, match="build"):
        diagnostics.save_address(tmp_path, updated, previous)
    assert workspace.load_settings(tmp_path)["api_base_url"] == updated


def test_status_distinguishes_different_incomplete_and_offline_workers(tmp_path, monkeypatch):
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(tmp_path))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(tmp_path / "runs"))
    active = {"labels": {"app_home": str(tmp_path), "results_root": str(tmp_path / "runs")}}
    assert health.worker_report([active])["worker_paths"] == "Match"
    assert health.worker_report(None)["workers"] is None
    assert health.worker_report([])["workers"] == 0
    assert health.worker_report([active, {}])["worker_paths"] == "Incomplete labels"
    status = health.worker_report([active, {"labels": {"results_root": "/other"}}, {}])
    assert status["worker_mismatch"] == status["worker_unknown"] == 1
    assert status["worker_paths"] == "Paths differ"
    assert str(tmp_path) not in json.dumps(status)


def test_agent_reports_expire_and_must_match_local_identity(tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path))
    cfg = {"mode": "peer"}
    assert health.agent_state(cfg) == "No report"
    path = tmp_path / "agent-status.json"
    data = {"online": True, "last_heartbeat": time.time(), "node_id": config.identity()}
    config.atomic_json(path, data)
    assert health.agent_state(cfg) == "Recent"
    config.atomic_json(path, dict(data, last_heartbeat=time.time()-60))
    assert health.agent_state(cfg) == "Stale"
    config.atomic_json(path, dict(data, node_id="another"))
    assert health.agent_state(cfg) == "Wrong workstation"


def test_three_hosts_partial_reports_and_redacted_export(tmp_path, monkeypatch):
    local = dict(release.release_info(), name="private workstation", accounts="private digest",
                 jobs=5, workers=2, worker_paths="Match", active=1, sharing=True, agent="Recent")
    outdated = dict(local, name="private peer", code_revision="a"*64, worker_paths="/private/path")
    offline = {"name": "unavailable peer"}
    rows = list(diagnostics.comparison([local, outdated, offline], local))
    assert [r["Version"] for r in rows] == ["Match", "Differs", "Unavailable"]
    assert rows[-1]["Workers"] is None
    report = diagnostics.support_report(rows, local, {}, True)
    assert report["entry"] == "Workshop"
    assert "private" not in json.dumps(report)
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    path = config.home() / "config.json"
    path.write_text("invalid")
    (tmp_path / "settings.json").write_text(json.dumps({"api_base_url": "http://user:private@example"}))
    checks = diagnostics.checks(tmp_path, config.load(), "invalid")
    assert checks["Studio settings"] == checks["Connection settings"] == "Review file"
    assert "private" not in json.dumps(checks)
    with pytest.raises(ValueError):
        config.save({"accept_jobs": False})
    assert path.read_text() == "invalid"


def test_admin_settings_api_uses_the_same_folder_and_address_checks(api_data):
    client = api_data["client"]
    path = "/api/v1/admin/settings"
    snapshot = client.get(path).json()
    student = {"Authorization": "Bearer " + api_data["student_token"]}
    assert client.patch(path, json={"api_base_url": "http://localhost:8888"}, headers=student).status_code == 403
    target = api_data["root"] / "elsewhere"
    target.mkdir()
    (target / "foreign").touch()
    for change in ({"api_base_url": "http://studio:65536"}, {"results_directory": str(target)},
                   {"results_directory": snapshot["reference_directory"]}, {"reference_directory": "relative"}):
        assert client.patch(path, json=change).status_code == 422
        assert client.get(path).json() == snapshot
    valid = {"api_base_url": "http://localhost:8888", "catalog_highlight_days": 45}
    assert client.patch(path, json=valid).json() == snapshot | valid


def test_bad_coordinator_address_cannot_create_enrollment_or_save_credentials(api_data):
    client = api_data["client"]
    before = config.load()
    address = "/api/v1/admin/workstation"
    response = client.patch(address, json={"mode": "coordinator", "coordinator_url": "http://example:bad"})
    assert response.status_code == 422 and config.load() == before
    assert not (config.home() / "coordinator.sqlite3").exists()
    peers = [{"id": str(uuid.uuid4()), "url": url} for url in ("http://pc:8766", "http://PC:8766/")]
    assert client.patch(address, json={"peers": peers}).status_code == 422


def test_advanced_controls_are_not_exposed_to_students_or_service_sessions():
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.settings_advanced_ui import render
render(st.session_state["actor"], None, None, None, False)
""")
    for actor in ({"role": "user"}, {"role": "admin", "disabled": True}, {"role": "admin", "mcp_session": True}):
        app.session_state["actor"] = actor
        app.run()
        assert not app.exception and not app.button and not app.text_input and not app.subheader


def test_bad_peer_configuration_is_not_treated_as_an_empty_healthy_pool(tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path))
    current = dict(config.load(), mode="peer", coordinator_url="http://localhost:8766",
                   peers=[{"id": "invalid", "url": "http://host:invalid"}])
    monkeypatch.setattr(health, "_peer", lambda *_: pytest.fail("No malformed peer connections"))
    local = dict(release.release_info(), workers=1, active=1, accounts="ok", access="ok",
                 jobs=5, structures=0, sharing=True, presets="ok")
    monkeypatch.setattr(health, "local_report", lambda: local)
    monkeypatch.setattr(health, "api_report", lambda *_: local)
    rows, api = health.snapshot(current, "http://localhost:8766")
    assert len(rows) == 2 and "code_revision" not in rows[1]
    assert all(card[2] for card in health.summarize(rows, api, peer_mode=True).values())
