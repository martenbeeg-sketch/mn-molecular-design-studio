"""Admin calculation settings and permission previews without submitting jobs."""

from copy import deepcopy
import json

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import (
    calculation_defaults as defaults, calculation_settings_ui, candidate_execution, pipeline_graph_ui, workspace,
)
from mn_molecular_design_studio.cluster import config, ui, workstation_access as access
from test_workstation_access import lab, web, URL


def test_new_pipeline_uses_only_resource_defaults_and_keeps_saved_work(tmp_path, monkeypatch):
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(tmp_path))
    state = {}
    monkeypatch.setattr(pipeline_graph_ui.st, "session_state", state)
    pipeline_graph_ui.start_new_pipeline("original")
    original = deepcopy(state["original-graph"])
    before = defaults.load()
    assert before == defaults.factory()
    proposal = dict(before, cpu_cores=7, min_vram_gb=12., max_in_flight=6, retries=0, ram_gb=9.)
    defaults.save(tmp_path, before, proposal)
    pipeline_graph_ui.start_new_pipeline("new")
    new = state["new-graph"]
    assert set(new["candidate_execution"]) == set(defaults.PIPELINE_FIELDS)
    policy = candidate_execution.policy(new["candidate_execution"])
    assert policy["mode"] == "native" and "gpu_device" not in policy
    assert policy["placement"] == candidate_execution.policy()["placement"]
    assert policy["batch_size"] == candidate_execution.policy()["batch_size"]
    assert all(proposal[name] == policy[name] for name in defaults.PIPELINE_FIELDS)
    step = {"kind": "ipsae", "execution": {"cpu_cores": 2, "mode": "sharded", "batch_size": 500}}
    assert candidate_execution.node_policy(new, step)["cpu_cores"] == 2
    assert candidate_execution.node_policy(new, step)["batch_size"] == 500
    pipeline_graph_ui._activate_graph("old", original, "r1")
    assert state["old-graph"] == state["original-graph"] == original
    defaults.save(tmp_path, proposal, defaults.factory())
    assert defaults.new_pipeline_settings() == {}
    assert new["candidate_execution"]["cpu_cores"] == 7


def test_only_calculation_fields_change_and_stale_edits_are_rejected(tmp_path):
    path = tmp_path / "settings.json"
    initial = {"reference_directory": str(tmp_path / "absent"), "api_base_url": "http://localhost:8766",
               "custom": {"version": 4}}
    path.write_text(json.dumps(initial))
    before = defaults.load(tmp_path)
    updated = dict(before, parallel_cpu_workers=21, retries=0)
    defaults.save(tmp_path, before, updated)
    assert defaults.load(tmp_path) == updated
    assert json.loads(path.read_text()).items() >= initial.items()
    assert not (tmp_path / "absent").exists()
    with pytest.raises(ValueError, match="Reload"):
        defaults.save(tmp_path, before, dict(before, cpu_cores=3))
    assert defaults.load(tmp_path) == updated
    workspace.save_settings(dict(workspace.load_settings(tmp_path), catalog_highlight_days=2), tmp_path)
    assert defaults.load(tmp_path) == updated


@pytest.mark.parametrize("change", [{"placement": "auto"}, {"gpu_device": "0"}, {"parallel_cpu_workers": False},
                                    {"max_in_flight": 0}, {"cpu_cores": 0}, {"min_vram_gb": float("inf")},
                                    {"ram_gb": -2.0}, {"retries": 6}, {"mode": "sharded"}])
def test_local_defaults_validate_with_the_pipeline_policy(tmp_path, change):
    before = defaults.factory()
    with pytest.raises(ValueError):
        defaults.save(tmp_path, before, before | change)
    assert not (tmp_path / "settings.json").exists()


def test_broken_settings_are_preserved(tmp_path):
    path = tmp_path / "settings.json"
    path.write_text("invalid")
    with pytest.raises(ValueError):
        defaults.save(tmp_path, defaults.factory(), defaults.factory())
    assert path.read_text() == "invalid"


def test_preview_effective_workers_discard_and_stale_save(tmp_path, monkeypatch):
    monkeypatch.setattr(calculation_settings_ui, "configured_cpu_slots", lambda: 5)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.calculation_settings_ui import render
render(st.session_state["actor"], st.session_state["home"])
""", default_timeout=20)
    app.session_state["home"] = tmp_path
    app.session_state["actor"] = {"role": "user"}
    app.run()
    assert not app.exception and not app.number_input and not app.button
    app.session_state["actor"] = {"role": "admin"}
    app.run()
    assert not app.exception
    assert any("5 workers per job" in m.value for m in app.markdown)
    app.number_input(key="settings-default-cpu_cores").set_value(7).run()
    assert any("exceeds local" in w.value for w in app.warning)
    assert app.button(key="settings-open-queues").disabled
    app.button(key="settings-discard-calculation").click().run()
    assert app.number_input(key="settings-default-cpu_cores").value == 4
    app.number_input(key="settings-default-cpu_cores").set_value(3).run()
    defaults.save(tmp_path, defaults.factory(), dict(defaults.factory(), cpu_cores=8))
    app.run()
    assert app.button(key="settings-save-calculation").disabled
    app.button(key="settings-discard-calculation").click().run()
    assert app.number_input(key="settings-default-cpu_cores").value == 8
    assert not app.exception


def test_access_preview_counts_only_enabled_accounts_and_respects_exclusions(lab, web):
    store, local, remote, payload = lab
    client, _ = web
    payload["rules"][local]["excluded_users"] = ["g"]
    assert client.put(URL, json=payload).status_code == 200
    report = client.get(URL).json()
    before = deepcopy(report)
    accounts = {a["id"]: a["username"] for a in report["accounts"] if not a["disabled"]}
    rules = {key: dict(rule, paused_gpu_ids=[]) for key, rule in payload["rules"].items()}
    rules[local]["paused_gpu_ids"] = [0]
    changes, blocked = ui._access_changes(report["computers"], accounts, report["groups"],
                                          {"Students": ["g"]}, rules)
    assert blocked == ["student"]
    assert len(changes) == 1 and changes[0]["Lose access"] == "student"
    assert changes[0]["Gain access"] == "—" and changes[0]["Pause GPU IDs"] == "0"
    assert report == before
    assert access.permits(access.read(), local, "s")


def test_monitoring_does_not_read_account_lists_or_expose_editors(lab, monkeypatch):
    store, local, remote, payload = lab
    calls = []

    def request(path, *args, **kwargs):
        calls.append(path)
        return {"nodes": store.workstation_reports("a")}

    monkeypatch.setattr(ui, "_request", request)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.cluster.ui import settings
settings(st.session_state["actor"], "test")
""")
    for actor in ({"role": "user"}, {"role": "admin", "disabled": True}, {"role": "admin", "mcp_session": True}):
        app.session_state["actor"] = actor
        app.run()
        assert not app.exception and not app.button and not app.tabs
    assert not calls
    app.session_state["actor"] = {"id": "a", "role": "admin"}
    app.run()
    assert not app.exception and calls == ["/nodes"]
    assert [t.label for t in app.tabs] == ["Status", "Queues", "Access & GPUs", "Connection"]
    assert not app.toggle and not app.multiselect
    assert config.load()["mode"] == "peer"
