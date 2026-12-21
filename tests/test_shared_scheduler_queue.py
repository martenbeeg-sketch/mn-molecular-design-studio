"""Shared scheduler reporting must not affect Studio admission or dispatch."""

from types import SimpleNamespace
from unittest.mock import Mock, call

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio.cluster import scheduler_queue_ui as ui
from mn_molecular_design_studio.engine.workflow_engine.core import central_scheduler as scheduler
from mn_molecular_design_studio.engine.workflow_engine.core.scheduler_queue import read_queue


def job(key, app="mn-benchmark", status="queued", **params):
    return {"job_id": key, "status": status, "app_id": app, **params}


def row(app, waiting=0, paused=0, running=0, campaigns=0, unverified=0):
    return dict(app_id=app, waiting=waiting, paused=paused, running=running,
                paused_campaigns=campaigns, unverified=unverified)


def test_same_campaign_id_is_independent_per_app_and_running_work_stays_running(monkeypatch):
    bench = "mn-benchmark"
    studio = scheduler.APP_ID
    jobs = [
        job("a", campaign_id="one"),
        job("b", payload={"campaign_id": "one"}),
        job("c", payload={"request": {"inputs": {"campaign_id": "two"}}}),
        job("d", studio, campaign_id="one"),
        job("e", "another-tool"),
        job("f", bench, "running", campaign_id="one"),
    ]
    control = Mock(side_effect=lambda **kw: {**kw, "paused": kw["app_id"] == bench, "reason": "private"})
    client = SimpleNamespace(
        base_url="local", health=lambda: {"status": "ok"},
        status=lambda: {"job_counts": {"running": 1, "queued": 5, "cancelled": 388},
                        "workers": [{"app_id": studio, "online": True}, {"app_id": bench, "online": True}]},
        list_jobs=lambda status, limit, app_id: [j for j in jobs if j["status"] == status],
        campaign_status=control,
    )
    monkeypatch.setattr(scheduler, "_client", lambda **kw: client)
    result = scheduler.scheduler_status()
    assert result["workers"] == [{"app_id": studio, "online": True}]
    assert result["queue"] == [
        row("another-tool", waiting=1), row(bench, paused=3, running=1, campaigns=2), row(studio, waiting=1),
    ]
    assert control.call_count == 3
    assert control.call_args_list.count(call(app_id=bench, campaign_id="one")) == 1


def test_empty_queue_is_different_from_missing_status_and_does_not_read_history():
    assert read_queue(None, {"completed": 20000, "cancelled": 388}) == []
    assert read_queue(None, None) is None
    assert read_queue(None, {"queued": "bad"}) is None


def test_large_campaign_uses_full_verified_count_and_marks_remaining_jobs_unknown():
    client = Mock()
    client.list_jobs.return_value = [job(str(i), campaign_id="a") for i in range(1000)]
    client.campaign_status.return_value = dict(app_id="mn-benchmark", campaign_id="a", paused=True,
                                               job_counts={"queued": 1200})
    assert read_queue(client, {"queued": 1203}) == [
        row("", unverified=3), row("mn-benchmark", paused=1200, campaigns=1),
    ]
    client.list_jobs.assert_called_once_with(status="queued", app_id="", limit=1000)
    client.campaign_status.assert_called_once()


@pytest.mark.parametrize("response", [
    TimeoutError(), {"app_id": "other", "campaign_id": "one", "paused": False},
    {"app_id": "mn-benchmark", "campaign_id": "one", "paused": "false"}, {},
])
def test_control_lookup_failure_or_mismatch_never_reports_waiting(response):
    client = Mock()
    client.list_jobs.return_value = [job("a", campaign_id="one")]
    client.campaign_status.side_effect = [response]
    assert read_queue(client, {"queued": 1}) == [row("mn-benchmark", unverified=1)]


def test_partially_available_pages_and_job_transition_do_not_overstate_waiting():
    client = Mock()
    client.list_jobs.side_effect = [[job("a", status="running")], [job("a"), job("b"), job("b")]]
    assert read_queue(client, {"running": 1, "queued": 2}) == [
        row("", unverified=1), row("mn-benchmark", waiting=1, running=1),
    ]
    client.list_jobs.side_effect = TimeoutError()
    assert read_queue(client, {"running": 2, "queued": 10}) == [row("", running=2, unverified=10)]


def test_for_admin_only_and_on_demand(monkeypatch, tmp_path):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path))
    queues = Mock(return_value=[("here", [row("mn-benchmark", paused=388, campaigns=2)])])
    monkeypatch.setattr(ui, "workstation_queues", queues)
    script = 'from mn_molecular_design_studio.cluster.ui import settings\nsettings({"role": "%s"}, "token")'
    student = AppTest.from_string(script % "user").run()
    assert not student.exception and not student.button
    admin = AppTest.from_string(script % "admin").run()
    queues.assert_not_called()
    admin.button(key="settings-check-queues").click().run()
    assert not admin.exception
    assert [(m.label, m.value) for m in admin.metric] == [
        ("Waiting to run", "0"), ("Paused jobs", "388"), ("Running", "0"),
    ]
    assert admin.dataframe[0].value["App"].tolist() == ["MN-Benchmark"]
    assert admin.dataframe[0].value["Paused campaigns"].tolist() == [2]
    queues.return_value = [("here", [])]
    admin.button(key="settings-check-queues").click().run()
    assert not admin.dataframe and all(m.value == "0" for m in admin.metric)


def test_missing_or_wrong_peer_cannot_be_mistaken_for_an_empty_queue(monkeypatch):
    monkeypatch.setattr(scheduler, "scheduler_status", lambda: {"queue": [row(scheduler.APP_ID, waiting=3)]})

    def remote(path, base_url, timeout):
        assert path == "/peer/scheduler-queue"
        if base_url == "offline":
            raise ui.transport.ClusterUnavailable("offline")
        return {"node_id": "b", "queue": [row("mn-benchmark", paused=388, campaigns=2)]}

    monkeypatch.setattr(ui.transport, "node_request", remote)
    peers = [{"name": name, "id": name, "url": name} for name in ("b", "offline", "wrong")]
    reports = ui.workstation_queues({"mode": "peer", "name": "a", "peers": peers})
    assert reports == [("a", [row(scheduler.APP_ID, waiting=3)]),
                       ("b", [row("mn-benchmark", paused=388, campaigns=2)]),
                       ("offline", None), ("wrong", None)]
    app = AppTest.from_string(
        f"from mn_molecular_design_studio.cluster.scheduler_queue_ui import render_queues\nrender_queues({reports!r})"
    ).run()
    assert not app.exception
    assert "offline, wrong" in app.warning[0].value
    assert [metric.value for metric in app.metric] == ["3", "388", "—"]
    assert app.dataframe[0].value["App"].tolist() == ["Molecular Design Studio", "MN-Benchmark"]


def test_full_shared_page_does_not_hide_studio_or_count_it_twice(monkeypatch):
    client = Mock()
    client.status.return_value = {"job_counts": {"queued": 1002}, "workers": []}
    first = job("studio-1", scheduler.APP_ID)
    client.list_jobs.side_effect = [
        [job(str(i)) for i in range(999)] + [first],
        [first, job("studio-2", scheduler.APP_ID), job("studio-3", scheduler.APP_ID)],
    ]
    monkeypatch.setattr(scheduler, "_client", lambda **kw: client)
    assert scheduler.scheduler_status()["queue"] == [row("mn-benchmark", waiting=999),
                                                      row(scheduler.APP_ID, waiting=3)]
    assert client.list_jobs.call_args_list[-1] == call(status="queued", app_id=scheduler.APP_ID, limit=1000)
