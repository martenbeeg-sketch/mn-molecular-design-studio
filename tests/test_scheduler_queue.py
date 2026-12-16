import json

from mn_molecular_design_studio.engine.workflow_engine.core.scheduler import _docker_cpu_quota_supported, queued_worker_runs


def _write_run(root, name, metadata):
    run_dir = root / "design" / name
    run_dir.mkdir(parents=True)
    (run_dir / "metadata.json").write_text(json.dumps(metadata))
    (run_dir / "worker_request.json").write_text("{}")
    return run_dir


def test_local_scheduler_ignores_distributed_proxy_runs(tmp_path):
    local_run = _write_run(tmp_path, "local", {"status": "queued"})
    cluster_proxy = _write_run(tmp_path, "cluster-proxy", {
        "status": "queued", "cluster_remote": True,
    })
    central_scheduler_run = _write_run(tmp_path, "central-scheduler", {
        "status": "queued", "scheduler_backend": "mn-compute-scheduler",
    })

    assert queued_worker_runs(tmp_path) == [local_run]
    assert cluster_proxy not in queued_worker_runs(tmp_path)
    assert central_scheduler_run not in queued_worker_runs(tmp_path)


def test_cgroup_v2_root_can_support_quotas_without_a_cpu_max_file(tmp_path):
    controllers = tmp_path / "cgroup.controllers"
    controllers.write_text("cpuset cpu io memory\n")
    assert _docker_cpu_quota_supported(tmp_path)
    controllers.write_text("cpuset io memory\n")
    assert not _docker_cpu_quota_supported(tmp_path)


def test_automatic_gpu_count_skips_a_busy_device_and_waits_for_a_full_group(tmp_path, monkeypatch):
    from mn_molecular_design_studio.engine.workflow_engine.core import scheduler
    from types import SimpleNamespace
    from mn_molecular_design_studio.engine.mn_compute_scheduler.resources import GPUCapacity, ResourceSnapshot

    run = tmp_path / "queued"
    run.mkdir()
    scheduler.write_json(run / "metadata.json", {"status": "queued", "queue_resource": "gpu", "tool": "boltz2"})
    snapshot = ResourceSnapshot(8, 24, 32, 99, 100, (GPUCapacity(0, 20, 24), GPUCapacity(1, 20, 24)))
    state = tmp_path / "resources"
    monkeypatch.setattr(scheduler, "shared_state_dir", lambda: state)
    monkeypatch.setattr(scheduler, "capture_resource_snapshot", lambda _path: snapshot)
    monkeypatch.setattr(scheduler, "queued_worker_runs", lambda _root: [run])
    allocations = []
    worker_status = None

    def launch(_run, request):
        allocations.append(request.gpu_device)
        return SimpleNamespace(pid=1234, poll=lambda: worker_status)

    service = scheduler.WorkerScheduler(cpu_slots=8, gpu_devices=["0", "1"], launcher=launch, root=tmp_path)
    busy = scheduler.acquire_gpu_lease(0, run_id="busy", worker_id="other", workflow="other", state_root=state)
    try:
        scheduler.write_json(run / "worker_request.json", {"resources": {"gpu_device": "auto", "gpu_count": 2}})
        assert service.schedule_once() == []
        assert "Waiting for 2 eligible GPUs" in scheduler.read_json(run / "metadata.json")["scheduler_wait_reason"]

        # The waiting group released GPU 1, so a one-device step can proceed.
        scheduler.write_json(run / "worker_request.json", {"resources": {"gpu_device": "auto", "gpu_count": 1}})
        assert service.schedule_once() == [run]
        assert allocations == ["1"]
    finally:
        busy.release()
    worker_status = 0
    scheduler.write_json(run / "metadata.json", {"status": "queued", "queue_resource": "gpu", "tool": "boltz2"})
    scheduler.write_json(run / "worker_request.json", {"resources": {"gpu_device": "auto", "gpu_count": 2}})
    assert service.schedule_once() == [run]
    assert allocations == ["1", "0,1"]
    service._refresh_active()
