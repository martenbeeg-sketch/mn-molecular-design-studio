from __future__ import annotations

import json

from mn_molecular_design_studio.job_catalog import set_job_hidden


def test_results_visibility_changes_without_removing_run_files(tmp_path, monkeypatch):
    run_root = tmp_path / "runs"
    run_dir = run_root / "vina" / "run-1"
    run_dir.mkdir(parents=True)
    metadata_path = run_dir / "metadata.json"
    metadata_path.write_text(json.dumps({"tool": "vina", "status": "completed"}))
    output_path = run_dir / "result.json"
    output_path.write_text('{"success": true}')
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(run_root))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(tmp_path / "studio"))

    set_job_hidden("vina", "run-1", True)
    assert json.loads(metadata_path.read_text())["hidden"] is True
    assert output_path.read_text() == '{"success": true}'

    set_job_hidden("vina", "run-1", False)
    assert json.loads(metadata_path.read_text())["hidden"] is False


def test_revoking_membership_hides_owned_jobs_across_all_catalog_views(tmp_path, monkeypatch):
    from mn_molecular_design_studio import auth, job_catalog

    root = tmp_path / "runs"
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(root))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(tmp_path / "studio"))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(tmp_path / "studio"))
    owner = {"id": "owner", "role": "user"}
    admin = {"id": "admin", "role": "admin"}
    member = {"id": "member", "role": "user"}
    memberships = {"owner": ["team"], "member": ["team"]}
    monkeypatch.setattr(auth, "accessible_project_ids", lambda u: memberships[u["id"]])
    for name, project in (("shared", "team"), ("personal", None), ("legacy", "")):
        run = root / "fixture" / name
        run.mkdir(parents=True)
        (run / "metadata.json").write_text(json.dumps({
            "status": "completed", "tool": name, "studio_owner_id": "owner", "project_id": project,
        }))
        job_catalog.update_job_project(run)

    def verify(user, names):
        scope = dict(access_owner_id=user["id"], accessible_project_ids=memberships.get(user["id"], []),
                     access_admin=user["role"] == "admin")
        page = job_catalog.search_jobs(**scope, include_status_counts=True)
        assert page["total"] == len(names)
        assert {item["run_id"] for item in page["items"]} == names
        assert {item["run_id"] for item in job_catalog.iter_jobs_for_export(**scope)} == names
        assert set(job_catalog.job_list_facets(**scope)["tools"]) == names
        for name in ("shared", "personal", "legacy"):
            job = job_catalog.get_job_access_record("fixture", name)
            assert auth.can_access_job(user, job) == (name in names)
            assert job_catalog.path_is_within_accessible_job(root / "fixture" / name / "metadata.json", **scope) == (name in names)

    all_jobs = {"shared", "personal", "legacy"}
    verify(owner, all_jobs)
    memberships["owner"] = ["unrelated"]
    verify(owner, {"personal", "legacy"})
    verify(member, {"shared"})
    verify(admin, all_jobs)
    memberships["owner"] = ["team"]
    verify(owner, all_jobs)
    assert not auth.can_access_job({"role": "user"}, {"owner_id": None, "project_id": None})


def test_coordinator_checks_project_membership_before_ownership(tmp_path):
    import pytest
    from mn_molecular_design_studio.cluster import config
    from mn_molecular_design_studio.cluster.store import Store

    store = Store(tmp_path / "coordinator")
    node = store.enroll("test")["node_id"]
    owner = {"id": "owner", "role": "user", "project_ids": ["team"]}
    job_id = config.job_id(node, "fixture/sample")
    store.heartbeat(node, {}, [{
        "task_group": "fixture", "run_id": "sample", "cluster_job_id": job_id,
        "owner_id": owner["id"], "project_id": "team", "status": "completed",
    }])
    assert store.job(job_id, owner)["run_id"] == "sample"
    assert store.search(owner)["total"] == 1
    owner["project_ids"] = []
    assert store.search(owner)["total"] == 0
    with pytest.raises(LookupError):
        store.job(job_id, owner)
    member = {"id": "member", "role": "user", "project_ids": ["team"]}
    assert store.search(member)["total"] == 1
    assert store.job(job_id, member)["run_id"] == "sample"
