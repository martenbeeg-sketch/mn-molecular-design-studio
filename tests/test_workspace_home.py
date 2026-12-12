from __future__ import annotations

import json

import pytest

from mn_molecular_design_studio import workspace


def test_app_home_is_used_when_workspace_home_is_not_set(tmp_path, monkeypatch):
    app_home = tmp_path / "isolated-studio"
    results = app_home / "saved-results"
    references = app_home / "references"
    app_home.mkdir()
    (app_home / "settings.json").write_text(json.dumps({
        "results_directory": str(results),
        "reference_directory": str(references),
    }))
    monkeypatch.delenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", raising=False)
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(app_home))

    assert workspace._studio_home() == app_home.resolve()
    assert workspace.ensure_studio_workspace() == app_home.resolve()
    assert workspace._studio_home() == app_home.resolve()
    assert results.is_dir()
    assert references.is_dir()


def test_workspace_home_override_has_precedence_over_app_home(tmp_path, monkeypatch):
    workspace_home = tmp_path / "workspace"
    app_home = tmp_path / "runtime"
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(workspace_home))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(app_home))

    assert workspace._studio_home() == workspace_home.resolve()


def test_parallel_worker_default_is_shared_and_preserves_overrides(tmp_path, monkeypatch):
    from mn_molecular_design_studio import candidate_execution
    from mn_molecular_design_studio.engine.workflow_engine.core import scheduler
    from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import (
        validate_workflow_request, workflow_schema,
    )

    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(tmp_path))
    monkeypatch.setattr(scheduler, "configured_cpu_slots", lambda: 24)
    assert workspace.parallel_cpu_workers() == 16
    workspace.save_settings({"parallel_cpu_workers": 12}, tmp_path)
    assert candidate_execution.policy({"mode": "sharded"})["cpu_cores"] == 12
    assert candidate_execution.node_policy({}, {"kind": "ipsae"})["cpu_cores"] == 12
    assert candidate_execution.node_policy({}, {"kind": "rosetta_metrics", "execution": {"cpu_cores": 5}})["cpu_cores"] == 5

    candidates = tmp_path / "candidates.jsonl"
    candidates.write_text("")
    request_path = tmp_path / "workflow.json"
    for workflow in ("analysis.ipsae", "analysis.rosetta", "analysis.plip", "analysis.pandamap", "analysis.posebusters"):
        request = {"schema_version": 1, "workflow": workflow,
                   "parameters": {"source_run_dir": str(tmp_path), "candidates_jsonl": str(candidates)}}
        request_path.write_text(json.dumps(request))
        assert validate_workflow_request(request_path)["resources"]["cpu_cores"] == 12
        request["resources"] = {"cpu_cores": 6}
        request_path.write_text(json.dumps(request))
        assert validate_workflow_request(request_path)["resources"]["cpu_cores"] == 6

    for workflow in ("analysis.native_ligand_interactions", "analysis.pharmit_pose_match",
                     "analysis.rosetta_fastrelax", "analysis.foldseek", "analysis.binderscope",
                     "ligand.docking.vina", "ligand.docking.rosetta_ligand",
                     "library.prepare", "library.centroids"):
        fields = {field["name"]: field for field in workflow_schema(workflow)["parameters"]}
        assert fields["cpu_cores"]["default"] == 12

    workspace.save_settings({"parallel_cpu_workers": 32}, tmp_path)
    assert workspace.parallel_cpu_workers() == 24
    with pytest.raises(ValueError, match="whole number"):
        workspace.save_settings({"parallel_cpu_workers": True}, tmp_path)
