"""Resume a real saved pipeline output in an isolated Studio project."""
import json
from types import SimpleNamespace

import pytest

from mn_molecular_design_studio import job_catalog, pipeline_graph as graphs, screening_stages as stages
from mn_molecular_design_studio.engine.workflow_engine.workflows import graph_pipeline as runner
from mn_molecular_design_studio.runtime import runs_root
from test_api_integrations import api_data
from test_molecular_database_policy import _make_run


@pytest.fixture
def saved(api_data):
    user, project = api_data["student"], api_data["project"]["id"]
    root = _make_run(SimpleNamespace(root=runs_root().parent / "db"), "campaign", "measurements",
                     owner=user["id"], project=project, tool="visual_pipeline", workflow="visual_pipeline")
    graph = graphs.use_shared_pipeline_template("assess_selected_poses")
    (root / "graph_snapshot.json").write_text(json.dumps(graph))
    rows = [dict(candidate_id=c, stage="analysis", source_tool="docked_pose_assess",
                 raw_metadata={"compound_id": c, "ligand_smiles": "CCO"}, metrics=metrics)
            for c, metrics in (("hit", {"posebusters_failed_test_count": 0}),
                               ("miss", {"posebusters_failed_test_count": 2}), ("unknown", {}))]
    runner._local_source(root, "output", rows)
    job_catalog._upsert(runs_root(), root, refresh_artifacts=True)
    draft = graphs.use_shared_pipeline_template("filter_pose_measurements")
    params = draft["nodes"][0]["data"]["params"]
    params.update(source_job="campaign/measurements", source_step="output")
    return user, project, draft, params


def test_filter_saved_results_without_rerunning_assessment(saved, monkeypatch, api_data):
    from test_api_integrations import headers

    user, project, draft, params = saved
    response = api_data["client"].post("/api/v1/pipelines/validate", headers=headers(api_data, "student"),
                                       json={"project_id": project, "graph": draft})
    assert response.is_success, response.text
    path = stages.resolve_stage(params, user, project)
    original = path.read_bytes()
    assert len(stages.measurement_sample(params, user, project)) == 3
    monkeypatch.setattr(runner, "_submit", lambda *a, **k: pytest.fail("No new tool job"))
    run = runner.run_graph_pipeline(draft, "Revisit", user["id"], project, reuse_completed=False)
    state = runner.read_json(run / "graph_execution.json")
    assert state["status"] == "completed", [s.get("error") for s in state["nodes"].values()]
    rows = runner.read_json(run / "result.json")["outputs"]["candidates"]
    assert {row["raw_metadata"]["pipeline_result_node"]: row["raw_metadata"]["compound_id"]
            for row in rows} == {"out": "hit", "fail": "miss", "unresolved": "unknown"}
    assert all(row["raw_metadata"]["screening_input"]["step"] == "output" for row in rows)
    assert path.read_bytes() == original
    assert "campaign/measurements" not in json.dumps(graphs.template_draft(draft))

    # Continue directly from the actual filter output. Never use a combined
    # review table or a rejected/unresolved Results port as the new library.
    job_catalog._upsert(runs_root(), run, refresh_artifacts=True)
    ref = "campaign/" + run.name
    assert set(stages.stages(ref, user, project, stages.SHORTLIST)) == {"select"}
    for template in ("screen_shortlist", "redock_shortlist"):
        graph = graphs.use_shared_pipeline_template(template)
        settings = graph["nodes"][0]["data"]["params"]
        settings.update(source_job=ref, source_step="select")
        passing, _, _ = stages.restore_stage(settings, user, project)
        assert [row["raw_metadata"]["compound_id"] for row in passing] == ["hit"]
        for key in ("fail", "unresolved", "out"):
            with pytest.raises(ValueError, match="available output"):
                stages.restore_stage({**settings, "source_step": key}, user, project)
    path = stages.resolve_stage(settings, user, project)
    passing[0]["raw_metadata"]["selection"]["selected"] = False
    path.write_text(json.dumps(passing[0]) + "\n")
    with pytest.raises(ValueError, match="confirmed passing"):
        stages.restore_stage(settings, user, project)


def test_saved_output_respects_project_user_type_and_location(saved, api_data, tmp_path):
    user, project, draft, params = saved
    with pytest.raises(PermissionError):
        stages.resolve_stage(params, user, "different")
    with pytest.raises((PermissionError, FileNotFoundError)):
        stages.resolve_stage(params, api_data["other"], project)
    for invalid in ({"source_step": "../output"}, {"source_job": "campaign/../other"},
                    {"pose_input": stages.EVIDENCE}, {"pose_input": stages.POSES}):
        with pytest.raises(ValueError):
            stages.resolve_stage({**params, **invalid}, user, project)
    path = stages.resolve_stage(params, user, project)
    moved = path.rename(tmp_path / "outside.jsonl")
    path.symlink_to(moved)
    with pytest.raises(ValueError):
        stages.resolve_stage(params, user, project)


def test_stage_picker_covers_all_steps_and_uses_registered_templates():
    from mn_molecular_design_studio.pipeline_templates_ui import SCREENING_STAGES
    assert len(SCREENING_STAGES) == 13
    for _, keys in SCREENING_STAGES:
        assert keys and set(keys) <= graphs.SHARED_TEMPLATE_STARTERS.keys()
