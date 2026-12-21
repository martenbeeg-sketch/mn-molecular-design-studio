import pytest

from mn_molecular_design_studio.result_profiles import PROFILES
from mn_molecular_design_studio.result_summary import METRICS, summarize


def test_every_profile_measure_has_an_explicit_display_definition():
    assert {key for profile in PROFILES.values() for key in profile.measurements} == set(METRICS)


@pytest.mark.parametrize("workflow,metrics,expected", [
    ("ligand.docking.unidock_pro", {"compound_count": 24, "scored_count": 24, "failed_count": 0},
     {"Compounds": "24", "Scored": "24", "Failed": "0"}),
    ("ligand.docking.gnina", {"best_score_kcal_mol": -8.13}, {"Best score": "-8.13 kcal/mol"}),
    ("ligand.docking.rosetta_ligand", {"scored_pose_count": 24, "best_estimated_dg_reu": -6.2},
     {"Scored poses": "24", "Best estimated ΔG": "-6.2 REU"}),
    ("ligand.md.analysis", {"selected_frame_count": 11, "trajectory_atom_count": 32888},
     {"Selected frames": "11", "Atoms": "32,888"}),
    ("ligand.md.openmm", {"production_ns": 0.05, "timestep_fs": 4.0},
     {"Production": "0.05 ns", "Time step": "4 fs"}),
    ("simulation.bioemu2", {"total_sampled_structures": 8}, {"Sampled structures": "8"}),
    ("library.prepare", {"compound_count": 5}, {"Compounds": "5"}),
    ("library.centroids", {"centroid_count": 4}, {"Centroids": "4"}),
    ("ligand.generation.omtra", {"generated_compound_count": 2}, {"Generated compounds": "2"}),
    ("sequence.boltzgen_inverse", {"sequence_count": 1}, {"Candidates": "0", "Sequences": "1"}),
    ("design.rfd4_proteina", {"input_design_count": 1}, {"Candidates": "0", "Input designs": "1"}),
])
def test_local_peer_inspection_and_catalog_agree(workflow, metrics, expected):
    job = {"workflow": workflow, "run_id": "run"}
    result = {"metrics": metrics}
    local = summarize(job, {"result": result, "candidate_count": 0})
    remote = summarize(dict(job, availability="online"),
                       {"results": {"result": result, "job": job, "candidates": []}})
    catalog = summarize(dict(job, metrics=metrics, candidate_summary={"candidate_count": 0}))
    assert remote.measurements == local.measurements == catalog.measurements
    assert {m.label: m.display for m in local.measurements} == expected


def test_missing_invalid_or_unrelated_metrics_do_not_produce_counts():
    job = {"tool": "gnina", "task_group": "ligand-docking", "metrics": {
        "compound_count": False, "scored_count": 2.5, "failed_count": -1, "best_score_kcal_mol": float("nan"),
        "selected_frame_count": 15, "input_path": "/private/file.pdb"}}
    summary = summarize(job)
    assert not summary.measurements and summary.candidate_count is None
    assert "/private" not in repr(summary)
    assert not summarize({}, {"result": {"outputs": {"tile_runs": [None]}, "metrics": []}}).measurements


def test_catalog_is_bounded_and_inspection_is_bound_to_the_source():
    reported = summarize({"tool": "ligandmpnn", "task_group": "design",
                          "metrics": {"candidate_count": 40}, "availability": "online"})
    assert reported.candidate_count == 40 and not reported.can_page

    class Unreadable(list):
        def __iter__(self):
            raise AssertionError("Summary enumerated candidates or artifacts")

    job = dict(tool="ligandmpnn", task_group="design", run_id="a", project_id="p", artifacts=Unreadable(),
               candidate_summary={"candidate_count": 100000}, availability="offline")
    assert not summarize(job).can_page
    job["availability"] = "online"
    assert summarize(job).can_page
    details = dict(job=job, candidates=Unreadable(), candidate_details_deferred=True, candidate_count=100000)
    assert summarize(job, details).deferred
    assert summarize(job, details).measurements[0].display == "100,000"
    for field in ("run_id", "task_group", "project_id"):
        with pytest.raises(ValueError, match="different job"):
            summarize(job, dict(details, results={"job": {field: "other"}}))


def test_pipeline_reports_preserve_independent_outputs_and_empty_clusters():
    job = {"tool": "visual_pipeline"}
    details = {"result": {"metrics": {"md_analysis_count": 2, "node_count": 3},
                          "outputs": {"tile_runs": [{"trajectory_paths": ["a", "b"]}],
                                      "md_analyses": [{}], "pipeline_nodes": {"n": {}}}}, "candidate_count": 0}
    summary = summarize(job, details)
    assert summary.outputs == {"trajectories", "report", "steps"}
    assert {m.label: m.value for m in summary.measurements} == {"Trajectories": 2, "MD analyses": 2, "Steps": 3}
    summary = summarize(job, {"foldseek_summary": {"rows": [{"cluster": 0}, {"cluster": None}]}})
    assert summary.measurements[0].value == 1
    assert "clusters" in summary.outputs


def test_header_prioritizes_reported_failures_and_keeps_each_original_measurement():
    from mn_molecular_design_studio.result_details_ui import _main_measurements

    summary = summarize({"tool": "optimized_prediction_af3_cuda", "task_group": "refolding-validation",
                         "metrics": {"candidate_count": 64, "task_count": 34, "completed_task_count": 32,
                                     "failed_task_count": 2, "sample_count": 64}})
    shown, full = _main_measurements(summary)
    assert shown == [("Failed tasks", "2"), ("Candidates", "64"), ("Tasks completed", "32 of 34")]
    assert dict(full)["Tasks completed"] == "32" and dict(full)["Tasks"] == "34"
    assert len(full) == len(summary.measurements)
    shown, full = _main_measurements(summarize({"tool": "visual_pipeline", "metrics": {"failed_steps": 0}}))
    assert shown == [("Failed steps", "0")] and not full


def test_common_renderer_escapes_job_labels():
    from mn_molecular_design_studio.result_details_ui import render_summary
    markup = []

    class Target:
        html = markup.append

    render_summary(Target, summarize({}), tool="<test>", context=[("Project", "<script>")],
                   run_id="<run>", location="<location>")
    assert "&lt;run&gt;" in markup[0] and "&lt;location&gt;" in markup[0]
    assert "<test>" not in markup[0] and "&lt;script&gt;" in markup[0]
    job = {"workflow": "ligand.md.prepare_amber", "has_candidate_collection": False}
    system = summarize(job, {"result": {"outputs": {"prepared_amber_system": "system.zip"}}, "candidate_count": 0})
    render_summary(Target, system, tool="Preparation")
    assert "Prepared system" in markup[-1] and "Candidates" not in markup[-1]


def test_output_capabilities_require_saved_evidence_and_respect_catalog_limits():
    job = {"workflow": "ligand.docking.gnina", "availability": "online"}
    assert not summarize(job).supports("poses", "view_3d")
    saved = {"result": {"outputs": {"pose_directory": "poses", "scores": "table"}}}
    summary = summarize(job, saved)
    assert summary.supports("poses", "view_3d") and summary.supports("scores", "export")
    assert not summary.supports("scores", "analyze_pose")
    assert not summarize(dict(job, availability="offline"), saved).supports("poses", "view_3d")
    stale = dict(job, has_candidate_collection=False, candidate_summary={"candidate_count": 33})
    assert not summarize(stale).can_page
    assert not summarize(stale, {"result": {"outputs": {"candidates": "old.jsonl"}}, "candidate_count": 33}).can_page


@pytest.mark.parametrize("workflow,fields,expected", [
    ("ligand.md.analysis", ["analysis_summary", "rmsf", "ligand_atom_pairs", "representative_frame"],
     {"report", "series", "contacts", "structures"}),
    ("ligand.generation.omtra", ["generated_compounds", "generated_coordinates", "generation_report"],
     {"compounds", "structures", "report"}),
    ("sequence.ligandmpnn", ["sequences_fasta", "sequences_csv", "candidates"], {"sequences", "candidates"}),
    ("refolding.optimized_prediction", ["batch_manifest", "structures", "validation_report"],
     {"manifest", "structures", "report"}),
])
def test_saved_output_shapes_survive_the_agent_envelope(workflow, fields, expected):
    job = {"workflow": workflow, "run_id": "sample"}
    result = {"outputs": {**dict.fromkeys(fields, "opaque"), "unknown_field": "ignored.pdb"}}
    local = summarize(job, {"result": result})
    peer = summarize(job, {"results": {"result": result, "job": job}})
    assert peer == local
    assert local.outputs == expected
    assert local.outputs <= set(local.profile.outputs)
    assert "opaque" not in repr(local)


def test_archived_validation_summary_preserves_decisions_without_offering_a_missing_collection():
    job = {"workflow": "analysis.validation_acceptance", "has_candidate_collection": False}
    metrics = {"validation_acceptance": {"candidate_count": 6, "accepted": 3, "rejected": 2, "unresolved": 1,
                                         "not_evaluated": 0, "source_run_id": "unrelated"}}
    summary = summarize(job, {"result": {"metrics": metrics}, "candidate_count": 0})
    assert not summary.can_page
    assert {m.label: m.value for m in summary.measurements} == {
        "Candidates": 6, "Accepted": 3, "Rejected": 2, "Unresolved": 1, "Not evaluated": 0,
    }
    assert not summarize({"workflow": "ligand.docking.vina", "metrics": metrics}).measurements


def test_historical_training_and_screening_are_not_interchangeable():
    model = {"task_group": "campaign", "tool": "active_learning_model",
             "metrics": {"training_compounds": 200, "round_number": 9}}
    screen = {"task_group": "campaign", "tool": "unidock_pro"}
    result = {"outputs": {"docking_scores.parquet": "scores"},
              "metrics": {"requested_compounds": 20, "failed_compounds": 3,
                          "verified_new_scores_and_poses": 17}}
    assert {m.label: m.value for m in summarize(model).measurements} == {"Training compounds": 200, "Round": 9}
    summary = summarize(screen, {"results": {"result": result}})
    assert summary.outputs == {"scores"} and summary.profile.key == "screen"
    assert {m.label: m.value for m in summary.measurements} == {
        "Requested compounds": 20, "Failed compounds": 3, "New scores and poses verified": 17,
    }
