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


def test_common_renderer_escapes_job_labels():
    from mn_molecular_design_studio.result_details_ui import render_summary
    markup = []

    class Target:
        html = markup.append

    render_summary(Target, summarize({}), tool="<test>", context=[("Project", "<script>")])
    assert "<test>" not in markup[0] and "&lt;script&gt;" in markup[0]
