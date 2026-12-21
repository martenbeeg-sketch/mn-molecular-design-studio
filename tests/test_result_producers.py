"""Additional My Results producers whose saved records have no workflow ID."""
import pytest

from mn_molecular_design_studio.result_profiles import DIRECT_PRODUCERS, for_job
from mn_molecular_design_studio.result_summary import summarize


@pytest.mark.parametrize("group,tool,expected,metrics,field", [
    ("candidate-import", "accepted_design_import", "Accepted design import",
     {"accepted_candidate_count": 3, "candidate_count": 3}, "Accepted designs imported"),
    ("target-prep", "target_fragment_splitter", "Target fragments",
     {"residue_count": 47, "source_fragment_count": 2, "split_chain_count": 2, "source_break_count": 1}, "Source fragments"),
    ("benchmark", "benchmark_pyrosetta_backfill", "Benchmark scoring",
     {"source_run_count": 4, "rows_scored": 32}, "Rows scored"),
    ("design-campaign", "design_campaign", "Design campaign",
     {"completed_engine_count": 2, "failed_engine_count": 1, "candidate_count": 15}, "Engines failed"),
    ("design-campaign", "design_campaign_collection_merge", "Design campaign collection",
     {"source_run_count": 3, "engine_count": 9, "candidate_count": 42}, "Source runs"),
    ("campaign", "campaign", "Campaign",
     {"step_count": 8, "completed_steps": 4}, "Completed steps"),
])
def test_direct_job_summaries_do_not_depend_on_titles(group, tool, expected, metrics, field):
    row = {"task_group": group, "tool": tool, "campaign_name": "A different workflow"}
    result = {"metrics": metrics}
    local = summarize(row, {"result": result})
    assert local == summarize(row, {"results": {"result": result, "job": row}})
    assert local.profile.label == expected
    assert field in {m.label for m in local.measurements}
    assert {m.field: m.value for m in local.measurements} == metrics
    assert not local.can_page


def test_direct_producer_catalog_is_unambiguous_and_keeps_unknown_jobs_generic():
    for (group, tool), family in DIRECT_PRODUCERS.items():
        assert for_job({"task_group": group, "tool": tool}).key == family != "generic"
    assert for_job({"task_group": "other", "tool": "campaign"}).key == "generic"
    assert for_job({"task_group": "campaign", "tool": "visual_pipeline"}).key == "pipeline"
    assert for_job({"task_group": "campaign", "tool": "active_learning_model"}).key == "screen"
