import pytest

from mn_molecular_design_studio import result_operations as operations
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_run_results import project_steps
from mn_molecular_design_studio.result_outputs import KINDS
from mn_molecular_design_studio.result_profiles import WORKFLOW_PROFILES


def test_all_canvas_operations_and_saved_hidden_kinds_have_an_output_contract():
    assert operations.INLINE.keys() <= NODE_CATALOG.keys()
    for kind, spec in NODE_CATALOG.items():
        view = operations.for_operation(kind)
        assert view and view.label and view.outputs, kind
        assert set(view.outputs) <= KINDS.keys()
        aliases = spec.get("workflow_aliases", ())
        assert set(aliases) <= WORKFLOW_PROFILES.keys()
        if spec.get("workflow"):
            assert view.workflow == spec["workflow"], kind
        elif aliases:
            assert view.workflow in aliases
        else:
            assert kind in operations.INLINE
    assert operations.for_operation("sabr").workflow == "analysis.sabr"
    assert operations.for_operation("old_unknown") is None


@pytest.mark.parametrize("kind,state,expected", [
    ("md_source", {"output": {"md_sources": [{}, {}]}}, "2 MD runs"),
    ("md_analysis", {"output": {"analysis_runs": [{}, {}]}}, "2 analyses"),
    ("results", {"output": {"analysis_runs": [{}], "candidates_jsonl": "empty"}}, "1 analysis"),
    ("results", {"output": {"analysis_runs": [{}], "candidate_count": 8}}, "1 analysis · 8 candidates"),
    ("structure_set_input", {"output": {"structure_paths": ["a", "b"]}}, "2 structures"),
    ("sequence_set_input", {"output": {"sequence_set": ["a"]}}, "1 sequence"),
    ("filter", {"output": {"candidate_count": 0, "port_outputs": {
        "fail": {"candidate_count": 2}, "unresolved": {"candidate_count": 1}}}}, "0 passed · 2 failed · 1 unresolved"),
    ("refold_select", {"output": {"refold_selection": {"selected_models": 3}}}, "3 selected models"),
    ("active_docking", {"scored_count": 10000, "failed_count": 0}, "10,000 scored · 0 failed"),
    ("active_select", {"predicted_count": 10, "random_count": 20}, "10 predicted · 20 random"),
    ("active_train", {"round_number": 2}, "Round 2"),
    ("active_results", {"unique_compound_count": 50, "round_count": 2}, "50 compounds · 2 rounds"),
    ("tile_docking_vina", {"output": {"tile_run": {"metrics": {
        "compound_count": 4, "scored_count": 3, "private_path": "ignored"}}}}, "Compounds 4 · Scored 3"),
    ("tile_md_openmm", {"output": {"tile_run": {"metrics": {"production_ns": 0.05}}}}, "Production 0.05 ns"),
    ("unknown", {}, ""),
])
def test_local_and_remote_pipeline_outputs_have_their_own_units(kind, state, expected):
    graph = {"nodes": [{"id": "step", "data": {"kind": kind, "label": "Custom title"}}]}
    execution = {"nodes": {"step": {"status": "completed", "candidate_count": 0, **state}}}
    for ref in ("campaign/test", "cluster:peer:test"):
        step = project_steps(ref, {}, graph, execution, step_id="step")["step"]
        assert step["output_summary"] == expected
        assert step["label"] == "Custom title"
        assert step["candidate_count"] == 0  # Original controller count is still available.
        assert "ignored" not in repr(step)


def test_grouped_step_uses_exact_authored_identity_not_its_display_name():
    from mn_molecular_design_studio.grouped_dataset_inputs import runtime_node_id
    key = runtime_node_id("one", "dock")
    graph = {"nodes": [{"id": "dock", "data": {"kind": "tile_docking_vina", "label": "Test"}}]}
    execution = {"nodes": {key: {"output": {"tile_run": {"metrics": {"scored_count": 3}}}}},
                 "target_groups": [{"id": "one", "nodes": {key: "Test"}}]}
    row, = project_steps("campaign/run", {}, graph, execution)["steps"]
    assert row["result_label"] == "Docking" and row["output_summary"] == "Scored 3"
