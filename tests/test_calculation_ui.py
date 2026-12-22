from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import calculation_ui as ui
from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program
from mn_molecular_design_studio.pipeline_run_preview import review_pipeline


def test_request_preview_only_uses_types_and_counts():
    params = {"structure_paths": ["/private/model", "/private/version"], "batch_size": 5,
              "num_designs": 12, "api_key": "do not show"}
    assert ui.request_facts(params) == ("2 structures", "12 designs", "5 per tool batch")
    assert ui.request_facts({"source_job": "private/id", "candidate_ids": ["one"]})[0] == "1 selected record"
    assert ui.request_facts({"compound_limit": 1000}) == ("", "", "")
    assert ui.progress_text({"completed_batches": 3, "total_batches": 9}) == "3 of 9 batches complete"
    assert ui.progress_text({"completed_batches": 3}) == ""


def test_only_editable_visible_modes_can_reopen():
    first = {"workflow_ids": ["prediction"], "optimized_engine": "one"}
    second = {"workflow_ids": ["prediction"], "optimized_engine": "two"}
    job = {"workflow": "prediction"}
    assert ui.retry_tile([first, second], job, {}) is None
    assert ui.retry_tile([first, second], job, {"engine": "two"}) == second
    assert ui.retry_tile([first], job, {"engine": "two"}) is None
    assert ui.retry_tile([], job, {}) is None
    assert ui.retry_tile([first], {"tool": "prediction"}, {}) is None


def test_incomplete_is_distinct_from_invalid_but_still_blocks_running(tmp_path):
    graph, key = add_block(blank_program(), "target")
    assert review_pipeline(graph).guidance == ("Needs attention", "orange")
    graph["nodes"][0]["data"]["params"].update(target_pdb=str(tmp_path / "input.pdb"), target_chains="A")
    review = review_pipeline(graph)
    assert not review.ready and review.guidance == ("Choose your next step", "blue")
    assert review.steps[key]["status"] == "Choose next step"
    graph["edges"].append({"id": "bad", "source": key, "target": "unknown"})
    assert review_pipeline(graph).guidance == ("Cannot run", "red")


def test_unknown_pipeline_receipt_never_opens_an_older_job():
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_run_setup
from mn_molecular_design_studio.scientific_tasks import new_task_graph
graph = st.session_state.setdefault("graph", new_task_graph("molecular_structure_prediction",
    {"inputs": {"target_protein_sequences": "ACDE"}}))
def submit(path, request):
    st.session_state.setdefault("sent", []).append(path)
    return {"valid": True} if path.endswith("validate") else {"job": {}}
_render_pipeline_run_setup("test", "project", graph, submit, True)
""").run(timeout=15)
    app.button(key="test-submit-run").click().run()
    assert not app.exception and "could not be confirmed" in app.error[0].value
    assert "test-last-job" not in app.session_state
    assert app.session_state.sent == ["/api/v1/pipelines/validate", "/api/v1/pipelines/run"]
    assert any(b.label == "View My Results" for b in app.button)
