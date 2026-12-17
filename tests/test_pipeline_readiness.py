"""Draft diagnostics must agree with the strict planner without running any jobs."""
import copy

import pytest

from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program, connect_blocks
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, clean_graph, validate_graph
from mn_molecular_design_studio.pipeline_canvas_preview import canvas_facts
from mn_molecular_design_studio.pipeline_run_preview import review_pipeline


def test_registration_can_be_inspected_before_any_inputs_are_supplied():
    for kind, spec in NODE_CATALOG.items():
        draft = blank_program()
        settings = {field["name"]: field["default"] for field in spec["fields"]}
        draft["nodes"] = [{"id": "step", "data": {"kind": kind, "params": settings}}]
        review = review_pipeline(clean_graph(draft))
        assert not review.ready, kind
        canvas_facts(review, read_path=lambda *_: None)
        assert review.steps["step"]["outputs"] == [port["label"] for port in spec["outputs"]]


def test_collect_independent_problems_and_preserve_strict_validation():
    draft, target = add_block(blank_program(), "target")
    draft, molecules = add_block(draft, "cofold_input")
    draft, predictor = add_block(draft, "boltz2", source=molecules)
    draft, results = add_block(draft, "results", source=predictor)
    before = copy.deepcopy(draft)
    review = review_pipeline(draft)
    assert not review.ready
    assert {issue.node_id for issue in review.issues} >= {target, molecules}
    assert {issue.action for issue in review.issues if issue.node_id == target} == {"connections", "configure"}
    assert review.steps[predictor]["status"] == review.steps[results]["status"] == "Waiting for upstream"
    assert before == draft
    with pytest.raises(ValueError, match="downstream"):
        validate_graph(draft, require_inputs=True, require_files=False)


def test_draft_review_tracks_input_roles_and_disabled_and_retained_steps():
    draft, source = add_block(blank_program(), "cofold_input")
    draft["nodes"][-1]["data"]["params"].update(target_protein_sequences="ACDE", partner_protein_sequences="GHIK")
    draft, predictor = add_block(draft, "boltz2", source=source)
    draft, results = add_block(draft, "results", source=predictor)
    draft, other = add_block(draft, "boltz2", source=source)
    draft = connect_blocks(draft, other, "out", results, "in")
    nodes = {node["id"]: node["data"] for node in draft["nodes"]}
    nodes[other]["enabled"] = False
    review = review_pipeline(draft)
    assert review.ready
    assert review.steps[other]["status"] == "Disabled"
    assert other not in canvas_facts(review, read_path=lambda *_: None)
    assert review.steps[source]["status"] == review.steps[predictor]["status"] == "Ready"
    assert review.steps[results]["status"] == "Waiting for upstream"
    nodes[predictor]["retained_run_dir"] = "previous-run"
    assert review_pipeline(draft).steps[predictor]["status"] == "Reusing results"
    assert review_pipeline(draft).plan == validate_graph(draft, require_inputs=True, require_files=False)


def test_invalid_wire_is_attached_to_the_receiving_step():
    draft, source = add_block(blank_program(), "target")
    draft, receiver = add_block(draft, "cofold_input")
    draft["edges"].append(dict(id="invalid", source=source, sourceHandle="out", target=receiver, targetHandle="compounds"))
    review = review_pipeline(draft)
    assert not review.ready
    assert review.steps[receiver]["status"] == "Invalid"
    assert any(issue.node_id == receiver and issue.invalid and issue.action == "connections" for issue in review.issues)
    with pytest.raises(ValueError):
        validate_graph(draft, require_inputs=True, require_files=False)


def test_canvas_uses_same_readiness_and_run_links_to_the_affected_step(monkeypatch, tmp_path):
    import streamlit as st
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph as graph, pipeline_graph_ui as ui
    from mn_molecular_design_studio.binder_pipeline import SEQUENCE_TARGET_STEPS

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    rendered = {}
    monkeypatch.setattr(ui, "_component", lambda: lambda **args: rendered.update(args))
    draft, source = add_block(blank_program(), "target")
    saved = graph.save_definition(draft, "user", "project")
    prefix = "visual-pipeline-project"
    app = AppTest.from_string("""
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder
render_pipeline_builder(owner_id="user", project_selector=lambda _: "project",
                        submit_api=None, search_jobs=lambda **_: {"items": []})
""").run()
    app.button(key=prefix + "-open-" + saved["graph"]["id"]).click().run()
    assert not app.exception
    assert rendered["readiness"][source]["status"] == "Needs attention"
    assert set(rendered["connections"]["sequence_target_steps"]) == SEQUENCE_TARGET_STEPS
    app.session_state[prefix + "-view"] = "run-setup"
    app.run()
    assert app.button(key=prefix + "-submit-run").disabled
    next(button for button in app.button if button.label == "Show connections").click().run()
    assert not app.exception and rendered["locate_step"]["node_id"] == source


def test_structure_sequence_selection_matches_editor_and_run_preview(monkeypatch, tmp_path):
    from mn_molecular_design_studio.engine.workflow_engine.workflows import design
    from mn_molecular_design_studio.pipeline_molecule_inputs import molecular_task, target_sequence_source
    from mn_molecular_design_studio.pipeline_run_preview import run_input_preview

    monkeypatch.setattr(design, "_sequences_by_chain", lambda _: {"A": "ACDE"})
    draft, target = add_block(blank_program(), "target")
    params = draft["nodes"][-1]["data"]["params"]
    params.update(target_pdb=str(tmp_path / "example.pdb"), target_chains="A")
    draft, molecules = add_block(draft, "cofold_input", source=target, target_port="target")
    draft["nodes"][-1]["data"]["params"].update(task_type="protein")
    draft, prediction = add_block(draft, "boltz2", source=molecules)
    draft, results = add_block(draft, "results", source=prediction)
    review = review_pipeline(draft)
    route = review.steps[molecules]["inputs"]["target"]
    assert not route["required"] and not route["multiple"] and route["sources"][0]["id"] == target
    assert review.steps[results]["inputs"]["in"]["multiple"]
    preview = {row[0]: row[2] for row in run_input_preview(
        review.plan, read_path=lambda path, _: path, expand_predictions=True, steps=review.steps)}
    assert preview[molecules].summary == "Target sequence source · selected chains of the connected structure"
    inputs = {"target": {"target": params}}
    assert molecular_task({}, inputs, resolve_path=str)["target_protein_sequences"] == "ACDE"
    entered = {"target_protein_sequences": "QRST"}
    assert molecular_task(entered, inputs, resolve_path=str)["target_protein_sequences"] == "QRST"
    assert target_sequence_source(entered, inputs) == "sequences entered in this step"
    assert target_sequence_source(entered, {"target", "sequences"}) == "connected sequence collection"


def test_batching_uses_actual_artifacts_and_copied_node_editor_follows_parent():
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import candidate_execution as ce, candidate_pipeline

    draft, source = add_block(blank_program(), "cofold_input")
    draft, predictor = add_block(draft, "boltz2", source=source)
    draft, producer = add_block(draft, "esm_if1", source=predictor)
    draft, evaluation = add_block(draft, "ipsae", source=producer)
    draft, _ = add_block(draft, "results", source=evaluation)
    draft["candidate_execution"] = {"mode": "sharded", "batch_size": 5}
    nodes = {node["id"]: node["data"] for node in draft["nodes"]}
    nodes[producer]["execution"] = {"mode": "sharded", "batch_size": 50}
    nodes[evaluation]["execution"] = {"mode": "sharded", "batch_size": 7, "cpu_cores": 11, "inherit_batch": True}
    plan = {row["node"]: row for row in candidate_pipeline.execution_plan(draft, dict.fromkeys(nodes, 103))}
    assert plan[predictor]["execution"] == "ordinary native workflow"
    assert plan[evaluation]["batch_count"] == 3
    assert ce.node_policy(draft, nodes[evaluation])["cpu_cores"] == 11
    app = AppTest.from_string("""
import copy
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_step_execution
graph = st.session_state["graph"]
for node in graph["nodes"]:
    if node["data"]["kind"] in {"boltz2", "ipsae"}:
        _render_step_execution(copy.deepcopy(node), graph, node["id"])
""")
    app.session_state["graph"] = clean_graph(draft)
    app.run()
    assert not app.exception
    assert any("native collection" in c.value for c in app.caption)
    assert any("Inherited from" in c.value and "50 inputs" in c.value for c in app.caption)
    nodes[producer]["execution"] = {"mode": "native"}
    assert ce.node_policy(draft, nodes[evaluation])["mode"] == "native"
    nodes[evaluation]["execution"].pop("inherit_batch")
    assert ce.node_policy(draft, nodes[evaluation])["batch_size"] == 7


def test_canvas_filter_shows_source_and_rule_without_assuming_yield():
    draft, source = add_block(blank_program(), "cofold_input")
    draft["nodes"][-1]["data"]["params"].update(target_protein_sequences="ACDE", partner_protein_sequences="GHIK")
    draft, model = add_block(draft, "boltz2", source=source)
    draft, filtered = add_block(draft, "filter", source=model)
    draft["nodes"][-1]["data"]["params"].update(
        rules=[{"field": "common.confidence.generator.complex.iptm", "operator": ">=", "value": 0.7}])
    draft, _ = add_block(draft, "results", source=filtered)
    facts = canvas_facts(review_pipeline(draft), read_path=lambda *_: None)
    assert facts[filtered] == {"name": "Boltz-2", "settings": ["iptm >= 0.7"], "counts": []}
