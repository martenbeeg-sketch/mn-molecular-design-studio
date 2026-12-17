"""Draft diagnostics must agree with the strict planner without running any jobs."""
import copy

import pytest

from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program, connect_blocks
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, clean_graph, validate_graph
from mn_molecular_design_studio.pipeline_run_preview import review_pipeline


def test_registration_can_be_inspected_before_any_inputs_are_supplied():
    for kind, spec in NODE_CATALOG.items():
        draft = blank_program()
        settings = {field["name"]: field["default"] for field in spec["fields"]}
        draft["nodes"] = [{"id": "step", "data": {"kind": kind, "params": settings}}]
        review = review_pipeline(clean_graph(draft))
        assert not review.ready, kind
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
