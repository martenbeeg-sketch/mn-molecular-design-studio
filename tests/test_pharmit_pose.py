import json

import pytest

from mn_molecular_design_studio.engine.workflow_engine.workflows import pharmit_pose
from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import node_request


def test_positional_matching_is_one_to_one_in_the_original_frame():
    required = [("Hydrophobic", (0, 0, 0), 0.6), ("Hydrophobic", (0.4, 0, 0), 0.6)]
    first = ("Hydrophobic", (0.3, 0, 0), 1)
    alternative = ("Hydrophobic", (-0.5, 0, 0), 1)
    assert len(pharmit_pose.matched_points(required, [first])) == 1
    assert pharmit_pose.matched_points(required, [first, alternative]) == [0, 1]
    moved = ("Hydrophobic", (5, 0, 0), 1)
    assert pharmit_pose.matched_points(required, [moved]) == []


def test_pharmit_rejects_an_unrelated_receptor_frame(tmp_path):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("other receptor")
    query = tmp_path / "query.json"
    query.write_text(json.dumps({
        "points": [{"name": "Hydrophobic", "x": 0, "y": 0, "z": 0, "radius": 1}],
        "frame": {"receptor_sha256": "0" * 64},
    }))
    with pytest.raises(ValueError, match="different coordinate frame"):
        pharmit_pose.evaluate_pose({"receptor_file": str(receptor)}, {"pharmacophore_query": str(query)}, tmp_path)


def test_pharmit_pipeline_node_receives_a_local_candidate_collection():
    request = node_request("pharmit_pose_match", {"pharmacophore_query": "/tmp/query.json"},
                           {"run_dir": "/tmp/results", "candidates_jsonl": "/tmp/poses.jsonl"}, "Pose match")
    assert request["workflow"] == "analysis.pharmit_pose_match"
    assert request["parameters"]["pharmacophore_query"] == "/tmp/query.json"
    assert request["parameters"]["candidates_jsonl"] == "/tmp/poses.jsonl"
