import pytest

from mn_molecular_design_studio.docked_pose_shortlist import check_selection, passes, rank
from mn_molecular_design_studio.pipeline_graph import new_graph, validate_graph


def test_template_saves_inputs_before_cutoffs_are_known():
    graph = new_graph("docked_pose_shortlist")
    node = next(node for node in graph["nodes"] if node["id"] == "docked_pose_source")
    sources = [{"source_job": "campaign/hybrid", "field": "vina_score", "direction": "lower", "threshold": None},
               {"source_job": "ligand-docking/gnina", "field": "cnn_affinity", "direction": "higher", "threshold": 7.0}]
    node["data"]["params"]["docking_sources"] = sources
    validate_graph(graph)
    with pytest.raises(ValueError, match="Enter a score cutoff"):
        validate_graph(graph, require_inputs=True)
    sources[0]["threshold"] = -10.0
    check_selection(sources, require_cutoffs=True)
    assert passes(-11, sources[0])
    assert not passes(-9, sources[0])
    assert passes(7, sources[1])
    assert not passes(6, sources[1])


def test_ranking_keeps_exact_poses_and_marks_missing_contact_evidence():
    def row(identifier, **metrics):
        return {"candidate_id": identifier, "metrics": metrics,
                "raw_metadata": {"shortlist_pose_id": identifier,
                                 "pose_shortlist_contact_rules": [{"residue": "A:277:SER"}]}}

    rows = rank([
        ("rosetta_fastrelax", [row("first", rosetta_ligand_interface_reu=-20),
                              row("second", rosetta_ligand_interface_reu=-30),
                              row("third", rosetta_ligand_interface_reu=-40)]),
        ("posebusters", [row("first", posebusters_passed_all=True), row("second", posebusters_passed_all=True),
                         row("third", posebusters_passed_all=False)]),
        ("native_ligand_interactions", [row("first", shortlist_target_contacts_passed=True),
                                        row("third", shortlist_target_contacts_passed=True)]),
        ("pharmit_pose_match", [row("first", pharmit_fraction_matched=.8)]),
    ], 1)
    assert [(row["candidate_id"], row["metrics"]["shortlist_status"], row["metrics"]["shortlist_selected"])
            for row in rows] == [("first", "eligible", True), ("second", "unresolved", False), ("third", "failed", False)]
