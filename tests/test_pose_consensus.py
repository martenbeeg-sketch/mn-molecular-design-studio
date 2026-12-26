"""Agreement uses each wired engine's own evidence on the same receptor."""
import math

import pytest

from mn_molecular_design_studio import screening_panel as panel
from mn_molecular_design_studio.connected_ligand_screen import compare_poses
from mn_molecular_design_studio.docked_pose_shortlist import contact_metrics


def pose(engine, *, shift=0., passes=True, angle=True, bond=False, smiles="CCO",
         original="CCO", compound="one", atoms=3):
    return {
        "candidate_id": engine + compound,
        "raw_metadata": {
            "compound_id": compound, "ligand_smiles": original, "pose_reference_sha256": "frame",
            "pose_geometry": {"smiles": smiles, "xyz": [[shift+i, 0., 0.] for i in range(atoms)]},
        },
        "metrics": {
            "pose_engine": engine, "posebusters_passed_all": passes,
            "target_side_chain_angle_supported_hydrogen_bond": angle,
            "target_side_chain_hydrogen_bond": True, "target_residue_hydrogen_bond": bond,
            "target_residue_proximity_contact": True,
        },
    }


def compare(primary, counter=(), minimum=2, contact=panel.ANGLE, expected=None):
    params = dict(rmsd_cutoff=2., minimum_agreeing_engines=minimum, reference_contact=contact)
    return next(compare_poses(primary, counter, params, expected_engines=expected))["metrics"]


def test_each_member_needs_its_own_geometry_and_contact():
    votes = [pose("A"), pose("B", passes=False), pose("C", angle=False)]
    assert compare(votes)["primary_consensus_engine_count"] == 1
    assert compare(votes, contact=panel.REPORTED)["primary_consensus_engine_count"] == 2
    assert compare(votes, contact=panel.NO_CONTACT_RULE)["primary_consensus_engine_count"] == 2
    assert "primary_pose_consensus_pass" not in compare([pose("A"), pose("B", angle=None)])
    assert compare([pose("A"), pose("B"), pose("C", angle=None)])["primary_pose_consensus_pass"] == 1


def test_votes_are_pairwise_and_distinct_even_if_one_engine_has_more_poses():
    rows = [pose("A"), pose("B", shift=1.5), pose("C", shift=-1.5)]
    extra = pose("A")
    extra["candidate_id"] += "-extra"
    rows.append(extra)
    result = compare(rows, minimum=3)
    assert result["primary_pose_consensus_pass"] == 0
    assert result["primary_consensus_engine_count"] == 2
    assert compare(rows)["primary_pose_consensus_pass"] == 1
    assert compare([pose("A"), pose("B", shift=2.), pose("C", shift=1.)], minimum=3)[
        "primary_consensus_engine_count"] == 3


def test_unmeasured_is_not_a_negative_on_either_site():
    expected = [{"A", "B"}, {"X", "Y", "Z"}]
    primary, counter = [pose("A"), pose("B")], [pose("X"), pose("Y")]
    incomplete = compare(primary, counter, expected=expected)
    assert incomplete["counter_evaluated_engines"] == 2
    assert "counter_any_residue_hbond" not in incomplete
    complete = compare(primary, counter + [pose("Z")], expected=expected)
    assert complete["counter_any_residue_hbond"] == 0
    assert complete["counter_any_proximity"] == 1
    assert compare(primary, [pose("X", bond=True)], expected=expected)["counter_any_residue_hbond"] == 1
    for missing in (pose("Z", bond=None), pose("Z", shift=math.nan), pose("Z", smiles="CCN"),
                    pose("Z", original="")):
        assert "counter_any_residue_hbond" not in compare(primary, counter+[missing], expected=expected)
    other = pose("Z", compound="two")
    assert "counter_any_residue_hbond" not in compare(primary, counter+[other])
    rule = dict(residue="A:1:SER", region="side_chain", interaction="hydrogen_bond", mode="prefer", atom="")
    assert "shortlist_target_direct_hbond_residues" not in contact_metrics([rule], {}, [])
    assert contact_metrics([rule], {"1": rule["residue"]}, [])["shortlist_target_direct_hbond_residues"] == 0


def test_stereo_and_protonation_are_checked_against_input_and_across_engines():
    def pair(original, structure):
        return compare([pose(engine, original=original, smiles=structure, atoms=4) for engine in ("A", "B")])

    assert pair("CC(O)F", "C[C@H](O)F")["primary_pose_consensus_pass"] == 1
    assert "primary_pose_consensus_pass" not in pair("C[C@@H](O)F", "C[C@H](O)F")
    assert pair("CCCN", "CCC[NH3+]")["primary_pose_consensus_pass"] == 1
    with pytest.raises(ValueError, match="conflicting"):
        compare([pose("A"), pose("B", original="CCN", smiles="CCN")])


def test_reports_do_not_combine_different_contact_sites():
    primary = [pose("A"), pose("B")]
    for item, site in zip(primary, ("B:11:SER", "X:98:SER")):
        item["metrics"]["target_contact_residue"] = site
    with pytest.raises(ValueError, match="same contact site"):
        compare(primary)


def test_edited_pair_uses_one_contact_rule_and_the_actual_counter_wires():
    from mn_molecular_design_studio import candidate_selection, pipeline_graph, screening_recipes

    draft = pipeline_graph.template_draft(screening_recipes.saved_screen_to_shortlist())
    params = {node["id"]: node["data"]["params"] for node in draft["nodes"]}
    assert params["consensus"]["reference_contact"] == panel.ANGLE
    primary = [pose("A", angle=False), pose("B", angle=False)]
    for row in primary:
        row["metrics"]["target_side_chain_hydrogen_bond"] = False
    params["consensus"]["reference_contact"] = panel.NO_CONTACT_RULE
    rows = list(compare_poses(primary, [pose("X")], params["consensus"], expected_engines=[{"A", "B"}, {"X"}]))
    decisions = candidate_selection.evaluate_selection(rows, params["shortlist"])
    assert [r["candidate_id"] for r in candidate_selection.selected_candidates(decisions)] == ["one"]
    assert "counter_any_residue_hbond" not in compare(primary, [pose("X")])
