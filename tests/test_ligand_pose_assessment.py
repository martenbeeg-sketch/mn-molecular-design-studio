import json

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdDistGeom, rdMolTransforms

from mn_molecular_design_studio.collection_policy import default_policy_for_workflow
from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation
from mn_molecular_design_studio.engine.workflow_engine.workflows import ligand_pose_assessment, ligand_torsions
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, connection_compatibility
from mn_molecular_design_studio.run_graph import compatible_docking_pose_analysis


def test_pose_assessment_workflow_has_independent_choices_and_a_pose_handoff():
    workflow = "analysis.ligand_pose_assessment"
    schema = workflow_automation.workflow_schema(workflow)
    assert default_policy_for_workflow(workflow) == "manual"
    parameters = {parameter["name"]: parameter for parameter in schema["parameters"]}
    assert parameters["buried_polar_atoms"]["default"] is True
    assert parameters["torsions"]["default"] is False
    assert {field["name"]: field["default"] for field in NODE_CATALOG["ligand_pose_assessment"]["fields"]} == {
        "buried_polar_atoms": True, "torsions": False,
    }
    assert compatible_docking_pose_analysis("ligand_pose_assessment")
    assert connection_compatibility("tile_tmol", "ligand_pose_assessment")["compatible"]
    with pytest.raises(workflow_automation.AutomationError, match="Enable at least one"):
        workflow_automation._validate_workflow_inputs(
            workflow_automation.WORKFLOWS[workflow], {"buried_polar_atoms": False, "torsions": False}
        )


def test_pose_assessment_keeps_rosetta_result_when_torsions_are_unavailable(tmp_path, monkeypatch):
    def missing_torsions(*args):
        raise ValueError("Torsion assessment requires one 3D ligand conformation.")

    monkeypatch.setattr(ligand_pose_assessment, "assess_torsion_preferences", missing_torsions)
    monkeypatch.setattr(ligand_pose_assessment, "assess_buried_polar_atoms",
                        lambda *args: ({"rosetta_buried_unsatisfied_polar_atoms": 2}, {"atoms": []}))
    result = ligand_pose_assessment.assess_pose(
        {"candidate_id": "pose1"}, {"buried_polar_atoms": True, "torsions": True}, tmp_path,
    )
    assert result["rosetta_buried_unsatisfied_polar_atoms"] == 2
    assert result["torsions_status"] == "unavailable"
    assert ligand_torsions.MAX_PENALTY not in result
    report = json.loads((tmp_path / "ligand_pose_assessment.json").read_text())
    assert report["errors"]["torsions"].startswith("Torsion assessment requires")


def test_rosetta_maps_only_bound_minus_unbound_atoms_to_the_source_pose():
    log = """all_heavy_atom_unsats = 3
AFTER SUBTRACTING UNBOUND STATE:
all_heavy_atom_unsats = 1
Unsatisfied HEAVY polar atom at residue 2: LG1 O1
Unsatisfied Hpol polar atom at residue 2: LG1 H1
"""
    lines = ["ATOM      1  CA  ALA A  34", "HETATM    2  O1  LG1 L   1"]
    count, details = ligand_pose_assessment._buried_atom_details(log, lines, "L", {"O1": 5})
    assert count == 1
    assert details[0]["side"] == "ligand"
    assert details[0]["ligand_sdf_atom"] == 5


def test_etkdg_penalty_detects_a_high_penalty_butane_torsion(tmp_path, monkeypatch):
    molecule = Chem.AddHs(Chem.MolFromSmiles("CCCC"))
    assert AllChem.EmbedMolecule(molecule, randomSeed=2) == 0
    source = tmp_path / "butane.sdf"
    scores = []
    for angle in (180.0, 0.0):
        rdMolTransforms.SetDihedralDeg(molecule.GetConformer(), 0, 1, 2, 3, angle)
        with Chem.SDWriter(str(source)) as writer:
            writer.write(molecule)
        report = ligand_torsions.assess_torsions(source)
        assert report["profiled_bonds"] == report["eligible_bonds"] == 1
        assert report["torsions"][0]["sdf_atoms"] in ([1, 2, 3, 4], [4, 3, 2, 1])
        scores.append(report["max_penalty"])
    assert scores[0] == pytest.approx(0.0, abs=1e-5)
    assert scores[1] > scores[0] + 0.1
    monkeypatch.setattr(rdDistGeom, "GetExperimentalTorsions", lambda *args: ())
    report = ligand_torsions.assess_torsions(source)
    assert report["unmeasured_bonds"] == 1
    assert report["max_penalty"] is None
