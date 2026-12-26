import json

import pytest

from mn_molecular_design_studio.pose_diversity import select


def test_diversity_preserves_originals_and_routes_duplicates_and_conflicts():
    records = [
        ("other", "CCC", -7), ("conflict", "CCC", -6), ("conflict", "CCCC", -8),
        ("ethanol", "CCO", -10), ("duplicate", "OCC", -9), ("bad", "", -5), ("missing", "CC", None)]
    rows = [{"candidate_id": key, "metrics": {"rank": value},
             "raw_metadata": {"compound_id": key, "ligand_smiles": smiles,
                              "worker_structure": key, "selection": {"status": "pass"}}}
            for key, smiles, value in records]
    output = list(select(rows, dict(ranking_metric="rank", higher_is_better=False,
                                    cluster_limit=1, members_per_cluster=3, similarity_threshold=1.)))
    assert len(output) == len(rows)
    assert [r["raw_metadata"]["selection"]["routed_to"] for r in output] == [
        "out", "fail", "unresolved", "fail", "unresolved", "unresolved", "unresolved"]
    assert output[0]["metrics"]["tanimoto_leader"] == "ethanol"
    assert output[0]["raw_metadata"]["worker_structure"] == "ethanol"
    assert output[0]["raw_metadata"]["prior_selections"] == [{"status": "pass"}]
    assert all("tanimoto_cluster" not in r["metrics"] for r in rows)


def test_control_is_aligned_for_classic_without_hybrid_sdf(tmp_path):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from mn_molecular_design_studio.engine.workflow_engine.workflows.docking_assessment import control_reference

    inputs = tmp_path / "dock/artifacts/input"
    inputs.mkdir(parents=True)
    (inputs / "alignment_transform.json").write_text(json.dumps({
        "pivot": [0, 0, 0], "rotation": [[-1, 0, 0], [0, -1, 0], [0, 0, 1]]}))
    ref = tmp_path / "native.sdf"
    mol = Chem.MolFromSmiles("CCO")
    AllChem.Compute2DCoords(mol)
    Chem.MolToMolFile(mol, str(ref))
    control = control_reference(tmp_path / "dock", ref, "classic")
    actual = Chem.MolFromMolFile(str(control)).GetConformer().GetPositions()
    assert actual == pytest.approx(-mol.GetConformer().GetPositions(), abs=.0001)
    assert control_reference(tmp_path / "dock", ref, "hybrid") == inputs / "reference_ligand.sdf"


@pytest.mark.parametrize("workflow", ["unidock_pro_assessment", "redock_assess"])
def test_mode_is_a_registered_parameter_and_rejects_bad_values(workflow):
    from mn_molecular_design_studio.pipeline_tile_workflows import parameter_descriptors
    from mn_molecular_design_studio.engine.workflow_engine.workflows.ligand_tools import validate_ligand_tool_request

    name = "ligand.docking." + workflow
    spec = next(v for v in parameter_descriptors(name) if v["name"] == "docking_mode")
    assert spec["default"] == "hybrid"
    with pytest.raises(ValueError, match="Classic or Hybrid"):
        validate_ligand_tool_request(name, {"engine": "unidock_pro", "docking_mode": "unknown"}, require_files=False)
