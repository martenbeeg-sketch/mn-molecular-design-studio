import json
from pathlib import Path

import numpy as np

from mn_molecular_design_studio import freebindcraft_pae, pipeline_graph, tool_catalog
from mn_molecular_design_studio.binder_pipeline import new_binder_pipeline
from mn_molecular_design_studio.cluster.capabilities import requirements
from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import workflow_catalog, workflow_schema
from mn_molecular_design_studio.engine.workflow_engine.workflows import design, graph_pipeline
from mn_molecular_design_studio.pipeline_tile_workflows import TILES


def _pdb(chain_order):
    return "".join(
        f"ATOM  {index:5d}  CA  {residue} {chain}{index:4d}    "
        f"{float(index):8.3f}{0.:8.3f}{0.:8.3f}{1.:6.2f}{0.:6.2f}           C\n"
        for index, (chain, residue) in enumerate(chain_order, 1)
    ) + "END\n"


def test_freebindcraft_uses_classic_bindcraft_inputs_and_a_separate_image(tmp_path):
    workflow = "design.freebindcraft"
    assert workflow_schema(workflow)["parameters"] == workflow_schema("design.bindcraft")["parameters"]
    assert any(row.get("workflow") == workflow and row["title"] == "FreeBindCraft"
               for row in tool_catalog.catalog_rows(workflow_catalog(category="design")))
    assert TILES["tile_design_freebindcraft"].inputs == TILES["tile_design_bindcraft"].inputs
    target = tmp_path / "target.pdb"
    target.write_text(_pdb([("A", "GLY")]))
    graph = new_binder_pipeline("freebindcraft", target_input="structure", binder_format="miniprotein")
    pipeline = pipeline_graph.validate_graph(graph)["graph"]
    node = next(row for row in pipeline["nodes"] if row["data"]["kind"] == "tile_design_freebindcraft")
    request = graph_pipeline.node_request(node["data"]["kind"], node["data"]["params"], {
        "workflow_inputs": {"target": {"target": {"target_pdb": str(target), "target_chains": ["A"]}}},
    }, "FreeBindCraft test")
    assert request["workflow"] == workflow
    assert request["parameters"]["target_pdb"] == str(target)
    assert request["parameters"]["binder_length"] == "60-100"
    needed = requirements(request, installed_images={})
    assert set(needed["images"]) == {"mn-freebindcraft:v2.3.0-0c48b4a-cu12-pae-v1"}
    assert needed["references"] == ["alphafold_models"]


def test_freebindcraft_associates_only_the_matching_af2_matrix(tmp_path):
    target = tmp_path / "target.pdb"
    target.write_text(_pdb([("A", "GLY")]))
    output = tmp_path / "artifacts/raw/bindcraft/output"
    mpnn, accepted = output / "MPNN", output / "Accepted"
    mpnn.mkdir(parents=True)
    accepted.mkdir()
    ordered = [("A", "GLY"), ("B", "ALA")]
    matrix = np.array([[0.5, 6.0], [3.0, 0.6]], dtype=np.float32)
    for name in ("trial_mpnn1_model1", "trial_mpnn2_model1"):
        prediction = mpnn / f"{name}.pdb"
        prediction.write_text(_pdb(ordered))
        assert freebindcraft_pae.write_prediction_pae(prediction, matrix).is_file()
        (accepted / prediction.name).write_text(_pdb(ordered if "mpnn1" in name else ordered[::-1]))

    candidates = design._normalize_bindcraft_candidates(tmp_path, {
        "engine_variant": "freebindcraft", "target_chains": ["A"], "enable_mpnn": True,
    }, target)
    assert len(candidates) == 2
    good, mismatched = candidates
    assert good["source_tool"] == "freebindcraft"
    artifact = tmp_path / good["raw_metadata"]["pae_path"]
    assert artifact.parent == accepted and artifact.suffix == ".json"
    np.testing.assert_array_equal(json.loads(artifact.read_text())["predicted_aligned_error"], matrix)
    assert "pae_path" not in mismatched["raw_metadata"]
    assert Path(good["raw_metadata"]["pae_reference_pdb"]).parent.name == "MPNN"
