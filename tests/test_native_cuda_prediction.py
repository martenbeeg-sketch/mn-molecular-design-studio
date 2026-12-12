import json

import pytest

from mn_molecular_design_studio import native_cuda_prediction as cuda
from mn_molecular_design_studio.capability_pipeline import build_capability_graph
from mn_molecular_design_studio.cluster.capabilities import requirements
from mn_molecular_design_studio.cofolding_input import prediction_settings_for
from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import workflow_catalog
from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import node_request
from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import (
    ENGINE_PROFILES,
    _prepare_prediction,
)
from mn_molecular_design_studio.pipeline_graph import capability_contract, validate_graph
from mn_molecular_design_studio.scientific_contracts import verify_prediction_structure
from mn_molecular_design_studio.tool_catalog import catalog_rows


def test_native_cuda_tiles_share_the_prediction_editor_settings():
    tiles = {row["key"]: row for row in catalog_rows(workflow_catalog())}
    for engine, (model, label) in cuda.MODELS.items():
        profile = ENGINE_PROFILES[engine]
        fields = {field["key"]: field for field in prediction_settings_for(profile)["fields"]}
        assert tiles[f"optimized-image-{engine}"]["title"] == f"{label} (CUDA)"
        assert profile["image"] == cuda.IMAGE
        assert "model" not in fields
        assert "optimization_mode" not in fields
        if model == "helico":
            assert fields["contacts"]["multiline"]
            assert not profile["supports_templates"]
            assert "use_msa" not in fields
        else:
            assert profile["supports_msa_upload"] and profile["supports_templates"]
            assert fields["use_msa"]["default"] is True


def test_native_cuda_capability_button_opens_a_prediction_pipeline(monkeypatch):
    from streamlit.testing.v1 import AppTest

    from mn_molecular_design_studio import design_capabilities_ui as ui

    def choose_boltz(**kwargs):
        for engine in cuda.MODELS:
            assert f'data-engine="prediction_{engine}"' in kwargs["data"]
        return {"choose": ["prediction_boltz2_cuda"]}

    monkeypatch.setattr(ui, "_matrix", choose_boltz)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.design_capabilities_ui import render_capabilities
render_capabilities("cuda", lambda graph: st.session_state.__setitem__("graph", graph))
""")
    app.session_state["cuda-capability"] = "Structure prediction & cofolding"
    app.run()
    key = "cuda-operations-Structure prediction & cofolding-prediction_boltz2_cuda"
    app.selectbox(key=f"{key}-molecular-mode").set_value("protein_ligand").run()
    app.button(key=f"{key}-create-pipeline").click().run()
    assert not app.exception and not app.error
    assert [node["data"]["kind"] for node in app.session_state["graph"]["nodes"]] == [
        "cofold_input", "prediction_boltz2_cuda", "results",
    ]


@pytest.mark.parametrize("engine", cuda.MODELS)
def test_native_cuda_pipeline_uses_its_profile_and_worker_requirements(engine):
    kind = f"prediction_{engine}"
    contract = capability_contract(kind)
    assert set(contract["inputs"][0]["artifact_types"]) == {"molecule_task", "sequence", "prediction", "candidates"}
    assert contract["constraints"]["formats"] == ["cif"]
    output = contract["outputs"][0]
    assert output["artifact_types"] == ["prediction"]
    assert {metric["key"] for metric in output["metrics"]} >= {
        "confidence.validation.monomer.ptm", "confidence.validation.complex.iptm",
    }
    graph = build_capability_graph(kind, prediction_mode="protein")
    node = next(row for row in graph["nodes"] if row["data"]["kind"] == kind)
    if engine != "helico_cuda":
        node["data"]["params"]["target_use_msa"] = False
    if engine == "af3_cuda":
        node["data"]["params"]["accept_alphafold3_terms"] = True
    cleaned = validate_graph(graph)["graph"]
    params = next(row["data"]["params"] for row in cleaned["nodes"] if row["data"]["kind"] == kind)
    source = {"molecule_task": {"task_type": "protein", "target_protein_sequences": "ACDEFGHIK"}}
    request = node_request(kind, params, source, "Verify CUDA prediction")
    prepared = _prepare_prediction(**request["parameters"], resolve_random_seed=False)
    model = cuda.MODELS[engine][0]
    assert prepared.profile["native_cuda_model"] == model
    needs = requirements({"graph": cleaned}, installed_images={cuda.IMAGE: "cuda-image"})
    assert needs["images"] == {cuda.IMAGE: "cuda-image"}
    assert set(needs["references"]) == set(cuda.required_references(model))


def test_native_cuda_batch_keeps_exact_confidence_for_each_ranked_sample(tmp_path):
    folder = tmp_path / "output" / "test-item"
    folder.mkdir(parents=True)
    for stem, score in (("fold", .9), ("fold_sample0", .3), ("fold_sample1", .9)):
        (folder / f"{stem}.cif").touch()
        (folder / f"{stem}_summary_confidences.json").write_text(json.dumps({"ranking_score": score}))
        (folder / f"{stem}_confidences.json").write_text(json.dumps({"pae": [[0.0, 3.0], [1.0, 0.0]]}))
    items = [{"id": "test-item"}]
    receipt = cuda.batch_results(tmp_path, folder.parent, items, samples=2)
    assert receipt["items"] == [{
        "id": "test-item", "status": "completed",
        "outputs": ["output/test-item/fold_sample1.cif", "output/test-item/fold_sample0.cif"],
    }]
    (folder / "fold_sample1_confidences.json").unlink()
    incomplete = cuda.batch_results(tmp_path, folder.parent, items, samples=2)["items"][0]
    assert incomplete["status"] == "failed"
    assert incomplete["outputs"] == ["output/test-item/fold_sample0.cif"]


def test_prediction_identity_excludes_ccd_t3_even_with_an_atom_named_ca(tmp_path):
    prediction = tmp_path / "prediction.pdb"
    prediction.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 80.00           C  \n"
        "HETATM    2  CA   T3 B   1       0.000   1.000   0.000  1.00 80.00           C  \n"
        "END\n"
    )
    task = {"proteins": [{"id": "A", "sequence": "A"}]}
    assert verify_prediction_structure(prediction, task)["sequence_chain_identity"] == "pass"
