import json

import pytest

from mn_molecular_design_studio import capability_pipeline, pipeline_graph, run_graph, tool_catalog
from mn_molecular_design_studio.bioemu2_results import trajectory_preview_artifacts
from mn_molecular_design_studio.cluster.capabilities import requirements
from mn_molecular_design_studio.engine.workflow_engine.core.manifests import load_manifest
from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import (
    AutomationError, validate_workflow_request, workflow_catalog,
)
from mn_molecular_design_studio.engine.workflow_engine.workflows import bioemu2, bioemu2_cuda, graph_pipeline


def test_bioemu2_cuda_tile_can_start_a_sampling_pipeline(tmp_path):
    workflow = bioemu2_cuda.WORKFLOW
    assert any(row["workflow"] == workflow for row in tool_catalog.catalog_rows(workflow_catalog()))
    assert load_manifest("bioemu2_cuda")["image"] == bioemu2_cuda.IMAGE
    draft = capability_pipeline.build_capability_graph("tile_bioemu2_cuda", bioemu2_mode="sample-equilibrium")
    sampler, results = draft["nodes"]
    assert (sampler["data"]["kind"], results["data"]["kind"]) == ("tile_bioemu2_cuda", "results")
    sampler["data"]["params"]["workflow_parameters"].update(protein_sequences=["ACDEFGHIK"], sampler="edm_gd")
    pipeline_graph.validate_graph(draft, require_inputs=True, require_files=False)
    request = graph_pipeline.node_request("tile_bioemu2_cuda", sampler["data"]["params"], {}, "Equilibrium test")
    assert request["workflow"] == workflow
    assert request["parameters"]["mode"] == "sample-equilibrium"
    request_path = tmp_path / "request.json"
    request_path.write_text(json.dumps(request))
    validate_workflow_request(request_path)
    needed = requirements({"graph": draft}, installed_images={})
    assert set(needed["images"]) == {bioemu2_cuda.IMAGE}
    assert set(needed["references"]) == set(bioemu2_cuda.required_references("edm_gd"))


def test_bioemu2_cuda_saved_run_propagation_uses_ensemble_results(tmp_path):
    assert run_graph.compatible("tile_bioemu2_cuda")
    draft = capability_pipeline.build_capability_graph("tile_bioemu2_cuda", bioemu2_mode="propagate")
    params = draft["nodes"][0]["data"]["params"]
    request = run_graph.source_request("tile_bioemu2_cuda", params, {
        "run_dir": str(tmp_path), "candidates_jsonl": str(tmp_path / "candidates.jsonl"), "deferred_run_source": True,
    }, "Propagate")
    assert request["workflow"] == bioemu2_cuda.WORKFLOW
    assert request["parameters"]["candidates_jsonl"] == str(tmp_path / "candidates.jsonl")
    folder = tmp_path / "artifacts/bioemu2/system-001"
    folder.mkdir(parents=True)
    trajectory = folder / "samples.xtc"
    topology = folder / "topology.cif"
    trajectory.touch()
    topology.touch()
    assert trajectory_preview_artifacts("bioemu2_cuda", tmp_path, [({}, trajectory)]) == [({}, trajectory, topology)]


def test_bioemu2_cuda_rejects_steered_propagation_before_enqueuing(tmp_path):
    structure = tmp_path / "start.cif"
    structure.touch()
    request = tmp_path / "request.json"
    request.write_text(json.dumps({
        "schema_version": 1, "workflow": bioemu2_cuda.WORKFLOW,
        "parameters": {"mode": "propagate", "sampler": "edm_gd", "structure_paths": [str(structure)]},
    }))
    with pytest.raises(AutomationError, match="propagation uses the EDM sampler"):
        validate_workflow_request(request)


def test_native_cif_can_be_reopened_for_propagation_and_ensemble_retry(tmp_path):
    import gemmi

    structure = gemmi.read_pdb_string(
        "ATOM      1  CA  GLY A   1       1.700   2.300   0.500  1.00  0.00           C  \nEND\n"
    )
    structure.setup_entities()
    structure.assign_label_seq_id()
    document = structure.make_mmcif_document()
    block = document.sole_block()
    atoms = block.get_mmcif_category("_atom_site.")
    atoms.pop("B_iso_or_equiv")
    atoms.pop("occupancy")
    block.set_mmcif_category("_atom_site.", atoms)
    sample = tmp_path / "sample.cif"
    document.write_file(str(sample))

    assert bioemu2_cuda._stage_starting_frame(sample, tmp_path / "start.cif") == ([("A", "G")], [])
    bioemu2_cuda._ensemble_files(tmp_path, 1)
    bioemu2_cuda._ensemble_files(tmp_path, 1)
    assert len(gemmi.read_structure(str(tmp_path / "topology.cif"))) == 1
    assert (tmp_path / "samples.xtc").stat().st_size > 0


@pytest.mark.parametrize("kind", ["tile_bioemu2", "tile_bioemu2_cuda"])
def test_ligand_ccd_override_reaches_the_pipeline_workflow(kind, tmp_path):
    graph = capability_pipeline.build_capability_graph(kind, bioemu2_mode="propagate")
    params = graph["nodes"][0]["data"]["params"]
    params["workflow_parameters"]["ligand_ccd_overrides"] = "LIG=T3"
    request = run_graph.source_request(kind, params, {
        "run_dir": str(tmp_path), "candidates_jsonl": str(tmp_path / "candidates.jsonl"), "deferred_run_source": True,
    }, "THRA with T3")
    assert request["parameters"]["ligand_ccd_overrides"] == "LIG=T3"


def test_propagation_staging_records_the_ccd_ligand_and_preserves_coordinates(tmp_path):
    import gemmi

    source = tmp_path / "complex.pdb"
    source.write_text(
        "ATOM      1  CA  GLY A   1       1.700   2.300   0.500  1.00  0.00           C  \n"
        "HETATM    2  I1  LIG A 501       5.000   2.300   0.500  1.00  0.00           I  \nEND\n"
    )
    with pytest.raises(ValueError, match="LIG=T3"):
        bioemu2_cuda._stage_starting_frame(source, tmp_path / "missing.cif")

    microsoft = tmp_path / "microsoft.cif"
    cuda = tmp_path / "cuda.cif"
    bioemu2._write_propagation_cif(source, microsoft, {"LIG": "T3"})
    assert bioemu2_cuda._stage_starting_frame(source, cuda, {"LIG": "T3"}) == ([("A", "G")], [("B", "T3")])
    for path in (microsoft, cuda):
        block = gemmi.cif.read_file(str(path)).sole_block()
        assert list(block.find_values("_pdbx_entity_nonpoly.comp_id")) == ["T3"]
        structure = gemmi.make_structure_from_block(block)
        ligand, = [r for chain in structure[0] for r in chain if r.name == "T3"]
        assert ligand[0].name == "I1"
        assert ligand[0].pos.x == 5
