import json

from mn_molecular_design_studio import pipeline_graph, tool_catalog
from mn_molecular_design_studio.cluster.capabilities import requirements
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json
from mn_molecular_design_studio.engine.workflow_engine.core.local_worker import run_worker_job
from mn_molecular_design_studio.engine.workflow_engine.core.manifests import load_manifest
from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import (
    submit_workflow_request,
    workflow_catalog,
    workflow_schema,
)
from mn_molecular_design_studio.engine.workflow_engine.workflows import bindcraft2, graph_pipeline


def test_turbocraft2_tile_and_starter_use_the_native_workflow(tmp_path, monkeypatch):
    workflow = "design.turbocraft2"
    assert any(row["workflow"] == workflow for row in tool_catalog.catalog_rows(workflow_catalog(category="design")))
    assert load_manifest("turbocraft2")["image"] == bindcraft2.TURBOCRAFT2_IMAGE
    monkeypatch.setattr(pipeline_graph, "app_home", lambda: tmp_path)
    starter = pipeline_graph.get_shared_pipeline_template("protein_design_turbocraft2")["graph"]
    nodes = pipeline_graph.validate_graph(starter)["graph"]["nodes"]
    assert [node["data"]["kind"] for node in nodes] == ["target", "turbocraft2", "results"]

    params = {**nodes[1]["data"]["params"], "num_designs": 2, "max_trajectories": 5}
    request = graph_pipeline.node_request("turbocraft2", params, {"target": {
        "target_fasta": str(tmp_path / "target.fasta"), "target_sequence": "ACDEFGHIKLMNPQRSTVWY",
    }}, "Pipeline test")
    assert request["workflow"] == workflow
    assert request["parameters"]["target_type"] == "sequence"
    assert request["parameters"]["number_of_final_designs"] == 2
    assert request["parameters"]["max_trajectories"] == 5
    needed = requirements({"graph": starter}, installed_images={})
    assert set(needed["images"]) == {bindcraft2.TURBOCRAFT2_IMAGE}
    assert set(needed["references"]) == {"alphafold_models"}


def test_queued_turbocraft2_worker_adopts_the_submission(tmp_path, monkeypatch):
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(tmp_path / "runs"))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_SCHEDULER_MODE", "local")
    monkeypatch.setattr(bindcraft2, "missing_bindcraft2_parameters", lambda: [])
    monkeypatch.setattr(bindcraft2, "bindcraft2_image_available", lambda image: image == bindcraft2.TURBOCRAFT2_IMAGE)
    fasta = tmp_path / "target.fasta"
    fasta.write_text(">target\nACDEFGHIKLMNPQRSTVWY\n")
    schema = workflow_schema("design.turbocraft2")
    assert not {"dispatch_worker", "trajectory_only", "distributed_campaign", "_runtime"} & {p["name"] for p in schema["parameters"]}
    request = tmp_path / "request.json"
    request.write_text(json.dumps({
        "schema_version": schema["schema_version"], "workflow": schema["workflow"],
        "parameters": {"target_type": "sequence", "target_fasta": str(fasta), "binder_length": "60"},
    }))

    run_id = submit_workflow_request(request, defer_dispatch=True)["job"]["run_id"]
    run_dir = tmp_path / "runs" / "design" / run_id
    native_calls = []
    monkeypatch.setattr(bindcraft2, "run_bindcraft2_job", native_calls.append)
    assert run_worker_job(run_dir) == 0
    assert native_calls == [run_dir]
    params = read_json(run_dir / "input.json")["params"]
    assert params["docker_image"] == bindcraft2.TURBOCRAFT2_IMAGE
    assert params["bindcraft2_source_commit"] == bindcraft2.TURBOCRAFT2_SOURCE_COMMIT
    settings = read_json(run_dir / "artifacts/raw/bindcraft2/settings.json")
    assert settings["trajectory_only"] is False
