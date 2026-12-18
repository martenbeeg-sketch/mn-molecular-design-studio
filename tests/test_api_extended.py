"""Extended API/MCP journeys with private fixtures and no scientific processes."""
from __future__ import annotations

import asyncio
import csv
import hashlib
import io
import json
from pathlib import Path
from types import SimpleNamespace

import httpx
import numpy as np
import pytest

from test_api_integrations import api_data, headers, import_compounds, screening_run


def test_remote_cluster_source_can_authorize_its_unmirrored_project_for_analysis(monkeypatch):
    from mn_molecular_design_studio import api
    from mn_molecular_design_studio import api_files

    remote_project = "coordinator-project"
    user = {"id": "student", "role": "student"}
    monkeypatch.setattr(api_files, "resolve_references", lambda payload, user: dict(payload))
    monkeypatch.setattr(api, "validate_project_id", lambda value: (_ for _ in ()).throw(
        ValueError("Unknown project ID: " + str(value))))
    looked_up = []

    def authorized_source(reference, selected_user):
        looked_up.append((reference, selected_user))
        return {"project_id": remote_project, "cluster_job_id": "remote-job"}

    def authorized_source(reference, selected_user, token):
        looked_up.append((reference, selected_user, token))
        return {"project_id": remote_project, "cluster_job_id": "remote-job"}

    monkeypatch.setattr("mn_molecular_design_studio.cluster.service.lookup_job", authorized_source)
    payload = {
        "project_id": remote_project, "source_job": "cluster:remote-job",
        "workflow": "analysis.biotite_interface", "parameters": {},
    }
    request, project_id = api._request_payload_and_project(
        payload, user, allow_authorized_remote_source_project=True,
        credentials=SimpleNamespace(credentials="session-token"),
    )

    assert project_id == remote_project
    assert "project_id" not in request
    assert looked_up == [("cluster:remote-job", user, "session-token")]

    monkeypatch.setattr("mn_molecular_design_studio.cluster.service.lookup_job", lambda *_a, **_k: {
        "project_id": "different-project", "cluster_job_id": "remote-job",
    })
    with pytest.raises(api.HTTPException) as denied:
        api._request_payload_and_project(payload, user, allow_authorized_remote_source_project=True,
                                         credentials=SimpleNamespace(credentials="session-token"))
    assert denied.value.status_code == 404

    with pytest.raises(api.HTTPException) as no_remote_source:
        api._request_payload_and_project(
            {"project_id": remote_project, "workflow": "analysis.biotite_interface", "parameters": {}},
            user, allow_authorized_remote_source_project=True,
        )
    assert no_remote_source.value.status_code == 404


def write_structure(path, *, chains=(("A", 4), ("B", 4))):
    path.parent.mkdir(parents=True, exist_ok=True)
    records, serial = [], 0
    for chain, length in chains:
        for residue in range(1, length + 1):
            for atom, element in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")):
                serial += 1
                records.append(f"ATOM  {serial:5d} {atom:^4s} GLY {chain}{residue:4d}    {float(serial):8.3f}{0.:8.3f}{0.:8.3f}{1.:6.2f}{20.:6.2f}          {element:>2s}")
        records.append("TER")
    path.write_text("\n".join(records) + "\nEND\n")
    return path


def test_database_complex_analysis_validation_preserves_source_access_and_project_scope(api_data, monkeypatch):
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from mn_molecular_design_studio.molecule_imports import parse_structure

    data, client = api_data, api_data["client"]
    database = MolecularDatabase()
    structure_path = write_structure(data["root"] / "imported-complex.pdb")
    record = parse_structure(structure_path.read_bytes(), structure_path.name)[0]
    private_import = database.import_records(data["student"], [record], name="Private imported PPI")
    private_record = database.list_molecules(data["student"], molecule_ids=private_import["molecule_ids"])["items"][0]
    private_structure = private_record["representations"][0]

    def validate(selection, project_id=None, role="student"):
        return client.post("/api/v1/workflows/validate", headers=headers(data, role), json={
            "schema_version": 1, "workflow": "analysis.biotite_interface",
            "project_id": project_id,
            "database_source": selection,
            "parameters": {"contact_distance": 5.0},
            "execution": {"placement": "auto", "idempotency_key": "database-validation"},
        })

    private_source = {"molecule_id": private_record["id"], "structure_id": private_structure["id"],
                      "group_id": private_import["group_id"], "model_id": private_structure["id"],
                      "binder_chains": ["A"], "target_chains": ["B"]}
    allowed_private = validate(private_source)
    assert allowed_private.status_code == 200, allowed_private.text
    parameters = allowed_private.json()["parameters"]
    assert parameters["candidate_ids"] and parameters["selected_model_id"] == private_structure["id"]
    assert Path(parameters["source_run_dir"]).is_relative_to(data["root"] / "studio" / "users" / data["student"]["id"] / "inputs")
    denied = validate(private_source, role="other")
    assert denied.status_code == 404

    # Submission resolves the same stable selector at the API boundary and
    # passes only ordinary registered-workflow inputs to Studio's scheduler.
    from mn_molecular_design_studio import api
    captured = {}

    def queue_existing_workflow(request_path):
        captured.update(json.loads(Path(request_path).read_text()))
        return {"workflow": "analysis.biotite_interface", "job": {"run_id": "queued-database-analysis"}}

    monkeypatch.setattr(api, "submit_workflow_request", queue_existing_workflow)
    monkeypatch.setattr(api, "mark_studio_job", lambda result, **kwargs: result)
    submitted = client.post("/api/v1/workflows", headers=headers(data, "student"), json={
        "schema_version": 1, "workflow": "analysis.biotite_interface",
        "database_source": private_source, "parameters": {"contact_distance": 5.0},
    })
    assert submitted.status_code == 202, submitted.text
    assert captured["workflow"] == "analysis.biotite_interface"
    assert "database_source" not in captured
    assert captured["parameters"]["selected_model_id"] == private_structure["id"]
    assert captured["parameters"]["binder_chains"] == ["A"]
    assert captured["parameters"]["target_chains"] == ["B"]
    assert captured["parameters"]["source_run_dir"]

    project_import = database.import_records(data["student"], [record], name="Project imported PPI",
                                             project_id=data["project"]["id"])
    project_record = database.list_molecules(data["student"], molecule_ids=project_import["molecule_ids"])["items"][0]
    project_structure = project_record["representations"][0]
    project_source = {"molecule_id": project_record["id"], "structure_id": project_structure["id"],
                      "group_id": project_import["group_id"], "model_id": project_structure["id"],
                      "binder_chains": ["A"], "target_chains": ["B"]}
    allowed_project = validate(project_source, project_id=data["project"]["id"])
    assert allowed_project.status_code == 200, allowed_project.text
    assert validate(project_source).status_code == 404


def test_interface_clustering_saved_collection_validates_and_submits_registered_workflow(api_data, monkeypatch):
    from mn_molecular_design_studio.evaluations import file_digest
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from mn_molecular_design_studio.molecule_imports import parse_structure

    data, client = api_data, api_data["client"]
    database = MolecularDatabase()
    first_path = write_structure(data["root"] / "cluster-first.pdb")
    second_path = write_structure(data["root"] / "cluster-second.pdb")
    lines = second_path.read_text().splitlines()
    second_path.write_text("\n".join(
        line[:30] + f"{float(line[30:38]) + 100.0:8.3f}" + line[38:] if line.startswith("ATOM  ") and line[21:22].strip() == "B" else line
        for line in lines
    ) + "\n")
    imported = []
    for index, path in enumerate((first_path, second_path), start=1):
        parsed = parse_structure(path.read_bytes(), path.name)[0]
        result = database.import_records(data["student"], [parsed], name=f"Private clustering source {index}")
        record = database.list_molecules(data["student"], molecule_ids=result["molecule_ids"])['items'][0]
        representation = record["representations"][0]
        structure_path = database.structure_file(data["student"], representation["id"])
        imported.append({
            "kind": "database", "molecule_id": record["id"], "structure_id": representation["id"],
            "group_id": result["group_id"],
            "model_id": str((representation.get("context") or {}).get("model_id")
                            or (representation.get("context") or {}).get("model_index")
                            or representation["id"]),
            "structure_digest": file_digest(structure_path), "target_chains": ["A"],
            "binder_chains": ["B"], "evaluation_ids": [],
        })

    collection_payload = {
        "schema_version": 1, "workflow": "analysis.interface_clustering",
        "interface_clustering_collection": {
            "schema": "studio.interface_clustering_selection.v1", "sources": imported,
        },
        "parameters": {"similarity_threshold": 0.5, "contact_distance": 5.0},
    }
    response = client.post("/api/v1/workflows/validate", headers=headers(data, "student"), json=collection_payload)

    assert response.status_code == 200, response.text
    payload = response.json()
    assert payload["valid"] is True
    assert payload["workflow"] == "analysis.interface_clustering"
    parameters = payload["parameters"]
    assert parameters["similarity_threshold"] == 0.5
    assert Path(parameters["source_run_dir"]).is_relative_to(
        data["root"] / "studio" / "users" / data["student"]["id"] / "inputs"
    )
    candidates = [json.loads(line) for line in Path(parameters["candidates_jsonl"]).read_text().splitlines()]
    assert len(candidates) == 2
    assert len({item["raw_metadata"]["target_structure_digest"] for item in candidates}) == 1
    assert {item["raw_metadata"]["database_source"]["structure_id"] for item in candidates} == {
        item["structure_id"] for item in imported
    }

    from mn_molecular_design_studio import api
    captured = {}

    def queue_registered_workflow(request_path):
        captured.update(json.loads(Path(request_path).read_text()))
        return {"workflow": "analysis.interface_clustering", "job": {"run_id": "queued-interface-clustering"}}

    monkeypatch.setattr(api, "submit_workflow_request", queue_registered_workflow)
    monkeypatch.setattr(api, "mark_studio_job", lambda result, **kwargs: result)
    submitted = client.post("/api/v1/workflows", headers=headers(data, "student"), json=collection_payload)

    assert submitted.status_code == 202, submitted.text
    assert captured["workflow"] == "analysis.interface_clustering"
    assert "interface_clustering_collection" not in captured
    assert Path(captured["parameters"]["candidates_jsonl"]).is_file()
    assert captured["parameters"]["similarity_threshold"] == 0.5


def test_foldseek_saved_collection_uses_local_registered_workflow(api_data, monkeypatch):
    from mn_molecular_design_studio.evaluations import file_digest
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from mn_molecular_design_studio.molecule_imports import parse_structure
    from mn_molecular_design_studio import api

    data, client = api_data, api_data["client"]
    database = MolecularDatabase()
    selectors = []
    for index in range(2):
        structure_path = write_structure(data["root"] / f"foldseek-source-{index}.pdb")
        if index == 1:
            lines = structure_path.read_text().splitlines()
            # The target group differs in sequence and author numbering. Foldseek
            # only clusters the declared binder chain, so this remains valid.
            structure_path.write_text("\n".join(
                line[:17] + "SER" + line[20:22] + f"{9:4d}" + line[26:]
                if line.startswith("ATOM  ") and line[21:22] == "B" else line
                for line in lines
            ) + "\n")
        parsed = parse_structure(structure_path.read_bytes(), structure_path.name)[0]
        imported = database.import_records(data["student"], [parsed], name=f"Foldseek private source {index + 1}")
        record = database.list_molecules(data["student"], molecule_ids=imported["molecule_ids"])['items'][0]
        representation = record["representations"][0]
        path = database.structure_file(data["student"], representation["id"])
        selectors.append({
            "kind": "database", "molecule_id": record["id"], "structure_id": representation["id"],
            "group_id": imported["group_id"], "model_id": representation["id"],
            "structure_digest": file_digest(path), "target_chains": ["B"], "binder_chains": ["A"],
            "evaluation_ids": [],
        })
    payload = {
        "schema_version": 1, "workflow": "analysis.foldseek",
        "foldseek_collection": {"schema": "studio.foldseek_selection.v1", "sources": selectors},
        "parameters": {"similarity_threshold": 0.55, "coverage": 0.75},
        "execution": {"placement": "auto", "idempotency_key": "foldseek-collection-test"},
    }

    def no_remote_submission(*args, **kwargs):
        raise AssertionError("Saved Foldseek collections must stay on the local scheduler path.")

    monkeypatch.setattr(api, "_cluster_submission", no_remote_submission)
    validated = client.post("/api/v1/workflows/validate", headers=headers(data, "student"), json=payload)
    assert validated.status_code == 200, validated.text
    validated_payload = validated.json()
    assert validated_payload["valid"] is True
    assert validated_payload["workflow"] == "analysis.foldseek"
    assert validated_payload["parameters"]["similarity_threshold"] == 0.55
    assert validated_payload["parameters"]["coverage"] == 0.75
    staged_candidates = Path(validated_payload["parameters"]["candidates_jsonl"])
    assert staged_candidates.is_file()
    assert len(staged_candidates.read_text().splitlines()) == 2

    captured = {}

    def queue_registered_workflow(request_path):
        captured.update(json.loads(Path(request_path).read_text()))
        return {"workflow": "analysis.foldseek", "job": {"run_id": "queued-foldseek"}}

    monkeypatch.setattr(api, "submit_workflow_request", queue_registered_workflow)
    monkeypatch.setattr(api, "mark_studio_job", lambda result, **kwargs: result)
    submitted = client.post("/api/v1/workflows", headers=headers(data, "student"), json=payload)

    assert submitted.status_code == 202, submitted.text
    assert captured["workflow"] == "analysis.foldseek"
    assert "foldseek_collection" not in captured
    assert captured["parameters"]["similarity_threshold"] == 0.55
    assert captured["parameters"]["coverage"] == 0.75
    assert Path(captured["parameters"]["candidates_jsonl"]).is_file()


@pytest.fixture
def design_assets(api_data):
    from mn_molecular_design_studio import kejia_idr_input as kejia, peptide_trap_input as trap
    source = kejia.source_root()
    (source / ".git").mkdir(parents=True)
    (source / ".git/HEAD").write_text(kejia.SOURCE_REVISION)
    for name in ("conf_2.pdb", "conf_3.pdb"):
        write_structure(source / "templates/walle" / name)
    source = trap.library_root() / "source"
    for scaffold in trap.SCAFFOLDS.values():
        write_structure(source / "pdb_models" / scaffold["file"], chains=(("A", len(scaffold["pattern"])), ("B", 4)))
    (source / "design_after_seqthread.xml").write_text("<ROSETTASCRIPTS/>")
    (trap.library_root() / "source_manifest.json").write_text(json.dumps({"archive_sha256": trap.ARCHIVE_SHA256,
        "files": {p.relative_to(source).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in source.rglob("*") if p.is_file()}}))
    return api_data


def candidate_run(data, *, tool="kejia_idr", task_group="design", status="completed", success=True):
    from mn_molecular_design_studio.runtime import runs_root
    from mn_molecular_design_studio.workspace import STUDIO_SOURCE_ID
    root = Path(runs_root()) / task_group / ("api-" + tool)
    root.mkdir(parents=True)
    write_structure(root / "complex.pdb")
    for name, payload in {
        "metadata.json": {"run_id": root.name, "task_group": task_group, "tool": tool, "status": status,
                          "job_type": tool, "created_at": "2026-10-26T00:00:00Z"},
        "input.json": {"params": {"generator_only": True}},
        "result.json": {"success": success},
        "molecular_design_studio.json": {"application": STUDIO_SOURCE_ID, "project_id": data["project"]["id"],
                                         "studio_owner_id": data["admin"]["id"]},
    }.items():
        (root / name).write_text(json.dumps(payload))
    candidate = {"candidate_id": "generated-1", "source_tool": tool, "complex_pdb": "complex.pdb",
        "stage": "generation.backbone" if tool == "kejia_idr" else "generation.backbone_sequence",
        "binder_chains": ["A"], "target_chains": ["B"], "binder_sequence": "GGGG",
        "metrics": {"result_kind": "generated", "rosetta_total_score": -9.5}, "raw_metadata": {}}
    folder = root / "artifacts/normalized_candidates"
    folder.mkdir(parents=True)
    (folder / "candidates.jsonl").write_text(json.dumps(candidate) + "\n")
    from mn_molecular_design_studio.job_catalog import reconcile
    reconcile()
    return root


@pytest.mark.parametrize("workflow", ["design.kejia_idr", "design.peptide_trap"])
def test_design_setup_schema_and_cpu_requirements_are_public(design_assets, workflow):
    from jsonschema import Draft202012Validator
    data, client = design_assets, design_assets["client"]
    response = client.get(f"/api/v1/workflows/{workflow}/setup", headers=headers(data, "student"))
    assert response.status_code == 200, response.text
    payload = response.json()
    assert payload["default_resources"] == {"gpu_device": "none", "cpu_cores": 4}
    assert payload["pipeline_nodes"][0]["workflow"] == workflow
    assert {"preview", "example", "stage-template"} <= set(payload["helpers"])
    schema = payload["schema"]["parameters_json_schema"]
    Draft202012Validator.check_schema(schema)
    bad = {"target_sequence": "GGGGGGGG", "cpu_cores": 0}
    assert list(Draft202012Validator(schema).iter_errors(bad))
    if workflow.endswith("peptide_trap"):
        assert list(Draft202012Validator(schema).iter_errors({"target_sequence": "GGGGGGGG", "scaffold_ids": ["unknown"]}))


def test_template_listing_download_and_staging_preserve_private_ownership(design_assets):
    data, client = design_assets, design_assets["client"]
    base = "/api/v1/workflows/design.kejia_idr/templates"
    listing = client.get(base, params={"library": "walle", "offset": 1, "limit": 1})
    assert listing.status_code == 200, listing.text
    assert listing.json()["total"] == 2 and listing.json()["items"][0]["id"] == "conf_3.pdb"
    response = client.get(base + "/conf_2.pdb/file", params={"library": "walle"})
    assert response.status_code == 200 and b"ATOM" in response.content
    staged = client.post(base + "/conf_2.pdb/stage", params={"library": "walle"}, headers=headers(data, "student"))
    assert staged.status_code == 201, staged.text
    payload = staged.json()
    assert payload["parameters"]["template_library"] == "upload"
    assert client.get(payload["file"]["download_url"], headers=headers(data, "student")).content == response.content
    assert client.get(payload["file"]["download_url"]).status_code == 404
    assert client.get(base, params={"library": "../../private"}).status_code == 422
    assert client.get(base + "/conf_2.pdb/file", params={"library": "mini"}).status_code == 404


def test_template_symlinks_cannot_escape_reference_library(design_assets):
    from mn_molecular_design_studio import kejia_idr_input
    path = design_assets["root"] / "private.pdb"
    path.write_text("private")
    (kejia_idr_input.source_root() / "templates/walle/escape.pdb").symlink_to(path)
    response = design_assets["client"].get("/api/v1/workflows/design.kejia_idr/templates/escape.pdb/file", params={"library": "walle"})
    assert response.status_code == 422 and "private" not in response.text


@pytest.mark.parametrize("workflow,example", [("design.kejia_idr", "tamarind"), ("design.peptide_trap", "c37")])
def test_example_preview_and_pipeline_draft_need_no_scientific_job(design_assets, workflow, example):
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    data, client = design_assets, design_assets["client"]
    before = client.get("/api/v1/jobs").json()["total"]
    example_response = client.post(f"/api/v1/workflows/{workflow}/examples/{example}", headers=headers(data, "student"))
    assert example_response.status_code == 201, example_response.text
    params = example_response.json()["parameters"]
    preview = client.post(f"/api/v1/workflows/{workflow}/preview", json={"parameters": params}, headers=headers(data, "student"))
    assert preview.status_code == 200, preview.text
    assert preview.json()["parameters"]["target_sequence"] == params["target_sequence"]
    if workflow.endswith("peptide_trap"):
        assert preview.json()["match_count"] == 1 and preview.json()["assets_ready"]
    else:
        assert preview.json()["template_count"] == 1
        assert client.post(f"/api/v1/workflows/{workflow}/preview", json={"parameters": params}).status_code == 404
    draft = client.post("/api/v1/pipelines/drafts", json={"project_id": data["project"]["id"],
        "template": workflow.split(".")[1], "parameters": params}, headers=headers(data, "student"))
    assert draft.status_code == 200, draft.text
    assert not draft.json()["saved"]
    assert draft.json()["graph"]["nodes"][0]["data"]["params"]["target_sequence"] == params["target_sequence"]
    assert client.get("/api/v1/jobs").json()["total"] == before
    assert MolecularDatabase().list_molecules(data["admin"])["total"] == 0


def test_preview_rejects_unknown_parameters_and_pages_matches(design_assets):
    client = design_assets["client"]
    path = "/api/v1/workflows/design.peptide_trap/preview"
    response = client.post(path, json={"parameters": {"target_sequence": "A" * 12}, "offset": 1, "limit": 2})
    assert response.status_code == 200, response.text
    assert response.json()["match_count"] == 8 and len(response.json()["matches"]) == 2
    assert client.post(path, json={"parameters": {"target_sequence": "A" * 12, "shell": "bad"}}).status_code == 422
    assert client.post(path, json={"parameters": {"target_sequence": "invalid"}}).status_code == 422
    assert client.post(path, json={"limit": 1001}).status_code == 422


def test_all_canvas_starters_are_available_as_unsaved_api_drafts(api_data):
    from mn_molecular_design_studio.pipeline_graph import STARTER_TEMPLATES, new_graph
    data, client = api_data, api_data["client"]
    items = client.get("/api/v1/pipelines/templates").json()["items"]
    assert {item["id"] for item in items} == set(STARTER_TEMPLATES.values())
    for item in items:
        response = client.post("/api/v1/pipelines/drafts", json={"project_id": data["project"]["id"], "template": item["id"]})
        assert response.status_code == 200, (item["id"], response.text)
        assert [n["data"]["kind"] for n in response.json()["graph"]["nodes"]] == [n["data"]["kind"] for n in new_graph(item["id"])["nodes"]]
    request = {"project_id": data["project"]["id"], "template": "kejia_idr"}
    assert client.post("/api/v1/pipelines/drafts", json=request, headers=headers(data, "other")).status_code == 404
    assert client.post("/api/v1/pipelines/drafts", json={**request, "template": "arbitrary"}).status_code == 422


def test_binder_picker_catalog_and_draft_use_the_same_routes(api_data):
    data, client = api_data, api_data["client"]
    catalog = client.get("/api/v1/pipelines/templates").json()["binder_builder"]
    assert catalog == client.get("/api/v1/pipelines/compatibility").json()["binder_builder"]
    route = next(route for route in catalog["routes"] if route["id"] == "rfd4-idr")
    request = {"project_id": data["project"]["id"], "template": catalog["template_id"],
               "configuration": {"route": route["id"], "target_input": route["target_input"], "binder_format": route["format"]},
               "parameters": {"target_sequence": "ACDEFGHIKLMN"}}
    response = client.post("/api/v1/pipelines/drafts", json=request)
    assert response.status_code == 200, response.text
    assert response.json()["saved"] is False
    graph = response.json()["graph"]
    target = graph["nodes"][0]["data"]["params"]
    assert target["target_input"] == "idr" and target["target_sequence"] == "ACDEFGHIKLMN"
    validation = client.post("/api/v1/pipelines/validate", json={"project_id": request["project_id"], "graph": graph})
    assert validation.status_code == 200, validation.text
    assert validation.json()["valid"]
    request["configuration"]["binder_format"] = "cyclic_peptide"
    assert client.post("/api/v1/pipelines/drafts", json=request).status_code == 422
    route = next(route for route in catalog["routes"] if route["id"] == "boltzgen-miniprotein")
    assert route["target_inputs"] == ["structure", "multidomain"]
    request["configuration"] = {"route": route["id"], "target_input": "multidomain", "binder_format": route["format"]}
    request["parameters"] = {}
    multidomain = client.post("/api/v1/pipelines/drafts", json=request)
    assert multidomain.status_code == 200, multidomain.text
    assert multidomain.json()["graph"]["nodes"][0]["data"]["params"]["target_input"] == "multidomain"
    request["configuration"].update(route="rfd4-external", refold_engine="rf3", interface_analysis=True,
                                    interface_constraints=True)
    modular = client.post("/api/v1/pipelines/drafts", json=request)
    assert modular.status_code == 200, modular.text
    steps = [node["data"] for node in modular.json()["graph"]["nodes"]]
    assert [step["kind"] for step in steps][1:4] == ["rfd4", "rf3", "ipsae"]
    assert steps[1]["interface_overrides"] == {}
    request["configuration"]["refold_engine"] = "wrong-engine"
    assert client.post("/api/v1/pipelines/drafts", json=request).status_code == 422


def test_design_capabilities_api_uses_shared_catalog_and_validates_filters(api_data):
    from mn_molecular_design_studio.design_capabilities import catalogue

    client = api_data["client"]
    endpoint = "/api/v1/pipelines/design-capabilities"
    filters = {"target_input": "structure", "binder_format": "cyclic_peptide"}
    assert client.get(endpoint, params=filters).json() == catalogue(**filters)
    filters = {"target_input": "multidomain", "binder_format": "miniprotein"}
    assert client.get(endpoint, params=filters).json() == catalogue(**filters)
    assert client.get(endpoint, params={"binder_format": "unknown"}).status_code == 422
    assert client.get(endpoint, headers={"Authorization": "Bearer invalid-token"}).status_code == 401


def test_binder_pipeline_validates_sequence_and_specialist_tool_inputs(api_data):
    from mn_molecular_design_studio.auth import user_input_root
    from mn_molecular_design_studio.binder_pipeline import new_binder_pipeline, stage_idr_target

    data, client = api_data, api_data["client"]
    project_id = data["project"]["id"]
    owner_id = data["admin"]["id"]
    structure = write_structure(user_input_root(owner_id) / "binder-target.pdb")

    def validate(graph):
        return client.post("/api/v1/pipelines/validate", json={"project_id": project_id, "graph": graph})

    idr = stage_idr_target("ACDEFGHIKLMN", owner_id)
    graph = new_binder_pipeline("bindcraft2-idr-miniprotein", target_input="idr", binder_format="miniprotein", inputs=idr)
    response = validate(graph)
    assert response.status_code == 200, response.text

    target = {"target_pdb": str(structure), "target_chains": "A"}
    graph = new_binder_pipeline("bindcraft-classic", target_input="structure", binder_format="miniprotein", inputs=target)
    response = validate(graph)
    assert response.status_code == 200, response.text

    graph = new_binder_pipeline("rfd4-tcr", target_input="structure", binder_format="tcr", inputs=target)
    response = validate(graph)
    assert response.status_code == 422 and "framework chains and CDR residues" in response.text
    graph["nodes"][1]["data"]["params"]["options_json"] = json.dumps({"design_chains": ["B"], "cdr_residues": "B2"})
    response = validate(graph)
    assert response.status_code == 200, response.text

    graph = new_binder_pipeline("rfantibody-mimosa-vhh", target_input="structure", binder_format="vhh", inputs=target)
    response = validate(graph)
    assert response.status_code == 422 and "source partner chain" in response.text


@pytest.mark.parametrize("tool", ["kejia_idr", "peptide_trap"])
def test_pipeline_continuation_validates_source_candidate_and_project(api_data, tool):
    data, client = api_data, api_data["client"]
    run = candidate_run(data, tool=tool)
    request = {"template": tool, "project_id": data["project"]["id"], "source_job": "local:design:" + run.name,
               "selected_candidate_ids": ["generated-1"]}
    response = client.post("/api/v1/pipelines/drafts", json=request, headers=headers(data, "student"))
    assert response.status_code == 200, response.text
    source = response.json()["graph"]["nodes"][0]["data"]["params"]
    assert Path(source["source_run_dir"]) == run and source["selected_candidate_ids"] == ["generated-1"]
    assert client.post("/api/v1/pipelines/drafts", json={**request, "selected_candidate_ids": ["forged"]}).status_code == 422
    assert client.post("/api/v1/pipelines/drafts", json={**request, "parameters": {"source_run_dir": "/private"}}).status_code == 422
    assert client.post("/api/v1/pipelines/drafts", json=request, headers=headers(data, "other")).status_code == 404


def test_canvas_complex_results_scope_accepts_only_the_exact_project_job(api_data):
    from mn_molecular_design_studio.pipeline_graph import SCHEMA
    from mn_molecular_design_studio.workspace import create_project

    data, client = api_data, api_data["client"]
    run = candidate_run(data, tool="optimized_prediction_boltz2", task_group="refolding-validation")
    source = {"source_run_dir": str(run), "source_scope": "complex_results",
              "selected_candidate_ids": ["generated-1"]}
    graph = {"schema_version": SCHEMA, "id": "b67cb605c100419790e7f6531b1ac8aa", "name": "Saved complex",
             "template_id": "blank",
             "nodes": [{"id": "source", "data": {"kind": "project_design_source", "params": source}},
                       {"id": "results", "data": {"kind": "results"}}],
             "edges": [{"id": "handoff", "source": "source", "target": "results"}]}
    endpoint = "/api/v1/pipelines/validate"
    request = {"project_id": data["project"]["id"], "graph": graph}
    response = client.post(endpoint, json=request, headers=headers(data, "student"))
    assert response.status_code == 200, response.text
    assert client.post(endpoint, json=request, headers=headers(data, "other")).status_code == 404
    other_project = create_project("Separate project", owner_id=data["admin"]["id"])
    assert client.post(endpoint, json={**request, "project_id": other_project["id"]}).status_code == 422
    source["source_scope"] = "designs"
    assert client.post(endpoint, json=request).status_code == 404


def test_structure_preview_and_saved_camera_are_private(api_data):
    data, client = api_data, api_data["client"]
    pdb = b"REMARK 465     GLY A     5\n" + write_structure(data["root"] / "input.pdb").read_bytes()
    uploaded = client.post("/api/v1/files?filename=template.pdb", content=pdb, headers=headers(data, "student")).json()
    response = client.post("/api/v1/structures/preview", json={"file_id": uploaded["id"]}, headers=headers(data, "student"))
    assert response.status_code == 200, response.text
    assert set(response.json()["inventory"]["chains"]) == {"A", "B"}
    assert response.json()["receptor_check"]["residues"] == 8
    coverage = response.json()["coordinate_coverage"]
    assert coverage["segments"] == [{
        "chain": "A", "first": "5", "last": "5", "count": 1, "position": "after_observed",
        "kind": "unobserved", "source": "PDB REMARK 465", "sequence": "G",
    }]
    filtered = client.post("/api/v1/structures/preview", json={"file_id": uploaded["id"], "coverage_chains": ["B"]},
                           headers=headers(data, "student")).json()
    assert filtered["coordinate_coverage"]["segments"] == []
    assert filtered["coordinate_coverage"]["chains"] == [{"chain": "B", "observed_count": 4}]
    assert client.post("/api/v1/structures/preview", json={"file_id": uploaded["id"]}).status_code == 404
    options = {"representation": "surface", "color": "chain-id", "background": "#112233", "camera_position": [1, 2, 3]}
    view = client.post("/api/v1/visualizations", json={"file_id": uploaded["id"], "options": options}, headers=headers(data, "student"))
    assert view.status_code == 201, view.text
    assert view.json()["view"]["options"]["camera_position"] == [1., 2., 3.]
    assert client.get(view.json()["file"]["download_url"]).status_code == 404
    assert client.post("/api/v1/visualizations", json={"file_id": uploaded["id"], "structure_id": "other"}).status_code == 422
    assert client.post("/api/v1/visualizations", json={"file_id": uploaded["id"], "options": {"camera_position": [1, 2]}}).status_code == 422


def test_cif_coverage_preview_reaches_mcp_with_exact_author_positions(api_data):
    import io
    from Bio.PDB import MMCIFIO
    from mcp import Client
    from mn_molecular_design_studio.api_client import StudioClient
    from mn_molecular_design_studio.mcp_server import create_server
    from mn_molecular_design_studio.molecule_imports import read_coordinate_structure

    data = api_data
    pdb = write_structure(data["root"] / "coordinate-coverage.pdb").read_bytes()
    structure = read_coordinate_structure(pdb, "fixture.pdb")
    structure[0]["A"].detach_child((" ", 2, " "))
    structure[0]["B"].detach_child((" ", 3, " "))
    writer, buffer = MMCIFIO(), io.StringIO()
    writer.set_structure(structure)
    writer.save(buffer)
    cif = buffer.getvalue() + """
loop_
_pdbx_unobs_or_zero_occ_residues.id
_pdbx_unobs_or_zero_occ_residues.auth_asym_id
_pdbx_unobs_or_zero_occ_residues.auth_seq_id
_pdbx_unobs_or_zero_occ_residues.PDB_ins_code
_pdbx_unobs_or_zero_occ_residues.PDB_model_num
_pdbx_unobs_or_zero_occ_residues.polymer_flag
_pdbx_unobs_or_zero_occ_residues.occupancy_flag
1 A 2   . 1 Y 1
2 A 2   A 1 Y 1
3 A 5   . 1 Y 0
4 A 100 . 2 Y 1
5 A 200 . 1 N 1
#
"""
    client = data["client"]
    uploaded = client.post("/api/v1/files?filename=coverage.cif", content=cif.encode(),
                           headers=headers(data, "student")).json()
    studio = StudioClient("http://studio.test", token=data["student_token"], transport=httpx.ASGITransport(app=data["app"]))

    async def check():
        async with Client(create_server(studio)) as mcp:
            reply = await mcp.call_tool("preview_structure", {"file_id": uploaded["id"], "coverage_chains": ["A"]})
            assert not reply.is_error, reply.content
            coverage = reply.structured_content["coordinate_coverage"]
            assert coverage["chains"] == [{"chain": "A", "observed_count": 3}]
            assert [(row["first"], row["kind"], row["position"]) for row in coverage["segments"]] == [
                ("2", "unobserved", "internal"), ("2A", "unobserved", "internal"),
                ("5", "zero_occupancy", "after_observed"),
            ]
            inferred = await mcp.call_tool("preview_structure", {"file_id": uploaded["id"], "coverage_chains": ["B"]})
            assert not inferred.is_error, inferred.content
            gap, = inferred.structured_content["coordinate_coverage"]["segments"]
            assert (gap["first"], gap["count"], gap["kind"]) == ("3", None, "numbering_jump")

    asyncio.run(check())


def test_local_execution_actions_and_results_preserve_identity(api_data, monkeypatch):
    from mn_molecular_design_studio.cluster import capabilities
    data, client = api_data, api_data["client"]
    monkeypatch.setattr(capabilities, "resources", lambda: (True, {"cpu_total": 12, "cpu_free": 10}))
    run = candidate_run(data)
    nodes = client.get("/api/v1/workstations").json()["nodes"]
    assert len(nodes) == 1 and nodes[0]["snapshot"]["resources"]["cpu_free"] == 10
    assert nodes[0]["activity"] == "Busy"
    listed = client.get("/api/v1/executions").json()
    reference = next(r["reference"] for r in listed["items"] if r["run_id"] == run.name)
    assert reference == "local:design:" + run.name
    path = "/api/v1/executions/" + reference
    details = client.get(path)
    assert details.status_code == 200, details.text
    assert details.json()["job"]["run_id"] == run.name
    actions = {a["action"]: a for a in client.get(path + "/actions").json()["items"]}
    assert actions["hide"]["enabled"] and not actions["cancel"]["enabled"]
    assert client.post(path + "/actions", json={"action": "cancel"}).status_code == 409
    assert client.post(path + "/actions", json={"action": "hide", "parameters": {"shell": "bad"}}).status_code == 422
    assert client.post(path + "/actions", json={"action": "hide"}).status_code == 202
    assert client.get("/api/v1/executions").json()["total"] == 0
    assert client.get(path + "/results").json()["pending"] is False
    assert client.post(path + "/actions", json={"action": "restore"}).status_code == 202
    assert client.get("/api/v1/executions").json()["total"] == 1
    assert client.get(path, headers=headers(data, "other")).status_code == 404


def test_resumable_actions_reuse_worker_services_without_starting_a_worker(api_data, monkeypatch):
    from mn_molecular_design_studio.engine.workflow_engine.core import jobs
    from mn_molecular_design_studio.engine.workflow_engine.workflows import distributed_campaign
    data, client = api_data, api_data["client"]
    run = candidate_run(data, status="paused", success=None)
    (run / "worker_request.json").write_text("{}")
    calls = []
    monkeypatch.setattr(jobs, "resume_job", lambda folder, **kwargs: calls.append((folder, kwargs)))
    path = "/api/v1/executions/local:design:" + run.name + "/actions"
    assert next(a for a in client.get(path).json()["items"] if a["action"] == "resume")["enabled"]
    from mn_molecular_design_studio.cluster import config
    config.save({"accept_jobs": False})
    assert client.post(path, json={"action": "resume"}).status_code == 403
    assert not calls
    config.save({"accept_jobs": True})
    assert client.post(path, json={"action": "resume", "parameters": {"gpu_device": 2}}).status_code == 422
    response = client.post(path, json={"action": "resume", "parameters": {"gpu_device": "1"}})
    assert response.status_code == 202, response.text
    assert calls == [(run, {"gpu_device": "1"})]

    failed_run = candidate_run(data, tool="failed_campaign", status="failed", success=False)
    (failed_run / "worker_request.json").write_text("{}")
    monkeypatch.setattr(distributed_campaign, "can_resume_campaign_finalization", lambda folder: Path(folder) == failed_run)
    failed_path = "/api/v1/executions/local:design:" + failed_run.name + "/actions"
    available = {a["action"]: a["enabled"] for a in client.get(failed_path).json()["items"]}
    assert available["resume"] is True
    response = client.post(failed_path, json={"action": "resume"})
    assert response.status_code == 202, response.text
    assert calls[-1] == (failed_run, {})

    completed_run = candidate_run(data, tool="completed_campaign", status="completed", success=True)
    (completed_run / "worker_request.json").write_text("{}")
    monkeypatch.setattr(
        distributed_campaign, "can_resume_campaign_finalization",
        lambda folder: Path(folder) == completed_run,
    )
    completed_path = "/api/v1/executions/local:design:" + completed_run.name + "/actions"
    available = {a["action"]: a["enabled"] for a in client.get(completed_path).json()["items"]}
    assert available["resume"] is True
    response = client.post(completed_path, json={"action": "resume"})
    assert response.status_code == 202, response.text
    assert calls[-1] == (completed_run, {})


def test_candidate_presentation_viewer_and_private_metric_exports(api_data):
    data, client = api_data, api_data["client"]
    run = candidate_run(data)
    base = "/api/v1/jobs/local:design:" + run.name
    response = client.get(base + "/presentation?limit=1")
    assert response.status_code == 200, response.text
    assert response.json()["items"][0]["candidate_id"] == "generated-1"
    view = client.get(base + "/candidates/generated-1/viewer")
    assert view.status_code == 200, view.text
    assert client.get(view.json()["layers"][0]["url"]).content == (run / "complex.pdb").read_bytes()
    for format, extension in (("CSV", "csv"), ("SVG", "svg"), ("HTML", "html")):
        report = client.post(base + "/reports", json={"format": format, "metric": "rosetta_total_score"})
        assert report.status_code == 201, report.text
        assert report.json()["row_count"] == 1 and report.json()["file"]["name"].endswith(extension)
        assert client.get(report.json()["file"]["download_url"]).status_code == 200
        assert client.get(report.json()["file"]["download_url"], headers=headers(data, "student")).status_code == 404
    assert client.get(base + "/presentation", headers=headers(data, "other")).status_code == 404


def test_prediction_presentation_and_viewer_link_the_exact_model(api_data):
    client = api_data["client"]
    run = candidate_run(api_data, tool="optimized_prediction_boltz2", task_group="refolding-validation")
    (run / "model_0_pae.json").write_text('{"pae":[[0,1],[2,0]]}')
    path = run / "artifacts/normalized_candidates/candidates.jsonl"
    original = json.loads(path.read_text())
    original.update(candidate_id="model-0", stage="complex_refolding", complex_pdb="",
                    raw_metadata={"batch_item_id": "complex-1", "input_name": "Test complex",
                                  "seed": 0, "structure_file": "complex.pdb", "pae_path": "model_0_pae.json"})
    path.write_text(json.dumps(original) + "\n")
    base = f"/api/v1/jobs/local:refolding-validation:{run.name}"
    response = client.get(base + "/presentation")
    assert response.status_code == 200, response.text
    model = response.json()["items"][0]["prediction_model"]
    assert (model["input_id"], model["input_name"], model["model_index"], model["seed"]) == (
        "complex-1", "Test complex", 0, 0,
    )
    assert client.get(model["confidence_artifacts"][0]["url"]).content == (run / "model_0_pae.json").read_bytes()
    view = client.get(base + "/candidates/model-0/viewer")
    assert view.status_code == 200, view.text
    assert client.get(view.json()["layers"][0]["url"]).content == (run / "complex.pdb").read_bytes()


@pytest.mark.parametrize("format", ["CSV", "SVG", "HTML"])
def test_convergence_reports_use_all_three_saved_top_series_and_engine_units(api_data, format):
    data, client = api_data, api_data["client"]
    run = screening_run(data)
    history = {"score_units": "REU", "rounds": [{"round": number, "score_summaries": [
        {"top_n": count, "count": count, "mean_score": -10 - number, "boundary_score": -5 - number}
        for count in (100, 1000, 10000)]} for number in (1, 2)]}
    (run / "artifacts/active_learning/round_history.json").write_text(json.dumps(history))
    report = client.post("/api/v1/jobs/api-screening/reports", json={"format": format})
    assert report.status_code == 201, report.text
    assert report.json()["row_count"] == 6 and not report.json()["truncated"]
    content = client.get(report.json()["file"]["download_url"]).content.decode()
    if format == "CSV":
        assert {int(row["top_n"]) for row in csv.DictReader(io.StringIO(content))} == {100, 1000, 10000}
    else:
        assert "REU" in content and "kcal/mol" not in content
        assert all("Top " + str(n) in content for n in (100, 1000, 10000))


def test_workstation_settings_are_admin_only_and_never_return_credentials(api_data):
    from mn_molecular_design_studio.cluster import config
    data, client = api_data, api_data["client"]
    config.save({"node_token": "private-node-credential"})
    path = "/api/v1/admin/workstation"
    response = client.get(path)
    assert response.status_code == 200 and "private-node-credential" not in response.text
    assert response.json()["credential_configured"]
    assert response.json()["share_molecular_database"] is True
    assert client.get(path, headers=headers(data, "student")).status_code == 403
    updated = client.patch(path, json={"name": "Research PC", "accept_jobs": False, "share_molecular_database": False})
    assert updated.status_code == 200, updated.text
    assert updated.json()["restart_required"] and config.load()["accept_jobs"] is False
    assert updated.json()["share_molecular_database"] is False and config.load()["share_molecular_database"] is False
    local_only = client.patch(path, json={"accept_jobs": True})
    assert not local_only.json()["restart_required"]
    sharing_only = client.patch(path, json={"share_molecular_database": True})
    assert sharing_only.status_code == 200, sharing_only.text
    assert not sharing_only.json()["restart_required"]
    assert "next peer sync" in sharing_only.json()["message"]
    assert config.load()["share_molecular_database"] is True
    assert client.patch(path, json={"node_token": "replacement"}).status_code == 422
    assert client.patch(path, json={"heartbeat_seconds": 0}).status_code == 422
    assert client.patch(path, json={"name": None}).status_code == 422
    assert "private-node-credential" == config.load()["node_token"]
    operations = client.get("/api/v1/capabilities", headers=headers(data, "student")).json()["operations"]
    assert not any(o["path"].startswith("/api/v1/admin/") for o in operations)


def test_new_mcp_tools_reach_rest_with_student_identity(design_assets, monkeypatch):
    pytest.importorskip("mcp")
    from mcp import Client
    from mn_molecular_design_studio.api_client import StudioClient
    from mn_molecular_design_studio.mcp_server import create_server
    from mn_molecular_design_studio.cluster import capabilities
    data = design_assets
    monkeypatch.setattr(capabilities, "resources", lambda: (True, {"cpu_free": 8}))
    studio = StudioClient("http://studio.test", token=data["student_token"], transport=httpx.ASGITransport(app=data["app"]))

    async def journey():
        async with Client(create_server(studio)) as client:
            tools = {tool.name for tool in (await client.list_tools()).tools}
            assert {"workflow_setup", "preview_workflow", "create_pipeline_draft", "control_job", "export_result_report", "save_visualization"} <= tools
            for workflow in ("design.kejia_idr", "design.peptide_trap"):
                setup = await client.call_tool("workflow_setup", {"workflow_id": workflow})
                assert not setup.is_error and setup.structured_content["workflow"] == workflow
            example = await client.call_tool("stage_workflow_example", {"workflow_id": "design.kejia_idr", "example_id": "tamarind"})
            assert not example.is_error
            preview = await client.call_tool("preview_workflow", {"workflow_id": "design.kejia_idr", "parameters": example.structured_content["parameters"]})
            assert not preview.is_error and preview.structured_content["template_count"] == 1
            nodes = await client.call_tool("list_workstations", {})
            assert not nodes.is_error and len(nodes.structured_content["nodes"]) == 1
            rejected = await client.call_tool("studio_api_request", {"method": "PATCH", "path": "/api/v1/admin/workstation", "body": {"accept_jobs": False}})
            assert rejected.is_error
    asyncio.run(journey())


def test_distributed_results_get_is_read_only_and_post_requests_inspection(api_data):
    from mn_molecular_design_studio.cluster import config
    from mn_molecular_design_studio.cluster.store import Store
    data, client = api_data, api_data["client"]
    config.save({"mode": "coordinator", "coordinator_url": "http://studio.test"})
    store = Store()
    node = store.enroll("remote")
    store.heartbeat(node["node_id"], {}, [{"task_group": "design", "run_id": "remote-design",
        "owner_id": data["admin"]["id"], "project_id": data["project"]["id"], "status": "completed", "tool": "kejia_idr"}])
    listed = client.get("/api/v1/executions").json()
    assert listed["total"] == 1
    reference = listed["items"][0]["reference"]
    assert reference.startswith("cluster:")
    path = "/api/v1/executions/" + reference
    assert client.get(path).json()["job"]["run_id"] == "remote-design"
    with store.connect() as db:
        before = db.execute("SELECT COUNT(*) FROM commands").fetchone()[0]
    response = client.get(path + "/results")
    assert response.status_code == 200 and response.json()["inspection_required"]
    with store.connect() as db:
        assert db.execute("SELECT COUNT(*) FROM commands").fetchone()[0] == before
    response = client.post(path + "/results")
    assert response.status_code == 202, response.text
    command = response.json()["command_id"]
    status = client.get(path + "/results")
    assert status.status_code == 200 and status.json()["pending"]
    assert status.json()["command"]["command_id"] == command
    assert client.get(path, headers=headers(data, "other")).status_code in {403, 404}
    assert client.post(path + "/actions", json={"action": "retry"}).status_code == 409


def test_connected_worker_forwards_controls_with_callers_token(api_data, monkeypatch):
    from mn_molecular_design_studio import api
    from mn_molecular_design_studio.cluster import config, transport
    data, client = api_data, api_data["client"]
    config.save({"mode": "worker", "coordinator_url": "http://coordinator.test", "node_token": "node-secret"})
    # Authentication itself is covered separately; here inspect outbound control identity.
    data["app"].dependency_overrides[api._current_user] = lambda: data["student"]
    calls = []

    def request(path, payload=None, **kwargs):
        calls.append((path, payload, kwargs))
        return {"forwarded": True}

    monkeypatch.setattr(transport, "request", request)
    try:
        path = "/api/v1/executions/cluster:remote/actions"
        response = client.post(path, json={"action": "hide"}, headers=headers(data, "student"))
        assert response.status_code == 202, response.text
        assert calls == [(path, {"action": "hide", "parameters": {}}, {"token": data["student_token"], "method": "POST"})]
        assert "node-secret" not in str(calls)
        calls.clear()
        assert client.get("/api/v1/workstations", headers=headers(data, "student")).status_code == 200
        assert calls[0][0] == "/api/v1/cluster/nodes" and calls[0][2]["token"] == data["student_token"]
    finally:
        data["app"].dependency_overrides.clear()


@pytest.mark.parametrize("legacy", [False, True])
def test_bound_viewer_keeps_target_and_ligand_separate_without_creating_files(api_data, legacy):
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    from mn_molecular_design_studio import bound_docking
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from mn_molecular_design_studio.auth import user_input_root
    data, client = api_data, api_data["client"]
    database = MolecularDatabase()
    receptor = write_structure(data["root"] / "receptor.pdb", chains=(("A", 4),))
    target = bound_docking.register_receptor(database, data["admin"], receptor, project_id=data["project"]["id"])
    imported = database.import_records(data["admin"], [{"name": "Docked compound", "components": [
        {"type": "small_molecule", "chain": "L", "smiles": "CCO"}]}], project_id=data["project"]["id"])
    molecule = Chem.MolFromSmiles("CCO")
    coordinates = Chem.Conformer(molecule.GetNumAtoms())
    for i in range(molecule.GetNumAtoms()):
        coordinates.SetAtomPosition(i, Point3D(5 + i, 2, 3))
    molecule.AddConformer(coordinates)
    pose = data["root"] / "pose.sdf"
    with Chem.SDWriter(str(pose)) as writer:
        writer.write(molecule)
    identifier = imported["molecule_ids"][0]
    context = {**target, "database_structure_policy": "best_docking_pose"}
    if legacy:
        context.pop("target_structure_id")
    structure = database.attach_structure(imported["group_id"], identifier, {"path": str(pose), "label": "Docked pose"}, context=context)
    files_root = user_input_root(data["admin"]["id"]) / "api_files"
    before = list(files_root.glob("*"))
    response = client.get(f"/api/v1/molecules/{identifier}/viewer", params={"structure_id": structure})
    assert response.status_code == 200, response.text
    view = response.json()
    assert view["coordinates_aligned"] and len(view["layers"]) == 2
    assert [layer["molecule_id"] for layer in view["layers"]] == [target["target_molecule_id"], identifier]
    for layer in view["layers"]:
        assert client.get(layer["url"]).status_code == 200
        assert client.get(layer["url"], headers=headers(data, "other")).status_code == 404
    assert list(files_root.glob("*")) == before
    assert database.list_molecules(data["admin"])["total"] == 2


def test_binary_download_descriptors_retain_encoded_query_parameters():
    from mn_molecular_design_studio.api_client import StudioClient

    def transport(request):
        if request.url.path == "/api/v1/auth/me":
            return httpx.Response(200, json={"id": "student", "role": "user", "development_mode": False})
        return httpx.Response(200, content=b"coordinates", headers={"content-type": "chemical/x-pdb"})

    async def request():
        client = StudioClient("http://studio.test", token="student-token", transport=httpx.MockTransport(transport))
        response = await client.request("GET", "/api/v1/jobs/run/artifact", query={"path": "artifacts/model one.pdb"})
        assert httpx.URL(response["download_url"]).params["path"] == "artifacts/model one.pdb"
        assert "student-token" not in response["download_url"]
    asyncio.run(request())


def test_group_schema_api_retains_owner_write_permission(api_data):
    data, client = api_data, api_data["client"]
    imported = import_compounds(data)
    group = client.get("/api/v1/molecules/groups/" + imported["group_id"]).json()
    schema = group["schema"]
    path = "/api/v1/molecules/groups/" + imported["group_id"] + "/schema"
    response = client.put(path, json=schema)
    assert response.status_code == 200, response.text
    assert client.put(path, json=schema, headers=headers(data, "other")).status_code == 404


def test_pipeline_campaign_tile_submits_through_normal_api_without_dispatching_inference(api_data, tmp_path, monkeypatch):
    from mn_molecular_design_studio import api
    from mn_molecular_design_studio.auth import user_input_root
    from mn_molecular_design_studio.distributed_campaign_config_ui import _default_validation_stages
    from mn_molecular_design_studio.engine.workflow_engine.services import local_automation
    from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, SCHEMA

    data, client = api_data, api_data["client"]
    target_path = user_input_root(data["admin"]["id"]) / "campaign-target.pdb"
    write_structure(target_path, chains=(("A", 4),))

    def pipeline_node(kind, identifier):
        spec = NODE_CATALOG[kind]
        params = {field["name"]: field["default"] for field in spec["fields"]}
        return {"id": identifier, "type": "studio", "position": {"x": 0, "y": 0},
                "data": {"kind": kind, "label": spec["label"], "params": params}}

    target = pipeline_node("target", "target")
    target["data"]["params"].update(target_pdb=str(target_path), target_chains="A")
    rfd4 = pipeline_node("rfd4", "generator")
    rfd4["data"]["params"]["distributed_campaign"] = {
        "enabled": True,
        "accepted_target": 2,
        "max_attempts": 5,
        "acceptance_level": "validated",
        "batch_size": 1,
        "max_concurrent_batches": 2,
        "max_concurrent_validations": 3,
        "workstation_selection": "eligible",
        "gpu_selection": "auto",
        "validation_stages": _default_validation_stages(),
    }
    results = pipeline_node("results", "results")
    graph = {
        "schema_version": SCHEMA, "id": "b" * 32, "name": "API campaign fixture",
        "nodes": [target, rfd4, results],
        "edges": [
            {"id": "target-generator", "source": "target", "sourceHandle": "out", "target": "generator", "targetHandle": "in"},
            {"id": "generator-results", "source": "generator", "sourceHandle": "out", "target": "results", "targetHandle": "in"},
        ],
        "viewport": {"x": 0, "y": 0, "zoom": 1},
    }

    target_run = tmp_path / "enqueued-campaign"
    target_run.mkdir()
    captured = {}
    original_call = api._call

    def call(function, *args, **kwargs):
        if getattr(function, "__name__", "") == "enqueue_graph_pipeline":
            captured["graph"] = args[0]
            captured["gpu_device"] = kwargs.get("gpu_device")
            return target_run
        return original_call(function, *args, **kwargs)

    monkeypatch.setattr(api, "_call", call)
    monkeypatch.setattr(api, "mark_studio_job", lambda result, **kwargs: result)
    monkeypatch.setattr(local_automation, "job_reference", lambda run_dir: {"run_id": "fixture-campaign", "run_dir": str(run_dir)})
    project = {"project_id": data["project"]["id"]}
    draft = client.post("/api/v1/pipelines/save", json={**project, "graph": dict(graph, name="Newer draft")})
    assert draft.status_code == 200, draft.text
    response = client.post("/api/v1/pipelines/run", json={**project, "graph": graph})

    assert response.status_code == 202, response.text
    [current] = client.get("/api/v1/pipelines", params=project).json()
    assert current["revision"] == draft.json()["revision"]
    revision = response.json()["revision"]
    snapshot = client.get(f"/api/v1/pipelines/{graph['id']}/versions/{revision}", params=project)
    assert snapshot.status_code == 200, snapshot.text
    assert snapshot.json()["graph"]["name"] == captured["graph"]["name"] == graph["name"]
    submitted = next(node for node in captured["graph"]["nodes"] if node["data"]["kind"] == "rfd4")
    config = submitted["data"]["params"]["distributed_campaign"]
    assert config["accepted_target"] == 2
    assert config["max_attempts"] == 5
    assert config["workstation_selection"] == "eligible"
    assert config["max_concurrent_batches"] == 2
    assert config["max_concurrent_validations"] == 3
    assert captured["gpu_device"] == "auto"


def test_shared_generator_objective_validates_and_runs_through_normal_pipeline_api(api_data, tmp_path, monkeypatch):
    from mn_molecular_design_studio import api
    from mn_molecular_design_studio.auth import user_input_root
    from mn_molecular_design_studio.distributed_campaign_config_ui import _default_validation_stages
    from mn_molecular_design_studio.engine.workflow_engine.services import local_automation
    from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, SCHEMA

    data, client = api_data, api_data["client"]
    target_path = user_input_root(data["admin"]["id"]) / "shared-campaign-target.pdb"
    write_structure(target_path, chains=(("A", 4),))

    def pipeline_node(kind, identifier):
        spec = NODE_CATALOG[kind]
        params = {field["name"]: field["default"] for field in spec["fields"]}
        return {"id": identifier, "type": "studio", "position": {"x": 0, "y": 0},
                "data": {"kind": kind, "label": spec["label"], "params": params}}

    target = pipeline_node("target", "target")
    target["data"]["params"].update(target_pdb=str(target_path), target_chains="A")
    bindcraft, rfd4, results = (pipeline_node(kind, identifier) for kind, identifier in (
        ("bindcraft2", "bindcraft"), ("rfd4", "rfd4"), ("results", "results"),
    ))
    graph = {
        "schema_version": SCHEMA, "id": "f" * 32, "name": "Shared PD-L1 objective",
        "workflow_mode": "native_comparative",
        "nodes": [target, bindcraft, rfd4, results],
        "edges": [
            {"id": "target-bindcraft", "source": "target", "sourceHandle": "out", "target": "bindcraft", "targetHandle": "in"},
            {"id": "target-rfd4", "source": "target", "sourceHandle": "out", "target": "rfd4", "targetHandle": "in"},
            {"id": "bindcraft-results", "source": "bindcraft", "sourceHandle": "out", "target": "results", "targetHandle": "in"},
            {"id": "rfd4-results", "source": "rfd4", "sourceHandle": "out", "target": "results", "targetHandle": "in"},
        ],
        "shared_campaign": {
            "enabled": True, "generator_nodes": ["bindcraft", "rfd4"],
            "accepted_target": 1, "max_attempts": 4,
            "max_concurrent_jobs": 2, "max_concurrent_generation_jobs": 2,
            "max_concurrent_validations": 1,
            "validation_stages": _default_validation_stages(),
        },
        "viewport": {"x": 0, "y": 0, "zoom": 1},
    }
    validate_response = client.post("/api/v1/pipelines/validate", json={
        "project_id": data["project"]["id"], "graph": graph,
    })
    assert validate_response.status_code == 200, validate_response.text
    assert validate_response.json()["valid"] is True

    target_run = tmp_path / "enqueued-shared-pipeline"
    target_run.mkdir()
    captured = {}
    original_call = api._call

    def call(function, *args, **kwargs):
        if getattr(function, "__name__", "") == "enqueue_graph_pipeline":
            captured["graph"] = args[0]
            return target_run
        return original_call(function, *args, **kwargs)

    monkeypatch.setattr(api, "_call", call)
    monkeypatch.setattr(api, "mark_studio_job", lambda result, **kwargs: result)
    monkeypatch.setattr(local_automation, "job_reference", lambda run_dir: {"run_id": "shared-run", "run_dir": str(run_dir)})
    run_response = client.post("/api/v1/pipelines/run", json={
        "project_id": data["project"]["id"], "graph": graph,
    })
    assert run_response.status_code == 202, run_response.text
    assert captured["graph"]["shared_campaign"]["accepted_target"] == 1
    assert captured["graph"]["shared_campaign"]["generator_nodes"] == ["bindcraft", "rfd4"]
    assert captured["graph"]["shared_campaign"]["workstation_selection"] == "auto"


def test_time_campaign_validates_on_workflow_and_pipeline_api_without_filter(api_data):
    from mn_molecular_design_studio.auth import user_input_root
    from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, SCHEMA
    data, client = api_data, api_data['client']
    target_path = user_input_root(data['admin']['id']) / 'timer-target.pdb'
    write_structure(target_path, chains=(("A", 4),))
    campaign = {'enabled': True, 'objective_type': 'time', 'max_attempts': 200,
                'max_runtime_seconds': 1800, 'deadline_at': '2026-10-31T08:00:00+01:00'}
    request = {'schema_version': 1, 'workflow': 'design.rfd4_proteina',
               'project_id': data['project']['id'], 'parameters': {
                   'target_structure': str(target_path), 'target_chains': ['A'],
                   'distributed_campaign': campaign}}
    response = client.post('/api/v1/workflows/validate', json=request)
    assert response.status_code == 200, response.text
    bad = json.loads(json.dumps(request))
    bad['parameters']['distributed_campaign'].pop('deadline_at')
    bad['parameters']['distributed_campaign'].pop('max_runtime_seconds')
    rejected = client.post('/api/v1/workflows/validate', json=bad)
    assert rejected.status_code in {400, 422}, rejected.text
    assert 'time objective requires' in rejected.text
    schema = client.get('/api/v1/workflows/design.rfd4_proteina/schema').json()
    # Public workflow schema documents the nested campaign stopping contract.
    assert schema['parameters_json_schema']['properties']['distributed_campaign']['properties']['objective_type']['enum'] == ['generated', 'accepted', 'time']
    def make(kind, ident):
        spec = NODE_CATALOG[kind]
        return {'id': ident, 'type': 'studio', 'position': {'x': 0, 'y': 0},
                'data': {'kind': kind, 'label': spec['label'],
                         'params': {field['name']: field['default'] for field in spec['fields']}}}
    target, generator, results = make('target', 'target'), make('rfd4', 'generator'), make('results', 'results')
    target['data']['params'].update(target_pdb=str(target_path), target_chains='A')
    graph = {'schema_version': SCHEMA, 'id': 'a' * 32, 'nodes': [target, generator, results],
             'edges': [{'id': 't-g', 'source': 'target', 'target': 'generator'},
                       {'id': 'g-r', 'source': 'generator', 'target': 'results'}],
             'shared_campaign': {**campaign, 'generator_nodes': ['generator']}}
    validated = client.post('/api/v1/pipelines/validate', json={'project_id': data['project']['id'], 'graph': graph})
    assert validated.status_code == 200, validated.text
    assert validated.json()['valid'] is True


def test_rfd4_native_refold_acceptance_campaign_validates_through_workflow_api(api_data):
    from mn_molecular_design_studio.auth import user_input_root
    from mn_molecular_design_studio.validation_acceptance import METRICS

    data, client = api_data, api_data["client"]
    target_path = user_input_root(data["admin"]["id"]) / "rfd4-native-acceptance-target.pdb"
    write_structure(target_path, chains=(("A", 12),))
    policy = {
        "binder_format": "miniprotein", "target_type": "fasta_idr",
        "mandatory_filters": [
            {"field": METRICS["rfd4_native_ptm"]["field"], "operator": ">=", "value": .55},
            {"field": METRICS["rfd4_native_iptm"]["field"], "operator": ">=", "value": .70},
            {"field": METRICS["rfd4_generator_interface_pae_norm31"]["field"], "operator": "<=", "value": .35},
        ],
    }
    request = {
        "schema_version": 1, "workflow": "design.rfd4_proteina",
        "project_id": data["project"]["id"],
        "parameters": {
            "target_structure": str(target_path), "target_chains": ["A"],
            "options": {"refold": True},
            "distributed_campaign": {
                "enabled": True, "generator_id": "rfd4_proteina",
                "acceptance_level": "validated", "accepted_target": 1,
                "max_attempts": 2, "batch_size": 1,
                "validation_stages": [{
                    "workflow": "analysis.validation_acceptance",
                    "acceptance_policy": policy,
                }],
            },
        },
    }
    response = client.post("/api/v1/workflows/validate", json=request)
    assert response.status_code == 200, response.text
    assert response.json()["valid"] is True
    normalized_campaign = response.json()["parameters"]["distributed_campaign"]
    assert normalized_campaign["remote_artifact_policy"] == "defer_accepted"
    assert normalized_campaign["unique_accepted"] is False


def test_campaign_stop_pipeline_validates_and_saves_through_studio_api(api_data):
    from mn_molecular_design_studio.auth import user_input_root
    from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, SCHEMA

    data, client = api_data, api_data["client"]
    target_path = user_input_root(data["admin"]["id"]) / "campaign-stop-target.pdb"
    write_structure(target_path, chains=(("A", 12),))

    def make(kind, identifier):
        spec = NODE_CATALOG[kind]
        return {"id": identifier, "type": "studio", "position": {"x": 0, "y": 0},
                "data": {"kind": kind, "label": spec["label"],
                         "params": {field["name"]: field["default"] for field in spec["fields"]}}}

    target = make("target", "target")
    target["data"]["params"].update(target_pdb=str(target_path), target_chains="A")
    generator = make("rfd4", "generator")
    generator["data"]["params"].update(options_json='{"refold":true}', num_designs=1000)
    acceptance = make("shared_filter", "acceptance")
    acceptance["data"]["params"].update(target_type="fasta_idr", rules=[
        {"field": "common.confidence.generator.complex.iptm", "operator": ">=", "value": .7},
    ])
    collection = make("candidate_merge", "collection")
    stop = make("campaign_stop", "stop")
    stop["data"]["params"].update(passing_design_target=10, max_design_attempts=100,
                                   designs_per_job=10, max_concurrent_generation_jobs=4,
                                   max_concurrent_validations=2)
    results = make("results", "results")
    definition = {
        "schema_version": SCHEMA, "id": "c" * 32, "name": "API Campaign Stop validation",
        "workflow_mode": "native_complete", "nodes": [target, generator, collection, acceptance, stop, results],
        "edges": [
            {"id": "target-generator", "source": "target", "target": "generator"},
            {"id": "generator-collection", "source": "generator", "target": "collection"},
            {"id": "collection-acceptance", "source": "collection", "target": "acceptance"},
            {"id": "acceptance-stop", "source": "acceptance", "target": "stop"},
            {"id": "stop-results", "source": "stop", "target": "results"},
        ],
        "viewport": {"x": 0, "y": 0, "zoom": 1},
    }
    payload = {"project_id": data["project"]["id"], "graph": definition}
    validated = client.post("/api/v1/pipelines/validate", json=payload)
    assert validated.status_code == 200, validated.text
    assert validated.json()["valid"] is True
    assert validated.json()["order"] == ["target", "generator", "collection", "acceptance", "stop", "results"]

    saved = client.post("/api/v1/pipelines/save", json=payload)
    assert saved.status_code == 200, saved.text
    listing = client.get("/api/v1/pipelines", params={"project_id": data["project"]["id"]})
    assert listing.status_code == 200, listing.text
    stored = next(item["graph"] for item in listing.json() if item["graph"]["id"] == definition["id"])
    assert [item["data"]["kind"] for item in stored["nodes"]] == ["target", "rfd4", "candidate_merge", "shared_filter", "campaign_stop", "results"]


def test_validation_acceptance_saved_evidence_is_public_and_api_validated(api_data):
    data, client = api_data, api_data["client"]
    source = candidate_run(data, tool="rfd4_proteina")
    request = {
        "schema_version": 1,
        "workflow": "analysis.validation_acceptance",
        "project_id": data["project"]["id"],
        "source_job": f"design/{source.name}",
        "parameters": {
            "candidate_ids": ["generated-1"],
            "acceptance_policy": {
                "binder_format": "miniprotein", "target_type": "fasta_idr",
                "mandatory_filters": [
                    {"field": "common.confidence.generator.complex.ptm", "operator": ">=", "value": 0.55},
                    {"field": "common.confidence.generator.complex.iptm", "operator": ">=", "value": 0.7},
                ],
            },
        },
    }
    schema = client.get("/api/v1/workflows/analysis.validation_acceptance/schema")
    assert schema.status_code == 200, schema.text
    assert "source_job" in schema.json()["request_fields"]
    validated = client.post("/api/v1/workflows/validate", json=request)
    assert validated.status_code == 200, validated.text
    assert validated.json()["valid"] is True
    bad = json.loads(json.dumps(request))
    bad["parameters"]["candidate_limit"] = 0
    rejected = client.post("/api/v1/workflows/validate", json=bad)
    assert rejected.status_code in {400, 422}, rejected.text
    assert "candidate_limit" in rejected.text


@pytest.mark.parametrize(("ppi_pass", "all_metrics_present", "expected_native_status"), [
    (1.0, 1.0, "passed"),
    (0.0, 1.0, "failed"),
    (0.0, 0.0, "unavailable · native PPI metrics incomplete"),
])
def test_validation_acceptance_api_runs_saved_rfd4_evidence_without_prediction(
    api_data, monkeypatch, ppi_pass, all_metrics_present, expected_native_status,
):
    data, client = api_data, api_data["client"]
    source = candidate_run(data, tool="rfd4_proteina")
    candidates = source / "artifacts/normalized_candidates/candidates.jsonl"
    row = json.loads(candidates.read_text())
    row["metrics"] = {
        "oracle_ppi.overall_ptm": 73.0,
        "oracle_ppi.overall_iptm": 78.0,
        "oracle_ppi.overall_plddt": 81.65,
        "oracle_ppi.ipae_coi": 17.48,
        "ppi.pass": ppi_pass,
        "ppi.all_metrics_present": all_metrics_present,
    }
    candidates.write_text(json.dumps(row) + "\n")
    from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation

    def execute_analysis_inline(function, **kwargs):
        assert kwargs.get("tool") == "validation_acceptance"
        return function(**kwargs["kwargs"])

    monkeypatch.setattr(workflow_automation, "enqueue_workflow_call", execute_analysis_inline)
    response = client.post("/api/v1/workflows", json={
        "schema_version": 1,
        "workflow": "analysis.validation_acceptance",
        "project_id": data["project"]["id"],
        "source_job": f"design/{source.name}",
        "database_collection_policy": "manual",
        "parameters": {
            "candidate_ids": ["generated-1"],
            "acceptance_policy": {
                "binder_format": "miniprotein", "target_type": "fasta_idr",
                "mandatory_filters": [
                    {"field": "common.confidence.generator.complex.ptm", "operator": ">=", "value": 0.55},
                    {"field": "common.confidence.generator.complex.iptm", "operator": ">=", "value": 0.70},
                ],
                "informational_scores": ["common.confidence.generator.complex.plddt",
                                         "common.confidence.generator.interface.ipae_coi"],
            },
        },
    })
    assert response.status_code == 202, response.text
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json
    from mn_molecular_design_studio.engine.workflow_engine.services.local_automation import resolve_job
    job = response.json()["job"]
    assert job["tool"] == "validation_acceptance"
    result = read_json(Path(resolve_job(f"{job['task_group']}/{job['run_id']}")["run_dir"]) / "result.json")
    summary = result["metrics"]["validation_acceptance"]
    assert summary["prediction_performed"] is False
    assert summary["accepted"] == 1 and summary["rejected"] == 0
    filtered = (Path(resolve_job(f"{job['task_group']}/{job['run_id']}")["run_dir"])
                / "artifacts/normalized_candidates/candidates.jsonl").read_text()
    output_candidate = json.loads(filtered)
    assert output_candidate["candidate_id"] == "generated-1"
    assert output_candidate["raw_metadata"]["validation_acceptance"]["native_filter_status"] == expected_native_status


def test_validation_acceptance_api_filters_saved_prediction_pae_from_cofold_run(api_data, monkeypatch):
    data, client = api_data, api_data["client"]
    from mn_molecular_design_studio.runtime import runs_root
    from mn_molecular_design_studio.workspace import STUDIO_SOURCE_ID

    source = Path(runs_root()) / "refolding-validation" / "saved-boltz-pae"
    source.mkdir(parents=True)
    # Give DSSP a non-degenerate backbone; the generic fixture above is
    # intentionally collinear and triggers divide-by-zero warnings there.
    structure_path = source / "complex.pdb"
    structure_path.parent.mkdir(parents=True, exist_ok=True)
    records, serial = [], 0
    for chain, offset in (("A", 0.0), ("B", 20.0)):
        for residue in range(1, 5):
            x = (residue - 1) * 3.8 + offset
            atoms = (
                ("N", x, 0.0, 0.0, "N"),
                ("CA", x + 1.45, 0.25, 0.1, "C"),
                ("C", x + 2.1, 1.45, -0.15, "C"),
                ("O", x + 1.8, 2.4, -0.7, "O"),
            )
            for atom, ax, ay, az, element in atoms:
                serial += 1
                records.append(
                    f"ATOM  {serial:5d} {atom:^4s} GLY {chain}{residue:4d}    "
                    f"{ax:8.3f}{ay:8.3f}{az:8.3f}{1.:6.2f}{20.:6.2f}          {element:>2s}"
                )
        records.append("TER")
    structure_path.write_text("\n".join(records) + "\nEND\n")
    pae = np.zeros((8, 8), dtype=float)
    pae[:4, 4:] = 3.0
    pae[4:, :4] = 5.0
    (source / "prediction-pae.json").write_text(json.dumps({"predicted_aligned_error": pae.tolist()}))
    for name, payload in {
        "metadata.json": {"run_id": source.name, "task_group": "refolding-validation",
                          "tool": "optimized_prediction_boltz2", "status": "completed",
                          "job_type": "optimized_prediction", "created_at": "2026-10-30T00:00:00Z"},
        "input.json": {"params": {"engine": "boltz2"}},
        "result.json": {"success": True},
        "molecular_design_studio.json": {"application": STUDIO_SOURCE_ID,
                                         "project_id": data["project"]["id"],
                                         "studio_owner_id": data["admin"]["id"]},
    }.items():
        (source / name).write_text(json.dumps(payload))
    candidate = {
        "candidate_id": "boltz-saved-complex", "source_tool": "optimized_prediction_boltz2",
        "stage": "complex_refolding", "complex_pdb": "complex.pdb",
        "binder_sequence": "GGGG", "binder_chains": ["A"], "target_chains": ["B"],
        "metrics": {"iptm": 0.76}, "raw_metadata": {"pae_path": "prediction-pae.json"},
    }
    candidate_dir = source / "artifacts/normalized_candidates"
    candidate_dir.mkdir(parents=True)
    (candidate_dir / "candidates.jsonl").write_text(json.dumps(candidate) + "\n")
    from mn_molecular_design_studio.job_catalog import reconcile
    reconcile()

    from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation

    def execute_analysis_inline(function, **kwargs):
        assert kwargs.get("tool") == "validation_acceptance"
        return function(**kwargs["kwargs"])

    monkeypatch.setattr(workflow_automation, "enqueue_workflow_call", execute_analysis_inline)
    from mn_molecular_design_studio.validation_acceptance import METRICS
    pae_field = METRICS["predicted_pae_bidirectional_norm31"]["field"]
    response = client.post("/api/v1/workflows", json={
        "schema_version": 1,
        "workflow": "analysis.validation_acceptance",
        "project_id": data["project"]["id"],
        "source_job": f"refolding-validation/{source.name}",
        "database_collection_policy": "manual",
        "parameters": {
            "candidate_ids": ["boltz-saved-complex"],
            "acceptance_policy": {
                "binder_format": "miniprotein", "target_type": "structured",
                "mandatory_filters": [{"field": pae_field, "operator": "<=", "value": 0.14}],
            },
        },
    })
    assert response.status_code == 202, response.text
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json
    from mn_molecular_design_studio.engine.workflow_engine.services.local_automation import resolve_job
    job = response.json()["job"]
    result = read_json(Path(resolve_job(f"{job['task_group']}/{job['run_id']}")["run_dir"]) / "result.json")
    assert result["metrics"]["validation_acceptance"]["prediction_performed"] is False
    assert result["metrics"]["validation_acceptance"]["accepted"] == 1
    output_candidate = json.loads((Path(resolve_job(f"{job['task_group']}/{job['run_id']}")["run_dir"])
                                  / "artifacts/normalized_candidates/candidates.jsonl").read_text())
    assert output_candidate["raw_metadata"]["validation_acceptance"]["status"] == "accepted"
    measured = output_candidate["raw_metadata"]["validation_acceptance"]["measurements"][pae_field]
    assert measured["value"] == pytest.approx(4.0 / 31.0, abs=1e-6)
    assert output_candidate["raw_metadata"]["prediction_pae_measurement"]["engine"] == "boltz2"


def test_validation_acceptance_can_filter_ipSAE_analysis_results(api_data, monkeypatch):
    data, client = api_data, api_data["client"]
    from mn_molecular_design_studio.runtime import runs_root
    from mn_molecular_design_studio.workspace import STUDIO_SOURCE_ID

    source = Path(runs_root()) / "analysis" / "saved-ipsae-for-acceptance"
    source.mkdir(parents=True)
    write_structure(source / "complex.pdb", chains=(("A", 4), ("B", 4)))
    for name, payload in {
        "metadata.json": {"run_id": source.name, "task_group": "analysis", "tool": "ipsae",
                          "status": "completed", "job_type": "analysis", "created_at": "2026-10-30T00:00:00Z"},
        "input.json": {"params": {"pae_cutoff": 10.0, "dist_cutoff": 10.0, "ipdae_contact_cutoff": 8.0}},
        "result.json": {"success": True},
        "molecular_design_studio.json": {"application": STUDIO_SOURCE_ID,
                                         "project_id": data["project"]["id"],
                                         "studio_owner_id": data["admin"]["id"]},
    }.items():
        (source / name).write_text(json.dumps(payload))
    original = {
        "candidate_id": "rfd4-design-1", "source_tool": "rfd4_proteina",
        "stage": "generation.backbone_sequence", "binder_sequence": "GGGG",
        "binder_chains": ["A"], "target_chains": ["B"],
        "raw_metadata": {"native_design_id": "rfd4-design-1"},
    }
    candidate = {
        "candidate_id": "rfd4-design-1_ipsae_001", "source_tool": "ipsae", "tool": "ipsae",
        "stage": "analysis", "complex_pdb": "complex.pdb", "binder_sequence": "GGGG",
        "binder_chains": ["A"], "target_chains": ["B"], "parents": ["rfd4-design-1"],
        "metrics": {"ipsae_min": 0.82, "ipsae_max": 0.91, "ipsae_avg": 0.86,
                    "bindcraft2_ipdae_recomputed": 0.74,
                    "ipae_binder_to_target": 7.5, "ipae_target_to_binder": 8.5,
                    "ipae_bidirectional": 8.0},
        "raw_metadata": {"result_kind": "app_reanalysis", "source_candidate": original,
                         "measurement_provenance": {"tool": "ipsae", "source_candidate_id": "rfd4-design-1"}},
    }
    candidate_dir = source / "artifacts/normalized_candidates"
    candidate_dir.mkdir(parents=True)
    (candidate_dir / "candidates.jsonl").write_text(json.dumps(candidate) + "\n")
    from mn_molecular_design_studio.job_catalog import reconcile
    reconcile()

    from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation

    def execute_analysis_inline(function, **kwargs):
        assert kwargs.get("tool") == "validation_acceptance"
        return function(**kwargs["kwargs"])

    monkeypatch.setattr(workflow_automation, "enqueue_workflow_call", execute_analysis_inline)
    from mn_molecular_design_studio.output_vocabulary import PREFIX
    ipsae_field = PREFIX + "interface.ipsae.minimum"
    ipdae_field = PREFIX + "interface.analysis.bindcraft2_definition.ipdae"
    response = client.post("/api/v1/workflows", json={
        "schema_version": 1,
        "workflow": "analysis.validation_acceptance",
        "project_id": data["project"]["id"],
        "source_job": f"analysis/{source.name}",
        "database_collection_policy": "manual",
        "parameters": {
            "candidate_ids": [candidate["candidate_id"]],
            "acceptance_policy": {
                "binder_format": "miniprotein", "target_type": "structured",
                "mandatory_filters": [
                    {"field": ipsae_field, "operator": ">=", "value": 0.7},
                    {"field": ipdae_field, "operator": ">=", "value": 0.7},
                ],
            },
        },
    })
    assert response.status_code == 202, response.text
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json
    from mn_molecular_design_studio.engine.workflow_engine.services.local_automation import resolve_job
    job = response.json()["job"]
    run_dir = Path(resolve_job(f"{job['task_group']}/{job['run_id']}")["run_dir"])
    result = read_json(run_dir / "result.json")
    summary = result["metrics"]["validation_acceptance"]
    assert summary["prediction_performed"] is False
    assert summary["accepted"] == 1 and summary["rejected"] == 0
    output_candidate = json.loads((run_dir / "artifacts/normalized_candidates/candidates.jsonl").read_text())
    assert output_candidate["candidate_id"] == candidate["candidate_id"]
    assert output_candidate["parents"] == ["rfd4-design-1"]
    measured = output_candidate["raw_metadata"]["validation_acceptance"]["measurements"][ipsae_field]
    assert measured["value"] == pytest.approx(0.82)
    assert output_candidate["raw_metadata"]["validation_acceptance"]["measurements"][ipdae_field]["value"] == pytest.approx(0.74)


def test_ipsae_analysis_api_emits_directional_contact_pae_and_bc2_definition_ipdae(api_data, monkeypatch):
    from types import SimpleNamespace

    data, client = api_data, api_data["client"]
    from mn_molecular_design_studio.runtime import runs_root
    from mn_molecular_design_studio.workspace import STUDIO_SOURCE_ID

    source = Path(runs_root()) / "refolding-validation" / "saved-complex-for-ipsae-measurements"
    source.mkdir(parents=True)
    write_structure(source / "designed_binder.pdb", chains=(("B", 4),))
    write_structure(source / "design_complex.pdb", chains=(("A", 4), ("B", 4)))
    atom_rows, serial = [], 0
    for chain, chain_offset in (("A", 0.0), ("B", 4.0)):
        for residue in range(1, 5):
            x = (residue - 1) * 3.0
            for atom, dx, dy, dz, element in (
                ("N", 0.0, 0.0, 0.0, "N"), ("CA", 1.0, 0.0, 0.0, "C"),
                ("C", 1.0, 1.0, 0.0, "C"), ("O", 1.0, 1.0, 1.0, "O"),
            ):
                serial += 1
                atom_rows.append(
                    f"ATOM  {serial:5d} {atom:^4s} GLY {chain}{residue:4d}    "
                    f"{x + dx:8.3f}{chain_offset + dy:8.3f}{dz:8.3f}{1.:6.2f}{85.:6.2f}          {element:>2s}"
                )
    (source / "complex.pdb").write_text("\n".join(atom_rows) + "\nEND\n")
    (source / "pae.json").write_text(json.dumps({"predicted_aligned_error": np.full((8, 8), 12.0).tolist()}))
    original = {
        "candidate_id": "r3-binder-1", "source_tool": "rfd4_proteina",
        "stage": "generation.backbone_sequence", "binder_sequence": "GGGG",
        "binder_chains": ["B"], "target_chains": ["A"], "binder_pdb": "designed_binder.pdb",
        "complex_pdb": "design_complex.pdb", "hotspots": "A1",
    }
    candidate = {
        "candidate_id": "r3-binder-1", "source_tool": "optimized_prediction_boltz2",
        "stage": "complex_refolding", "complex_pdb": "complex.pdb", "binder_sequence": "GGGG",
        "binder_chains": ["B"], "target_chains": ["A"], "metrics": {"iptm": 0.73},
        "raw_metadata": {"pae_path": "pae.json", "source_candidate": original},
    }
    candidate_path = source / "artifacts/normalized_candidates/candidates.jsonl"
    candidate_path.parent.mkdir(parents=True)
    candidate_path.write_text(json.dumps(candidate) + "\n")
    for name, payload in {
        "metadata.json": {"run_id": source.name, "task_group": "refolding-validation", "tool": "boltz2",
                          "status": "completed", "job_type": "complex_refolding", "created_at": "2026-10-30T00:00:00Z"},
        "input.json": {"params": {}}, "result.json": {"success": True},
        "molecular_design_studio.json": {"application": STUDIO_SOURCE_ID,
                                         "project_id": data["project"]["id"],
                                         "studio_owner_id": data["admin"]["id"]},
    }.items():
        (source / name).write_text(json.dumps(payload))
    from mn_molecular_design_studio.job_catalog import reconcile
    reconcile()

    from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation

    def execute_analysis_inline(function, **kwargs):
        assert kwargs.get("tool") == "ipsae"
        return function(**kwargs["kwargs"])

    monkeypatch.setattr(workflow_automation, "enqueue_workflow_call", execute_analysis_inline)
    from mn_molecular_design_studio.engine.workflow_engine.workflows import analysis

    def fake_container(command, stdout=None, stderr=None, check=False, **kwargs):
        if "-v" not in command:
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        run_dir = Path(command[command.index("-v") + 1].split(":", 1)[0])
        manifest_path = run_dir / "artifacts/analysis/ipsae/batch_manifest.json"
        manifest = json.loads(manifest_path.read_text())
        step = manifest["jobs"][0]
        row_command = step["command"]
        assert row_command[row_command.index("--ipdae-contact-cutoff") + 1] == "8.0"
        assert row_command[row_command.index("--measurement-target-chains") + 1] == "A"
        assert row_command[row_command.index("--structure-contact-cutoff") + 1] == "4.0"
        assert row_command[row_command.index("--hotspot-contact-cutoff") + 1] == "5.0"
        assert row_command[row_command.index("--hotspots") + 1] == "A1"
        assert "--design-structure" in row_command
        assert row_command[row_command.index("--design-reference-binder-chains") + 1] == "B"
        assert "--design-complex" in row_command
        assert row_command[row_command.index("--design-complex-binder-chains") + 1] == "B"
        assert row_command[row_command.index("--design-target-chains") + 1] == "A"
        row_path = Path(row_command[row_command.index("--output") + 1].replace("/work/", str(run_dir) + "/", 1))
        headers_list = ["ID", "ipsae", "ipsae_d0chn", "ipsae_d0dom", "iptm_af", "iptm_d0chn",
                        "binder_chain", "target_chain", "type", "engine", "pae_format", "error",
                        "ipae_binder_to_target", "ipae_target_to_binder", "ipae_bidirectional",
                        "ipae_binder_to_target_norm31", "ipae_target_to_binder_norm31", "ipae_bidirectional_norm31",
                        "ipae_contact_pair_count", "ipae_contact_cutoff", "bindcraft2_ipdae_recomputed",
                        "bindcraft2_ipdae_binder_anchor_max", "bindcraft2_ipdae_target_anchor_max",
                        "bindcraft2_ipdae_contact_pair_count", "bindcraft2_ipdae_contact_cutoff", "pae_measurement_error",
                        "structure_interface_atom_contact_pair_count", "structure_interface_residue_contact_pair_count",
                        "structure_binder_interface_residue_count", "structure_target_interface_residue_count",
                        "structure_ca_clash_pair_count_2_5a", "structure_binder_ca_bfactor_mean",
                        "structure_target_ca_bfactor_mean", "structure_complex_ca_bfactor_mean", "structure_contact_cutoff",
                        "structure_hotspot_count", "structure_hotspot_found_count", "structure_hotspot_contacted_count",
                        "structure_hotspot_contact_fraction_found", "structure_hotspot_contact_fraction_requested",
                        "structure_hotspot_min_distance", "structure_hotspot_mean_min_distance", "structure_hotspot_contact_cutoff",
                        "structure_hotspots_contacted", "structure_hotspots_missing", "structure_metrics_status",
                        "structure_metrics_error", "design_vs_cofold_rmsd_status", "design_vs_cofold_rmsd_error",
                        "structure_binder_design_to_cofold_fitted_ca_rmsd", "structure_binder_rmsd_ca_count",
                        "structure_binder_rmsd_alignment_coverage", "target_aligned_pose_rmsd_status",
                        "target_aligned_pose_rmsd_error", "structure_target_aligned_binder_pose_ca_rmsd",
                        "structure_target_alignment_ca_rmsd", "structure_target_alignment_ca_count",
                        "structure_target_aligned_binder_ca_count", "structure_target_aligned_binder_sequence_coverage",
                        "hotspot_analysis_status", "hotspot_analysis_error"]
        headers_list.extend(["interaction_preservation_status", "interaction_preservation_error",
                             "structure_design_interface_residue_contact_pairs", "structure_cofold_interface_residue_contact_pairs",
                             "structure_interface_contact_pairs_preserved", "structure_design_interaction_preservation_fraction",
                             "structure_interface_contact_jaccard", "structure_binder_interface_residue_preservation_fraction",
                             "structure_target_interface_residue_preservation_fraction", "structure_interaction_sequence_mapping_coverage"])
        row_path.parent.mkdir(parents=True, exist_ok=True)
        with row_path.open("w", newline="", encoding="utf-8") as handle:
            csv.DictWriter(handle, fieldnames=headers_list).writerow({
                "ID": step["id"], "ipsae": 0.82, "binder_chain": "B", "target_chain": "A",
                "ipae_binder_to_target": 9.0, "ipae_target_to_binder": 15.0, "ipae_bidirectional": 12.0,
                "ipae_binder_to_target_norm31": 9 / 31, "ipae_target_to_binder_norm31": 15 / 31,
                "ipae_bidirectional_norm31": 12 / 31, "ipae_contact_pair_count": 4, "ipae_contact_cutoff": 10,
                "bindcraft2_ipdae_recomputed": 0.71, "bindcraft2_ipdae_binder_anchor_max": 0.71,
                "bindcraft2_ipdae_target_anchor_max": 0.66, "bindcraft2_ipdae_contact_pair_count": 2,
                "bindcraft2_ipdae_contact_cutoff": 8.0, "structure_interface_atom_contact_pair_count": 16,
                "structure_interface_residue_contact_pair_count": 4, "structure_binder_interface_residue_count": 4,
                "structure_target_interface_residue_count": 4, "structure_binder_ca_bfactor_mean": 85.0,
                "structure_target_ca_bfactor_mean": 85.0, "structure_complex_ca_bfactor_mean": 85.0,
                "structure_contact_cutoff": 4.0, "structure_hotspot_count": 1, "structure_hotspot_found_count": 1,
                "structure_hotspot_contacted_count": 1, "structure_hotspot_contact_fraction_found": 1.0,
                "structure_hotspot_contact_fraction_requested": 1.0, "structure_hotspot_min_distance": 2.0,
                "structure_hotspot_mean_min_distance": 2.0, "structure_hotspot_contact_cutoff": 5.0,
                "structure_hotspots_contacted": "A1", "structure_metrics_status": "measured",
                "hotspot_analysis_status": "measured", "structure_binder_design_to_cofold_fitted_ca_rmsd": 0.5,
                "structure_binder_rmsd_ca_count": 4, "structure_binder_rmsd_alignment_coverage": 1.0,
                "design_vs_cofold_rmsd_status": "measured",
                "interaction_preservation_status": "measured", "structure_design_interface_residue_contact_pairs": 8,
                "structure_cofold_interface_residue_contact_pairs": 7, "structure_interface_contact_pairs_preserved": 6,
                "structure_design_interaction_preservation_fraction": 0.75, "structure_interface_contact_jaccard": 0.6,
                "structure_binder_interface_residue_preservation_fraction": 0.8,
                "structure_target_interface_residue_preservation_fraction": 0.75,
                "structure_interaction_sequence_mapping_coverage": 1.0,
            })
        (run_dir / "artifacts/analysis/ipsae/batch_status.json").write_text(json.dumps({"jobs": [
            {"id": step["id"], "return_code": 0, "log_path": step["log_path"]}]}))
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(analysis.subprocess, "run", fake_container)
    response = client.post("/api/v1/workflows", json={
        "schema_version": 1, "workflow": "analysis.ipsae", "project_id": data["project"]["id"],
        "source_job": f"refolding-validation/{source.name}", "database_collection_policy": "manual",
        "parameters": {"pae_cutoff": 10.0, "dist_cutoff": 10.0, "ipdae_contact_cutoff": 8.0,
                        "structure_contact_cutoff": 4.0, "hotspot_contact_cutoff": 5.0},
    })
    assert response.status_code == 202, response.text
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json
    from mn_molecular_design_studio.engine.workflow_engine.services.local_automation import resolve_job
    job = response.json()["job"]
    run_dir = Path(resolve_job(f"{job['task_group']}/{job['run_id']}")["run_dir"])
    result = read_json(run_dir / "result.json")
    assert result["success"] is True
    output_candidate = json.loads((run_dir / "artifacts/normalized_candidates/candidates.jsonl").read_text())
    assert output_candidate["metrics"]["ipae_binder_to_target"] == 9.0
    assert output_candidate["metrics"]["ipae_target_to_binder"] == 15.0
    assert output_candidate["metrics"]["ipae_bidirectional"] == 12.0
    assert output_candidate["metrics"]["bindcraft2_ipdae_recomputed"] == 0.71
    assert output_candidate["normalized_output"]["metrics"]["confidence.analysis.interface.pae_bidirectional_norm31"] == pytest.approx(12 / 31)
    assert output_candidate["normalized_output"]["metrics"]["interface.analysis.bindcraft2_definition.ipdae"] == 0.71
    assert output_candidate["metrics"]["structure_binder_ca_bfactor_mean"] == 85.0
    assert output_candidate["metrics"]["structure_hotspot_contact_fraction_requested"] == 1.0
    assert output_candidate["metrics"]["structure_binder_design_to_cofold_fitted_ca_rmsd"] == 0.5
    assert output_candidate["normalized_output"]["metrics"]["geometry.analysis.binder.design_to_cofold_fitted_ca_rmsd"] == 0.5
    assert output_candidate["metrics"]["structure_design_interaction_preservation_fraction"] == 0.75
    assert output_candidate["normalized_output"]["metrics"]["interface.analysis.ipsae_structure.design_contact_preservation_fraction"] == 0.75
    assert output_candidate["raw_metadata"]["analysis_parameters"]["ipdae_contact_cutoff"] == 8.0
    assert output_candidate["raw_metadata"]["analysis_parameters"]["structure_contact_cutoff"] == 4.0
    assert output_candidate["raw_metadata"]["analysis_parameters"]["hotspot_contact_cutoff"] == 5.0
    assert output_candidate["raw_metadata"]["measurement_provenance"]["ipsae_structure_analysis"]["design_reference_found"] is True
    assert output_candidate["raw_metadata"]["measurement_provenance"]["ipsae_structure_analysis"]["design_complex_found"] is True
    assert output_candidate["raw_metadata"]["measurement_provenance"]["ipsae_structure_analysis"]["interaction_preservation"].startswith("sequence-mapped")


def test_screen_retention_settings_and_round_results_through_mcp(api_data, monkeypatch):
    pytest.importorskip("mcp")
    from mcp import Client
    from mn_molecular_design_studio.api_client import StudioClient
    from mn_molecular_design_studio.engine.workflow_engine.core import workflow_queue
    from mn_molecular_design_studio.external_libraries import CENTROID_SCHEMA, FEATURE_SCHEMA
    from mn_molecular_design_studio.mcp_server import create_server
    from mn_molecular_design_studio.runtime import reference_root

    data = api_data
    project = data["project"]["id"]
    references = Path(reference_root())
    spec = {"algorithm": "morgan", "bits": 1024, "radius": 2,
            "use_chirality": False, "use_features": False}
    feature, centroid = references / "screen-features.json", references / "screen-centroids.json"
    for path, schema, library in ((feature, FEATURE_SCHEMA, "screen"), (centroid, CENTROID_SCHEMA, "seed")):
        path.write_text(json.dumps({"schema_version": schema, "status": "completed",
                                    "library_id": library, "fingerprint_spec": spec}))
    receptor = write_structure(data["root"] / "mcp-target.pdb")
    studio = StudioClient("http://studio.test", token=data["student_token"],
                          transport=httpx.ASGITransport(app=data["app"]))
    queued = []
    monkeypatch.setattr(workflow_queue, "spawn_worker_for_run", queued.append)
    saved = screening_run(data)
    import pyarrow as pa
    import pyarrow.parquet as pq
    pose = saved / "artifacts/active_learning/retained_poses/winner.pdbqt"
    pose.parent.mkdir()
    pose.write_text("REMARK winning pose fixture\n")
    old_pose = pose.parent / "lane-02-batch-005/legacy.pdbqt"
    old_pose.parent.mkdir()
    old_pose.write_text("REMARK older pose fixture\n")
    score_file = saved / "artifacts/active_learning/docking_scores.parquet"
    saved_scores = pq.read_table(score_file).to_pylist()
    saved_scores[0]["pose_path"] = pose.relative_to(saved).as_posix()
    saved_scores[1]["pose_path"] = str(pose)
    saved_scores[2]["pose_path"] = old_pose.relative_to(saved).as_posix()
    pq.write_table(pa.Table.from_pylist(saved_scores), score_file)
    (saved / "artifacts/active_learning/round_history.json").write_text(json.dumps({
        "retained_pose_limit": 200_000, "prune_completed_rounds": True,
        "rounds": [{"round": 1, "retained_pose_count": 11, "retained_cutoff_score": -19.9,
                    "worker_cleanup_completed": True}],
    }))

    async def journey():
        async with Client(create_server(studio)) as client:
            staged = await client.call_tool("stage_text_input", {"filename": receptor.name, "text": receptor.read_text()})
            assert not staged.is_error, staged.content
            draft = await client.call_tool("create_pipeline_draft", {
                "template": "small_molecule_hit_prioritization", "project_id": project,
                "configuration": {
                    "inputs": {"target_pdb": staged.structured_content["reference"]},
                    "method_settings": {"unidock_active_learning": {
                        "active_library": {"library_id": "screen", "feature_manifest": str(feature)},
                        "active_seed": {"library_id": "seed", "centroid_manifest": str(centroid)},
                        "active_accumulate": {"retained_pose_count": 200_000},
                        "active_docking": {"cleanup_after_round": True},
                    }},
                },
            })
            assert not draft.is_error, draft.content
            graph = draft.structured_content["graph"]
            by_kind = {node["data"]["kind"]: node["data"]["params"] for node in graph["nodes"]}
            assert by_kind["active_accumulate"]["retained_pose_count"] == 200_000
            assert by_kind["active_docking"]["cleanup_after_round"] is True
            request = {"project_id": project, "graph": graph}
            validated = await client.call_tool("validate_pipeline", {"request": request})
            assert not validated.is_error, validated.content
            submitted = await client.call_tool("run_pipeline", {"request": request, "idempotency_key": "retain-screen"})
            assert not submitted.is_error, submitted.content
            retried = await client.call_tool("run_pipeline", {"request": request, "idempotency_key": "retain-screen"})
            assert not retried.is_error, retried.content
            assert retried.structured_content["job"] == submitted.structured_content["job"]
            assert len(queued) == 1
            rounds = await client.call_tool("screening_convergence", {"task_group": "campaign", "run_id": saved.name})
            assert not rounds.is_error, rounds.content
            assert rounds.structured_content["retained_pose_limit"] == 200_000
            assert rounds.structured_content["rounds"][0]["retained_pose_count"] == 11
            page = await client.call_tool("screening_results", {"task_group": "campaign", "run_id": saved.name, "limit": 4})
            assert not page.is_error, page.content
            items = page.structured_content["items"]
            assert len(items) == 4
            assert items[0]["pose_uri"] == items[1]["pose_uri"]
            assert "pose_uri" not in items[3]
            for item, selected in ((items[0], pose), (items[2], old_pose)):
                pose_content = await client.read_resource(item["pose_uri"])
                assert pose_content.contents[0].text == selected.read_text()

    asyncio.run(journey())



def test_archived_pipeline_draft_is_restorable_through_mcp(api_data):
    pytest.importorskip("mcp")
    from mcp import Client
    from mn_molecular_design_studio.api_client import StudioClient
    from mn_molecular_design_studio.mcp_server import create_server

    data = api_data
    project = data["project"]["id"]
    student = StudioClient("http://studio.test", token=data["student_token"],
                           transport=httpx.ASGITransport(app=data["app"]))

    async def journey():
        async with Client(create_server(student)) as client:
            async def tool(name, args, *, failure=False):
                result = await client.call_tool(name, args)
                assert result.is_error == failure, result.content
                return result.structured_content
            draft = await tool("create_pipeline_draft", {"template": "md_analysis", "project_id": project})
            graph = draft["graph"]
            saved = await tool("save_pipeline_draft", {"graph": graph, "project_id": project, "version": True})
            identity = {"project_id": project, "pipeline_id": graph["id"], "expected_revision": saved["revision"]}
            await tool("archive_pipeline_draft", {**identity, "expected_revision": "a" * 64}, failure=True)
            archived = await tool("archive_pipeline_draft", identity)
            assert archived["archived_at"] and archived["revision"] == saved["revision"]
            assert (await tool("list_saved_pipelines", {"project_id": project}))["items"] == []
            inclusive = await tool("list_saved_pipelines", {"project_id": project, "include_archived": True})
            assert inclusive["items"][0]["graph"] == graph
            await tool("save_pipeline_draft", {"project_id": project, "graph": graph,
                                                "expected_revision": saved["revision"]}, failure=True)
            blocked_run = data["client"].post("/api/v1/pipelines/run",
                json={"project_id": project, "graph": graph}, headers=headers(data, "student"))
            assert blocked_run.status_code == 409, blocked_run.text
            versions = await tool("list_saved_pipelines", {"project_id": project, "pipeline_id": graph["id"]})
            assert versions["items"] == [saved]
            other = data["client"].post(f"/api/v1/pipelines/{graph['id']}/archive",
                json={"project_id": project, "archived": False, "expected_revision": saved["revision"]},
                headers=headers(data, "other"))
            assert other.status_code == 404
            another_owner = data["client"].post(f"/api/v1/pipelines/{graph['id']}/archive",
                json={"project_id": project, "expected_revision": saved["revision"], "archived": False})
            assert another_owner.status_code == 404
            restored = await tool("archive_pipeline_draft", {**identity, "archived": False})
            assert restored == saved
            assert (await tool("list_saved_pipelines", {"project_id": project}))["items"][0]["graph"] == graph

    asyncio.run(journey())


def test_pipeline_readiness_uses_node_local_residues_for_connected_designs(api_data):
    import shutil

    from mn_molecular_design_studio.auth import user_input_root
    from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program, connect_blocks
    from mn_molecular_design_studio.rfdiffusion3_input import ASSETS

    target = user_input_root(api_data["admin"]["id"]) / "crambin.pdb"
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(ASSETS.parent / "inverse_folding" / "1CRN.pdb", target)
    graph, source = add_block(blank_program(), "target")
    graph["nodes"][0]["data"]["params"].update(target_pdb=str(target), target_chains="A")
    graph, genie = add_block(graph, "genie3", source=source)
    graph, redesign = add_block(graph, "tile_design_boltzgen_tasks", source=source, target_port="target")
    graph, results = add_block(graph, "results")
    graph = connect_blocks(graph, genie, "out", results, "in")
    graph = connect_blocks(graph, redesign, "out", results, "in")
    by_id = {node["id"]: node["data"] for node in graph["nodes"]}
    by_id[genie]["interface_overrides"] = {"hotspots": "A10", "target_chains": "A"}
    by_id[redesign]["params"]["workflow_parameters"] = {"task": "redesign"}
    by_id[redesign]["interface_overrides"] = {"hotspots": "A12", "target_chains": "A"}

    response = api_data["client"].post("/api/v1/pipelines/validate", json={
        "project_id": api_data["project"]["id"], "graph": graph,
    })
    assert response.status_code == 200, response.text
    assert response.json()["ready_to_run"]
    assert by_id[source]["params"]["hotspots"] == ""
