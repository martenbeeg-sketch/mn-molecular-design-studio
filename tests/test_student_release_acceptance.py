import json
from pathlib import Path

import pytest

from test_api_integrations import api_data, headers


@pytest.mark.parametrize("role", ["admin", "student"])
def test_default_submission_stages_in_private_state_not_deployment(api_data, monkeypatch, role):
    from mn_molecular_design_studio import api

    deployment = api_data["root"] / "immutable-deployment"
    deployment.mkdir()
    monkeypatch.chdir(deployment)
    captured = []
    monkeypatch.setattr(api, "_cluster_submission", lambda *args, **kwargs: None)
    monkeypatch.setattr(api, "_guard_source_job", lambda *args, **kwargs: None)
    monkeypatch.setattr(api, "submit_workflow_request",
                        lambda path: captured.append(Path(path)) or {"job": {"run_id": "one-private-request"}})
    payload = {"schema_version": 1, "workflow": "analysis.ipsae", "parameters": {},
               "project_id": api_data["project"]["id"]}
    response = api_data["client"].post("/api/v1/workflows", json=payload, headers=headers(api_data, role))
    assert response.status_code == 202, response.text
    expected = api_data["root"] / "studio/users" / api_data[role]["id"] / "requests"
    assert captured[0].parent == expected
    assert expected.stat().st_mode & 0o777 == 0o700
    assert not captured[0].exists()
    assert not list(deployment.iterdir())


def test_explicit_server_directory_remains_admin_only(api_data):
    from mn_molecular_design_studio import api

    assert api._request_directory(api_data["admin"], str(api_data["root"])) == api_data["root"]
    with pytest.raises(api.HTTPException) as denied:
        api._request_directory(api_data["student"], str(api_data["root"]))
    assert denied.value.status_code == 403


def test_students_sign_in_separately_and_cannot_read_private_exports(api_data):
    client = api_data["client"]
    tokens = {}
    for username, password in [("student", "student-password-42"), ("otherstudent", "otherstudent-password-42")]:
        response = client.post("/api/v1/auth/login", json={"username": username, "password": password})
        assert response.status_code == 200, response.text
        tokens[username] = response.json()["access_token"]
    assert tokens["student"] != tokens["otherstudent"]
    first = {"Authorization": "Bearer " + tokens["student"]}
    second = {"Authorization": "Bearer " + tokens["otherstudent"]}
    imported = client.post("/api/v1/molecules/imports", headers=first,
                           json={"method": "smiles", "text": "CCO teaching_ethanol"})
    assert imported.status_code == 201, imported.text
    molecule = imported.json()["molecule_ids"][0]
    exported = client.post("/api/v1/molecules/exports", headers=first,
                           json={"molecule_ids": [molecule], "format": "CSV"})
    assert exported.status_code == 201, exported.text
    download = exported.json()["download_url"]
    assert client.get(download, headers=first).status_code == 200
    assert client.get(download, headers=second).status_code == 404
    assert client.get("/api/v1/molecules/" + molecule, headers=second).status_code == 404
    assert client.get("/api/v1/admin/users", headers=first).status_code == 403
    assert client.get("/api/v1/molecules/groups", headers={"Authorization": ""}).status_code == 401


@pytest.mark.parametrize("workflow", ["design.bindcraft2", "design.bindcraft2_generator", "design.turbocraft2"])
def test_bindcraft2_tile_renders_shared_settings_and_its_own_input_form(api_data, workflow):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(str(Path(__file__).parents[1] / "mn_molecular_design_studio" / "run_app.py"),
                            default_timeout=20)
    app.session_state["studio-session-token"] = api_data["student_token"]
    app.session_state["page"] = "Workflow setup"
    app.session_state["selected_workflow"] = workflow
    app.run()
    assert not app.exception
    assert app.selectbox(key="bindcraft2-modality").value == "binder"
    assert app.selectbox(key="bindcraft2-target-type").value == "structure"
    assert app.text_input(key="bindcraft2-binder-length-binder").value
    generator = workflow == "design.bindcraft2_generator"
    goal_key = "bindcraft2-generator-max-trajectories" if generator else "bindcraft2-final-designs"
    assert app.number_input(key=goal_key).value == (10 if generator else 1)
    assert app.button(key=f"bindcraft2-submit-{int(generator)}").disabled


@pytest.mark.parametrize("workflow", ["design.boltzgen", "design.boltzgen_generator", "design.boltzgen_mimosa"])
def test_boltzgen_tile_renders_shared_settings_without_a_target(api_data, workflow):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(str(Path(__file__).parents[1] / "mn_molecular_design_studio" / "run_app.py"),
                            default_timeout=20)
    app.session_state["studio-session-token"] = api_data["student_token"]
    app.session_state["page"] = "Workflow setup"
    app.session_state["selected_workflow"] = workflow
    app.run()
    assert not app.exception
    mimosa = workflow == "design.boltzgen_mimosa"
    if mimosa:
        assert app.number_input(key="boltzgen-mimosa-num-designs").value == 1
        assert app.number_input(key="boltzgen-mimosa-sampling-steps-v2").value == 500
    else:
        assert app.number_input(key="boltzgen-num-designs").value == 10
        assert app.number_input(key="boltzgen-sampling-steps").value == 20
        assert app.number_input(key="boltzgen-binder-length-min").value == 60
    assert app.text_input(key="boltzgen-diffusion-batch-size").value == ""
    submit = next(button for button in app.button if button.key.startswith("boltzgen-submit-"))
    assert submit.disabled


@pytest.mark.parametrize(("workflow", "setting", "value", "action"), [
    ("refolding.af2_initial_guess", "af2-ig-num-recycles", 3, "Run AlphaFold2 prediction"),
    ("analysis.docked_pose_assess", "setup-analysis.docked_pose_assess-advanced-relax_repeats", 1, "Run workflow"),
    ("design.esmfold2_binder", "esm2bd-binder-length", 80, "Submit"),
])
def test_shared_settings_render_on_the_standalone_tool_route(api_data, workflow, setting, value, action):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(str(Path(__file__).parents[1] / "mn_molecular_design_studio" / "run_app.py"),
                            default_timeout=20)
    app.session_state["studio-session-token"] = api_data["student_token"]
    app.session_state["page"] = "Workflow setup"
    app.session_state["selected_workflow"] = workflow
    app.run()
    assert not app.exception
    assert app.number_input(key=setting).value == value
    assert next(button for button in app.button if button.label == action).disabled


@pytest.mark.parametrize(("workflow", "engine", "setting"), [
    ("refolding.optimized_prediction", "localfold", "af2_num_models"),
    ("refolding.af3_jax_cofolding", "", "msa_max_depth"),
])
def test_shared_prediction_tiles_still_open_with_direct_molecular_inputs(api_data, workflow, engine, setting):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(str(Path(__file__).parents[1] / "mn_molecular_design_studio" / "run_app.py"),
                            default_timeout=20)
    app.session_state["studio-session-token"] = api_data["student_token"]
    app.session_state["page"] = "Workflow setup"
    app.session_state["selected_workflow"] = workflow
    app.session_state["selected_workflow_engine"] = engine
    app.run()
    assert not app.exception
    component = next(element for element in app.get("component_instance")
                     if "molecular_complex_editor" in element.proto.component_name)
    args = json.loads(component.proto.json_args)
    assert args["initial"]["cards"][0]["kind"] == "protein"
    capabilities = args["capabilities"]
    assert not capabilities["settings_only"]
    prediction = capabilities["localfold_profiles"]["af2_ptm"]["prediction"] if engine == "localfold" else capabilities["prediction"]
    assert any(field["key"] == setting for field in prediction["fields"])


def test_legacy_rf3_tile_preserves_its_saved_run_inputs(api_data):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(str(Path(__file__).parents[1] / "mn_molecular_design_studio" / "run_app.py"),
                            default_timeout=20)
    app.session_state["studio-session-token"] = api_data["student_token"]
    app.session_state["page"] = "Workflow setup"
    app.session_state["selected_workflow"] = "refolding.rf3"
    app.run()
    assert not app.exception
    assert app.text_input(key="setup-refolding.rf3-required-source_run_dir").value == ""
    assert app.text_area(key="setup-refolding.rf3-required-candidates_jsonl").value == ""
    component = next(element for element in app.get("component_instance")
                     if "molecular_complex_editor" in element.proto.component_name)
    args = json.loads(component.proto.json_args)
    assert args["initial"]["settings"]["samples"] == 5
    capabilities = args["capabilities"]
    assert capabilities["settings_only"]
    assert not capabilities["pipeline_settings"]
    assert capabilities["submit_label"] == "Run workflow"
    assert capabilities["prediction"]["sample_max"] is None
    assert next(field for field in capabilities["prediction"]["fields"] if field["key"] == "num_recycles")["min"] == 2


@pytest.mark.parametrize(("workflow", "engine", "prefix", "picker", "setting", "value"), [
    ("ligand.docking.vina", "", "ligand-tool-ligand.docking.vina", "vina-target-dataset",
     "ligand-vina-job-name", "Student docking"),
    ("refolding.optimized_prediction", "boltzgen_fold", "optimized-prediction-boltzgen_fold",
     "optimized-target-pdb-boltzgen_fold-1", "optimized-target-chain-boltzgen_fold-1", "B"),
    ("ligand.md.openmm", "", "ligand-tool-ligand.md.openmm", "ligand-tool-target-ligand.md.openmm",
     "ligand-ligand.md.openmm-replicas", 3),
])
def test_student_can_import_coordinates_return_to_setup_and_open_results(api_data, monkeypatch, workflow, engine,
                                                                        prefix, picker, setting, value):
    from streamlit.testing.v1 import AppTest

    from mn_molecular_design_studio import datasets, molecule_imports
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from test_molecular_database_policy import _pdb_acd

    def fixture_coordinates(*_args, **_kwargs):
        return "fixture.pdb", _pdb_acd().encode()

    monkeypatch.setattr(molecule_imports, "fetch_identifier", fixture_coordinates)
    app = AppTest.from_file(str(Path(__file__).parents[1] / "mn_molecular_design_studio" / "run_app.py"),
                            default_timeout=20)
    app.session_state["studio-session-token"] = api_data["student_token"]
    app.session_state["page"] = "Workflow setup"
    app.session_state["selected_workflow"] = workflow
    if engine:
        app.session_state["selected_workflow_engine"] = engine
    app.run()
    assert not app.exception

    project_id = api_data["project"]["id"]
    app.selectbox(key=prefix + "-project-id").set_value(project_id).run()
    preparation_key = ""
    preparation_id = ""
    if workflow == "ligand.docking.vina":
        preparation_key = next(field.key for field in app.selectbox if field.label == "Saved preparation")
        first_preparation = app.selectbox(key=preparation_key).value
        app.button(key="docking-new-preparation").click().run()
        preparation_id = app.selectbox(key=preparation_key).value
        assert preparation_id != first_preparation
    elif workflow == "ligand.md.openmm":
        app.number_input(key="ligand-openmm-temperature").set_value(310.0)
        app.checkbox(key="openmm-mmgbsa").check().run()
    widgets = app.text_input if isinstance(value, str) else app.number_input
    widgets(key=setting).set_value(value).run()
    from test_pipeline_saved_inputs import _open, _pick, _use
    _open(app, picker)
    app.button(key=picker + "-import").click().run()
    assert not app.exception
    assert app.session_state["page"] == "Datasets"
    from dataset_wizard import destination, identify
    identify(app, "1LYZ", opening=False)
    destination(app, "Student input", inspect=True)
    assert app.selectbox(key="molecular-import-project").value == project_id
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception
    group = datasets.catalog(MolecularDatabase(), api_data["student"])[0]
    assert group["name"] == "Student input"
    assert datasets.project_references(group) == [project_id]
    assert app.selectbox(key="datasets-project").value == project_id

    app.button(key="datasets-return-to-setup").click().run()
    assert not app.exception
    assert app.session_state["selected_workflow"] == workflow
    assert app.selectbox(key=prefix + "-project-id").value == project_id
    widgets = app.text_input if isinstance(value, str) else app.number_input
    assert widgets(key=setting).value == value
    if preparation_key:
        assert app.selectbox(key=preparation_key).value == preparation_id
    if workflow == "ligand.md.openmm":
        assert app.number_input(key="ligand-openmm-temperature").value == 310.0
        assert app.checkbox(key="openmm-mmgbsa").value
    _open(app, picker)
    assert len(next(table for table in app.dataframe if picker+"-members-" in table.proto.id).value) == 1
    _pick(app, picker)
    _use(app, picker)
    summaries = [block.proto.body for block in app.main.get("html") if "studio-picked-inputs" in block.proto.body]
    assert any("Student input" in body and "1 structure selected" in body for body in summaries), summaries
    assert len(app.session_state[picker + "-dataset-picked"]["ids"]) == 1
    assert app.session_state["page"] == "Workflow setup"

    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import create_job, finish_job
    from mn_molecular_design_studio.workspace import mark_studio_job

    result = {}
    if engine:
        run = create_job("refolding", "complex_refolding", "optimized_prediction", {}, {"engine": engine}).run_dir
        models = run / "artifacts" / "normalized_candidates"
        models.mkdir()
        (models / "candidates.jsonl").write_text(json.dumps({
            "candidate_id": "prediction-1", "source_tool": "optimized_prediction",
            "metrics": {"iptm": 0.8, "ranking_score": 0.9},
        }) + "\n")
    elif workflow == "ligand.docking.vina":
        run = create_job("ligand-docking", "ligand_docking", "vina", {}).run_dir
        (run / "artifacts" / "pose.pdb").write_text(_pdb_acd())
        (run / "artifacts" / "docking_scores.csv").write_text(
            "compound_id,status,best_score_kcal_mol,pose_path\nethanol,completed,-6.5,artifacts/pose.pdb\n")
    else:
        run = create_job("ligand-md", "ligand_md", "openmm_md", {}).run_dir
        result["mmgbsa"] = {"status": "completed", "delta": {"delta_g_bind_total_kcal_mol": -32.5}}
    mark_studio_job({"run_dir": str(run)}, project_id=project_id, owner_id=api_data["student"]["id"])
    finish_job(run, success=True, result=result)

    app.session_state["selected-job-reference"] = f"{run.parent.name}/{run.name}"
    app.session_state["page"] = "Job details"
    app.run()
    assert not app.exception
    assert not app.json
    if engine:
        assert any(item.value == "BoltzGen Fold predictions" for item in app.subheader)
    elif workflow == "ligand.docking.vina":
        assert any(field.label == "Docked pose" and "ethanol" in field.options[0] for field in app.selectbox)
    else:
        assert any("GB ΔG bind (kcal/mol)" in table.value.columns
                   and table.value["GB ΔG bind (kcal/mol)"].iloc[0] == -32.5 for table in app.dataframe)


def test_student_cannot_choose_a_server_input_directory(api_data):
    response = api_data["client"].post("/api/v1/workflows", params={"base_dir": str(api_data["root"])},
        headers=headers(api_data, "student"), json={
        "schema_version": 1, "workflow": "analysis.ipsae", "project_id": api_data["project"]["id"],
        "parameters": {},
    })
    assert response.status_code == 403


@pytest.mark.parametrize("state,authentication", [(Path("/production"), "production"), (Path("/state"), "development")])
def test_teaching_bootstrap_refuses_production_paths_or_shared_authentication(monkeypatch, state, authentication):
    from scripts.teaching_sandbox import seed

    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", "/state/home")
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_AUTH_MODE", authentication)
    with pytest.raises(RuntimeError):
        seed(state)
