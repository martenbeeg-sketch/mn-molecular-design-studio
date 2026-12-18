"""Selections stay one scheduled job and use native container batches when possible."""
import inspect
import json
from pathlib import Path

import pytest

from mn_molecular_design_studio import batching, ligand_compounds
from mn_molecular_design_studio.engine.workflow_engine.core import jobs, workflow_queue
from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation as workflows
from mn_molecular_design_studio.engine.workflow_engine.workflows import ligand_tools, optimized_prediction


@pytest.fixture
def compound_file(tmp_path):
    def make(name="compounds", count=3):
        path = tmp_path / (name + ".json")
        ligand_compounds.write_compound_set(path, name=name, compounds=[
            {"compound_id": f"compound_{i}", "smiles": "CCO"} for i in range(count)
        ], owner_id="owner", project_id="project", created_at="2026-10-20T00:00:00Z")
        return path
    return make


def test_sequence_records_batch_independently_but_keep_complex_chains():
    records = batching.sequence_tasks(">two-chain complex\nACD:\nEFG\n>second\nACDEFG\n")
    assert [row["protein_sequences"] for row in records] == ["ACD:EFG", "ACDEFG"]
    assert batching.sequence_tasks("ACD:EFG\nACDEFG")[0]["protein_sequences"] == "ACD:EFG"


@pytest.mark.parametrize('count,size,expected,last', [(1000, 10, 100, 10), (1003, 10, 101, 3), (0, 10, 0, 0)])
def test_studio_batch_arithmetic_is_independent_of_scientific_operation(count, size, expected, last):
    plan = batching.batch_plan(count, size)
    assert plan['batch_count'] == expected
    assert plan['last_batch_items'] == last
    from mn_molecular_design_studio.engine.workflow_engine.workflows.active_learning_controller import _compound_batches
    assert len(_compound_batches(list(range(count)), size)) == expected


def test_schema_reports_partition_capabilities_without_claiming_all_tiles_support_timers():
    prediction = workflows.workflow_schema('refolding.optimized_prediction')['collection_execution']
    analysis = workflows.workflow_schema('analysis.sequence_qc')['collection_execution']
    assert prediction['pipeline_dispatch_time_limits'] and prediction['pipeline_batch_nodes']
    assert analysis['pipeline_dispatch_time_limits'] and 'sequence_qc' in analysis['pipeline_batch_nodes']


@pytest.mark.parametrize("engine", ["boltz2", "alphafold3", "af3_torch", "protenix_v2"])
def test_compound_collection_is_native_prediction_batch(compound_file, engine):
    prepared = optimized_prediction._prepare_prediction(
        engine=engine, protein_sequences="ACDEFGHIK", compound_set_file=compound_file(count=40),
        samples=1, accept_alphafold3_terms=True, resolve_random_seed=False,
    )
    assert len(prepared.normalized_tasks) == 40
    assert {task["name"] for task in prepared.normalized_tasks} == {f"compound_{i}" for i in range(40)}
    assert {task["compound_name"] for task in prepared.normalized_tasks} == {f"compound_{i}" for i in range(40)}
    assert {task["compound_id"] for task in prepared.normalized_tasks} == {f"compound_{i}" for i in range(40)}
    assert all(len(task["proteins"]) == 1 and len(task["ligand_smiles"]) == 1 for task in prepared.normalized_tasks)
    if engine == "boltz2":
        assert prepared.selected_options["use_potentials"] is True
        assert all(task["affinity_binder"] == "B" for task in prepared.normalized_tasks)
        assert [task["source_compound_id"] for task in prepared.normalized_tasks] == [f"compound_{i}" for i in range(40)]


@pytest.mark.parametrize("input_type", ["smiles", "ccd", "collection"])
def test_boltz_affinity_pipeline_selects_one_ligand_chain_per_prediction(compound_file, input_type):
    from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import node_request
    from mn_molecular_design_studio.pipeline_graph import validate_graph
    from mn_molecular_design_studio.scientific_tasks import new_task_graph

    inputs = {"target_protein_sequences": "ACDEFGHIK:LMNPQRSTV"}
    if input_type == "collection":
        inputs["compound_set_file"] = str(compound_file(count=2))
    elif input_type == "ccd":
        inputs.update(ligand_input_type="ccd", ligand_ccd_codes="ATP", compound_name="ATP")
    else:
        inputs.update(ligand_smiles="CCO", compound_name="Ethanol")
    graph = new_task_graph("molecular_structure_prediction", {
        "mode": "protein_ligand", "methods": ["boltz2"], "inputs": inputs,
        "method_settings": {"boltz2": {"predict_affinity": True}},
    })
    validate_graph(graph, require_inputs=True)
    source, predictor, _ = graph["nodes"]
    request = node_request("boltz2", predictor["data"]["params"],
                           {"molecule_task": source["data"]["params"]}, "Affinity")
    prepared = optimized_prediction._prepare_prediction(**request["parameters"], resolve_random_seed=False)
    assert len(prepared.normalized_tasks) == (2 if input_type == "collection" else 1)
    assert all(task["affinity_binder"] == "C" for task in prepared.normalized_tasks)
    if input_type == "smiles":
        source["data"]["params"]["ligand_smiles"] += "\nCC"
        with pytest.raises(ValueError, match="Enter one ligand for Boltz-2 affinity"):
            validate_graph(graph, require_inputs=True)


def test_multiple_ligand_chains_in_one_complex_are_not_split():
    prepared = optimized_prediction._prepare_prediction(
        engine="boltz2", protein_sequences="ACDEFGHIK:KLMNPQ", ligand_smiles="CCO\nCCN",
        compound_name="Probe complex",
        samples=1, resolve_random_seed=False,
    )
    assert len(prepared.normalized_tasks) == 1
    assert len(prepared.normalized_tasks[0]["proteins"]) == 2
    assert len(prepared.normalized_tasks[0]["ligand_smiles"]) == 2
    assert prepared.normalized_tasks[0]["compound_id"] == "Probe complex"


def test_manual_ligand_prediction_requires_explicit_compound_name():
    with pytest.raises(ValueError, match="compound name"):
        optimized_prediction._prepare_prediction(
            engine="boltz2", protein_sequences="ACDEFGHIK", ligand_smiles="CCO",
            samples=1, resolve_random_seed=False,
        )


def test_default_compound_limit_keeps_whole_selection(compound_file):
    path = compound_file(count=137)
    for name in ("run_ligand_vina", "run_ligand_gnina", "run_ligand_autodock_gpu", "run_ligand_unidock_pro", "run_ligand_rosetta_ligand", "run_ligand_nesso"):
        default = inspect.signature(getattr(ligand_tools, name)).parameters["compound_limit"].default
        assert len(ligand_tools._validated_compound_set(path, default)[1]) == 137
    assert len(ligand_tools._validated_compound_set(path, 7)[1]) == 7


@pytest.fixture
def queue(monkeypatch, tmp_path):
    root = tmp_path / "runs"
    monkeypatch.setattr(jobs, "runs_root", lambda: root)
    monkeypatch.setattr("mn_molecular_design_studio.molecular_database_ingest.record_completed_run", lambda path: None)
    dispatched = []
    monkeypatch.setattr(workflow_queue, "spawn_worker_for_run", lambda path: dispatched.append(path))
    return root, dispatched


def test_scalar_adapter_is_one_job_continues_after_item_failure_and_keeps_resources(queue, monkeypatch, tmp_path):
    root, dispatched = queue
    calls = []
    def run_fake(value: int, cpu_cores: int = 2, gpu_device: str = "none", job_name: str = "test") -> Path:
        job = jobs.create_job("analysis", "analysis", "ipsae", {}, {"cpu_cores": cpu_cores, "gpu_device": gpu_device})
        calls.append((value, cpu_cores, gpu_device, jobs.read_json(job.run_dir / "metadata.json")))
        if value == 2:
            raise ValueError("bad selected input")
        jobs.finish_job(job.run_dir, True, {"metrics": {"answer": value * 2}})
        return job.run_dir
    monkeypatch.setattr(workflows, "_get_function", lambda spec: run_fake)
    monkeypatch.setattr(workflows, "_validate_workflow_inputs", lambda *args: None)
    request = tmp_path / "request.json"
    request.write_text(json.dumps({"schema_version": 1, "workflow": "analysis.ipsae", "parameters": [
        {"value": i, "cpu_cores": 2} for i in (1, 2, 3)
    ]}))
    response = workflows.submit_workflow_request(request)
    run = Path(response["job"]["run_dir"])
    assert dispatched == [run]
    metadata = jobs.read_json(run / "metadata.json")
    metadata.update(scheduler_backend="mn-compute-scheduler", resource_allocation={"cpu_cores": 2})
    jobs.write_json(run / "metadata.json", metadata)
    workflow_queue.run_workflow_call(run, jobs.read_json(run / "worker_request.json"))
    assert len(list(root.glob("*/*/metadata.json"))) == 1
    assert [call[:3] for call in calls] == [(i, 2, "none") for i in (1, 2, 3)]
    assert all(call[3]["resource_allocation"] == {"cpu_cores": 2} for call in calls)
    result = jobs.read_json(run / "result.json")
    assert [row["status"] for row in result["outputs"]["batch_items"]] == ["completed", "failed", "completed"]
    assert result["metrics"]["completed_items"] == 2
    assert result["success"] is True
    assert "1 of 3" in result["warning"]
    assert jobs.read_json(run / "metadata.json")["batch"]["completed"] == 2


def test_compatible_compound_selections_use_one_native_invocation(queue, compound_file, monkeypatch, tmp_path):
    root, dispatched = queue
    calls = []
    def run_fake(compound_set_file: Path, compound_limit: int = 0, cpu_cores: int = 2, gpu_device: str = "none") -> Path:
        rows = ligand_tools._validated_compound_set(compound_set_file, compound_limit)[1]
        calls.append(rows)
        job = jobs.create_job("ligand-docking", "ligand_docking", "vina", {"compound_set_file": str(compound_set_file)}, {})
        jobs.finish_job(job.run_dir, True, {"metrics": {"compound_count": len(rows)}})
        return job.run_dir
    monkeypatch.setattr(workflows, "_get_function", lambda spec: run_fake)
    monkeypatch.setattr(workflows, "_validate_workflow_inputs", lambda *args: None)
    request = tmp_path / "request.json"
    request.write_text(json.dumps({"schema_version": 1, "workflow": "ligand.docking.vina", "parameters": [
        {"compound_set_file": str(compound_file("first"))}, {"compound_set_file": str(compound_file("second"))}
    ]}))
    result = workflows.submit_workflow_request(request)
    run = Path(result["job"]["run_dir"])
    workflow_queue.run_workflow_call(run, jobs.read_json(run / "worker_request.json"))
    assert dispatched == [run] and len(calls) == 1 and len(calls[0]) == 6
    assert len({row["compound_id"] for row in calls[0]}) == 6
    assert len(list(root.glob("*/*/metadata.json"))) == 1


def test_pipeline_expands_compound_selection_in_one_native_request(compound_file):
    from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import _optimized_prediction_tasks
    source = {"molecule_task": {"task_type": "protein_ligand", "target_protein_sequences": "ACDEFGHIK",
                               "compound_set_file": str(compound_file())}}
    tasks = _optimized_prediction_tasks("boltz2", source, {"use_target_msa": True})
    assert len(tasks) == 3
    assert all(task["molecule_chain_options"] == [{"id": "A", "use_msa": True}] for task in tasks)


def test_scheduler_requirements_for_selection_are_maximum_not_sum(monkeypatch):
    from mn_molecular_design_studio.cluster.capabilities import requirements
    monkeypatch.setattr("mn_molecular_design_studio.cluster.capabilities.code_revision", lambda: "code")
    needs = requirements({"workflow": "refolding.optimized_prediction", "parameters": [
        {"engine": "boltz2", "cpu_cores": 4, "gpu_device": "0"},
        {"engine": "boltz2", "cpu_cores": 8, "gpu_device": "0"},
    ]}, installed_images={})
    assert needs["cpu_threads"] == 8
    assert needs["gpu_count"] == 1


def test_cancelled_batch_does_not_start_next_item_or_overwrite_cancellation(queue, monkeypatch, tmp_path):
    root, dispatched = queue
    calls = []
    def run_fake(value: int) -> Path:
        child = jobs.create_job("analysis", "analysis", "ipsae", {}, {})
        calls.append(value)
        jobs.update_status(dispatched[0], "cancelled")
        jobs.finish_job(child.run_dir, True, {})
        return child.run_dir
    monkeypatch.setattr(workflows, "_get_function", lambda spec: run_fake)
    monkeypatch.setattr(workflows, "_validate_workflow_inputs", lambda *args: None)
    request = tmp_path / "request.json"
    request.write_text(json.dumps({"schema_version": 1, "workflow": "analysis.ipsae",
                                   "parameters": [{"value": 1}, {"value": 2}]}))
    response = workflows.submit_workflow_request(request)
    run = Path(response["job"]["run_dir"])
    workflow_queue.run_workflow_call(run, jobs.read_json(run / "worker_request.json"))
    assert calls == [1]
    assert jobs.read_json(run / "metadata.json")["status"] == "cancelled"
    assert {row["status"] for row in jobs.read_json(run / "batch_manifest.json")["items"]} == {"cancelled"}


def test_sequence_file_is_one_native_prediction_collection(tmp_path):
    path = tmp_path / "sequences.fasta"
    path.write_text("".join(f">protein_{i}\nACDEFGHIK\n" for i in range(40)))
    prepared = optimized_prediction._prepare_prediction(engine="esmfold", sequence_file=path,
                                                         samples=1, resolve_random_seed=False)
    assert len(prepared.normalized_tasks) == 40
    assert prepared.normalized_tasks[-1]["name"] == "protein_39"


def test_pipeline_database_protein_selection_needs_no_structure(tmp_path):
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import write_candidates
    from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import _optimized_prediction_tasks
    run = tmp_path / "selection"
    run.mkdir()
    write_candidates(run, "database_selection", [
        {"candidate_id": f"protein_{i}", "binder_sequence": "ACDEFGHIK", "source_tool": "database_selection",
         "raw_metadata": {"studio_molecule_id": str(i), "components": [{"type": "protein", "chain": "A", "sequence": "ACDEFGHIK"}]}}
        for i in range(3)
    ])
    tasks = _optimized_prediction_tasks("esmfold", {"run_dir": str(run), "candidates_jsonl": str(run / "artifacts/normalized_candidates/candidates.jsonl")}, {})
    assert len(tasks) == 3
    assert {task["name"] for task in tasks} == {f"protein_{i}" for i in range(3)}


def test_prediction_tile_submits_full_compound_selection_without_batch_switch(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import design_validation_ui
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from test_molecular_database import A
    from test_pipeline_saved_inputs import _open, _pick, _use

    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(tmp_path))
    database = MolecularDatabase(tmp_path / "database")
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    database.import_records(A, [
        {"name": f"Compound {i}", "components": [{"chain": "L", "type": "small_molecule", "smiles": smiles}],
         "metadata": {"compound_id": f"compound_{i}"}}
        for i, smiles in enumerate(("CCO", "CCN", "CCC"))
    ], name="Selected compounds")
    monkeypatch.setattr(design_validation_ui, "render_molecule_editor", lambda *args, **kwargs: (
        {"protein_sequences": "ACDEFGHIK", "molecule_chain_options": [{"id": "A", "use_msa": True}]},
        {"optimization_mode": "off", "samples": 1, "cpu_cores": 4, "use_potentials": True}, kwargs["can_submit"]))
    app = AppTest.from_string(f'''
import streamlit as st
from mn_molecular_design_studio.design_validation_ui import render_batch_controls
from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES
st.session_state['_molecular_database_user'] = {A!r}
st.session_state['design-validation-boltz2-project-1-kind'] = 'Compound collection'
def submit(schema, workflow, parameters, project, settings, label):
    st.session_state['submitted'] = parameters
render_batch_controls('boltz2', ENGINE_PROFILES['boltz2'], 'project-1', 'prediction', {{}}, search_jobs=lambda **kwargs: {{}}, submit=submit)
''').run()
    assert not app.exception
    key = "design-validation-boltz2-project-1-collection-compounds"
    _open(app, key)
    _pick(app, key, 0, 1, 2)
    assert "submitted" not in app.session_state
    _use(app, key)
    parameters = app.session_state['submitted']
    assert len(parameters['tasks']) == 3
    assert all(task['molecule_chain_options'] == [{"id": "A", "use_msa": True}] for task in parameters['tasks'])
    assert not any(element.label == "Batch mode" for element in app.expander)


def test_acceptance_tile_selects_a_run_and_infers_recorded_binder_format(monkeypatch, design_source_factory):
    import json
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import design_validation_ui, run_inputs_ui
    from mn_molecular_design_studio.cluster import config as cluster_config
    from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES

    run, _ = design_source_factory(passed=False)
    input_path = run / "input.json"
    input_data = json.loads(input_path.read_text())
    input_data["params"] = {"modality": "VHH", "target_type": "structured"}
    input_path.write_text(json.dumps(input_data))
    monkeypatch.setattr(design_validation_ui, "render_molecule_editor", lambda *args, **kwargs: ({}, {
        "optimization_mode": "off", "samples": 1, "cpu_cores": 4, "seed": 1,
    }, False))
    monkeypatch.setattr(run_inputs_ui, "options", lambda *args, **kwargs: [{
        "reference": "source-run", "label": "VHH campaign · Results · 1 source collection · 1 candidate",
        "row": {"_run_sources": [{"node_id": cluster_config.identity(), "run_dir": str(run),
                                    "tool": "bindcraft2", "status": "completed"}]},
    }])
    app = AppTest.from_string(f'''
import streamlit as st
from mn_molecular_design_studio.design_validation_ui import render_batch_controls
from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES
def search_jobs(**kwargs):
    return {{"items": [{{"run_id": "source-run", "run_dir": {str(run)!r}, "tool": "bindcraft2", "campaign_name": "VHH campaign", "job_code": "VHH-1"}}], "next_cursor": None}}
st.session_state['_molecular_database_user'] = {{'id': 'test-user'}}
render_batch_controls("boltz2", {{**ENGINE_PROFILES["boltz2"], "form_key": "acceptance-boltz2"}},
    "project", "validation", {{}}, search_jobs=search_jobs, submit=lambda *args: None,
    include_acceptance=True, existing_designs_only=True)
''').run()
    assert not app.exception
    selected_run = next(widget for widget in app.selectbox if widget.label == "Run results")
    assert selected_run.value == "source-run"
    binder_format = next(widget for widget in app.selectbox if widget.label == "Binder format")
    assert binder_format.value == "vhh"


def test_validation_acceptance_tile_submits_saved_remote_idr_evidence_without_prediction(monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import run_inputs_ui
    from mn_molecular_design_studio.cluster import config as cluster_config, service as cluster_service

    monkeypatch.setattr(cluster_config, "load", lambda: {"mode": "coordinator"})
    monkeypatch.setattr(cluster_config, "identity", lambda: "local-node")
    monkeypatch.setattr(cluster_service, "shared_jobs", lambda *args, **kwargs: {"items": [{
        "cluster_job_id": "remote-rfd4-job", "node_id": "rfd4-node", "node_name": "4032",
        "project_id": "project", "tool": "rfd4_proteina", "run_id": "rfd4-run",
        "job_code": "RFD4-10", "candidate_summary": {
            "status": "complete", "candidate_count": 10, "eligible_count": 10,
            "native_filter_counts": {"passed": 0, "failed": 0, "unavailable": 10},
        },
    }], "total": 1})
    monkeypatch.setattr(run_inputs_ui, "options", lambda *args, **kwargs: [{
        "reference": "cluster:remote-rfd4-job", "label": "R3 acceptance · Results · 1 source collection · 10 candidates",
        "row": {"_run_sources": [{"cluster_job_id": "remote-rfd4-job", "node_id": "rfd4-node",
                                    "node_name": "4032", "project_id": "project", "tool": "rfd4_proteina",
                                    "run_id": "rfd4-run", "job_code": "RFD4-10", "status": "completed",
                                    "candidate_summary": {"candidate_count": 10, "eligible_count": 10}}]},
    }])
    app = AppTest.from_string('''
import streamlit as st
from mn_molecular_design_studio.design_validation_ui import render_batch_controls
from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import workflow_schema
st.session_state['_molecular_database_user'] = {'id': 'user'}
st.session_state['studio-session-token'] = 'test'
def submit(schema, workflow, parameters, project, settings, label):
    st.session_state['submitted'] = (workflow, parameters)
render_batch_controls(
    'rfd4_proteina', {'form_key': 'saved-evidence', 'input_kind': 'saved_results',
    'requires_target_template': True, 'label': 'Saved evidence', 'supports_cyclic': True},
    'project', 'R3 acceptance', workflow_schema('analysis.validation_acceptance'),
    search_jobs=lambda **kwargs: {'items': [], 'next_cursor': None}, submit=submit,
    allow_new_batch=False, include_acceptance=True, existing_designs_only=True,
    evaluation_only=True)
''').run()
    assert not app.exception
    assert not any(widget.label == "Prediction" for widget in app.radio)
    sources = next(widget for widget in app.selectbox if widget.label == "Run results")
    sources.set_value("cluster:remote-rfd4-job").run()
    next(widget for widget in app.selectbox if widget.label == "Binder format").set_value("miniprotein").run()
    next(widget for widget in app.selectbox if widget.label == "Target type").set_value("fasta_idr").run()
    confirms = [widget for widget in app.checkbox if widget.label.startswith("Confirm all selected")]
    for widget in confirms:
        widget.set_value(True)
    app.run()
    run_button = next(widget for widget in app.button if widget.label == "Run Validation & Acceptance")
    assert not run_button.disabled, next(
        (element.value for element in app.caption if "temporarily unavailable" in element.value),
        ([element.value for element in app.error], sources.value, sources.options),
    )
    run_button.click().run()
    workflow, parameters = app.session_state["submitted"]
    assert workflow == "analysis.validation_acceptance"
    assert parameters["source_job"] == "cluster:remote-rfd4-job"
    assert "candidate_limit" not in parameters  # Run output selection evaluates the complete saved output.
    assert parameters["acceptance_policy"]["binder_format"] == "miniprotein"
    assert parameters["acceptance_policy"]["target_type"] == "fasta_idr"
    assert parameters["_database_collection_policy"] == "manual"


def test_wired_molecular_collections_stay_in_one_prediction_job(tmp_path, compound_file, monkeypatch):
    from types import SimpleNamespace
    from mn_molecular_design_studio.engine.workflow_engine.workflows import graph_pipeline as runner
    from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program, connect_blocks
    from mn_molecular_design_studio import pipeline_graph, workspace

    graph, sequence = add_block(blank_program(), "sequence_set_input")
    graph["nodes"][-1]["data"]["params"]["sequences"] = ">one\nACDEFGHIK\n>two\nLMNPQRSTV:WYACDEFGH"
    graph, compounds = add_block(graph, "compound_set_input")
    graph["nodes"][-1]["data"]["params"]["compound_set_file"] = str(compound_file(count=2))
    graph, molecules = add_block(graph, "cofold_input", source=sequence, target_port="sequences")
    graph["nodes"][-1]["data"]["params"].update(task_type="protein_ligand", ligand_ccd_codes="ATP",
                                                  ligand_input_type="ccd", sequence_file="/obsolete.fasta")
    graph = connect_blocks(graph, compounds, "out", molecules, "compounds")
    graph, predictor = add_block(graph, "boltz2", source=molecules)
    graph["nodes"][-1]["data"]["params"]["predict_affinity"] = True
    graph, _ = add_block(graph, "results", source=predictor)

    parent = tmp_path / "pipeline"
    parent.mkdir()
    jobs.write_json(parent / "metadata.json", {"status": "queued", "job_type": "visual_pipeline"})
    jobs.write_json(parent / "input.json", {"params": {"pipeline_name": graph["name"]}})
    monkeypatch.setattr(pipeline_graph, "app_home", lambda: tmp_path / "studio")
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *args, **kwargs: None)
    monkeypatch.setattr(runner, "create_job", lambda *args, **kwargs: SimpleNamespace(run_dir=parent))
    submitted = []

    def capture(request, *args, **kwargs):
        submitted.append(request)
        raise ValueError("Native submission intercepted by test")

    monkeypatch.setattr(runner, "_submit", capture)
    runner.run_graph_pipeline(graph, "wired-collections", "owner", "project", reuse_completed=False)

    assert len(submitted) == 1
    request = submitted[0]
    assert request["workflow"] == "refolding.optimized_prediction"
    tasks = request["parameters"]["tasks"]
    assert {(item["protein_sequences"], item["compound_id"]) for item in tasks} == {
        (sequence, compound) for sequence in ("ACDEFGHIK", "LMNPQRSTV:WYACDEFGH")
        for compound in ("compound_0", "compound_1")
    }
    assert {item["affinity_binder"] for item in tasks} == {"B", "C"}
    assert all(not item["ligand_ccd_codes"] and item["ligand_smiles"] == "CCO" for item in tasks)


def test_wired_target_structure_and_partner_collection_use_native_prediction_batches():
    from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import _optimized_prediction_tasks, node_request
    from mn_molecular_design_studio.pipeline_molecule_inputs import molecular_task, sequence_collection
    from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG

    target = Path("mn_molecular_design_studio/assets/inverse_folding/1CRN.pdb").resolve()
    task = molecular_task({"task_type": "protein_protein", "partner_protein_sequences": "ACD"}, {
        "target": {"target": {"target_pdb": str(target), "target_chains": ["A"]}},
        "partners": {"sequence_set": sequence_collection(">one\nLMNPQRSTV\n>two\nACDEFGHIK")},
    }, resolve_path=Path)
    assert task["target_protein_sequences"].startswith("TTCCPS")
    settings = {field["name"]: field["default"] for field in NODE_CATALOG["af2"]["fields"]}
    request = node_request("af2", settings, {"molecule_task": task}, "Wired partners")
    assert request["workflow"] == "refolding.af2_initial_guess_input"
    inputs = request["parameters"]["batch_inputs"]
    assert [row["partner_sequence"] for row in inputs] == ["LMNPQRSTV", "ACDEFGHIK"]
    assert all(row["target_pdb"] == str(target) and row["target_chains"] == ["A"] for row in inputs)

    boltzgen = _optimized_prediction_tasks("boltzgen_fold", {"molecule_task": task}, {})
    assert [row["binder_sequence"] for row in boltzgen] == ["LMNPQRSTV", "ACDEFGHIK"]
    assert all(row["target_chain_id"] == "A" and "ATOM" in row["target_pdb_text"] for row in boltzgen)
