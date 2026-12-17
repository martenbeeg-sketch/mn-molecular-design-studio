import csv
from pathlib import Path
from types import SimpleNamespace

import pytest

from mn_molecular_design_studio import auth, benchmark_refolds, grouped_dataset_inputs as grouped, pipeline_graph, workspace
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json, write_json
from mn_molecular_design_studio.engine.workflow_engine.workflows import graph_pipeline as runner
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from mn_molecular_design_studio.pipeline_run_results import project_steps


USER = {"id": "bae0", "role": "admin", "disabled": False}
PROJECT = "grouped-tests"


def pdb(*chains):
    letters = {"A": "ALA", "G": "GLY", "L": "LEU", "S": "SER", "V": "VAL"}
    lines = []
    for chain, sequence in chains:
        for index, code in enumerate(sequence, 1):
            for offset, atom in enumerate(("N", "CA", "C", "O")):
                serial = len(lines) + 1
                lines.append(f"ATOM  {serial:5d} {atom:^4s} {letters[code]} {chain}{index:4d}    "
                             f"{index * 3.5 + offset:8.3f}{offset * 0.3:8.3f}{ord(chain) - 65:8.3f}"
                             f"{1.0:6.2f}{40.0:6.2f}          {atom[0]:>2s}")
    return ("\n".join(lines) + "\nEND\n").encode()


@pytest.fixture
def library(tmp_path, monkeypatch):
    monkeypatch.setattr(auth, "list_users", lambda: [USER])
    monkeypatch.setattr(auth, "require_project_access", lambda *_: None)
    monkeypatch.setattr(auth, "user_input_root", lambda _: tmp_path / "private-inputs")
    database = MolecularDatabase(tmp_path / "database")
    registration = {"collection_kind": "curated", "dataset_registration": {"role": "inputs", "version": 1}}
    target_group = database.create_group(USER, "Example targets", origin=registration)
    design_group = database.create_group(USER, "Original complexes", origin=registration)
    for label, sequence in [("example-1", "ASGLAV"), ("example-2", "VSLGAV")]:
        target = {"type": "protein", "sequence": sequence, "chain": "B", "role": "target"}
        database.import_records(USER, [{"name": label, "components": [target],
            "metadata": {"target_id": label, "dataset_input": True},
            "files": [{"name": "target.pdb", "content": pdb(("B", sequence))}]}], group_id=target_group)
        database.import_records(USER, [{"name": label + "-design", "components": [
            {"type": "protein", "sequence": "AALL", "chain": "A", "role": "binder"}, target],
            "metadata": {"benchmark_target_id": label, "Source design ID": label + "-design",
                         "Experimental binding detected": label == "example-2", "dataset_input": True},
            "files": [{"name": "original.pdb", "content": pdb(("A", "AALL"), ("B", sequence))}]}], group_id=design_group)
    selector = {"target_dataset_id": target_group, "design_dataset_id": design_group}
    targets, designs = grouped.load_records(database, USER, selector)
    matches = grouped.design_matches(targets, designs)
    selector["groups"] = [{"target_id": reference, "structure_id": grouped.structures(targets[reference])[0]["id"],
                           "design_ids": [design]} for design, (reference,) in matches.items()]
    return database, selector, targets, designs


def pipeline(selector):
    definitions = [
        ("target", "target", {}), ("source", "molecule_source", {"grouped_inputs": selector}),
        ("refold", "prediction_af3_cuda", {"target_use_msa": False, "use_target_template": True}),
        ("ipsae", "ipsae", {}), ("rosetta", "rosetta_metrics", {}),
        ("report", "results", {"publish_benchmark_refolds": True}),
    ]
    connections = [("target", "refold", "target"), ("source", "refold", "in"), ("source", "ipsae", "in"),
                   ("refold", "ipsae", "in"), ("refold", "rosetta", "in")] + [
                       (source, "report", "in") for source in ("source", "refold", "ipsae", "rosetta")]
    return {**pipeline_graph.new_graph("blank"), "name": "Grouped benchmark test",
            "nodes": [{"id": name, "position": {"x": 0, "y": 0}, "data": {"kind": kind, "params": params}}
                      for name, kind, params in definitions],
            "edges": [{"id": f"{source}-{target}", "source": source, "sourceHandle": "out",
                       "target": target, "targetHandle": handle} for source, target, handle in connections]}


def test_grouped_selection_requires_the_exact_construct(library):
    database, selector, targets, designs = library
    design = next(iter(designs))
    changed = {**designs[design], "components": [{**part, "sequence": "GLLLLL"} if part["role"] == "target" else part
                                                 for part in designs[design]["components"]]}
    assert grouped.design_matches(targets, {design: changed}) == {design: []}
    assert len(grouped.resolve_groups(database, USER, selector)) == 2
    first, second = selector["groups"]
    wrong = {**selector, "groups": [{**first, "design_ids": second["design_ids"]}]}
    with pytest.raises(ValueError, match="no longer match"):
        grouped.resolve_groups(database, USER, wrong)


def test_grouped_selection_resolves_owner_ids_on_peer(library):
    database, selector, _, _ = library
    origin_node = "e1927080-8d75-41ee-9745-d1700ee5a8bf"
    remote = {**selector, "target_dataset_id": "original-targets", "design_dataset_id": "original-designs"}
    remote["groups"] = [{**group, "structure_id": f"structure-original-{index}"}
                        for index, group in enumerate(selector["groups"])]
    with database.connection() as connection:
        for key in ("target_dataset_id", "design_dataset_id"):
            connection.execute("UPDATE molecule_groups SET origin=json_set(origin,'$._replica_node',?,'$._replica_group',?) WHERE id=?",
                               (origin_node, remote[key], selector[key]))
        for saved, replicated in zip(remote["groups"], selector["groups"], strict=True):
            connection.execute("UPDATE molecule_structures SET context=json_set(context,'$._replica_node',?,'$._replica_structure',?) WHERE id=?",
                               (origin_node, saved["structure_id"], replicated["structure_id"]))

    resolved = grouped.resolve_groups(database, USER, remote)
    assert [reference["id"] for _, reference, _ in resolved] == [group["structure_id"] for group in selector["groups"]]
    with pytest.raises(PermissionError):
        grouped.resolve_groups(database, {"id": "another-user", "role": "member"}, remote)


@pytest.fixture
def studio_api():
    # The API binds auth functions on import. Load it before the library fixture
    # replaces per-user paths and project access for these synthetic datasets.
    from mn_molecular_design_studio import api
    return api


def test_api_accepts_grouped_target_without_an_uploaded_structure(studio_api, library, tmp_path, monkeypatch):
    api = studio_api
    _, selector, _, _ = library
    monkeypatch.setattr(api, "_request_payload_and_project", lambda payload, _: (payload, PROJECT))
    monkeypatch.setattr(api, "_request_directory", lambda *_: tmp_path)
    monkeypatch.setattr("mn_molecular_design_studio.molecular_database.app_home", lambda: tmp_path)
    graph, project_id, _ = api._pipeline_payload({"graph": pipeline(selector)}, USER, runnable=True)
    assert project_id == PROJECT
    assert next(node for node in graph["nodes"] if node["id"] == "target")["data"]["params"]["target_pdb"] == ""


def test_pipeline_af3_cuda_forwards_only_existing_terms_acknowledgment(tmp_path, monkeypatch):
    import json
    from mn_molecular_design_studio import localfold
    from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation

    parent = tmp_path / "run"
    parent.mkdir()
    monkeypatch.setattr(localfold, "has_terms_acceptance", lambda user_id, model: user_id == USER["id"] and model == "alphafold3")
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *args, **kwargs: None)
    receipts = []

    def submit(request_file):
        receipts.append(json.loads(request_file.read_text())["parameters"]["accept_alphafold3_terms"])
        return {"job": {"run_dir": str(parent)}}

    monkeypatch.setattr(workflow_automation, "submit_workflow_request", submit)
    request = {"schema_version": 1, "workflow": "refolding.optimized_prediction",
               "parameters": {"engine": "af3_cuda", "accept_alphafold3_terms": False}}
    for owner in (USER["id"], "other-user"):
        runner._submit(request, parent, {"id": "refold"}, owner_id=owner, project_id=PROJECT, gpu_device="0")
    assert receipts == [True, False]


def test_oversized_target_switches_to_native_batches(library, tmp_path, monkeypatch):
    database, selector, _, designs = library
    group = selector["groups"][0]
    original = designs[group["design_ids"][0]]
    extra = {**original, "name": "another design", "files": [], "components": [
        {**part, "sequence": "LLAA"} if part["role"] == "binder" else part for part in original["components"]
    ]}
    added = database.import_records(USER, [extra], group_id=selector["design_dataset_id"])
    group["design_ids"].extend(added["molecule_ids"])
    monkeypatch.setattr("mn_molecular_design_studio.batching.MAX_PREDICTION_ITEMS", 1)
    graph, groups = grouped.expand(pipeline_graph.clean_graph(pipeline(selector)), database, USER, PROJECT, tmp_path)
    for node in graph["nodes"]:
        if node["data"]["kind"] != "prediction_af3_cuda":
            continue
        matching = next(group for group in groups if node["id"] in group["nodes"])
        if matching["input_count"] == 2:
            assert node["data"]["execution"]["mode"] == "sharded"
            assert node["data"]["execution"]["batch_size"] == 1
        else:
            assert "execution" not in node["data"]


@pytest.mark.parametrize("fail_one_target", [False, True])
def test_grouped_refolds_keep_templates_results_and_publication_separate(library, tmp_path, monkeypatch, fail_one_target):
    database, selector, targets, designs = library
    graph = pipeline_graph.upgrade_benchmark_refold_selection(pipeline(selector))
    assert pipeline_graph.upgrade_benchmark_refold_selection(graph) is graph
    if not fail_one_target:
        predictor = next(node for node in graph["nodes"] if node["id"] == "refold")
        predictor["data"]["execution"] = {"mode": "sharded", "batch_size": 1}
    parent = tmp_path / "campaign" / "grouped-test"
    parent.mkdir(parents=True)
    write_json(parent / "metadata.json", {"status": "queued", "job_type": "visual_pipeline"})
    write_json(parent / "input.json", {"params": {"pipeline_name": graph["name"]}})
    monkeypatch.setattr(runner, "create_job", lambda *args, **kwargs: SimpleNamespace(run_dir=parent))
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *args, **kwargs: None)
    monkeypatch.setattr(pipeline_graph, "app_home", lambda: tmp_path / "home")
    monkeypatch.setattr("mn_molecular_design_studio.molecular_database.app_home", lambda: tmp_path)
    monkeypatch.setattr("mn_molecular_design_studio.cluster.candidate_batches.actor", lambda *args, **kwargs: USER)
    monkeypatch.setattr("mn_molecular_design_studio.chaperone_adapter.worker_configuration", lambda: {})
    original_by_target_name = {row["metadata"]["benchmark_target_id"]: identifier for identifier, row in designs.items()}
    publication = benchmark_refolds.publish
    monkeypatch.setattr(benchmark_refolds, "publish", lambda *args, **kwargs: publication(*args, **kwargs, database=database))
    calls = []
    analyzed = {"ipsae": set(), "rosetta_metrics": set()}

    def submit(request, _parent, node, **kwargs):
        kind = node["data"]["kind"]
        params = request["parameters"]
        if kind == "prediction_af3_cuda":
            [task] = params["tasks"]
            original_id = task["source_candidate_id"]
            source_run = Path(task["source_run_dir"])
            [original] = runner._absolute_candidates({"run_dir": str(source_run),
                "candidates_jsonl": str(source_run / "artifacts/normalized_candidates/candidates.jsonl")})
            selected_template = task["structure_templates"][0]
            assert selected_template["query_chain_id"] == "A" and selected_template["template_chain_id"] == "B"
            target_metadata = original["raw_metadata"]["metadata"]["benchmark_target_id"]
            reference = next(target for target in targets.values() if target["metadata"]["target_id"] == target_metadata)
            assert selected_template["connected_target_reference"]["sha256"] == grouped.structures(reference)[0]["context"]["content_sha256"]
            assert original_id == original_by_target_name[target_metadata]
            calls.append(original_id)
            if fail_one_target and target_metadata == "example-2":
                raise ValueError("Simulated prediction failure")
            model = {**original, "parents": [original_id], "source_tool": "optimized_prediction_af3_cuda",
                     "stage": "complex_refolding", "raw_metadata": {"source_candidate": original}}
            rows = [{**model, "candidate_id": node["id"] + suffix, "metrics": {"ranking_score": score, "iptm": iptm}}
                    for suffix, score, iptm in [("-alternate", 0.4, 0.9), ("-best", 0.8, 0.6)]]
        else:
            [model] = runner._absolute_candidates({"run_dir": params["source_run_dir"], "candidates_jsonl": params["candidates_jsonl"]})
            assert model["metrics"]["ranking_score"] == 0.8
            analyzed[kind].add(model["candidate_id"])
            if kind == "ipsae":
                assert model["raw_metadata"]["analysis_design_pairing"]["status"] == "matched"
            row = {**model, "candidate_id": node["id"] + "-analysis", "parents": [model["candidate_id"]],
                   "source_tool": kind, "stage": "analysis",
                   "metrics": {"ipsae_min": 0.7} if kind == "ipsae" else {"rosetta_interface_dG": -5.0}}
            rows = [row]
        child = Path(runner._local_source(tmp_path, node["id"], rows)["run_dir"])
        write_json(child / "metadata.json", {"tool": kind, "status": "completed", "pipeline_parent_run_dir": str(parent)})
        return child

    monkeypatch.setattr(runner, "_submit", submit)
    run = runner.run_graph_pipeline(graph, graph["name"], USER["id"], PROJECT, reuse_completed=False)
    assert sorted(calls) == sorted(designs)
    result = read_json(run / "result.json")
    assert result["success"]
    assert result["outputs"]["comparison_status"] == ("partial" if fail_one_target else "completed")
    assert sorted(group["published"] for group in result["outputs"]["target_groups"]) == [int(not fail_one_target), 1]
    with (run / "artifacts/grouped_benchmark_features.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert {row["target_molecule_id"] for row in rows} == set(targets)
    assert {row["experimental_binding"] for row in rows} == {"True", "False"}
    assert {row["ipsae_min"] for row in rows if row["status"] != "prediction missing"} == {"0.7"}
    assert {row["rosetta_interface_dG"] for row in rows if row["status"] != "prediction missing"} == {"-5.0"}
    assert {row["model_count"] for row in rows if row["status"] != "prediction missing"} == {"2"}
    assert {row["candidate_id"] for row in rows if row["status"] != "prediction missing"} == analyzed["ipsae"] == analyzed["rosetta_metrics"]
    assert sum(row["status"] == "prediction missing" for row in rows) == int(fail_one_target)
    authored = read_json(run / "graph_snapshot.json")
    assert len(authored["nodes"]) == 7 and len(authored["edges"]) == 10
    state = read_json(run / "graph_execution.json")
    view = project_steps("campaign/grouped-test", {"task_group": "campaign", "run_id": "grouped-test"}, authored, state)
    assert len(view["steps"]) == 14 and len(view["target_groups"]) == 2
    saved = [group for group in database.groups(USER, project_id=PROJECT) if group["origin"].get("benchmark_refold")]
    assert {group["origin"]["target_molecule_id"] for group in saved} == {
        target_id for target_id, row in targets.items() if not fail_one_target or row["name"] == "example-1"
    }


def test_target_selector_includes_exact_matches_and_can_select_one_target(library, monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import grouped_dataset_inputs_ui

    database, selector, _, _ = library
    monkeypatch.setattr(grouped_dataset_inputs_ui, "MolecularDatabase", lambda: database)
    monkeypatch.setattr(grouped_dataset_inputs_ui, "actor", lambda *args, **kwargs: USER)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.grouped_dataset_inputs_ui import render
st.session_state["selection"] = render("groups", "bae0", "grouped-tests", {})
""").run()
    from test_pipeline_saved_inputs import _open, _use
    for field, name in (("target_dataset_id", "Example targets"), ("design_dataset_id", "Original complexes")):
        key = "groups-" + field
        _open(app, key)
        assert app.button(key=key+"-use").disabled
        app.text_input(key=key+"-find-dataset").set_value(name)
        _open(app, key)
        assert app.button(key=key+"-use").label == "Use dataset"
        _use(app, key)
        assert app.session_state[key+"-dataset-picked"] == {"group": selector[field]}
    assert not app.exception
    assert len(app.session_state["selection"]["groups"]) == 2
    prefix = f"groups-{selector['target_dataset_id']}-{selector['design_dataset_id']}"
    app.checkbox(key=prefix + "-all").uncheck().run()
    target_id = selector["groups"][0]["target_id"]
    app.multiselect(key=prefix + "-target-ids").select(target_id).run()
    assert not app.exception
    assert app.session_state["selection"]["groups"] == selector["groups"][:1]
