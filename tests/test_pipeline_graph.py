"""Visual graph contracts: dependency execution, immutable versions and reuse."""
import copy
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from mn_molecular_design_studio import pipeline_graph as graph
from mn_molecular_design_studio.engine.workflow_engine.workflows import graph_pipeline as runner


def node(kind, identifier):
    spec = graph.NODE_CATALOG[kind]
    return {"id": identifier, "type": "studio", "position": {"x": 0, "y": 0}, "data": {"kind":kind,"label":spec["label"],"params":{f["name"]:f["default"] for f in spec["fields"]}}}


def edge(source, target):
    return {"id": f"{source}-{target}", "source":source, "target":target,"sourceHandle":"out","targetHandle":"in"}


@pytest.mark.parametrize(("kind", "workflow", "refold"), [
    ("rfd4_cuda", "design.rfd4_proteina_cuda", True),
    ("rfd4_engine_cuda", "design.rfd4_proteina_engine_cuda", False),
])
def test_rfd4_cuda_nodes_share_generation_image_and_distinguish_openfold(kind, workflow, refold):
    from mn_molecular_design_studio.cluster.capabilities import requirements
    from mn_molecular_design_studio.engine.workflow_engine.workflows.rfd4_oracle import ORACLE_IMAGE

    params = node(kind, "design")["data"]["params"]
    request = runner.node_request(kind, {**params, "task": "unconditional"}, {}, "CUDA test")
    assert request["workflow"] == workflow
    assert request["parameters"]["options"]["refold"] is refold
    needed = requirements(request, installed_images={})
    assert "mn-rfd4-cuda:1063c96-cu128" in needed["images"]
    assert (ORACLE_IMAGE in needed["images"]) is refold
    assert any("openfold3/weights/" in path for path in needed["references"]) is refold


def test_rfd4_openbind_cuda_starter_uses_two_native_cuda_nodes(tmp_path, monkeypatch):
    from mn_molecular_design_studio.cluster.capabilities import requirements
    from mn_molecular_design_studio.native_cuda_prediction import IMAGE, required_references

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    template = graph.get_shared_pipeline_template("protein_design_rfd4_openbind_cuda")
    pipeline = graph.validate_graph(template["graph"])["graph"]
    target, generator, predictor, results = pipeline["nodes"]
    assert [row["data"]["kind"] for row in (target, generator, predictor, results)] == [
        "target", "rfd4_engine_cuda", "prediction_openbind0_cuda", "results",
    ]
    assert [(row["source"], row["target"]) for row in pipeline["edges"]] == [
        (target["id"], generator["id"]),
        (generator["id"], predictor["id"]),
        (predictor["id"], results["id"]),
    ]
    params = predictor["data"]["params"]
    assert params["num_recycles"] == 5
    assert not params["target_use_msa"] and not params["use_target_template"]
    needed = requirements({"graph": pipeline}, installed_images={})
    assert {"mn-rfd4-cuda:1063c96-cu128", IMAGE} <= set(needed["images"])
    assert set(needed["references"]) == set(required_references("openbind0"))
    assert "mn-rfd4-oracle:598acab-cu13" not in needed["images"]


def test_rfd4_cuda_structure_prediction_accepts_pipeline_protein_inputs():
    from mn_molecular_design_studio.cluster.capabilities import requirements
    from mn_molecular_design_studio.engine.workflow_engine.workflows.rfd4_oracle import ORACLE_IMAGE
    from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program
    from mn_molecular_design_studio.rfd4_proteina_input import CUDA_FOLDING_WORKFLOW

    pipeline, target = add_block(blank_program(), "target")
    pipeline, generator = add_block(pipeline, "rfd4_engine_cuda", source=target)
    pipeline, prediction = add_block(pipeline, "rfd4_fold_cuda", source=generator)
    assert any(edge["source"] == generator and edge["target"] == prediction for edge in pipeline["edges"])

    params = node("rfd4_fold_cuda", "prediction")["data"]["params"]
    request = runner.node_request("rfd4_fold_cuda", params, {"molecule_task": {
        "target_protein_sequences": "ACDEFG", "partner_protein_sequences": "HIKLMN",
    }}, "Native CUDA prediction")
    assert request["workflow"] == CUDA_FOLDING_WORKFLOW
    assert request["parameters"]["protein_sequences"] == "ACDEFG:HIKLMN"
    needed = requirements(request, installed_images={})
    assert "mn-rfd4-cuda:1063c96-cu128" in needed["images"]
    assert ORACLE_IMAGE not in needed["images"]


@pytest.mark.parametrize(("starter", "kind", "refold"), [
    ("protein_design_rfd4_native", "rfd4_full", True),
    ("protein_design_rfd4_external", "rfd4_engine", False),
])
def test_original_rfd4_starters_use_fixed_modes_without_a_preselected_predictor(tmp_path, monkeypatch, starter, kind, refold):
    from mn_molecular_design_studio.cluster.capabilities import requirements
    from mn_molecular_design_studio.engine.workflow_engine.workflows.rfd4_oracle import ORACLE_IMAGE
    from mn_molecular_design_studio.pipeline_blocks import canvas_cards, insert_block
    from mn_molecular_design_studio.rfd4_proteina_input import IMAGE

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    template = graph.get_shared_pipeline_template(starter)
    pipeline = graph.validate_graph(template["graph"])["graph"]
    assert [row["data"]["kind"] for row in pipeline["nodes"]] == ["target", kind, "results"]
    target, design, results = pipeline["nodes"]
    assert [(row["source"], row["target"]) for row in pipeline["edges"]] == [
        (target["id"], design["id"]), (design["id"], results["id"]),
    ]
    cards = canvas_cards(pipeline)
    assert "rfd4_full" in cards and "rfd4_engine" in cards and "rfd4" not in cards
    request = runner.node_request(kind, design["data"]["params"], {}, "Original RFD4 test")
    assert request["workflow"] == "design.rfd4_proteina"
    assert request["parameters"]["options"]["refold"] is refold
    needed = requirements({"graph": pipeline}, installed_images={})
    assert IMAGE in needed["images"]
    assert (ORACLE_IMAGE in needed["images"]) is refold
    if not refold:
        updated, _ = insert_block(pipeline, pipeline["edges"][1]["id"], "prediction_openbind0_cuda", "in")
        assert any(item["data"]["kind"] == "prediction_openbind0_cuda" for item in updated["nodes"])


def test_saved_original_rfd4_mode_is_preserved_and_engine_cannot_start_an_oracle():
    params = node("rfd4", "design")["data"]["params"]
    assert runner.node_request("rfd4", params, {}, "Legacy default")["parameters"]["options"]["refold"] is False
    params["options_json"] = '{"refold": true}'
    assert runner.node_request("rfd4", params, {}, "Legacy refold")["parameters"]["options"]["refold"] is True
    with pytest.raises(ValueError, match="matches the requested refolding mode"):
        runner.node_request("rfd4_engine", params, {}, "Conflicting mode")
    params["options_json"] = '{"apo": true}'
    with pytest.raises(ValueError, match="separate prediction node"):
        runner.node_request("rfd4_engine", params, {}, "Apo refold")


def test_auto_filter_target_profile_tracks_target_and_idr_design_spec():
    target = node("target", "target")
    generator = node("rfd4", "generator")
    collection = node("candidate_merge", "collection")
    acceptance = node("shared_filter", "acceptance")
    target["data"]["params"].update(target_pdb="target.cif")
    acceptance["data"]["params"]["target_type"] = "auto"
    nodes = {item["id"]: item for item in (target, generator, collection, acceptance)}
    incoming = {"target": [], "generator": ["target"], "collection": ["generator"],
                "acceptance": ["collection"]}
    assert graph.resolve_pipeline_target_type(nodes, incoming, "acceptance") == "structured"

    generator["data"]["params"].update(
        input_mode="condition_spec",
        condition_spec="idr_peptide_binder:\n  input: target.cif\n  conditions:\n    C_SEQ:\n      true: []\n",
    )
    assert graph.resolve_pipeline_target_type(nodes, incoming, "acceptance") == "fasta_idr"


def test_auto_filter_binder_profile_tracks_rfd4_task():
    target, generator = node("target", "target"), node("rfd4", "generator")
    collection, acceptance = node("candidate_merge", "collection"), node("shared_filter", "acceptance")
    nodes = {item["id"]: item for item in (target, generator, collection, acceptance)}
    incoming = {"target": [], "generator": ["target"], "collection": ["generator"],
                "acceptance": ["collection"]}
    acceptance["data"]["params"]["binder_format"] = "auto"
    generator["data"]["params"]["task"] = "protein_binder"
    assert graph.resolve_pipeline_binder_format(nodes, incoming, "acceptance") == "miniprotein"
    generator["data"]["params"]["task"] = "nanobody"
    assert graph.resolve_pipeline_binder_format(nodes, incoming, "acceptance") == "vhh"
    generator["data"]["params"]["task"] = "antibody"
    assert graph.resolve_pipeline_binder_format(nodes, incoming, "acceptance") is None


def test_shared_filter_preview_resolves_effective_rfd4_reference_thresholds():
    from mn_molecular_design_studio.pipeline_node_ui import _shared_filter_effective_policy

    target, generator = node("target", "target"), node("rfd4", "generator")
    collection, acceptance = node("candidate_merge", "collection"), node("shared_filter", "acceptance")
    target["data"]["params"]["target_pdb"] = "pdl1.cif"
    generator["data"]["params"]["task"] = "protein_binder"
    acceptance["data"]["params"].update(
        binder_format="auto", target_type="auto", policy_profile="auto",
        rules=[], informational_scores=[],
    )
    graph_data = {
        "nodes": [target, generator, collection, acceptance],
        "edges": [edge("target", "generator"), edge("generator", "collection"),
                  edge("collection", "acceptance")],
    }

    target_type, binder_format, source_tools, policy, error = _shared_filter_effective_policy(
        graph_data, "acceptance", acceptance["data"]["params"],
    )

    assert error is None
    assert target_type == "structured"
    assert binder_format == "miniprotein"
    assert source_tools == ["rfd4_proteina"]
    assert policy["reference_preset"]["source"]
    assert {(rule["metric_id"], rule["operator"], rule["value"])
            for rule in policy["mandatory_filters"]} == {
        ("rfd4_native_ptm", ">=", 0.55),
        ("rfd4_native_iptm", ">=", 0.70),
        ("rfd4_generator_interface_pae_norm31", "<=", 0.35),
        ("rfd4_interface_residues_4a", ">=", 7),
        ("rfd4_backbone_clashes_2_5a", "<=", 0),
    }


def test_target_picker_uses_input_memberships_and_separates_sequence_targets(tmp_path, monkeypatch):
    from mn_molecular_design_studio import auth
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from mn_molecular_design_studio.target_editor import _saved_protein_inputs

    monkeypatch.setattr(auth, "require_project_access", lambda *_: None)
    user = {"id": "owner", "role": "admin"}
    database = MolecularDatabase(tmp_path)

    def add(group, name, sequence, *, project="", kind="user_uploads", role="", sequence_only=False, block=None):
        group_id = database.create_group(user, group, project_id=project, import_method=kind)
        files = [{"name": "target.cif", "content": block}] if block else []
        with database.connection() as connection:
            return database._put(connection, group_id, {
                "name": name, "components": [{"type": "protein", "chain": "A", "sequence": sequence, "role": role}],
                "metadata": {"target_identity_type": "sequence_only"} if sequence_only else {}, "files": files,
            }, source_key=group, origin={"input_role": "target"} if role == "target" and kind == "tool_inputs" else {})

    reusable = add("My targets", "Reusable target", "ACDEFG", block=b"data_reusable\n")
    project_input = add("Campaign inputs", "Used target", "ACDEFA", project="selected", kind="tool_inputs",
                        role="target", block=b"data_used\n")
    add("Repeat import", "Used target", "ACDEFA", project="selected", role="target", block=b"data_used\n")
    add("Workflow outputs", "Output", "ACDEFA", project="selected", kind="tool_output", block=b"data_output\n")
    add("Imported designs", "Binder", "ACDEFC", project="selected", role="binder", block=b"data_binder\n")
    add("Validation", "Other project", "ACDEFD", project="validation", block=b"data_other\n")
    sequence = add("Sequence references", "Sequence target", "ACDEFE", project="selected", kind="tool_inputs",
                   role="target", sequence_only=True, block=b"data_idr_sequence_carrier\n")

    options = _saved_protein_inputs(database, user, project_id="selected")
    assert [item["molecule_id"] for item in options] == [project_input, reusable]
    assert [item["molecule_id"] for item in _saved_protein_inputs(database, user, project_id="selected", query="ACDEFA")] == [project_input]
    sequences = _saved_protein_inputs(database, user, project_id="selected", sequences=True)
    assert [(row["molecule_id"], row["sequence"]) for row in sequences] == [(sequence, "ACDEFE")]


def test_target_source_materializes_selected_database_structure_without_reimport(tmp_path, monkeypatch):
    from mn_molecular_design_studio import dataset_picker, target_editor
    from mn_molecular_design_studio.dataset_structure_input import DatasetFile

    structure_path = tmp_path / "saved-target.pdb"
    structure_path.write_text("TARGET STRUCTURE")
    option = DatasetFile("saved-target.pdb", structure_path, "mol-pdl1", "structure-pdl1")

    def choose(kind, label, **kwargs):
        assert kind == "structure" and kwargs["include_metadata"]
        return [(option, {"name": "PD-L1 benchmark"})]

    monkeypatch.setattr(dataset_picker, "choose", choose)

    source = target_editor.render_target_source(
        key_prefix="target-test", label="Target", owner_id="user-1", allow_cif=True,
        allow_saved_targets=True,
    )

    assert source.path == structure_path
    assert source.name == "PD-L1 benchmark"
    assert source.molecule_id == "mol-pdl1"
    assert source.structure_id == "structure-pdl1"


def test_rfd4_binder_campaign_legacy_template_is_generic_and_exposes_tile_settings():
    template_id = "rfd4_binder_acceptance_campaign"
    graph_data = graph.new_graph(template_id)
    plan = graph.validate_graph(graph_data)
    graph_data = plan["graph"]
    by_kind = {item["data"]["kind"]: item for item in plan["graph"]["nodes"]}

    assert graph.LEGACY_STARTER_TEMPLATES["RFD4 binder campaign · Native refold → automatic acceptance"] == template_id
    assert plan["order"] == ["target-0", "rfd4-1", "candidate_merge-2", "shared_filter-3", "campaign_stop-4", "results-5"]
    assert by_kind["target"]["data"]["params"]["target_pdb"] == ""
    assert by_kind["target"]["data"]["params"]["hotspots"] == ""
    assert by_kind["rfd4"]["data"]["params"]["input_mode"] == "guided"
    assert by_kind["rfd4"]["data"]["params"]["condition_spec"] == ""
    assert json.loads(by_kind["rfd4"]["data"]["params"]["options_json"]) == {"refold": True}
    assert by_kind["shared_filter"]["data"]["params"]["policy_profile"] == "auto"
    assert by_kind["shared_filter"]["data"]["params"]["binder_format"] == "auto"
    assert by_kind["shared_filter"]["data"]["params"]["target_type"] == "auto"
    assert by_kind["campaign_stop"]["data"]["params"]["designs_per_job"] == 50
    assert {item["name"] for item in graph.NODE_CATALOG["rfd4"]["fields"] if item["section"] == "basic"} >= {
        "task", "input_mode", "num_designs", "length_min", "length_max", "nsteps", "seed",
    }
    with pytest.raises(ValueError, match="Load a target structure"):
        graph.validate_graph(graph_data, require_inputs=True)

    target = by_kind["target"]["data"]["params"]
    target["target_pdb"] = "structured-target.cif"
    structured = graph.validate_graph(graph_data)["campaign_stops"]["campaign_stop-4"]["campaign"]
    assert structured["validation_stages"][0]["acceptance_policy"]["target_type"] == "structured"
    by_kind["rfd4"]["data"]["params"].update(
        task="nanobody", input_mode="condition_spec",
        condition_spec="idr_peptide_binder:\n  input: structured-target.cif\n  conditions:\n    C_SEQ:\n      true:\n        - select: sel('A')\n",
    )
    idr = graph.validate_graph(graph_data)["campaign_stops"]["campaign_stop-4"]["campaign"]
    policy = idr["validation_stages"][0]["acceptance_policy"]
    assert policy["target_type"] == "fasta_idr"
    assert policy["binder_format"] == "vhh"


def test_foundry_template_has_explicit_generation_sequence_and_prediction():
    plan=graph.validate_graph(graph.new_graph())
    kinds = [n["data"]["kind"] for n in plan["graph"]["nodes"]]
    assert kinds == ["target", "rfd3", "foundry_mpnn", "rf3", "results"]
    assert len(plan["order"]) == 5


def test_ipsae_analysis_accepts_design_only_and_design_to_cofold_inputs():
    from mn_molecular_design_studio.pipeline_node_ui import _analysis_input_profile

    for include_cofolder, expected_label in ((False, "Design structures / sequences"),
                                             (True, "Design → cofold path")):
        nodes = [node("target", "target"), node("rfd4", "design"),
                 node("ipsae", "analysis"), node("results", "results")]
        edges = [edge("target", "design")]
        if include_cofolder:
            nodes.insert(2, node("boltz2", "cofold"))
            edges.extend([edge("design", "cofold"), edge("cofold", "analysis")])
        else:
            edges.append(edge("design", "analysis"))
        edges.append(edge("analysis", "results"))
        draft = graph.new_graph("blank")
        draft["nodes"], draft["edges"] = nodes, edges
        validated = graph.validate_graph(draft)
        assert "analysis" in validated["order"]
        assert _analysis_input_profile(validated["graph"], "analysis")[0] == expected_label


def test_ipsae_accepts_separate_design_and_cofold_inputs_and_profiles_identity_join():
    from mn_molecular_design_studio.pipeline_node_ui import _analysis_input_profile

    g = graph.new_graph("blank")
    g["nodes"] = [node(kind, identifier) for kind, identifier in [
        ("target", "target"), ("rfd4", "design"), ("boltz2", "cofold"),
        ("ipsae", "analysis"), ("results", "results"),
    ]]
    g["edges"] = [edge("target", "design"), edge("design", "cofold"),
                  edge("design", "analysis"), edge("cofold", "analysis"), edge("analysis", "results")]
    validated = graph.validate_graph(g)
    assert _analysis_input_profile(validated["graph"], "analysis")[0] == \
        "Separate design + cofold inputs · matched by candidate identity"


def test_ipsae_fanin_joins_by_exact_candidate_lineage_and_marks_unmatched(tmp_path, design_source_factory):
    source_dir, design = design_source_factory()
    design = copy.deepcopy(design)
    design.update(candidate_id="rfd4-design-1", stage="generation.backbone_sequence",
                  complex_pdb=str(source_dir / "designed.cif"), binder_chains=["B"], target_chains=["A"])
    unrelated = copy.deepcopy(design)
    unrelated["candidate_id"] = "other-design"
    cofolded = copy.deepcopy(design)
    cofolded.update(candidate_id="of3-prediction-1", stage="complex_refolding",
                     parents=[design["candidate_id"]],
                     raw_metadata={"source_candidate": {**design, "candidate_id": "stale-lineage"}})
    orphan = copy.deepcopy(cofolded)
    unrelated_prediction_structure = tmp_path / "orphan.cif"
    unrelated_prediction_structure.write_text("prediction")
    orphan.update(candidate_id="of3-orphan", parents=["missing-design"], complex_pdb=str(unrelated_prediction_structure),
                  raw_metadata={"source_candidate": {**design, "candidate_id": "stale-lineage"},
                                "design_structure_path": str(source_dir / "designed.cif")})

    design_output = runner._local_source(tmp_path, "design", [design, unrelated])
    cofold_output = runner._local_source(tmp_path, "cofold", [cofolded, orphan])
    nodes = {"design": node("rfd4", "design"), "cofold": node("boltz2", "cofold")}
    joined = runner._ipsae_design_cofold_inputs(
        tmp_path, "analysis", ["design", "cofold"], [design_output, cofold_output], nodes)
    rows = runner._absolute_candidates(joined)
    matched, unmatched = rows

    assert matched["candidate_id"] == "of3-prediction-1"
    assert matched["raw_metadata"]["analysis_design_pairing"]["status"] == "matched"
    assert matched["raw_metadata"]["source_candidate"]["candidate_id"] == "rfd4-design-1"
    assert unmatched["raw_metadata"]["analysis_design_pairing"]["status"] == "unmatched"
    assert "source_candidate" not in unmatched["raw_metadata"]
    assert unmatched["raw_metadata"]["unmatched_upstream_source_candidate"]["candidate_id"] == "stale-lineage"
    assert joined["analysis_input_join"]["matched_count"] == 1
    assert joined["analysis_input_join"]["unmatched_count"] == 1
    from mn_molecular_design_studio.engine.workflow_engine.workflows.analysis import _candidate_design_reference
    assert _candidate_design_reference(Path(tmp_path), unmatched) == (None, [])


def test_graph_routes_rfd4_and_independent_cofold_to_ipsae(monkeypatch, tmp_path, design_source_factory):
    from types import SimpleNamespace
    from mn_molecular_design_studio import workspace

    source_dir, base = design_source_factory()
    pipeline_run = tmp_path / "pipeline"
    pipeline_run.mkdir()
    (pipeline_run / "metadata.json").write_text(json.dumps({"status": "queued", "job_type": "visual_pipeline"}))
    (pipeline_run / "input.json").write_text(json.dumps({"tool": "visual_pipeline", "params": {"pipeline_name": "rfd4-of3-analysis"}}))
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *args, **kwargs: None)
    monkeypatch.setattr(graph, "app_home", lambda: tmp_path / "home")
    monkeypatch.setattr(runner, "create_job", lambda *args, **kwargs: SimpleNamespace(run_dir=pipeline_run))

    g = graph.new_graph("blank")
    g["nodes"] = [node(kind, identifier) for kind, identifier in [
        ("target", "target"), ("rfd4", "design"), ("boltz2", "cofold"),
        ("ipsae", "analysis"), ("results", "results"),
    ]]
    next(item for item in g["nodes"] if item["id"] == "target")["data"]["params"].update(
        target_pdb=str(source_dir / "designed.cif"), target_chains="A")
    g["edges"] = [edge("target", "design"), edge("design", "cofold"),
                  edge("design", "analysis"), edge("cofold", "analysis"), edge("analysis", "results")]

    captured = {}
    original_request = runner.node_request

    def node_request(kind, params, input_source, name):
        if kind == "ipsae":
            captured["analysis_rows"] = runner._absolute_candidates(input_source)
            return {"workflow": graph.NODE_CATALOG[kind]["workflow"], "parameters": {
                "source_run_dir": input_source["run_dir"], "candidates_jsonl": input_source["candidates_jsonl"],
                "job_name": name,
            }}
        return {"workflow": graph.NODE_CATALOG[kind]["workflow"], "parameters": {
            "source_run_dir": input_source.get("run_dir", ""),
            "candidates_jsonl": input_source.get("candidates_jsonl", ""),
        }}

    monkeypatch.setattr(runner, "node_request", node_request)
    submitted = []

    def submit(request, parent, current_node, **kwargs):
        kind = current_node["data"]["kind"]
        submitted.append(kind)
        child = tmp_path / f"child-{kind}"
        child.mkdir()
        if kind == "ipsae":
            result = {"success": True, "outputs": {"tool_status": {"ipsae": {"success": True}}}}
        else:
            candidate = copy.deepcopy(base)
            candidate.update(
                candidate_id="rfd4-design-1" if kind == "rfd4" else "of3-prediction-1",
                complex_pdb=str(source_dir / "designed.cif"),
                stage="generation.backbone_sequence" if kind == "rfd4" else "complex_refolding",
                parents=[] if kind == "rfd4" else ["rfd4-design-1"],
            )
            normalized = child / "artifacts/normalized_candidates"
            normalized.mkdir(parents=True)
            (normalized / "candidates.jsonl").write_text(json.dumps(candidate) + "\n")
            result = {"success": True}
        (child / "metadata.json").write_text(json.dumps({
            "status": "completed", "job_code": kind, "task_group": "test",
            "pipeline_parent_run_dir": str(parent),
        }))
        (child / "result.json").write_text(json.dumps(result))
        (child / "input.json").write_text(json.dumps({"params": {}}))
        return child

    monkeypatch.setattr(runner, "_submit", submit)
    try:
        result_dir = runner.run_graph_pipeline(g, "rfd4-of3-analysis", "owner", "project")
    finally:
        monkeypatch.setattr(runner, "node_request", original_request)

    assert submitted == ["rfd4", "boltz2", "ipsae"]
    row = captured["analysis_rows"][0]
    assert row["candidate_id"] == "of3-prediction-1"
    assert row["raw_metadata"]["source_candidate"]["candidate_id"] == "rfd4-design-1"
    assert row["raw_metadata"]["analysis_design_pairing"]["status"] == "matched"
    results = json.loads((result_dir / "result.json").read_text())
    assert results["success"] is True


def test_supported_campaign_tile_settings_survive_graph_validation_and_use_normal_workflow_requests():
    from mn_molecular_design_studio.distributed_campaign_config_ui import _default_validation_stages

    campaign = {
        "enabled": True,
        "accepted_target": 2,
        "max_attempts": 6,
        "acceptance_level": "validated",
        "batch_size": 1,
        "max_concurrent_batches": 2,
        "max_concurrent_validations": 3,
        "workstation_selection": "eligible",
        "gpu_selection": "auto",
        "validation_stages": _default_validation_stages(),
    }
    target = node("target", "target-1")
    target["data"]["params"].update(target_pdb="/tmp/pd-l1.pdb", target_chains="A")
    generator = node("rfd4", "rfd4-1")
    generator["data"]["params"]["distributed_campaign"] = copy.deepcopy(campaign)
    saved_graph = graph.clean_graph({
        "schema_version": graph.SCHEMA,
        "id": "a" * 32,
        "name": "Retained campaign fixture",
        "nodes": [target, generator],
        "edges": [edge("target-1", "rfd4-1")],
        "viewport": {"x": 0, "y": 0, "zoom": 1},
    })
    saved_node = next(item for item in saved_graph["nodes"] if item["id"] == "rfd4-1")
    assert saved_node["data"]["params"]["distributed_campaign"]["generator_id"] == "rfd4_proteina"
    assert saved_node["data"]["params"]["distributed_campaign"]["max_concurrent_batches"] == 2
    assert saved_node["data"]["params"]["distributed_campaign"]["max_concurrent_validations"] == 3

    request = runner.node_request(
        "rfd4", saved_node["data"]["params"],
        {"target": {"target_pdb": "/tmp/pd-l1.pdb", "target_chains": ["A"], "hotspots": "A40"}},
        "RFD4 tile campaign",
    )
    assert request["workflow"] == "design.rfd4_proteina"
    assert request["parameters"]["distributed_campaign"]["generator_id"] == "rfd4_proteina"
    assert request["parameters"]["distributed_campaign"]["accepted_target"] == 2
    assert request["parameters"].get("batch_size", 1) == 1


def test_bindcraft2_campaign_tile_keeps_authoritative_native_policy():
    campaign = {
        "enabled": True,
        "accepted_target": 1,
        "max_attempts": 2,
        "acceptance_level": "native",
        "batch_size": 1,
        "max_concurrent_batches": 2,
        "max_concurrent_validations": 3,
        "workstation_selection": "auto",
        "gpu_selection": "auto",
        "validation_stages": [],
    }
    target = node("target", "target-1")
    bindcraft = node("bindcraft2", "bindcraft2-1")
    bindcraft["data"]["params"]["distributed_campaign"] = campaign
    cleaned = graph.clean_graph({
        "schema_version": graph.SCHEMA,
        "id": "c" * 32,
        "name": "BindCraft campaign fixture",
        "nodes": [target, bindcraft], "edges": [edge("target-1", "bindcraft2-1")],
        "viewport": {"x": 0, "y": 0, "zoom": 1},
    })
    params = next(item["data"]["params"] for item in cleaned["nodes"] if item["data"]["kind"] == "bindcraft2")
    request = runner.node_request("bindcraft2", params,
        {"target": {"target_pdb": "/tmp/pd-l1.pdb", "target_chains": ["A"]}},
        "BindCraft2 tile campaign")
    assert request["workflow"] == "design.bindcraft2"
    assert request["parameters"]["distributed_campaign"]["generator_id"] == "bindcraft2"
    assert request["parameters"]["distributed_campaign"]["acceptance_level"] == "native"


@pytest.mark.parametrize("mode", ["native_complete", "native_comparative", "modular_design"])
def test_shared_objective_normalizes_two_generator_branches_with_common_target_and_metrics(mode):
    from mn_molecular_design_studio.distributed_campaign_config_ui import _default_validation_stages

    target = node("target", "target")
    bindcraft = node("bindcraft2", "bindcraft")
    rfd4 = node("rfd4", "rfd4")
    results = node("results", "results")
    saved = graph.validate_graph({
        "schema_version": graph.SCHEMA, "id": "d" * 32, "name": "Shared objective",
        "workflow_mode": mode, "nodes": [target, bindcraft, rfd4, results],
        "edges": [edge("target", "bindcraft"), edge("target", "rfd4"),
                  edge("bindcraft", "results"), edge("rfd4", "results")],
        "shared_campaign": {
            "enabled": True, "generator_nodes": ["bindcraft", "rfd4"],
            "accepted_target": 3, "max_attempts": 12,
            "max_concurrent_jobs": 4, "max_concurrent_generation_jobs": 3,
            "max_concurrent_validations": 2,
            "validation_stages": _default_validation_stages(),
            "generator_limits": {"rfd4": {"max_attempts": 5, "max_concurrent_generation_jobs": 1}},
        },
        "viewport": {"x": 0, "y": 0, "zoom": 1},
    })["graph"]
    shared = saved["shared_campaign"]
    assert shared["accepted_target"] == 3
    assert shared["generator_nodes"] == ["bindcraft", "rfd4"]
    assert shared["generator_limits"]["rfd4"]["max_attempts"] == 5
    assert "bindcraft" not in shared["generator_limits"]
    assert shared["workstation_selection"] == "auto"
    assert shared["validation_stages"][0]["parameters"]["engine"] == "boltz2"
    edited = copy.deepcopy(saved)
    edited["shared_campaign"]["max_concurrent_generation_jobs"] = 1
    edited["shared_campaign"]["generator_limits"] = {}
    assert graph.validate_graph(edited)["graph"]["shared_campaign"]["generator_limits"] == {}
    edited["shared_campaign"]["workstation_selection"] = "local"
    assert graph.validate_graph(edited)["graph"]["shared_campaign"]["workstation_selection"] == "local"
    edited["shared_campaign"]["workstation_selection"] = "unsupported"
    with pytest.raises(ValueError, match="workstation_selection"):
        graph.validate_graph(edited)


@pytest.mark.parametrize("mode,kinds", [
    ("native_complete", ("bindcraft2", "boltzgen")),
    ("native_comparative", ("bindcraft2", "pxdesign_pipeline")),
    ("modular_design", ("rfd3", "genie3")),
])
def test_generated_shared_objective_accepts_registered_fixed_size_native_branches(mode, kinds):
    target = node("target", "target")
    branches = [node(kind, f"design-{index}") for index, kind in enumerate(kinds)]
    results = node("results", "results")
    data = {
        "schema_version": graph.SCHEMA, "id": "f" * 32, "name": "Generated objective",
        "workflow_mode": mode, "nodes": [target, *branches, results],
        "edges": [edge("target", branch["id"]) for branch in branches]
                + [edge(branch["id"], "results") for branch in branches],
        "shared_campaign": {
            "enabled": True, "objective_type": "generated",
            "generator_nodes": [branch["id"] for branch in branches],
            "generated_target": 2, "max_attempts": 20,
            "max_concurrent_jobs": 4, "max_concurrent_generation_jobs": 3,
            "max_concurrent_validations": 2, "validation_stages": [],
        },
        "viewport": {"x": 0, "y": 0, "zoom": 1},
    }
    validated = graph.validate_graph(data)["graph"]
    assert validated["shared_campaign"]["objective_type"] == "generated"
    assert validated["shared_campaign"]["generated_target"] == 2
    assert validated["shared_campaign"]["accepted_target"] is None
    assert validated["shared_campaign"]["generator_nodes"] == [branch["id"] for branch in branches]


def test_generated_campaign_runs_filters_reviews_and_exports_through_graph_results(
    tmp_path, monkeypatch, design_source_factory,
):
    from mn_molecular_design_studio import candidate_pipeline, candidate_sets
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json, write_json
    from mn_molecular_design_studio.workflow_modes import capability
    from mn_molecular_design_studio import workspace

    target_run, _ = design_source_factory(tmp_path / 'target-source')
    parent = tmp_path / 'generated-campaign'
    parent.mkdir()
    write_json(parent / 'metadata.json', {'status': 'queued', 'job_type': 'visual_pipeline'})
    write_json(parent / 'input.json', {'params': {'pipeline_name': 'Generated PD-L1 fixture'}})
    monkeypatch.setattr(graph, 'app_home', lambda: tmp_path / 'studio-home')
    monkeypatch.setattr(workspace, 'mark_studio_job', lambda *args, **kwargs: None)
    monkeypatch.setattr(runner, 'create_job', lambda *args, **kwargs: SimpleNamespace(run_dir=parent))
    monkeypatch.setattr(candidate_pipeline, 'preflight', lambda *args, **kwargs: None)

    target = node('target', 'target')
    target['data']['params'].update(target_pdb=str(target_run / 'designed.cif'), target_chains='A')
    generators = [node(kind, identifier) for kind, identifier in (
        ('rfd3', 'generator-rfd3'), ('genie3', 'generator-genie3'),
    )]
    for generator in generators:
        count_field = capability(generator['data']['kind'])['design_count_field']
        generator['data']['params'][count_field] = 2
    collection = node('candidate_merge', 'collection')
    scientific_filter = node('shared_filter', 'scientific-filter')
    scientific_filter['data']['params']['rules'] = [{
        'field': 'common.confidence.generator.complex.iptm', 'operator': '>=', 'value': 0.6,
    }]
    results = node('results', 'results')
    graph_data = {
        'schema_version': graph.SCHEMA, 'id': 'a' * 32, 'name': 'Generated PD-L1 fixture',
        'workflow_mode': 'modular_design',
        'nodes': [target, *generators, collection, scientific_filter, results],
        'edges': [*(edge('target', generator['id']) for generator in generators),
                  *(edge(generator['id'], 'collection') for generator in generators),
                  edge('collection', 'scientific-filter'), edge('scientific-filter', 'results')],
        'shared_campaign': {
            'enabled': True, 'objective_type': 'generated',
            'generator_nodes': [generator['id'] for generator in generators],
            'generated_target': 4, 'max_attempts': 4,
            'max_concurrent_jobs': 2, 'max_concurrent_generation_jobs': 2,
            'max_concurrent_validations': 1, 'validation_stages': [],
            'generator_limits': {generator['id']: {'target_count': 2} for generator in generators},
        },
        'viewport': {'x': 0, 'y': 0, 'zoom': 1},
    }
    submissions = []

    def submit(request, graph_parent, branch, **kwargs):
        kind = branch['data']['kind']
        outputs = target_run / ('native-output-' + branch['id'])
        (outputs / 'artifacts/normalized_candidates').mkdir(parents=True)
        native_rows = [{
            'candidate_id': f"{branch['id']}-native-{index}", 'source_tool': capability(kind)['tool'],
            'stage': 'generation.backbone_sequence', 'binder_sequence': 'KLMNP',
            'complex_pdb': str(target_run / 'designed.cif'), 'target_pdb': str(target_run / 'designed.cif'),
            'target_chains': ['A'], 'binder_chains': ['B'],
            'metrics': {'native_pass_filters': True, 'iptm': iptm}, 'raw_metadata': {},
        } for index, iptm in enumerate((0.85, 0.35))]
        (outputs / 'artifacts/normalized_candidates/candidates.jsonl').write_text(
            ''.join(json.dumps(row) + '\n' for row in native_rows))
        write_json(outputs / 'metadata.json', {'status': 'completed', 'tool': capability(kind)['tool'],
            'job_code': f'{kind}-1', 'pipeline_parent_run_dir': str(graph_parent)})
        write_json(outputs / 'input.json', {'params': request['parameters']})
        write_json(outputs / 'result.json', {'success': True, 'metrics': {'candidate_count': 2}})
        submissions.append(branch['id'])
        return outputs

    monkeypatch.setattr(runner, '_submit', submit)

    run = runner.run_graph_pipeline(graph_data, 'Generated PD-L1 fixture', 'owner', 'project', reuse_completed=False)
    result = read_json(run / 'result.json')
    ledger = read_json(run / 'artifacts/shared_campaign/ledger.json')
    summary = result['outputs']['workflow_summary']['shared_campaign']
    rows = result['outputs']['candidates']
    assert result['success'] is True
    assert len(rows) == 4  # Failed candidates remain in review Results.
    assert set(submissions) == {generator['id'] for generator in generators}
    assert summary['generated_designs'] == 4 and summary['status'] == 'target_reached'
    assert summary['generated_native_pass'] == 4
    assert summary['scientifically_passing_designs'] == 2
    assert summary['scientifically_rejected_designs'] == 2
    assert summary['scheduler_jobs'] == 2 and summary['scheduler_jobs_active'] == 0
    assert summary['compute_seconds'] is None
    assert len(ledger['participants']) == 4 and len(ledger['evaluations']) == 4
    for generator in generators:
        branch_summary = summary['per_generator'][generator['id']]
        assert branch_summary['candidates_generated'] == 2
        assert branch_summary['scientifically_passing_designs'] == 1
        assert branch_summary['scientifically_rejected_designs'] == 1
    assert all(candidate_sets.metadata(row)['shared_filter']['status'] in {'passed', 'failed'} for row in rows)
    assert (run / 'artifacts/normalized_candidates/final_evidence.csv').is_file()
    assert (run / 'artifacts/candidate_set/manifest.json').is_file()


def test_shared_objective_rejects_different_target_and_incompatible_downstream_policy():
    from mn_molecular_design_studio.distributed_campaign_config_ui import _default_validation_stages

    target_a, target_b = node("target", "target-a"), node("target", "target-b")
    bindcraft, rfd4, results = node("bindcraft2", "bindcraft"), node("rfd4", "rfd4"), node("results", "results")
    common = {"enabled": True, "generator_nodes": ["bindcraft", "rfd4"], "accepted_target": 1,
              "max_attempts": 3, "max_concurrent_jobs": 2, "max_concurrent_generation_jobs": 2,
              "max_concurrent_validations": 2, "validation_stages": _default_validation_stages()}
    graph_data = {"schema_version": graph.SCHEMA, "id": "e" * 32, "name": "Incompatible shared objective",
                  "nodes": [target_a, target_b, bindcraft, rfd4, results],
                  "edges": [edge("target-a", "bindcraft"), edge("target-b", "rfd4"),
                            edge("bindcraft", "results"), edge("rfd4", "results")],
                  "shared_campaign": common, "viewport": {"x": 0, "y": 0, "zoom": 1}}
    with pytest.raises(ValueError, match="same target structure"):
        graph.validate_graph(graph_data)

    incompatible = copy.deepcopy(graph_data)
    incompatible["nodes"] = [item for item in incompatible["nodes"] if item["id"] != "target-b"]
    incompatible["edges"] = [edge("target-a", "bindcraft"), edge("target-a", "rfd4"),
                              edge("bindcraft", "results"), edge("rfd4", "results")]
    branch_stages = _default_validation_stages()
    branch_stages[0]["rules"] = [{"field": "iptm", "operator": ">=", "value": 0.75}]
    bindcraft = next(item for item in incompatible["nodes"] if item["id"] == "bindcraft")
    bindcraft["data"]["params"]["distributed_campaign"] = {
        "enabled": True, "accepted_target": 1, "max_attempts": 3,
        "acceptance_level": "validated", "validation_stages": branch_stages,
    }
    with pytest.raises(ValueError, match="differ from the shared"):
        graph.validate_graph(incompatible)


@pytest.mark.parametrize("objective_type", ["accepted", "time"])
def test_graph_runner_injects_one_shared_campaign_context_into_normal_branch_requests(tmp_path, monkeypatch, design_source_factory, objective_type):
    from mn_molecular_design_studio import workspace
    from mn_molecular_design_studio.distributed_campaign_config_ui import _default_validation_stages

    source, template_candidate = design_source_factory()
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *args, **kwargs: None)
    monkeypatch.setattr(graph, "app_home", lambda: tmp_path / "studio-home")
    parent = tmp_path / "graph-parent"
    parent.mkdir()
    (parent / "metadata.json").write_text(json.dumps({"status": "queued", "job_type": "visual_pipeline"}))
    (parent / "input.json").write_text(json.dumps({"params": {"pipeline_name": "Shared graph"}}))
    monkeypatch.setattr(runner, "create_job", lambda *args, **kwargs: SimpleNamespace(run_dir=parent))

    target = node("target", "target")
    target["data"]["params"].update(target_pdb=str(source / "designed.cif"), target_chains="A")
    bindcraft, rfd4, results = node("bindcraft2", "bindcraft"), node("rfd4", "rfd4"), node("results", "results")
    graph_data = {
        "schema_version": graph.SCHEMA, "id": "9" * 32, "name": "Shared graph",
        "workflow_mode": "native_comparative",
        "nodes": [target, bindcraft, rfd4, results],
        "edges": [edge("target", "bindcraft"), edge("target", "rfd4"),
                  edge("bindcraft", "results"), edge("rfd4", "results")],
        "shared_campaign": {
            "enabled": True, "generator_nodes": ["bindcraft", "rfd4"],
            "accepted_target": 1, "max_attempts": 4,
            "max_concurrent_jobs": 2, "max_concurrent_generation_jobs": 2,
            "max_concurrent_validations": 1, "validation_stages": _default_validation_stages(),
        },
        "viewport": {"x": 0, "y": 0, "zoom": 1},
    }
    if objective_type == "time":
        graph_data['shared_campaign'].update(objective_type='time', max_runtime_seconds=300, validation_stages=[])
        graph_data['shared_campaign'].pop('accepted_target')
    requests = []
    children = []

    def submit(request, graph_parent, current_node, **kwargs):
        requests.append(copy.deepcopy(request))
        child = tmp_path / f"child-{current_node['id']}"
        child.mkdir()
        candidate = copy.deepcopy(template_candidate)
        candidate.update(candidate_id=f"{current_node['id']}-candidate", binder_sequence=(
            "ACDEFGHIKLMNPQRSTVWY" if current_node["id"] == "bindcraft" else "MNPQRSTVWYACDEFGHIKL"
        ))
        normalized = child / "artifacts/normalized_candidates"
        normalized.mkdir(parents=True)
        (normalized / "candidates.jsonl").write_text(json.dumps(candidate) + "\n")
        (child / "input.json").write_text(json.dumps({"params": request.get("parameters", {})}))
        (child / "metadata.json").write_text(json.dumps({"status": "completed", "job_code": child.name}))
        (child / "result.json").write_text(json.dumps({"success": True, "metrics": {}}))
        children.append(child)
        return child

    monkeypatch.setattr(runner, "_submit", submit)
    result = runner.run_graph_pipeline(graph_data, "shared-graph", "owner", "project", reuse_completed=False)

    assert [request["parameters"]["distributed_campaign"]["_shared_objective"]["generator_node"]
            for request in requests] == ["bindcraft", "rfd4"]
    assert all(request["parameters"]["distributed_campaign"]["accepted_target"] == (None if objective_type == "time" else 1) for request in requests)
    if objective_type == "time":
        assert all(request["parameters"]["distributed_campaign"]["validation_stages"] == [] for request in requests)
        assert len({request["parameters"]["distributed_campaign"]["deadline_at"] for request in requests}) == 1
    assert all(request["parameters"]["distributed_campaign"]["workstation_selection"] == "auto" for request in requests)
    shared_path = result / "artifacts/shared_campaign/ledger.json"
    assert shared_path.is_file()
    state = json.loads(shared_path.read_text())
    assert state["config"]["generator_nodes"] == ["bindcraft", "rfd4"]


def test_shared_objective_results_preserve_successful_branch_when_other_generator_fails(
    tmp_path, monkeypatch, design_source_factory,
):
    from mn_molecular_design_studio import workspace
    from mn_molecular_design_studio.distributed_campaign_config_ui import _default_validation_stages

    source, template_candidate = design_source_factory()
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *args, **kwargs: None)
    monkeypatch.setattr(graph, "app_home", lambda: tmp_path / "studio-home")
    parent = tmp_path / "graph-parent"
    parent.mkdir()
    (parent / "metadata.json").write_text(json.dumps({"status": "queued", "job_type": "visual_pipeline"}))
    (parent / "input.json").write_text(json.dumps({"params": {"pipeline_name": "Shared partial Results"}}))
    monkeypatch.setattr(runner, "create_job", lambda *args, **kwargs: SimpleNamespace(run_dir=parent))

    target = node("target", "target")
    target["data"]["params"].update(target_pdb=str(source / "designed.cif"), target_chains="A")
    bindcraft, rfd4, results = node("bindcraft2", "bindcraft"), node("rfd4", "rfd4"), node("results", "results")
    graph_data = {
        "schema_version": graph.SCHEMA, "id": "8" * 32, "name": "Shared partial Results",
        "workflow_mode": "native_comparative",
        "nodes": [target, bindcraft, rfd4, results],
        "edges": [edge("target", "bindcraft"), edge("target", "rfd4"),
                  edge("bindcraft", "results"), edge("rfd4", "results")],
        "shared_campaign": {
            "enabled": True, "generator_nodes": ["bindcraft", "rfd4"],
            "accepted_target": 1, "max_attempts": 2,
            "max_concurrent_jobs": 1, "max_concurrent_generation_jobs": 1,
            "max_concurrent_validations": 1,
            "validation_stages": _default_validation_stages(),
        },
        "viewport": {"x": 0, "y": 0, "zoom": 1},
    }

    def submit(_request, _parent, current_node, **_kwargs):
        if current_node["id"] == "bindcraft":
            raise RuntimeError("simulated BindCraft branch startup failure")
        child = tmp_path / "child-rfd4"
        child.mkdir()
        (child / "designed.cif").write_bytes((source / "designed.cif").read_bytes())
        candidate = copy.deepcopy(template_candidate)
        candidate["candidate_id"] = "rfd4-candidate"
        normalized = child / "artifacts/normalized_candidates"
        normalized.mkdir(parents=True)
        (normalized / "candidates.jsonl").write_text(json.dumps(candidate) + "\n")
        (child / "input.json").write_text(json.dumps({"params": {}}))
        (child / "metadata.json").write_text(json.dumps({"status": "completed", "job_code": "RFD4"}))
        (child / "result.json").write_text(json.dumps({"success": True, "metrics": {}}))
        return child

    monkeypatch.setattr(runner, "_submit", submit)
    result_dir = runner.run_graph_pipeline(graph_data, "shared-partial-results", "owner", "project", reuse_completed=False)

    result = json.loads((result_dir / "result.json").read_text())
    results_node = result["outputs"]["pipeline_nodes"]["results"]
    assert result["success"] is True
    assert result["metrics"]["candidate_count"] == 1
    assert result["outputs"]["comparison_status"] == "partial"
    assert results_node["status"] == "completed"
    assert results_node["partial"] is True
    assert results_node["output"]["candidate_count"] == 1
    assert results_node["output"]["partial_pool"]["missing_branches"] == ["bindcraft"]


def test_shared_campaign_child_is_started_after_graph_lineage_is_persisted(tmp_path, monkeypatch):
    from mn_molecular_design_studio import workspace
    from mn_molecular_design_studio.engine.workflow_engine.core import local_worker
    from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    parent, child = tmp_path / "graph-parent", tmp_path / "shared-child"
    parent.mkdir(); child.mkdir()
    (parent / "input.json").write_text(json.dumps({"params": {"pipeline_name": "Shared graph"}}))
    (parent / "metadata.json").write_text(json.dumps({"studio_development_mode": True}))
    (child / "metadata.json").write_text(json.dumps({"status": "queued", "job_code": "child"}))
    submitted, started = [], []

    def submit(path, *, defer_dispatch=False):
        from mn_molecular_design_studio.engine.workflow_engine.core.jobs import _SUBMISSION_TAGS

        submitted.append((json.loads(Path(path).read_text()), defer_dispatch))
        metadata = json.loads((child / "metadata.json").read_text())
        metadata.update(_SUBMISSION_TAGS.get())
        (child / "metadata.json").write_text(json.dumps(metadata))
        return {"job": {"run_dir": str(child)}}

    def start(run_dir):
        metadata = json.loads((Path(run_dir) / "metadata.json").read_text())
        started.append(metadata)

    monkeypatch.setattr(workflow_automation, "submit_workflow_request", submit)
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *args, **kwargs: None)
    monkeypatch.setattr(local_worker, "spawn_worker_for_run", start)
    request = {"workflow": "design.bindcraft2", "parameters": {"distributed_campaign": {
        "enabled": True,
        "_shared_objective": {"ledger_path": str(parent / "artifacts/shared_campaign/ledger.json"), "generator_node": "bindcraft"},
    }}}

    assert runner._submit(
        request, parent, {"id": "bindcraft"}, owner_id="owner", project_id="project", gpu_device="all",
    ) == child
    assert len(submitted) == 1 and submitted[0][1] is True
    assert len(started) == 1
    assert started[0]["pipeline_parent_run_dir"] == str(parent)
    assert started[0]["graph_node_id"] == "bindcraft"


@pytest.mark.parametrize("workflow", ["design.bindcraft2", "design.rfd4_proteina"])
def test_distributed_tile_submission_uses_cpu_controller_and_normal_workflow_api(tmp_path, monkeypatch, workflow):
    from mn_molecular_design_studio.cluster import config as cluster_config

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    parent = tmp_path / "parent"
    child = tmp_path / "child"
    parent.mkdir()
    child.mkdir()
    (parent / "input.json").write_text(json.dumps({"params": {"pipeline_name": "Fixture"}}))
    (parent / "metadata.json").write_text(json.dumps({"studio_development_mode": True}))
    (child / "metadata.json").write_text(json.dumps({"status": "queued", "tool": workflow.rsplit(".", 1)[-1]}))
    submitted = []
    submission_context = []

    def submit_workflow_request(path):
        from mn_molecular_design_studio.engine.workflow_engine.core.jobs import _SUBMISSION_TAGS
        submission_context.append(dict(_SUBMISSION_TAGS.get()))
        submitted.append(json.loads(Path(path).read_text()))
        return {"job": {"run_dir": str(child)}}

    from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation
    from mn_molecular_design_studio import workspace
    monkeypatch.setattr(workflow_automation, "submit_workflow_request", submit_workflow_request)
    monkeypatch.setattr(workspace, "mark_studio_job", lambda result, **kwargs: result)

    request = {"workflow": workflow, "parameters": {"distributed_campaign": {
        "enabled": True, "generator_id": "rfd4_proteina" if workflow.endswith("rfd4_proteina") else "bindcraft2",
        "gpu_selection": "auto", "workstation_selection": "eligible",
    }}}
    runner._submit(request, parent, {"id": "tile-1"}, owner_id="owner", project_id="project", gpu_device="all")

    assert len(submitted) == 1
    assert submission_context == [{
        "studio_owner_id": "owner", "studio_project_id": "project", "studio_development_mode": True,
        "parent_run_id": parent.name, "pipeline_parent_node_id": cluster_config.identity(),
        "pipeline_parent_run_dir": str(parent),
        "campaign_id": parent.name, "campaign_name": "Fixture", "graph_node_id": "tile-1",
    }]
    assert submitted[0]["parameters"]["distributed_campaign"]["enabled"] is True
    assert submitted[0]["parameters"]["distributed_campaign"]["workstation_selection"] == "eligible"
    assert submitted[0]["resources"]["gpu_device"] == "none"
    assert submitted[0]["resources"]["min_vram_gb"] == 0


def test_all_generators_template_has_two_sequence_stages_and_boltz2_analysis():
    g = graph.new_graph("all_generators_boltz2")
    plan = graph.validate_graph(g)
    kinds = [n["data"]["kind"] for n in g["nodes"]]
    generators = {"rfd3", "rfdiffusion", "genie3", "pxdesign", "protpardelle", "bindcraft2_generator", "boltzgen_generator", "complexa_generator", "esm_binder"}
    assert generators <= set(kinds)
    assert kinds.count("ligandmpnn") == 2
    assert kinds.count("boltz2") == kinds.count("ipsae") == kinds.count("rosetta_metrics") == 1
    by_id = {n["id"]: n["data"]["kind"] for n in g["nodes"]}
    incoming = plan["incoming"]
    target_id = next(n["id"] for n in g["nodes"] if n["data"]["kind"] == "target")
    mpnn_id = next(n["id"] for n in g["nodes"] if n["data"]["kind"] == "ligandmpnn")
    assert len(incoming[mpnn_id]) == len(generators)
    assert "binder_context" not in kinds
    assert all(incoming[node_id] == [target_id] for node_id, kind in by_id.items() if kind in generators)
    downstream = [by_id[node_id] for node_id in plan["order"] if by_id[node_id] in {"ligandmpnn", "boltz2", "ipsae", "rosetta_metrics", "results"}]
    assert downstream == ["ligandmpnn", "ligandmpnn", "boltz2", "ipsae", "rosetta_metrics", "results"]
    boltz = next(n for n in g["nodes"] if n["data"]["kind"] == "boltz2")
    assert boltz["data"]["params"]["write_full_pae"] is True
    mpnn = next(n for n in g["nodes"] if n["data"]["kind"] == "ligandmpnn")
    assert mpnn["data"]["params"]["fix_interface_residues"] is False


@pytest.mark.parametrize("case",["cycle","wrong_type","duplicate_id","two_inputs","missing_input","bad_number"])
def test_graph_rejects_invalid_dependencies_before_execution(case):
    g=graph.new_graph()
    by_kind={n["data"]["kind"]:n["id"] for n in g["nodes"]}
    if case=="cycle":
        # Sequence nodes can feed each other, but the cycle must still fail.
        g["nodes"]=[node("ligandmpnn","a"),node("ligandmpnn","b"),node("results","r")]
        g["edges"]=[edge("a","b"),edge("b","a"),edge("b","r")]
    elif case=="wrong_type":
        g["edges"][0]["target"]=by_kind["rf3"]
    elif case=="duplicate_id":
        g["nodes"][1]["id"]=g["nodes"][0]["id"]
    elif case=="two_inputs":
        g["edges"].append(edge(by_kind["target"],by_kind["rfd3"]))
    elif case=="missing_input":
        g["edges"].pop(1)
    else:
        next(n for n in g["nodes"] if n["data"]["kind"]=="rfd3")["data"]["params"]["num_designs"]=-1
    with pytest.raises(ValueError):graph.validate_graph(g)


def test_filter_keeps_upstream_type_and_format_constraints():
    g=graph.new_graph()
    by_kind={n["data"]["kind"]:n["id"] for n in g["nodes"]}
    g["nodes"].append(node("filter","f"))
    g["edges"]=[edge(by_kind["target"],by_kind["rfd3"]),
                 edge(by_kind["rfd3"],"f"),edge("f",by_kind["foundry_mpnn"]),
                 edge(by_kind["foundry_mpnn"],by_kind["rf3"]),
                 edge(by_kind["rf3"],by_kind["results"])]
    graph.validate_graph(g)
    index=next(i for i,n in enumerate(g["nodes"]) if n["data"]["kind"]=="rfd3")
    g["nodes"][index]=node("rfdiffusion",by_kind["rfd3"])
    # The common MPNN adapter can use a shared PDB backend through a filter too.
    graph.validate_graph(g)
    g["nodes"][index]=node("rfd3",by_kind["rfd3"])
    g["edges"]=[edge(by_kind["target"],by_kind["rfd3"]),edge(by_kind["rfd3"],"f"),
                 edge("f",by_kind["rf3"]),edge(by_kind["rf3"],by_kind["results"])]
    g["nodes"]=[n for n in g["nodes"] if n["data"]["kind"]!="foundry_mpnn"]
    with pytest.raises(ValueError,match="required"):graph.validate_graph(g)


def test_versions_remain_immutable_while_draft_and_positions_change(monkeypatch,tmp_path):
    monkeypatch.setattr(graph,"app_home",lambda:tmp_path)
    g=graph.new_graph();first=graph.save_definition(g,"owner","project",version=True)
    changed=copy.deepcopy(g);changed["nodes"][1]["position"]["x"]+=200
    second=graph.save_definition(changed,"owner","project",version=True,expected_revision=first["revision"])
    assert first["revision"]!=second["revision"]
    versions=graph.list_versions("owner","project",g["id"])
    assert len(versions)==2
    assert next(v for v in versions if v["revision"]==first["revision"])["graph"]==g
    assert graph.list_definitions("owner","other-project")==[]
    assert graph.list_definitions("other-owner","project")==[]


def test_concurrent_drafts_and_run_snapshot_keep_the_winning_edit(monkeypatch, tmp_path):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    original = graph.new_graph()
    initial = graph.save_definition(original, "owner", "project", version=True)
    ready = Barrier(2)

    def save(name):
        ready.wait(timeout=5)
        try:
            return graph.save_definition(dict(original, name=name), "owner", "project",
                                         version=True, expected_revision=initial["revision"])
        except graph.PipelineDraftConflictError:
            return None

    with ThreadPoolExecutor(max_workers=2) as pool:
        [winner] = [saved for saved in pool.map(save, ["First edit", "Second edit"]) if saved]

    root = graph.scope_root("owner", "project") / original["id"]
    draft_bytes = (root / "draft.json").read_bytes()
    assert graph.save_definition(winner["graph"], "owner", "project",
                                 expected_revision=initial["revision"]) == winner
    snapshot = graph.save_definition(dict(original, name="Other session run"), "owner", "project", for_run=True)
    assert (root / "draft.json").read_bytes() == draft_bytes
    assert graph.list_definitions("owner", "project")[0]["revision"] == winner["revision"]
    assert {v["revision"]: v["graph"] for v in graph.list_versions("owner", "project", original["id"])} == {
        initial["revision"]: original, winner["revision"]: winner["graph"], snapshot["revision"]: snapshot["graph"],
    }


def test_adapters_disable_hidden_downstream_pipelines_and_bind_existing_signatures(design_source_factory):
    import inspect
    from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import WORKFLOWS,_get_function
    from mn_molecular_design_studio.rfdiffusion3_input import ASSETS
    source_run, _ = design_source_factory()
    source={"run_dir":str(source_run),"candidates_jsonl":str(source_run/"artifacts/normalized_candidates/candidates.jsonl"),"target":{"target_pdb":str(ASSETS/"5o45_cropped.pdb"),"target_chains":["A"],"hotspots":"A54"}}
    source["md_source"] = {"source_run_dir": str(source_run), "topology_path": str(source_run / "system.pdb"),
        "trajectory_path": str(source_run / "production.xtc"), "source_segments": []}
    for kind,spec in graph.NODE_CATALOG.items():
        if not spec["workflow"]:continue
        p={f["name"]:f["default"] for f in spec["fields"]}
        source_for_step = source
        if "use_target_template" in p:
            # The target fixture here serves generators and is unrelated to the refolding candidates.
            p["use_target_template"] = False
        elif spec.get("requires_target_structure") and spec.get("engine_profile") == "boltzgen_fold":
            source_for_step = {**source, "target": {}}
        if "workflow_parameters" in p:
            from mn_molecular_design_studio.pipeline_tile_workflows import parameters_for
            p["workflow_parameters"] = {name: "test-input" for name, required in parameters_for(spec["workflow"]) if required}
            if spec["workflow"] == "analysis.binderscope":
                p["workflow_parameters"].update(native_run_dirs=[str(source_run)],
                                                target_pdb=source["target"]["target_pdb"])
            elif kind in {"tile_pose_redocking", "tile_hybrid_pose_assessment"}:
                p["workflow_parameters"].update(center_x=1., center_y=2., center_z=3.)
                if kind == "tile_pose_redocking":
                    p["workflow_parameters"]["engine"] = "unidock_pro"
            elif spec["workflow"] in {"design.bindcraft", "design.freebindcraft"}:
                p["workflow_parameters"]["target_pdb"] = source["target"]["target_pdb"]
            elif spec["workflow"] in {"structure.tmol", "simulation.bioemu2", "simulation.bioemu2_cuda"}:
                p["workflow_parameters"]["structure_paths"] = [source["target"]["target_pdb"]]
        request=runner.node_request(kind,p,source_for_step,"test")
        inspect.signature(_get_function(WORKFLOWS[request["workflow"]])).bind(**request["parameters"])
        if kind in {"rfdiffusion","genie3","pxdesign","protpardelle"}:
            assert request["workflow"]=="design."+kind+"_generate"
            assert "run_vanilla_pipeline" not in request["parameters"]
            assert "run_mode" not in request["parameters"]
        if kind=="rfd3":assert request["parameters"]["low_memory_mode"] is False


def test_rfd4_campaign_graph_accepts_native_condition_spec_input():
    campaign = {
        "enabled": True, "objective_type": "generated", "generated_target": 1,
        "max_attempts": 1, "batch_size": 1, "max_concurrent_batches": 1,
        "max_concurrent_generation_jobs": 1, "workstation_selection": "eligible",
        "gpu_selection": "all",
    }
    target_path = "/tmp/rfd4-idr-target.cif"
    condition_spec = "idr_peptide_binder:\n  input: rfd4-idr-target.cif\n  contig: '70-110, /0, A1-70'\n  conditions:\n    C_SEQ:\n      true:\n        - select: \"sel('A')\"\n"
    request = runner.node_request("rfd4", {
        "task": "protein_binder", "input_mode": "condition_spec",
        "condition_spec": condition_spec, "target_structure": target_path,
        "num_designs": 1, "input_files": "", "options_json": "{}",
        "distributed_campaign": campaign,
    }, {"target": {"target_pdb": target_path, "target_chains": ["A"], "hotspots": ""}}, "IDR campaign")
    assert request["workflow"] == "design.rfd4_proteina"
    assert request["parameters"]["input_mode"] == "condition_spec"
    assert request["parameters"]["condition_spec"] == condition_spec
    assert request["parameters"]["distributed_campaign"]["generated_target"] == 1


def test_rfd4_condition_spec_follows_changed_graph_target_and_preserves_extra_inputs():
    import yaml
    from mn_molecular_design_studio.rfd4_proteina_input import rebind_condition_spec_target

    request = runner.node_request("rfd4", {
        "task": "protein_binder", "input_mode": "condition_spec",
        "condition_spec": "protein_binder:\n  input: old-target.cif\n  contig: 70-110, /0, A1-115\n",
        "target_structure": "", "input_files": "/data/extra-context.cif", "options_json": "{}",
    }, {"target": {"target_pdb": "/data/new-target.cif", "target_chains": ["A"]}}, "design")
    spec = yaml.safe_load(request["parameters"]["condition_spec"])
    assert spec["protein_binder"]["input"] == "new-target.cif"
    assert request["parameters"]["input_files"] == ["/data/extra-context.cif"]

    multi = {
        "protein_binder": {"input": ["old-target.cif", "extra-context.cif"]},
    }
    rebound = rebind_condition_spec_target(yaml.safe_dump(multi), "new-target.cif", ["/data/extra-context.cif"])
    assert yaml.safe_load(rebound)["protein_binder"]["input"] == ["new-target.cif", "extra-context.cif"]


def test_existing_design_inputs_require_successful_filter_passes_in_same_project(design_source_factory):
    source,_=design_source_factory()
    assert len(runner.source_designs(str(source),"test-project")[1])==1
    for project,selected in [("other-project",None),("test-project",[]),("test-project",["unknown"])]:
        with pytest.raises(ValueError):runner.source_designs(str(source),project,selected)
    result=json.loads((source/"result.json").read_text());result["success"]=False;(source/"result.json").write_text(json.dumps(result))
    with pytest.raises(ValueError):runner.source_designs(str(source),"test-project")


@pytest.fixture
def execution_harness(monkeypatch,tmp_path,design_source_factory):
    from mn_molecular_design_studio import workspace
    monkeypatch.setattr(workspace,"mark_studio_job",lambda *a,**k:None)
    monkeypatch.setattr(graph,"app_home",lambda:tmp_path/"home")
    source,base=design_source_factory()
    g=graph.new_graph();g["nodes"][0]["data"]["params"].update(target_pdb=str(source/"designed.cif"),target_chains="A")
    calls=[];parents=[]
    def create(*a,**k):
        p=tmp_path/f"run-{len(parents)}";p.mkdir();parents.append(p)
        (p/"metadata.json").write_text(json.dumps({"status":"queued","job_type":"visual_pipeline"}))
        (p/"input.json").write_text(json.dumps({"tool":"visual_pipeline","params":{"pipeline_name":"test"}}))
        return SimpleNamespace(run_dir=p)
    monkeypatch.setattr(runner,"create_job",create)
    def submit(request,parent,n,**kwargs):
        calls.append(n["data"]["kind"])
        p=tmp_path/f"child-{len(calls)}";p.mkdir()
        c=copy.deepcopy(base);c["candidate_id"]="design";c["complex_pdb"]=str(source/"designed.cif")
        c["stage"] = {"rfd3": "generation.backbone", "rfd4": "generation.backbone_sequence",
                      "foundry_mpnn": "generation.backbone_sequence"}.get(n["data"]["kind"], "complex_refolding")
        if c["stage"] == "complex_refolding":
            c["source_tool"] = n["data"]["kind"]
            c["candidate_id"] = c["source_tool"] + "-prediction"
            params = request["parameters"]
            tasks = params.get("tasks")
            if tasks:
                parent_id = tasks[0].get("source_candidate_id")
                c["parents"] = [parent_id] if parent_id else []
            elif params.get("candidates_jsonl"):
                parent_row = json.loads(Path(params["candidates_jsonl"]).read_text().splitlines()[0])
                c["parents"] = [parent_row["candidate_id"]]
            else:
                c["parents"] = []
        c["metrics"]={"ranking_score":.8}
        normalized=p/"artifacts/normalized_candidates";normalized.mkdir(parents=True)
        (normalized/"candidates.jsonl").write_text(json.dumps(c)+"\n")
        (p/"metadata.json").write_text(json.dumps({"status":"completed","job_code":str(len(calls)),"pipeline_parent_run_dir":str(parent)}))
        (p/"result.json").write_text(json.dumps({"success":True}))
        return p
    monkeypatch.setattr(runner,"_submit",submit)
    return g,calls,parents


def test_checkpoint_ignores_only_timestamp_and_frozen_manifest_on_idle_polls():
    batch = {"status": "collecting", "transfers": {}, "attempts": []}
    output = {"fingerprint": "fixed", "content_manifest": {"pose": "digest"}}
    state = {"nodes": {"source": {"output": output}, "worker": {"batches": [batch]}}}
    saved = runner._checkpoint_digest(state)
    state["updated_at"] = "next poll"
    assert runner._checkpoint_digest(state) == saved
    batch["transfers"]["result"] = {"command_id": "pending"}
    collecting = runner._checkpoint_digest(state)
    assert collecting != saved
    batch["attempts"].append({"submission_key": "existing-job"})
    submitted = runner._checkpoint_digest(state)
    assert submitted != collecting
    output["fingerprint"] = "new input"
    assert runner._checkpoint_digest(state) != submitted
    assert output["content_manifest"] == {"pose": "digest"}


def test_unchanged_worker_polls_do_not_rewrite_the_graph_checkpoint(execution_harness, monkeypatch):
    g, calls, parents = execution_harness
    original_submit = runner._submit
    checkpoints = []

    def submit(request, parent, step, **kwargs):
        child = original_submit(request, parent, step, **kwargs)
        if len(calls) == 1:
            metadata = child / "metadata.json"
            completed = metadata.read_text()
            metadata.write_text(json.dumps({"status": "running"}))

            def poll(_seconds):
                checkpoint = parents[0] / "graph_execution.json"
                checkpoints.append(checkpoint.read_bytes())
                if len(checkpoints) == 3:
                    metadata.write_text(completed)
                assert len(checkpoints) <= 3

            monkeypatch.setattr(runner, "time", SimpleNamespace(sleep=poll))
        return child

    writes = []
    original_write = runner.write_json

    def write(path, data):
        if path.name == "graph_execution.json":
            writes.append(len(checkpoints))
        original_write(path, data)

    monkeypatch.setattr(runner, "_submit", submit)
    monkeypatch.setattr(runner, "write_json", write)
    run = runner.run_graph_pipeline(g, "polling", "owner", "project", reuse_completed=False)
    assert len(checkpoints) == 3
    assert 1 not in writes and 2 not in writes
    assert 0 in writes and 3 in writes
    assert json.loads((run / "graph_execution.json").read_text())["status"] == "completed"


def test_execution_reuses_only_unchanged_steps_and_preserves_prior_results(execution_harness):
    g,calls,parents=execution_harness
    p1=runner.run_graph_pipeline(g,"first","owner","project")
    assert calls==["rfd3","foundry_mpnn","rf3"]
    original=(p1/"result.json").read_bytes();snapshot=(p1/"graph_snapshot.json").read_bytes()
    moved=copy.deepcopy(g);next(n for n in moved["nodes"] if n["data"]["kind"]=="rfd3")["position"]["y"]+=400
    p2=runner.run_graph_pipeline(moved,"moved","owner","project")
    assert len(calls)==3
    cached = json.loads((p2/"graph_execution.json").read_text())["nodes"]
    original_prediction = json.loads((p1/"graph_execution.json").read_text())["nodes"]["rf3-4"]["output"]
    assert cached["rf3-4"]["output"]["candidates_jsonl"] == original_prediction["candidates_jsonl"]
    assert cached["rf3-4"]["output"]["fingerprint"] == original_prediction["fingerprint"]
    assert {node for node, state in cached.items() if state["status"] == "cached"} == {
        "rfd3-2", "foundry_mpnn-3", "rf3-4", "results-5",
    }
    assert json.loads((p2/"result.json").read_text())["outputs"]["candidates"] == json.loads(original)["outputs"]["candidates"]
    changed=copy.deepcopy(g);next(n for n in changed["nodes"] if n["data"]["kind"]=="foundry_mpnn")["data"]["params"]["sequences"]+=1
    p3 = runner.run_graph_pipeline(changed,"changed","owner","project")
    assert calls==["rfd3","foundry_mpnn","rf3","foundry_mpnn","rf3"]
    rerun = json.loads((p3/"graph_execution.json").read_text())["nodes"]
    assert rerun["rfd3-2"]["status"] == "cached"
    assert rerun["results-5"]["status"] == "completed"
    assert rerun["results-5"]["fingerprint"] != cached["results-5"]["fingerprint"]
    assert (p1/"result.json").read_bytes()==original and (p1/"graph_snapshot.json").read_bytes()==snapshot


def test_inline_overrides_match_legacy_input_and_stay_on_their_branch(execution_harness, monkeypatch):
    original, _, _ = execution_harness
    target, generator = original["nodes"][:2]
    target["data"]["params"]["hotspots"] = "A1"
    generator["data"]["interface_overrides"] = {"hotspots": "A2"}
    sibling = copy.deepcopy(generator)
    sibling["id"] = "sibling"
    sibling["data"].pop("interface_overrides")
    result = node("results", "sibling-results")
    original["nodes"].extend([sibling, result])
    original["edges"].extend([edge(target["id"], sibling["id"]), edge(sibling["id"], result["id"])])
    submit = runner._submit
    hotspots = {}

    def record(request, parent, step, **kwargs):
        if step["data"]["kind"] == "rfd3":
            hotspots[step["id"]] = request["parameters"]["hotspots"]
        return submit(request, parent, step, **kwargs)

    monkeypatch.setattr(runner, "_submit", record)
    run = runner.run_graph_pipeline(original, "inline", "owner", "project", reuse_completed=False)
    assert hotspots == {generator["id"]: "A2", sibling["id"]: "A1"}
    snapshot = json.loads((run / "graph_snapshot.json").read_text())
    assert snapshot["nodes"][1]["data"]["interface_overrides"] == {"hotspots": "A2"}

    legacy = copy.deepcopy(original)
    annotation = node("binder_context", "annotation")
    annotation["data"]["params"]["hotspots"] = "A2"
    legacy["nodes"].append(annotation)
    legacy["nodes"][1]["data"].pop("interface_overrides")
    legacy["edges"][0]["source"] = annotation["id"]
    legacy["edges"].append(edge(target["id"], annotation["id"]))
    runner.run_graph_pipeline(legacy, "legacy", "owner", "project", reuse_completed=False)
    assert hotspots == {generator["id"]: "A2", sibling["id"]: "A1"}

    original["nodes"][1]["data"]["interface_overrides"]["hotspots"] = ""
    runner.run_graph_pipeline(original, "clear", "owner", "project")
    assert hotspots == {generator["id"]: "", sibling["id"]: "A1"}


def test_connected_design_steps_select_their_own_interface(execution_harness, monkeypatch):
    draft, _, _ = execution_harness
    target, generator = draft["nodes"][:2]
    generator["data"]["interface_overrides"] = {"target_chains": "A", "hotspots": "A2"}
    sibling = copy.deepcopy(generator)
    sibling["id"] = "sibling"
    sibling["data"]["interface_overrides"]["hotspots"] = ""
    draft["nodes"].extend([sibling, node("results", "sibling-results")])
    draft["edges"].extend([edge(target["id"], sibling["id"]), edge(sibling["id"], "sibling-results")])
    submit = runner._submit
    selections = {}

    def record(request, parent, step, **kwargs):
        if step["data"]["kind"] == "rfd3":
            params = request["parameters"]
            selections[step["id"]] = (params["target_structure"], params["target_chains"], params["hotspots"])
        return submit(request, parent, step, **kwargs)

    monkeypatch.setattr(runner, "_submit", record)
    run = runner.run_graph_pipeline(draft, "per-step", "owner", "project", reuse_completed=False)
    structure, chains, hotspots = selections[generator["id"]]
    assert (chains, hotspots) == (["A"], "A2")
    assert selections[sibling["id"]] == (structure, ["A"], "")
    snapshot = json.loads((run / "graph_snapshot.json").read_text())
    assert snapshot["nodes"][0]["data"]["params"]["hotspots"] == ""


def test_preflight_validates_the_inline_selection_and_can_clear_unsupported_annotations(design_source_factory, monkeypatch):
    from mn_molecular_design_studio.candidate_pipeline import preflight
    from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation

    source, _ = design_source_factory()
    target, generator, collection = (node("target", "target"), node("rfd3", "generator"), node("candidate_merge", "collection"))
    target["data"]["params"].update(target_pdb=str(source / "designed.cif"), target_chains="A", hotspots="A1", coldspots="A5")
    draft = {**graph.new_graph("blank"), "nodes": [target, generator, collection],
             "edges": [edge("target", "generator"), edge("generator", "collection")]}
    plan = {"order": ["target", "generator", "collection"],
            "incoming": {"target": [], "generator": ["target"], "collection": ["generator"]}}
    requests = []
    monkeypatch.setattr(workflow_automation, "validate_workflow_request",
                        lambda path: requests.append(json.loads(path.read_text())))
    with pytest.raises(ValueError, match="Clear inherited coldspots"):
        preflight(draft, plan, "project")
    generator["data"]["interface_overrides"] = {"hotspots": "A2", "coldspots": ""}
    preflight(graph.clean_graph(draft), plan, "project")
    request, = requests
    assert request["parameters"]["hotspots"] == "A2"
    assert target["data"]["params"]["coldspots"] == "A5"


def test_parallel_branches_collect_distinct_candidate_ids(execution_harness):
    g,calls,_=execution_harness
    by_kind={n["data"]["kind"]:n["id"] for n in g["nodes"]}
    g["nodes"].append(node("esmfold","esm"));g["edges"] += [edge(by_kind["foundry_mpnn"],"esm"),edge("esm",by_kind["results"])]
    p=runner.run_graph_pipeline(g,"branched","owner","project")
    assert set(calls)=={"rfd3","foundry_mpnn","rf3","esmfold"}
    candidates=json.loads((p/"result.json").read_text())["outputs"]["candidates"]
    assert len(candidates)==2 and len({c["candidate_id"] for c in candidates})==2


@pytest.mark.parametrize("analysis_success", [True, False])
def test_surface_analysis_branch_is_collected_as_a_pipeline_result(execution_harness, monkeypatch, tmp_path, analysis_success):
    g, _calls, _parents = execution_harness
    target = next(n for n in g["nodes"] if n["data"]["kind"] == "target")
    target["data"]["params"].update(target_chains="A")
    analysis = node("surface_analysis", "surface")
    results = node("results", "results")
    g["nodes"] = [target, analysis, results]
    g["edges"] = [edge("target-0", "surface"), edge("surface", "results")]
    child = tmp_path / "surface-child"
    child.mkdir()
    (child / "metadata.json").write_text(json.dumps({"status": "completed" if analysis_success else "failed", "run_id": child.name, "task_group": "detection", "job_code": "SA-1"}))
    statuses = {tool: {"success": analysis_success} for tool in ("pesto", "scannet", "surf2spot", "masif_seed")}
    (child / "result.json").write_text(json.dumps({"success": analysis_success, "outputs": {"tool_status": statuses}}))
    captured = {}

    def submit(request, _parent, _node, **_kwargs):
        captured.update(request)
        return child

    monkeypatch.setattr(runner, "_submit", submit)
    parent = runner.run_graph_pipeline(g, "surface-test", "owner", "project")

    result = json.loads((parent / "result.json").read_text())
    execution = json.loads((parent / "graph_execution.json").read_text())
    assert captured["workflow"] == "detection.surface_analysis"
    assert result["success"] is analysis_success
    assert len(result["outputs"]["surface_analyses"]) == 1
    assert execution["nodes"]["surface"]["output"]["analysis_run"]["job_code"] == "SA-1"
    assert execution["nodes"]["results"]["status"] == "completed"


def test_surface_cache_requires_predictions_and_valid_result_references(execution_harness, monkeypatch, tmp_path):
    g, _calls, _parents = execution_harness
    target = next(n for n in g["nodes"] if n["data"]["kind"] == "target")
    target["data"]["params"].update(target_chains="A")
    g["nodes"] = [target, node("surface_analysis", "surface"), node("results", "results")]
    g["edges"] = [edge("target-0", "surface"), edge("surface", "results")]
    submissions = []

    def submit(*_args, **_kwargs):
        child = tmp_path / f"surface-child-{len(submissions)}"
        child.mkdir()
        prediction = child / "prediction.csv"
        prediction.write_text("chain,residue,score\nA,1,0.9\n")
        (child / "metadata.json").write_text(json.dumps({"status": "completed", "run_id": child.name, "task_group": "detection"}))
        (child / "result.json").write_text(json.dumps({"success": True, "outputs": {
            "tool_status": {"pesto": {"success": True}}, "artifacts": [{"path": str(prediction)}],
        }}))
        submissions.append(child)
        return child

    monkeypatch.setattr(runner, "_submit", submit)
    runner.run_graph_pipeline(g, "first", "owner", "project")
    cached = runner.run_graph_pipeline(g, "cached", "owner", "project")
    assert len(submissions) == 1
    assert json.loads((cached / "result.json").read_text())["metrics"]["cached_steps"] == 2

    (submissions[0] / "prediction.csv").unlink()
    rerun = runner.run_graph_pipeline(g, "missing-prediction", "owner", "project")
    assert len(submissions) == 2
    result = json.loads((rerun / "result.json").read_text())
    assert result["metrics"]["surface_analysis_count"] == 1
    assert result["outputs"]["surface_analyses"][0]["run_id"] == submissions[1].name


def test_completed_surface_job_without_method_results_fails_instead_of_waiting(execution_harness, monkeypatch, tmp_path):
    g, _calls, _parents = execution_harness
    target = next(n for n in g["nodes"] if n["data"]["kind"] == "target")
    target["data"]["params"].update(target_chains="A")
    g["nodes"] = [target, node("surface_analysis", "surface"), node("results", "results")]
    g["edges"] = [edge("target-0", "surface"), edge("surface", "results")]
    child = tmp_path / "surface-child"
    child.mkdir()
    (child / "metadata.json").write_text('{"status":"completed"}')
    (child / "result.json").write_text('{"success":true,"outputs":{}}')
    monkeypatch.setattr(runner, "_submit", lambda *_args, **_kwargs: child)

    parent = runner.run_graph_pipeline(g, "missing-results", "owner", "project")

    execution = json.loads((parent / "graph_execution.json").read_text())
    assert execution["nodes"]["surface"]["status"] == "failed"
    assert "method results" in execution["nodes"]["surface"]["error"]
    assert execution["nodes"]["results"]["status"] == "blocked"


def test_generator_fan_in_merges_every_candidate_before_shared_mpnn(tmp_path, monkeypatch, design_source_factory):
    from mn_molecular_design_studio import workspace
    from types import SimpleNamespace
    source, base = design_source_factory()
    parent = tmp_path / "pipeline-run"
    parent.mkdir()
    (parent / "metadata.json").write_text(json.dumps({"status": "queued", "job_type": "visual_pipeline"}))
    (parent / "input.json").write_text(json.dumps({"tool": "visual_pipeline", "params": {"pipeline_name": "fan-in-test"}}))
    monkeypatch.setattr(graph, "app_home", lambda: tmp_path / "home")
    monkeypatch.setattr(runner, "create_job", lambda *a, **k: SimpleNamespace(run_dir=parent))
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *a, **k: None)
    g = graph.new_graph("blank")
    g["nodes"] = [node(kind, identifier) for kind, identifier in [
        ("target", "target"), ("genie3", "gen-a"), ("genie3", "gen-b"),
        ("ligandmpnn", "mpnn"), ("boltz2", "boltz"), ("ipsae", "ipsae"),
        ("rosetta_metrics", "rosetta"), ("results", "results"),
    ]]
    target = next(n for n in g["nodes"] if n["data"]["kind"] == "target")
    target["data"]["params"].update(target_pdb=str(source / "designed.cif"), target_chains="A")
    for n in g["nodes"]:
        if n["data"]["kind"] == "boltz2":
            n["data"]["params"]["write_full_pae"] = True
    g["edges"] = [edge("target", "gen-a"), edge("target", "gen-b"), edge("gen-a", "mpnn"), edge("gen-b", "mpnn"),
                  edge("mpnn", "boltz"), edge("boltz", "ipsae"), edge("ipsae", "rosetta"), edge("rosetta", "results")]
    captured = {}
    child_index = 0

    def submit(request, parent, current_node, **kwargs):
        nonlocal child_index
        kind = current_node["data"]["kind"]
        if kind == "ligandmpnn":
            candidate_path = Path(request["parameters"]["candidates_jsonl"])
            rows = [json.loads(line) for line in candidate_path.read_text().splitlines() if line.strip()]
            captured["fan_in"] = rows
        child_index += 1
        child = tmp_path / f"child-{child_index}"
        normalized = child / "artifacts/normalized_candidates"
        normalized.mkdir(parents=True)
        row = copy.deepcopy(base)
        row.update(candidate_id=f"{kind}-{child_index}", complex_pdb=str(source / "designed.cif"),
                   stage="generation.backbone" if kind == "genie3" else "complex_refolding")
        (normalized / "candidates.jsonl").write_text(json.dumps(row) + "\n")
        (child / "metadata.json").write_text(json.dumps({"status": "completed", "job_code": str(child_index), "pipeline_parent_run_dir": str(parent)}))
        (child / "result.json").write_text(json.dumps({"success": True}))
        (child / "input.json").write_text(json.dumps({"params": {}}))
        return child

    monkeypatch.setattr(runner, "_submit", submit)
    runner.run_graph_pipeline(g, "fan-in-test", "owner", "project")
    assert len(captured["fan_in"]) == 2
    assert {row["raw_metadata"]["pipeline_generator_node"] for row in captured["fan_in"]} == {"gen-a", "gen-b"}


def test_refolded_result_includes_target_aligned_binder_rmsd(tmp_path, design_source_factory):
    source, candidate = design_source_factory()
    prediction = copy.deepcopy(candidate)
    prediction.update(candidate_id="refolded", complex_pdb=str(source / "designed.cif"), parents=[candidate["candidate_id"]])
    output = runner._local_source(tmp_path, "predicted", [prediction])
    source_output = {"run_dir": str(source), "candidates_jsonl": str(source / "artifacts/normalized_candidates/candidates.jsonl")}
    tagged = runner._attach_refold_input_references(output, source_output, tmp_path, "boltz")
    row = runner._absolute_candidates(tagged)[0]
    scored = runner._add_target_aligned_pose_rmsd(row, tmp_path)
    assert scored["metrics"]["target_aligned_binder_rmsd"] == pytest.approx(0.0, abs=1e-5)
    assert scored["metrics"]["target_aligned_binder_rmsd_status"] == "ok"


def test_pipeline_recovery_keeps_upstream_even_with_cross_run_reuse_off(execution_harness, monkeypatch):
    from types import SimpleNamespace
    from mn_molecular_design_studio import pipeline_recovery as recovery
    from mn_molecular_design_studio.engine.workflow_engine.core import jobs

    draft, calls, _ = execution_harness
    original = runner._submit

    def fail_second(request, parent, node, **kwargs):
        child = original(request, parent, node, **kwargs)
        if len(calls) == 2:
            jobs.write_json(child / "metadata.json", {"status": "failed", "parent_run_id": parent.name,
                                                      "graph_node_id": node["id"]})
            jobs.write_json(child / "result.json", {"success": False})
        return child

    monkeypatch.setattr(runner, "_submit", fail_second)
    folder = runner.run_graph_pipeline(draft, "test", "owner", "project", reuse_completed=False)
    assert len(calls) == 2
    state = jobs.read_json(folder / "graph_execution.json")
    plan = recovery.recovery_plan(jobs.read_json_raw(folder / "graph_snapshot.json"), state)
    upstream = copy.deepcopy(state["nodes"]["rfd3-2"])
    recovery._prepare(folder, state, plan)
    jobs.write_json(folder / "graph_execution.json", state)
    monkeypatch.setattr(runner, "create_job", lambda *a, **k: SimpleNamespace(run_dir=folder))
    monkeypatch.setattr(runner, "_submit", original)
    runner.run_graph_pipeline(draft, "test", "owner", "project", reuse_completed=False)
    after = jobs.read_json(folder / "graph_execution.json")
    assert after["status"] == "completed"
    assert after["nodes"]["rfd3-2"] == upstream
    assert calls == ["rfd3", "foundry_mpnn", "foundry_mpnn", "rf3"]


def test_failure_blocks_descendants_without_submitting_them(execution_harness,monkeypatch):
    g,calls,_=execution_harness
    def fail(*a,**k):raise ValueError("test engine failure")
    monkeypatch.setattr(runner,"_submit",fail)
    p=runner.run_graph_pipeline(g,"failure","owner","project")
    assert calls==[]
    result=json.loads((p/"result.json").read_text())
    assert result["success"] is False
    foundry_mpnn_id=next(n["id"] for n in g["nodes"] if n["data"]["kind"]=="foundry_mpnn")
    assert result["outputs"]["pipeline_nodes"][foundry_mpnn_id]["status"]=="blocked"


def test_foundry_mpnn_locks_target_and_selects_binder_chain(monkeypatch,tmp_path,design_source_factory):
    from mn_molecular_design_studio.engine.workflow_engine.workflows import sequence_design as sequence
    source,candidate=design_source_factory();candidate["stage"]="generation.backbone"
    candidate["complex_pdb"]=str(source/"designed.cif")
    monkeypatch.setattr(sequence,"read_candidates",lambda *a:[candidate])
    run=tmp_path/"mpnn";run.mkdir()
    monkeypatch.setattr(sequence,"create_job",lambda *a,**k:SimpleNamespace(run_dir=run))
    commands=[]
    monkeypatch.setattr(sequence,"_run_shell_steps",lambda run,steps:commands.extend(s["command"] for s in steps) or 1)
    monkeypatch.setattr(sequence,"finish_job",lambda *a:None)
    sequence.run_foundry_mpnn_sequence_design(source,source/"artifacts/normalized_candidates/candidates.jsonl",model_type="protein_mpnn")
    command=commands[0]
    assert command[command.index("--designed_chains")+1]=="B"


def test_parent_is_queued_once_as_a_cpu_coordinator(monkeypatch,tmp_path):
    from mn_molecular_design_studio.engine.workflow_engine.core import workflow_queue
    calls=[]
    monkeypatch.setattr(workflow_queue,"enqueue_workflow_call",lambda *a,**k:calls.append((a,k)) or tmp_path)
    g=graph.new_graph();g["nodes"][0]["data"]["params"]["target_pdb"]="/tmp/target.pdb"
    result=runner.enqueue_graph_pipeline(g,pipeline_name="test",owner_id="owner",project_id="project")
    assert result==tmp_path and len(calls)==1
    assert calls[0][1]["gpu_device"]=="none" and calls[0][1]["job_type"]=="visual_pipeline"
    assert calls[0][1]["kwargs"]["gpu_device"]=="auto"


def test_api_saves_and_validates_without_queuing_jobs(monkeypatch,tmp_path):
    from fastapi.testclient import TestClient
    from mn_molecular_design_studio import api
    from mn_molecular_design_studio.rfdiffusion3_input import ASSETS
    from shutil import copy2
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    actor={"id":"test-user","role":"user"}
    api.app.dependency_overrides[api._current_user]=lambda:actor
    monkeypatch.setattr(graph,"app_home",lambda:tmp_path/"home")
    monkeypatch.setattr(api,"_request_payload_and_project",lambda payload,user:({k:v for k,v in payload.items() if k!="project_id"},payload["project_id"]))
    uploaded=tmp_path/"inputs";uploaded.mkdir();copy2(ASSETS/"5o45_cropped.pdb",uploaded/"target.pdb")
    monkeypatch.setattr(api,"user_input_root",lambda _:uploaded)
    monkeypatch.setattr(api,"reference_root",lambda:tmp_path/"refs")
    monkeypatch.setattr(api,"path_is_within_accessible_job",lambda *a,**k:False)
    monkeypatch.setattr(api,"accessible_project_ids",lambda _:[])
    calls=[]
    monkeypatch.setattr(runner,"enqueue_graph_pipeline",lambda *a,**k:calls.append((a,k)))
    g=graph.new_graph();g["nodes"][0]["data"]["params"]["target_pdb"]=str(uploaded/"target.pdb")
    client=TestClient(api.app)
    try:
        payload={"project_id":"project","graph":g}
        assert client.post("/api/v1/pipelines/save",json=payload).status_code==200
        assert client.post("/api/v1/pipelines/validate",json=payload).status_code==200
        assert calls==[]

        surface_graph = graph.new_graph("blank")
        surface_graph["nodes"] = [node("target", "target"), node("surface_analysis", "surface"), node("results", "results")]
        surface_graph["nodes"][0]["data"]["params"].update(target_pdb=str(uploaded / "target.pdb"), target_chains="A")
        surface_graph["nodes"][1]["data"]["params"]["masif_chain_id"] = "A"
        surface_graph["edges"] = [edge("target", "surface"), edge("surface", "results")]
        surface_payload = {"project_id": "project", "graph": surface_graph}
        assert client.post("/api/v1/pipelines/validate", json=surface_payload).status_code == 200
        surface_graph["nodes"][1]["data"]["params"]["masif_chain_id"] = "not-a-target-chain"
        invalid_surface = client.post("/api/v1/pipelines/validate", json=surface_payload)
        assert invalid_surface.status_code == 422 and "MaSIF-seed chain" in invalid_surface.text

        split_analysis_graph = graph.new_graph("blank")
        split_analysis_graph["nodes"] = [node(kind, identifier) for kind, identifier in [
            ("target", "target"), ("rfd4", "design"), ("boltz2", "cofold"),
            ("ipsae", "analysis"), ("results", "results"),
        ]]
        next(item for item in split_analysis_graph["nodes"] if item["id"] == "target")["data"]["params"].update(
            target_pdb=str(uploaded / "target.pdb"), target_chains="A")
        split_analysis_graph["edges"] = [edge("target", "design"), edge("design", "cofold"),
                                          edge("design", "analysis"), edge("cofold", "analysis"),
                                          edge("analysis", "results")]
        split_response = client.post("/api/v1/pipelines/validate", json={
            "project_id": "project", "graph": split_analysis_graph,
        })
        assert split_response.status_code == 200, split_response.text
        assert calls == []

        bad=copy.deepcopy(payload);bad["graph"]["nodes"][0]["data"]["params"]["target_pdb"]="/etc/passwd"
        assert client.post("/api/v1/pipelines/save",json=bad).status_code==403
        missing=copy.deepcopy(payload);missing["graph"]["nodes"][0]["data"]["params"]["target_pdb"]=""
        assert client.post("/api/v1/pipelines/run",json=missing).status_code==422
        assert calls==[]
        assert client.post("/api/v1/pipelines/save",json=payload|{"owner_id":"another-user"}).status_code==422
    finally:
        api.app.dependency_overrides.clear()


def test_cancel_only_stops_active_jobs_owned_by_this_pipeline(monkeypatch,tmp_path):
    from mn_molecular_design_studio.cluster import candidate_batches
    from mn_molecular_design_studio.engine.workflow_engine.core import jobs
    parent=tmp_path/"pipeline";parent.mkdir()
    nodes={}
    for name,status,owner in [("running","running",str(parent)),("done","completed",str(parent)),("unrelated","running","another-pipeline")]:
        child=tmp_path/name;child.mkdir();(child/"metadata.json").write_text(json.dumps({"status":status,"pipeline_parent_run_dir":owner}));nodes[name]={"job_run_dir":str(child)}
    nodes["remote"] = {"batches": [{"status": "running", "cluster_job_id": "peer-job",
                                   "prepared_envelope": {"source_run_dir": "cluster://peer/refolding-validation/source"}}]}
    (parent/"graph_execution.json").write_text(json.dumps({"nodes":nodes}))
    stopped=[];monkeypatch.setattr(jobs,"stop_job",lambda p,**k:stopped.append(p.name))
    remote = []
    monkeypatch.setattr(candidate_batches, "cancel", lambda batch, **kwargs: remote.append(batch["cluster_job_id"]))
    runner.cancel_graph_children(parent)
    assert stopped==["running"]
    assert remote == ["peer-job"]


def test_canvas_host_renders_without_running_a_job(monkeypatch):
    from streamlit.testing.v1 import AppTest
    app=AppTest.from_string('''
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder
render_pipeline_builder(owner_id="test-user",project_selector=lambda _:None,
    submit_api=lambda *a:(_ for _ in ()).throw(AssertionError("No request expected")),
    search_jobs=lambda **k:{"items":[]})
''').run()
    assert not app.exception
    assert any("Choose a project" in c.value for c in app.info)


def test_saving_unassigned_template_keeps_the_canvas_in_the_chosen_project(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    draft = graph.new_graph("unidock_active_learning")
    draft["nodes"][0]["position"] = {"x": 216, "y": 48}
    draft["viewport"] = {"x": 154, "y": -38, "zoom": .66}
    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: lambda **kwargs: None if kwargs["draft_saved"] else {
        "graph": kwargs["graph"], "action": {"type": "save", "id": "save-open-canvas"},
    })
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import save_definition
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder

def project(_key):
    return st.session_state.get("project-pending-selection", {}).get("visual-pipeline-project-id")

def destination(_key):
    return st.selectbox("Project", ["", "screening"], key="save-destination")

def submit(path, request):
    assert path == "/api/v1/pipelines/save"
    return save_definition(request["graph"], "test-user", request["project_id"])

render_pipeline_builder(owner_id="test-user", project_selector=project, save_project_selector=destination,
    submit_api=submit, search_jobs=lambda **k: {"items": []})
""")
    app.session_state["visual-pipeline-unassigned-graph"] = draft
    app.session_state["visual-pipeline-unassigned-reset"] = "unassigned-canvas"
    app.run()
    assert app.button(key="visual-pipeline-unassigned-save-project-open-confirm").disabled
    app.selectbox(key="save-destination").set_value("screening").run()
    app.button(key="visual-pipeline-unassigned-save-project-open-confirm").click().run()
    assert not app.exception
    saved = graph.list_definitions("test-user", "screening")[0]["graph"]
    assert saved["id"] == draft["id"]
    assert saved["viewport"] == draft["viewport"]
    assert saved["nodes"][0]["position"] == draft["nodes"][0]["position"]
    assert app.session_state["visual-pipeline-screening-graph"] == saved


def test_screen_run_setup_opens_each_required_input_editor(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    monkeypatch.setattr(pipeline_graph_ui, "_show_node_editor", lambda *args, **kwargs: None)

    def canvas(**args):
        action = pipeline_graph_ui.st.session_state.pop("canvas-test-action", None)
        if action:
            return {"graph": args["graph"], "action": {"type": action, "id": "template-action"}}

    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: canvas)
    app = AppTest.from_string("""
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder
render_pipeline_builder(owner_id="test-user", project_selector=lambda _: "project",
    submit_api=lambda *a: (_ for _ in ()).throw(AssertionError("No request expected")),
    search_jobs=lambda **k: {"items": []})
""").run()
    prefix = "visual-pipeline-project"
    app.segmented_control(key=prefix + "-library-section").set_value("Templates").run()
    app.button(key=prefix + "-template-unidock_active_learning").click().run()
    assert not app.exception
    assert prefix + "-graph" not in app.session_state
    template_id = app.session_state["visual-pipeline-shared-template-graph"]["id"]
    app.session_state["canvas-test-action"] = "use_template"
    app.run()
    assert app.session_state[prefix + "-graph"]["id"] != template_id
    app.session_state[prefix + "-view"] = "run-setup"
    app.run()
    assert not app.exception
    assert {row.value for row in app.warning} >= {
        "Choose a prepared compound library and fingerprint dataset.",
        "Choose a registered centroid dataset.",
        "Choose a receptor structure and review its docking box.",
        "Open this step to refresh available computers.",
    }
    assert app.button(key=prefix + "-submit-run").disabled
    draft = app.session_state[prefix + "-graph"]
    docking = next(node for node in draft["nodes"] if node["data"]["kind"] == "active_docking")
    assert "Compounds per distributed batch · 2,000" in [item.value for item in app.caption]
    app.button(key=f"{prefix}-run-tool-batch-{docking['id']}").click().run()
    assert app.session_state[prefix + "-editor"]["node_id"] == docking["id"]
    target = next(node for node in draft["nodes"] if node["data"]["kind"] == "active_target")
    app.button(key=prefix + "-run-input-" + target["id"]).click().run()
    assert not app.exception
    assert app.session_state[prefix + "-editor"]["node_id"] == target["id"]


def test_run_setup_previews_wired_inputs_without_submitting(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import dataset_structure_input
    from mn_molecular_design_studio.ligand_compounds import write_compound_set
    from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program, connect_blocks

    compounds = tmp_path / "compounds.json"
    write_compound_set(
        compounds, name="Demo compounds", owner_id="owner", project_id="project", created_at="2026-01-01",
        compounds=[{"compound_id": "ethanol", "smiles": "CCO"}, {"compound_id": "acetamide", "smiles": "CC(=O)N"}],
    )

    def read_path(value, formats):
        assert value == str(compounds) and "json" in formats
        return compounds

    monkeypatch.setattr(dataset_structure_input, "readable_input_path", read_path)
    draft, sequences = add_block(blank_program(), "sequence_set_input")
    draft["nodes"][-1]["data"]["params"]["sequences"] = ">first\nACDE\n>second\nGHIK\n"
    draft, compound_set = add_block(draft, "compound_set_input")
    draft["nodes"][-1]["data"]["params"]["compound_set_file"] = str(compounds)
    draft, molecules = add_block(draft, "cofold_input", source=sequences, target_port="sequences")
    draft["nodes"][-1]["data"]["params"].update(task_type="protein_ligand", compound_set_file="ignored.json")
    draft = connect_blocks(draft, compound_set, "out", molecules, "compounds")
    draft, prediction = add_block(draft, "boltz2", source=molecules)
    draft, structures = add_block(draft, "structure_set_input")
    draft["nodes"][-1]["data"]["params"]["structure_paths"] = ["first.pdb", "second.cif"]
    draft, design = add_block(draft, "esm_if1", source=structures)
    draft, score = add_block(draft, "tile_tmol", source=structures, target_port="structures")
    draft, results = add_block(draft, "results", source=prediction)
    draft = connect_blocks(draft, design, "out", results, "in")
    draft = connect_blocks(draft, score, "out", results, "in")

    from mn_molecular_design_studio.pipeline_canvas_preview import canvas_facts
    from mn_molecular_design_studio.pipeline_run_preview import review_pipeline

    review = review_pipeline(draft)
    facts = canvas_facts(review, read_path=read_path)
    assert facts[sequences]["sequence"] == "ACDE"
    assert facts[compound_set]["name"] == "Demo compounds"
    assert facts[molecules]["counts"] == ["4 sequence–compound pairs"]
    assert facts[prediction]["counts"] == ["4 sequence–compound pairs in", "20 predictions requested", "1 planned job"]
    assert facts[design]["counts"][0] == facts[score]["counts"][0] == "2 structures in"
    assert facts[results]["counts"] == ["3 sources"]
    assert str(tmp_path) not in str(facts)
    # A cached compound summary must not bypass a different account's file access.
    restricted = canvas_facts(review, read_path=lambda *_: None)
    assert not restricted[compound_set]["counts"] and not restricted[prediction]["counts"]

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_run_setup

def submit(*args):
    raise AssertionError("Opening Run setup must not submit or validate a run")

_render_pipeline_run_setup("test", "project", st.session_state["graph"], submit, True)
""")
    app.session_state["graph"] = draft
    app.run()

    assert not app.exception
    assert not app.button(key="test-submit-run").disabled
    titles = [item.label for item in app.expander]
    assert len(titles) == 3
    assert any("4 sequence–compound pairs" in title and "20 samples requested" in title for title in titles)
    assert sum("2 structures" in title and "1 job" in title for title in titles) == 2
    assert "8 steps · 3 branches · 1 shared structure input" in [item.value for item in app.caption]
    app.toggle(key=f"test-all-steps-{draft['id']}").set_value(True).run()
    assert not app.exception
    assert len(app.expander) == len(draft["nodes"])
    captions = [item.value for item in app.caption]
    assert "4 sequence–compound pairs · 5 samples per input" in captions
    assert "Target sequence source · connected sequence collection" in captions
    assert "Requested prediction samples · 20" in captions
    assert "first + ethanol · first + acetamide · second + ethanol · second + acetamide" in captions
    assert captions.count("first.pdb · second.cif") == 3
    assert "Input details resolve when the source step runs." in captions
    connections = [item.value for item in app.text]
    assert "Target sequences ← Sequence collection · Sequence collection" in connections
    assert "Compounds ← Compound set · Compound set" in connections
    assert "Starting structures ← Structure collection · Structure collection" in connections
    assert not any(button.label == "Edit scheduler batching" for button in app.button)


def test_run_setup_edits_scheduler_batches_independently_for_connected_steps():
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program, connect_blocks

    draft, inputs = add_block(blank_program(), "cofold_input")
    draft["nodes"][-1]["data"]["params"].update(target_protein_sequences="ACDE", partner_protein_sequences="GHIK")
    draft, predictor = add_block(draft, "boltz2", source=inputs)
    draft, first = add_block(draft, "esm_if1", source=predictor)
    draft["nodes"][-1]["data"]["execution"] = {"mode": "sharded", "batch_size": 25}
    draft, second = add_block(draft, "ligandmpnn", source=predictor)
    draft, evaluation = add_block(draft, "ipsae", source=first)
    draft, results = add_block(draft, "results", source=evaluation)
    draft = connect_blocks(draft, second, "out", results, "in")
    draft["nodes"].reverse()

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_run_setup, _show_pipeline_resources

def submit(*args):
    raise AssertionError("This view should not submit a run")

_render_pipeline_run_setup("test", "project", st.session_state["test-graph"], submit, True)
_show_pipeline_resources("test", "owner", None, submit)
""")
    app.session_state["test-graph"] = draft
    app.run()
    assert not app.exception
    assert "25 candidates per scheduler batch · Step override" in [item.value for item in app.caption]
    batch_key = f"test-{draft['id']}"
    app.button(key=f"test-run-scheduler-batch-{second}").click().run()
    assert app.selectbox(key=batch_key + "-scheduled-step").value == second
    evaluate_key = f"{batch_key}-{evaluation}-scheduler-size-inherited"
    assert app.number_input(key=f"{evaluate_key}-25").value == 25
    app.number_input(key=f"{batch_key}-{first}-scheduler-size").set_value(10_000).run()
    assert app.number_input(key=f"{evaluate_key}-10000").value == 10_000
    app.number_input(key=f"{batch_key}-{second}-scheduler-size").set_value(50).run()
    app.button(key=batch_key + "-resources-apply").click().run()

    assert not app.exception
    evaluation_data = next(item["data"] for item in app.session_state["test-graph"]["nodes"] if item["id"] == evaluation)
    assert not evaluation_data.get("execution")
    titles = [item.label for item in app.expander]
    assert any("**10,000 inherited**" in title for title in titles)
    assert any("**50**" in title for title in titles)
    assert {item.value for item in app.caption} >= {
        "10,000 candidates per scheduler batch · Step override",
        "50 candidates per scheduler batch · Step override",
    }
    app.button(key=f"test-run-scheduler-batch-{evaluation}").click().run()
    app.number_input(key=f"{evaluate_key}-10000").set_value(7).run()
    assert app.number_input(key=f"{batch_key}-{evaluation}-scheduler-size").value == 7
    app.button(key=f"{batch_key}-{evaluation}-inherit").click().run()
    assert app.number_input(key=f"{evaluate_key}-10000").value == 10_000
    app.number_input(key=f"{batch_key}-{first}-scheduler-size").set_value(63).run()
    app.button(key=batch_key + "-resources-apply").click().run()
    assert not app.exception
    assert any("63 candidates per scheduler batch · Inherited from" in item.value for item in app.caption)


def test_run_setup_reads_native_batch_sizes_from_registered_tool_settings():
    from mn_molecular_design_studio.pipeline_run_preview import step_batching

    data = {"kind": "tile_generation_conditar", "params": {"workflow_parameters": {}}}
    assert step_batching({}, data, {"target"}) == ([('Native batch size', 8)], "", "")
    data["params"]["workflow_parameters"]["batch_size"] = 50
    assert step_batching({}, data, {"target"}) == ([('Native batch size', 50)], "", "")


@pytest.mark.parametrize(("job", "reference", "manual_check"), [
    ({"run_id": "pipeline-1", "task_group": "campaign"}, "campaign/pipeline-1", False),
    ({"cluster_job_id": "pipeline-1", "status": "waiting_for_workstation"}, "cluster:pipeline-1", True),
])
def test_canvas_reviews_before_submitting_and_opens_exact_run(monkeypatch, tmp_path, job, reference, manual_check):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: lambda **props: {
        "graph": props["graph"], "action": {"id": "submit", "type": "run"},
    })
    sent = []

    def submit(path, payload):
        sent.append(path)
        if path.endswith("/validate"):
            return {"valid": True, "ready_to_run": "run_id" in job}
        return {"job": job}

    prefix = "visual-pipeline-project"
    app = AppTest.from_function(_render_test_pipeline, args=(submit,)).run()
    assert not app.exception
    assert sent == []
    assert app.button(key=prefix + "-submit-run").label == "Run pipeline"
    if manual_check:
        app.button(key=prefix + "-preflight").click().run()
        assert not app.exception
        assert sent == ["/api/v1/pipelines/validate"]
    assert not app.button(key=prefix + "-submit-run").disabled
    app.button(key=prefix + "-submit-run").click().run()
    assert not app.exception
    assert app.session_state[prefix + "-view"] == "runs"
    app.button(key=prefix + "-results-" + reference).click().run()
    assert not app.exception
    assert app.session_state["selected-job-reference"] == reference
    assert app.session_state["page"] == "Job details"
    assert sent == ["/api/v1/pipelines/validate", "/api/v1/pipelines/run"]


def test_run_pipeline_keeps_review_open_when_readiness_check_fails(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: lambda **props: {
        "graph": props["graph"], "action": {"id": "run", "type": "run"},
    })
    sent = []

    def submit(path, payload):
        sent.append(path)
        assert path == "/api/v1/pipelines/validate"
        return {"valid": False}

    prefix = "visual-pipeline-project"
    app = AppTest.from_function(_render_test_pipeline, args=(submit,)).run()
    app.button(key=prefix + "-submit-run").click().run()
    assert not app.exception
    assert sent == ["/api/v1/pipelines/validate"]
    assert app.session_state[prefix + "-view"] == "run-setup"
    assert app.error[0].value == "The pipeline did not pass validation."
    assert not app.button(key=prefix + "-submit-run").disabled


def _render_test_pipeline(submit):
    import streamlit as st
    from mn_molecular_design_studio.pipeline_graph_ui import _activate_graph, render_pipeline_builder
    from mn_molecular_design_studio.scientific_tasks import new_task_graph

    prefix = "visual-pipeline-project"
    if prefix + "-graph" not in st.session_state:
        _activate_graph(prefix, new_task_graph("molecular_structure_prediction", {
            "inputs": {"target_protein_sequences": "ACDE"},
        }))
    render_pipeline_builder(owner_id="test-user", project_selector=lambda _: "project",
        submit_api=submit, search_jobs=lambda **kwargs: {"items": []})


@pytest.mark.parametrize("action", ["edit_node", "resources"])
def test_canvas_settings_open_after_a_failed_autosave(monkeypatch, tmp_path, action):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    sent = []

    def component(**props):
        updated = copy.deepcopy(props["graph"])
        node = next(node for node in updated["nodes"] if node["data"]["kind"] == "results")
        node["position"]["x"] = 120
        return {"graph": updated, "action": {"id": "open-settings", "type": action, "node_id": node["id"]}}

    def fail_save(endpoint, payload):
        sent.append(endpoint)
        raise RuntimeError("Project storage unavailable")

    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: component)
    app = AppTest.from_function(_render_test_pipeline, args=(fail_save,)).run()

    assert not app.exception
    assert sent == ["/api/v1/pipelines/save"]
    assert any("Project storage unavailable" in item.value for item in app.error)
    if action == "edit_node":
        assert any(button.label == "Save step" for button in app.button)
    else:
        assert any(button.label == "Apply pipeline settings" for button in app.button)


def test_mixed_canvas_run_opens_review_even_if_autosave_fails(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    calls = []

    def component(**props):
        updated = copy.deepcopy(props["graph"])
        updated["nodes"][-1]["position"]["x"] += 120
        return {"graph": updated, "action": {"id": "open-mixed-run", "type": "run"}}

    def fail_save(endpoint, payload):
        calls.append(endpoint)
        raise RuntimeError("Project storage unavailable")

    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: component)
    app = AppTest.from_function(_render_mixed_pipeline, args=(fail_save,)).run()
    assert not app.exception
    assert calls == ["/api/v1/pipelines/save"]
    assert app.session_state["visual-pipeline-project-view"] == "run-setup"
    assert not app.session_state["visual-pipeline-project-resources-open"]
    assert any("Project storage unavailable" in item.value for item in app.warning)


def _render_mixed_pipeline(submit):
    import streamlit as st
    from mn_molecular_design_studio.pipeline_blocks import add_block
    from mn_molecular_design_studio.pipeline_graph import new_graph
    from mn_molecular_design_studio.pipeline_graph_ui import _activate_graph, render_pipeline_builder

    prefix = "visual-pipeline-project"
    if prefix + "-graph" not in st.session_state:
        draft = new_graph("unidock_active_learning")
        draft.pop("template_id")
        draft.pop("template_version")
        draft, source = add_block(draft, "cofold_input")
        draft["nodes"][-1]["data"]["params"].update(task_type="protein", target_protein_sequences="ACDE")
        draft, predictor = add_block(draft, "boltz2", source=source)
        draft, _ = add_block(draft, "results", source=predictor)
        _activate_graph(prefix, draft)
        st.session_state[prefix + "-resources-open"] = True
    render_pipeline_builder(owner_id="test-user", project_selector=lambda _: "project",
        submit_api=submit, search_jobs=lambda **kwargs: {"items": []})


def test_canvas_edits_preserve_trusted_parameters_for_every_tool_kind():
    from mn_molecular_design_studio import candidate_pipeline, pipeline_graph_ui

    cases = [
        (candidate_pipeline.new_pipeline(['rfd3'], mode='modular_design'), 'rfd3', 'seed', 11, 99),
        (candidate_pipeline.new_pipeline(['boltzgen'], mode='native_complete'), 'boltzgen', 'num_designs', 3, 77),
    ]
    for graph_data, kind, field_name, trusted_value, component_value in cases:
        target = next(node for node in graph_data['nodes'] if node['data']['kind'] == 'target')
        target['data']['params']['target_pdb'] = '/tmp/trusted-pdl1-target.pdb'
        design = next(node for node in graph_data['nodes'] if node['data']['kind'] == kind)
        design['data']['params'][field_name] = trusted_value
        component_graph = copy.deepcopy(graph_data)
        next(node for node in component_graph['nodes'] if node['data']['kind'] == 'target')['data']['params']['target_pdb'] = '/etc/passwd'
        next(node for node in component_graph['nodes'] if node['data']['kind'] == kind)['data']['params'][field_name] = component_value
        restored = pipeline_graph_ui._restore_component_parameters(component_graph, graph_data)
        assert next(node for node in restored['nodes'] if node['data']['kind'] == 'target')['data']['params']['target_pdb'] == '/tmp/trusted-pdl1-target.pdb'
        assert next(node for node in restored['nodes'] if node['data']['kind'] == kind)['data']['params'][field_name] == trusted_value


def test_schema_editor_applies_graph_and_undoes_validated_settings(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    original = graph.new_graph("md_analysis")
    replacement = copy.deepcopy(original)
    replacement.update(id="0" * 32, name="Edited from JSON")
    replacement["nodes"][1]["position"] = {"x": 70, "y": 300}
    replacement["nodes"][1]["data"]["params"]["stride"] = 4
    event = {"id": "apply", "pipeline_id": original["id"], "text": json.dumps(replacement)}
    sent = []

    def submit(endpoint, payload):
        sent.append(endpoint)
        return graph.save_definition(payload["graph"], "test-user", "project", expected_revision=payload["expected_revision"])

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: lambda **_: {"schema_edit": event})
    prefix = "visual-pipeline-project"
    app = AppTest.from_function(_render_test_pipeline, args=(submit,))
    app.session_state[prefix + "-view"] = "editor"
    app.session_state[prefix + "-reset"] = "initial"
    app.session_state[prefix + "-graph"] = original
    app.run()

    assert not app.exception
    assert app.session_state[prefix + "-schema-response"] == {"id": "apply", "applied": True}
    updated = app.session_state[prefix + "-graph"]
    assert updated["id"] == original["id"]
    assert updated["name"] == "Edited from JSON"
    assert updated["nodes"][1]["position"] == {"x": 70, "y": 300}
    assert updated["nodes"][1]["data"]["params"]["stride"] == 4
    assert sent == ["/api/v1/pipelines/save"]

    broken = copy.deepcopy(updated)
    broken["edges"][0]["target"] = "missing"
    event.update(id="invalid", text=json.dumps(broken))
    app.run()
    assert not app.exception
    assert "existing nodes" in app.session_state[prefix + "-schema-response"]["error"]
    assert app.session_state[prefix + "-graph"] == updated
    assert sent == ["/api/v1/pipelines/save"]

    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: lambda **_: {
        "graph": original, "restore_settings": True,
    })
    app.run()
    assert not app.exception
    assert app.session_state[prefix + "-graph"]["nodes"][1]["data"]["params"]["stride"] == 1
    assert sent == ["/api/v1/pipelines/save", "/api/v1/pipelines/save"]


def test_schema_editor_preserves_form_managed_inputs():
    from mn_molecular_design_studio.pipeline_graph_ui import _edit_pipeline_schema

    current = graph.new_graph("md_analysis")
    current["nodes"][0]["data"]["params"]["source_run_dir"] = "/owned/recorded-run"
    edited = copy.deepcopy(current)
    edited["nodes"][0]["data"].pop("params")
    updated = _edit_pipeline_schema(json.dumps(edited), current)
    assert updated["nodes"][0]["data"]["params"]["source_run_dir"] == "/owned/recorded-run"
    edited["nodes"][0]["data"]["params"] = {"source_run_dir": "/other/recorded-run"}
    with pytest.raises(ValueError, match="Configure step to change source_run_dir"):
        _edit_pipeline_schema(json.dumps(edited), current)
    with pytest.raises(ValueError, match="line 1 column"):
        _edit_pipeline_schema('{"nodes":', current)


def test_api_address_persists_when_saving_other_workspace_settings(tmp_path):
    from mn_molecular_design_studio.workspace import load_settings, save_settings
    settings={"results_directory":str(tmp_path/"results"),"reference_directory":str(tmp_path/"references"),"api_base_url":"http://127.0.0.1:8767/"}
    save_settings(settings,home=tmp_path)
    assert load_settings(home=tmp_path)["api_base_url"]=="http://127.0.0.1:8767"
    save_settings({"results_directory":str(tmp_path/"results"),"reference_directory":str(tmp_path/"references")},home=tmp_path)
    assert load_settings(home=tmp_path)["api_base_url"]=="http://127.0.0.1:8767"
    with pytest.raises(ValueError,match="HTTP API address"):
        save_settings({**settings,"api_base_url":"https://user:password@example.org/path"},home=tmp_path)


def test_canvas_restores_saved_version_in_place(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    original = graph.new_graph()
    original["name"] = "Saved pipeline"
    saved = graph.save_definition(original, "test-user", "test-project", version=True)
    graph.save_definition(dict(original, name="Updated draft"), "test-user", "test-project",
                          expected_revision=saved["revision"])
    app = AppTest.from_string("""
from mn_molecular_design_studio.pipeline_graph import save_definition
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder
def submit(path, request):
    return save_definition(request["graph"], "test-user", request["project_id"],
                           expected_revision=request["expected_revision"])
render_pipeline_builder(owner_id="test-user", project_selector=lambda _:"test-project",
    submit_api=submit, search_jobs=lambda **k:{"items":[]})
""").run()
    prefix = "visual-pipeline-test-project"
    app.button(key=prefix + "-open-" + original["id"]).click().run()
    assert not app.exception
    assert app.session_state[prefix + "-graph"]["name"] == "Updated draft"
    app.session_state[prefix + "-versions-open"] = True
    app.run()
    app.button(key=prefix + "-restore").click().run()
    assert not app.exception
    assert app.session_state[prefix + "-graph"]["name"] == "Saved pipeline"
    assert graph.list_definitions("test-user", "test-project")[0]["graph"]["name"] == "Saved pipeline"


def test_pipeline_library_opens_a_saved_pipeline_or_a_blank_canvas(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    draft = graph.new_graph("md_simulation")
    draft["name"] = "Existing pipeline"
    graph.save_definition(draft, "test-user", "project", version=True)
    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: lambda **props: {
        "graph": dict(props["graph"], viewport={"x": 12, "y": 34, "zoom": 1}),
    })
    app = AppTest.from_string("""
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder
render_pipeline_builder(owner_id="test-user", project_selector=lambda _: "project",
    submit_api=lambda *a: (_ for _ in ()).throw(AssertionError("Browsing must not submit a request")),
    search_jobs=lambda **kwargs: {"items": []})
""").run()
    prefix = "visual-pipeline-project"
    key = prefix + "-graph"
    assert not app.exception
    assert key not in app.session_state
    app.button(key=prefix + "-open-" + draft["id"]).click().run()
    assert not app.exception
    assert app.session_state[key]["id"] == draft["id"]

    app.session_state[prefix + "-view"] = "library"
    app.run()
    app.button(key=prefix + "-new").click().run()
    assert not app.exception
    assert app.session_state[key]["nodes"] == []
    assert app.session_state[key]["id"] != draft["id"]
    assert len(graph.list_definitions("test-user", "project")) == 1


def test_canvas_save_as_creates_a_separate_named_draft():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string('''
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import new_graph
from mn_molecular_design_studio.pipeline_graph_ui import _show_pipeline_save_as
prefix = "save-as-test"
if prefix + "-graph" not in st.session_state:
    source = new_graph()
    source["name"] = "Original pipeline"
    st.session_state[prefix + "-graph"] = source
    st.session_state[prefix + "-save-as-open"] = True
def submit_api(endpoint, payload):
    st.session_state["saved-copy"] = payload["graph"]
_show_pipeline_save_as(prefix, "test-project", submit_api)
''').run()
    assert not app.exception
    source_id = app.session_state["save-as-test-graph"]["id"]
    name_key = f"save-as-test-save-as-name-{source_id}"
    app.text_input(key=name_key).set_value("PD-L1 copy").run()
    app.button(key="save-as-test-save-as-submit").click().run()
    assert not app.exception
    saved = app.session_state["saved-copy"]
    assert saved["name"] == "PD-L1 copy"
    assert saved["id"] != source_id
    assert app.session_state["save-as-test-graph"] == saved


def test_archived_project_shows_saved_graph_without_starting_the_editor(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: pytest.fail("Archived project opened an editable canvas"))
    graph.save_definition(graph.new_graph("md_analysis"), "test-user", "archived", version=True)
    app = AppTest.from_string('''
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder
render_pipeline_builder(owner_id="test-user", project_selector=lambda _: "archived",
    submit_api=lambda *a: None, search_jobs=lambda **k: {"items": []}, read_only_projects={"archived"})
''').run()
    assert not app.exception
    assert "read-only" in app.info[0].value
    assert len(app.selectbox(key="visual-pipeline-archived-archived-revision").options) == 2
    assert len(app.get("download_button")) == 1


def test_canvas_recovers_stale_edits_as_a_copy(monkeypatch, tmp_path):
    import streamlit as st
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: lambda **_: st.session_state.get("canvas-event"))
    original = graph.save_definition(graph.new_graph(), "test-user", "test-project")
    script = '''
from mn_molecular_design_studio.api_client import StudioAPIConflictError
from mn_molecular_design_studio.pipeline_graph import PipelineDraftConflictError, save_definition
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder

def submit_api(endpoint, payload):
    assert endpoint == "/api/v1/pipelines/save"
    try:
        return save_definition(payload["graph"], "test-user", payload["project_id"],
                               expected_revision=payload.get("expected_revision"))
    except PipelineDraftConflictError as exc:
        raise StudioAPIConflictError(str(exc)) from exc

render_pipeline_builder(owner_id="test-user", project_selector=lambda _: "test-project",
    submit_api=submit_api, search_jobs=lambda **_: {"items": []})
'''
    first = AppTest.from_string(script).run()
    second = AppTest.from_string(script).run()
    for tab in (first, second):
        tab.button(key="visual-pipeline-test-project-open-" + original["graph"]["id"]).click().run()
    first.session_state["canvas-event"] = {"graph": dict(original["graph"], name="First tab")}
    first.run()
    second.session_state["canvas-event"] = {"graph": dict(original["graph"], name="Second tab")}
    second.run()
    assert not first.exception and not second.exception
    assert any("Your edits are still in this tab" in item.value for item in second.warning)

    prefix = "visual-pipeline-test-project"
    source_id = original["graph"]["id"]
    second.button(key=prefix + "-copy-edits").click().run()
    second.text_input(key=f"{prefix}-save-as-name-{source_id}").set_value("Second tab copy").run()
    second.button(key=prefix + "-save-as-submit").click().run()
    assert not second.exception and not second.warning
    drafts = graph.list_definitions("test-user", "test-project")
    assert {item["graph"]["name"] for item in drafts} == {"First tab", "Second tab copy"}
    copy_id = second.session_state[prefix + "-graph"]["id"]
    assert copy_id != source_id


def test_pipeline_resource_dialog_updates_graph_level_scheduler_policy(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    app = AppTest.from_string('''
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import new_graph
from mn_molecular_design_studio.pipeline_graph_ui import _show_pipeline_resources
prefix = "resource-test"
if prefix + "-graph" not in st.session_state:
    st.session_state[prefix + "-graph"] = new_graph("foundry")
    st.session_state[prefix + "-resources-open"] = True
_show_pipeline_resources(prefix, "test-user", None, lambda *args: {})
''').run()
    assert not app.exception
    graph_id = app.session_state["resource-test-graph"]["id"]
    resource_key = f"resource-test-{graph_id}"
    app.checkbox(key=resource_key + "-resources-sharded").set_value(True).run()
    assert not app.exception
    app.checkbox(key=resource_key + "-resources-serial-batches").set_value(True).run()
    app.number_input(key=resource_key + "-resources-cpu").set_value(16).run()
    app.button(key=f"resource-test-{graph_id}-resources-apply").click().run()
    assert not app.exception
    policy = app.session_state["resource-test-graph"]["candidate_execution"]
    assert policy["mode"] == "sharded"
    assert policy["placement"] == "local"
    assert policy["gpu_device"] == "auto"
    assert policy["one_batch_per_workstation"] is True
    assert policy["cpu_cores"] == 16


@pytest.mark.parametrize("local_submission_id", ["submission-1", None])
def test_pipeline_runs_reconciles_the_local_shared_and_submitted_rows(monkeypatch, local_submission_id):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio.cluster import config
    from mn_molecular_design_studio.cluster import ui as cluster_ui

    monkeypatch.setattr(config, "identity", lambda: "workstation-1")

    def open_results(reference, **options):
        import streamlit as st
        st.session_state["opened-result"] = reference

    monkeypatch.setattr(cluster_ui, "_navigate_to_job_details", open_results)
    app = AppTest.from_string(f'''
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_runs

local = {{"task_group": "campaign", "run_id": "real-run", "cluster_job_id": {local_submission_id!r},
          "status": "completed", "run_dir": "/local/runs/campaign/real-run", "job_code": "ABCDE",
          "pipeline_name": "MD verification", "pipeline_graph_id": "graph-1"}}
shared = {{**local, "cluster_job_id": "submission-1", "node_id": "workstation-1",
          "node_name": "MD workstation", "local_reference": "campaign/real-run",
          "run_dir": "cluster://workstation-1/campaign/real-run"}}
other = {{**shared, "cluster_job_id": "submission-2", "node_id": "workstation-2",
         "node_name": "Other workstation", "pipeline_name": "Independent execution"}}
st.session_state["test-last-job"] = {{"cluster_job_id": "submission-1", "status": "dispatching"}}
st.session_state["test-last-job-graph"] = "graph-1"
_render_pipeline_runs("test", "project-1", lambda **kwargs: {{"items": [local]}},
                      lambda **kwargs: {{"items": [shared, other]}},
                      graph={{"id": "graph-1", "name": "MD verification"}})
''').run()

    assert not app.exception
    assert any(item.value == "2 runs" for item in app.caption)
    assert sum(button.label == "Open results" for button in app.button) == 2
    assert len(app.selectbox(key="test-run-progress").options) == 1
    assert any("MD workstation" in item.value for item in app.caption)
    expected_reference = "cluster:submission-1" if local_submission_id else "campaign/real-run"
    app.button(key=f"test-results-{expected_reference}").click().run()
    assert not app.exception
    assert app.session_state["opened-result"] == expected_reference


def test_new_remote_submission_never_displays_an_old_local_monitor(monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio.cluster import config

    monkeypatch.setattr(config, "identity", lambda: "here")
    app = AppTest.from_string('''
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_runs

local = dict(task_group="campaign", run_id="old", run_dir="/local/runs/campaign/old", job_code="OLD")
remote = dict(cluster_job_id="new", node_id="elsewhere", job_code="NEW", run_dir="cluster://elsewhere/new")
if "test-last-job" not in st.session_state:
    st.session_state["test-last-job"] = remote
    st.session_state["test-run-notice"] = "NEW"
_render_pipeline_runs("test", "project", lambda **kwargs: {"items": [local]}, None)
''').run()
    assert not app.exception
    assert app.selectbox(key="test-run-progress").value is None
    assert any("follow NEW" in item.value for item in app.info)
    assert app.button(key="test-results-cluster:new")
    app.button(key="test-monitor-campaign/old").click().run()
    assert not app.exception
    assert app.selectbox(key="test-run-progress").value == "campaign/old"


def test_canvas_campaign_dialog_keeps_shared_objective_editor_available():
    from streamlit.testing.v1 import AppTest
    app = AppTest.from_string('''
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import new_graph
from mn_molecular_design_studio.pipeline_graph_ui import _show_pipeline_campaign
prefix = "campaign-test"
if prefix + "-graph" not in st.session_state:
    st.session_state[prefix + "-graph"] = new_graph("foundry")
    st.session_state[prefix + "-campaign-open"] = True
_show_pipeline_campaign(prefix, None, lambda *args: {})
''').run()
    assert not app.exception
    assert any("Use a shared campaign objective" in item.label for item in app.checkbox)
    app.button(key="campaign-test-campaign-apply").click().run()
    assert not app.exception


def test_pipeline_settings_store_step_execution_override_and_node_reports_it(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    app = AppTest.from_string('''
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import new_graph
from mn_molecular_design_studio.pipeline_blocks import add_block
from mn_molecular_design_studio.pipeline_graph_ui import _show_pipeline_resources
from mn_molecular_design_studio.pipeline_node_ui import _render_step_execution
prefix = "test"
if prefix + "-graph" not in st.session_state:
    graph = new_graph("cofold_protein_protein")
    predictor = next(item["id"] for item in graph["nodes"] if item["data"]["kind"] == "boltz2")
    graph, _ = add_block(graph, "esm_if1", source=predictor)
    st.session_state[prefix + "-graph"] = graph
    st.session_state[prefix + "-resources-open"] = True
_show_pipeline_resources(prefix, "test-user", None, lambda *args: {})
graph = st.session_state[prefix + "-graph"]
node = next(item for item in graph["nodes"] if item["data"]["kind"] == "esm_if1")
if not st.session_state[prefix + "-resources-open"]:
    _render_step_execution(node, graph, "step-test")
''').run()
    assert not app.exception
    graph_data = app.session_state["test-graph"]
    prefix = f"test-{graph_data['id']}"
    node_id = next(item["id"] for item in graph_data["nodes"] if item["data"]["kind"] == "esm_if1")
    app.number_input(key=f"{prefix}-{node_id}-scheduler-size").set_value(7).run()
    app.button(key=prefix + "-resources-apply").click().run()
    assert not app.exception
    saved = next(item["data"]["execution"] for item in app.session_state["test-graph"]["nodes"] if item["id"] == node_id)
    assert saved["mode"] == "sharded"
    assert saved["placement"] == "local"
    assert any("7 inputs per scheduler batch" in item.value for item in app.caption)


@pytest.mark.parametrize('failure_policy', ['all', 'partial'])
def test_explicit_partial_fan_in_reports_missing_branch_without_changing_saved_default(execution_harness, monkeypatch, failure_policy):
    base, calls, _ = execution_harness
    target = copy.deepcopy(next(n for n in base['nodes'] if n['data']['kind'] == 'target'))
    target['id'] = 'target'
    graph_data = graph.new_graph('blank')
    result_node = node('results', 'results')
    if failure_policy == 'partial':
        result_node['data']['execution'] = {'failure_policy': 'partial'}
    graph_data['nodes'] = [target, node('rfd3', 'good'), node('rfd3', 'bad'), result_node]
    graph_data['edges'] = [edge('target', 'good'), edge('target', 'bad'), edge('good', 'results'), edge('bad', 'results')]
    original_submit = runner._submit
    def submit(request, parent, current_node, **kwargs):
        if current_node['id'] == 'bad':
            raise RuntimeError('Independent generator failed')
        return original_submit(request, parent, current_node, **kwargs)
    monkeypatch.setattr(runner, '_submit', submit)
    run = runner.run_graph_pipeline(graph_data, 'partial-fan-in', 'owner', 'project', reuse_completed=False)
    payload = json.loads((run / 'result.json').read_text())
    assert payload['success'] is (failure_policy == 'partial')
    states = payload['outputs']['pipeline_nodes']
    if failure_policy == 'partial':
        assert states['results']['missing_branches'] == ['bad']
        assert payload['outputs']['comparison_status'] == 'partial'
        assert payload['outputs']['candidates'][0]['raw_metadata']['partial_pool']['missing_branches'] == ['bad']
    else:
        assert states['results']['status'] == 'blocked'


def test_timed_pipeline_objective_requires_no_filter_node_and_round_trips():
    target, generator, results = node('target', 'target'), node('rfd4', 'generator'), node('results', 'results')
    definition = {'schema_version': graph.SCHEMA, 'id': 'e' * 32,
                  'nodes': [target, generator, results],
                  'edges': [edge('target', 'generator'), edge('generator', 'results')],
                  'shared_campaign': {'enabled': True, 'objective_type': 'time',
                                      'generator_nodes': ['generator'], 'max_attempts': 100,
                                      'max_runtime_seconds': 1800}}
    saved = graph.validate_graph(definition)['graph']
    scope = saved['shared_campaign']
    assert scope['validation_stages'] == []
    assert scope['accepted_target'] is None and scope['generated_target'] is None
    assert 'acceptance_node' not in scope
    assert graph.validate_graph(saved)['graph']['shared_campaign'] == scope


def test_passing_objective_references_optional_format_aware_filter_node():
    from mn_molecular_design_studio.validation_acceptance import METRICS
    target, generator = node('target', 'target'), node('rfd4', 'generator')
    merge, accept, results = node('candidate_merge', 'collection'), node('shared_filter', 'acceptance'), node('results', 'results')
    accept['data']['params'].update(binder_format='peptide', target_type='fasta_idr',
                                   rules=[{'field': METRICS['iptm']['field'], 'operator': '>=', 'value': .71}])
    definition = {'schema_version': graph.SCHEMA, 'id': 'f' * 32,
                  'nodes': [target, generator, merge, accept, results],
                  'edges': [edge('target', 'generator'), edge('generator', 'collection'),
                            edge('collection', 'acceptance'), edge('acceptance', 'results')],
                  'shared_campaign': {'enabled': True, 'objective_type': 'accepted',
                                      'generator_nodes': ['generator'], 'accepted_target': 100, 'max_attempts': 300,
                                      'acceptance_node': 'acceptance',
                                      'validation_stages': [{'workflow': 'refolding.optimized_prediction',
                                                             'parameters': {'engine': 'boltz2'}}]}}
    saved = graph.validate_graph(definition)['graph']
    stage = saved['shared_campaign']['validation_stages'][0]
    assert stage['acceptance_node'] == 'acceptance'
    assert stage['acceptance_policy']['mandatory_filters'][0]['value'] == .71
    assert stage['acceptance_policy']['binder_format'] == 'peptide'
    assert stage['acceptance_policy']['target_type'] == 'fasta_idr'
    assert graph.validate_graph(saved)['graph']['shared_campaign'] == saved['shared_campaign']
    definition['shared_campaign'] = {'enabled': True, 'objective_type': 'generated',
                                     'generator_nodes': ['generator'], 'generated_target': 10, 'max_attempts': 10}
    generator['data']['params']['num_designs'] = 10
    scope = graph.validate_graph(definition)['graph']['shared_campaign']
    assert 'acceptance_node' not in scope
    assert scope['validation_stages'] == []  # Optional filter remains an ordinary pipeline node.
    generator['data']['params']['num_designs'] = 9
    with pytest.raises(ValueError, match='target exceeds the sum of selected per-branch design targets'):
        graph.validate_graph(definition)


def test_campaign_stop_compiles_filter_and_limits_to_existing_native_rfd4_controller():
    target, generator = node("target", "target"), node("rfd4", "rfd4")
    generator["data"]["params"].update(
        task="protein_binder", input_mode="condition_spec", seed=2026110101,
        condition_spec="idr_peptide_binder:\n  input: idr_sequence_carrier.cif\n  contig: 70-110, /0, A1-70\n  conditions:\n    C_SEQ:\n      true:\n        - select: sel('A')\n",
        options_json='{"filter_conditions":false,"folding_engine":"openfold3_jax","folding_recycles":5,"refold":true}',
        num_designs=3000, length_min=70, length_max=110,
    )
    scientific_filter = node("shared_filter", "acceptance")
    scientific_filter["data"]["params"].update(
        binder_format="miniprotein", target_type="fasta_idr",
        rules=[
            {"field": "common.confidence.generator.complex.ptm", "operator": ">=", "value": .55},
            {"field": "common.confidence.generator.complex.iptm", "operator": ">=", "value": .7},
            {"field": "common.interface.native.rfd4_proteina.binder_residue_count_4a", "operator": ">=", "value": 7},
            {"field": "common.geometry.native.rfd4_proteina.backbone_ca_clashes_2_5a", "operator": "<=", "value": 0},
            {"field": "common.confidence.generator.interface.pae_bidirectional_norm31", "operator": "<=", "value": .35},
        ],
        informational_scores=["common.confidence.generator.complex.plddt", "common.confidence.generator.interface.ipae_coi"],
    )
    collection = node("candidate_merge", "collection")
    stop = node("campaign_stop", "stop")
    stop["data"]["params"].update(
        passing_design_target=100, max_design_attempts=100000, designs_per_job=50,
        max_concurrent_generation_jobs=4, max_concurrent_validations=4,
        workstation_selection="eligible", gpu_selection="all", unique_accepted=False,
        max_runtime_hours=12.5, deadline_at="2026-11-02T08:30:00+01:00",
    )
    results = node("results", "results")
    definition = {
        "schema_version": graph.SCHEMA, "id": "e" * 32, "name": "Tau IDR RFD4 acceptance run",
        "workflow_mode": "native_complete", "nodes": [target, generator, collection, scientific_filter, stop, results],
        "edges": [edge("target", "rfd4"), edge("rfd4", "collection"), edge("collection", "acceptance"),
                  edge("acceptance", "stop"), edge("stop", "results")],
        "viewport": {"x": 0, "y": 0, "zoom": 1},
    }

    plan = graph.validate_graph(definition)
    saved = plan["graph"]
    campaign = next(item for item in saved["nodes"] if item["id"] == "rfd4")["data"]["params"]["distributed_campaign"]
    assert plan["order"] == ["target", "rfd4", "collection", "acceptance", "stop", "results"]
    assert plan["campaign_stops"]["stop"]["generator_tool"] == "rfd4_proteina"
    assert campaign["accepted_target"] == 100
    assert campaign["max_attempts"] == 100000
    assert campaign["native_designs_per_job"] == 50
    assert campaign["max_concurrent_generation_jobs"] == 4
    assert campaign["max_concurrent_validations"] == 4
    assert campaign["resources"]["cpu_cores"] == 8
    assert campaign["resources"]["min_vram_gb"] == 16.0
    assert campaign["workstation_selection"] == "eligible"
    assert campaign["gpu_selection"] == "all"
    assert campaign["max_runtime_seconds"] == 45000
    assert campaign["deadline_at"] == "2026-11-02T07:30:00+00:00"
    assert campaign["remote_artifact_policy"] == "defer_accepted"
    acceptance_policy = campaign["validation_stages"][0]["acceptance_policy"]
    assert [rule["field"] for rule in acceptance_policy["mandatory_filters"]] == [rule["field"] for rule in scientific_filter["data"]["params"]["rules"]]
    assert acceptance_policy["informational_scores"] == scientific_filter["data"]["params"]["informational_scores"]
    request = runner.node_request("rfd4", next(item for item in saved["nodes"] if item["id"] == "rfd4")["data"]["params"],
                                  {"target": {"target_pdb": "/tmp/tau-idr.cif", "target_chains": ["A"]}},
                                  "Tau IDR RFD4 campaign")
    assert request["parameters"]["options"]["refold"] is True
    assert request["parameters"]["distributed_campaign"]["max_attempts"] == 100000


def test_campaign_stop_requires_filter_and_a_verified_upstream_campaign_adapter():
    target, generator = node("target", "target"), node("pxdesign", "generator")
    sequence = node("ligandmpnn", "sequence")
    collection = node("candidate_merge", "collection")
    stop, results = node("campaign_stop", "stop"), node("results", "results")
    definition = {"schema_version": graph.SCHEMA, "id": "d" * 32,
                  "nodes": [target, generator, sequence, collection, stop, results],
                  "edges": [edge("target", "generator"), edge("generator", "sequence"),
                            edge("sequence", "collection"), edge("collection", "stop"), edge("stop", "results")]}
    with pytest.raises(ValueError, match="directly after a Shared scientific filters"):
        graph.validate_graph(definition)

    filter_node = node("shared_filter", "filter")
    filter_node["data"]["params"]["rules"] = [{"field": "common.confidence.generator.complex.iptm", "operator": ">=", "value": .7}]
    definition["nodes"] = [target, generator, sequence, collection, filter_node, stop, results]
    definition["edges"] = [edge("target", "generator"), edge("generator", "sequence"), edge("sequence", "collection"),
                            edge("collection", "filter"),
                            edge("filter", "stop"), edge("stop", "results")]
    with pytest.raises(ValueError, match="verified validated-count campaign adapter"):
        graph.validate_graph(definition)


def test_campaign_stop_executes_after_candidate_filter_and_reports_controller_counts(execution_harness, tmp_path, monkeypatch):
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json, write_json
    graph_data, _calls, _parents = execution_harness
    target = next(item for item in graph_data["nodes"] if item["data"]["kind"] == "target")
    target_path = Path(target["data"]["params"]["target_pdb"])
    target["data"]["params"].update(target_chains="A", hotspots="", coldspots="")
    generator = node("rfd4", "rfd4-campaign")
    acceptance = node("shared_filter", "acceptance")
    acceptance["data"]["params"].update(target_type="fasta_idr", rules=[
        {"field": "iptm", "operator": ">=", "value": .7},
    ])
    collection, stop, results = node("candidate_merge", "collection"), node("campaign_stop", "stop"), node("results", "results")
    stop["data"]["params"].update(passing_design_target=1, max_design_attempts=5, designs_per_job=1)
    graph_data["name"] = "RFD4 IDR campaign stop runtime test"
    graph_data["workflow_mode"] = "native_complete"
    graph_data["nodes"] = [target, generator, collection, acceptance, stop, results]
    graph_data["edges"] = [edge(target["id"], generator["id"]), edge(generator["id"], collection["id"]),
                            edge(collection["id"], acceptance["id"]), edge(acceptance["id"], stop["id"]),
                            edge(stop["id"], results["id"])]
    from mn_molecular_design_studio import candidate_pipeline
    monkeypatch.setattr(candidate_pipeline, "preflight", lambda *_args, **_kwargs: None)
    candidate = {
        "candidate_id": "rfd4-design-1", "source_tool": "rfd4_proteina",
        "stage": "generation.backbone_sequence", "binder_sequence": "KLMNP",
        "complex_pdb": str(target_path), "target_pdb": str(target_path),
        "target_chains": ["A"], "binder_chains": ["B"], "metrics": {"iptm": .8},
        "raw_metadata": {},
    }
    child = tmp_path / "rfd4-campaign-child"
    child.mkdir()
    normalized = child / "artifacts/normalized_candidates"
    normalized.mkdir(parents=True)
    (normalized / "candidates.jsonl").write_text(json.dumps(candidate) + "\n")
    (child / "artifacts/distributed_campaign").mkdir(parents=True)
    write_json(child / "artifacts/distributed_campaign/summary.json", {
        "campaign_id": "campaign-fixture", "status": "target_reached",
        "validation_acceptance": {"accepted": 1, "rejected": 0},
        "counters": {"designs_started": 1, "designs_completed": 1},
        "termination_reason": "accepted_target_reached",
    })
    write_json(child / "input.json", {"params": {}})
    write_json(child / "result.json", {"success": True, "metrics": {"candidate_count": 1}})

    def submit(_request, parent, _node, **_kwargs):
        write_json(child / "metadata.json", {"status": "completed", "tool": "rfd4_proteina", "job_code": "RF-1",
                                              "pipeline_parent_run_dir": str(parent)})
        return child

    monkeypatch.setattr(runner, "_submit", submit)
    run = runner.run_graph_pipeline(graph_data, graph_data["name"], "owner", "project", reuse_completed=False)
    result = read_json(run / "result.json")
    stop_result = result["outputs"]["workflow_summary"]["campaign_stop"]["stop"]
    assert result["success"] is True
    assert len(result["outputs"]["candidates"]) == 1
    assert stop_result["controller"] == "existing_native_distributed_campaign"
    assert stop_result["generator_node"] == "rfd4-campaign"
    assert stop_result["campaign_summary"]["validation_acceptance"] == {"accepted": 1, "rejected": 0}
    assert stop_result["campaign_summary"]["termination_reason"] == "accepted_target_reached"


def test_ipsae_structure_analysis_outputs_candidates_for_downstream_acceptance():
    analysis = graph.NODE_CATALOG["ipsae"]
    acceptance = graph.NODE_CATALOG["shared_filter"]

    assert analysis["outputs"][0]["type"] == "candidates"
    assert "candidates" in analysis["inputs"][0]["accepts"]
    assert analysis["outputs"][0]["type"] in acceptance["inputs"][0]["accepts"]


def test_canvas_archive_moves_open_draft_and_can_restore_it(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    original = graph.new_graph("md_analysis")
    graph.save_definition(original, "test-user", "test-project", version=True)
    script = '''
from mn_molecular_design_studio.pipeline_graph import set_draft_archived
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder

def submit_api(endpoint, payload):
    return set_draft_archived("test-user", payload["project_id"], endpoint.split("/")[-2],
        archived=payload["archived"], expected_revision=payload["expected_revision"])

render_pipeline_builder(owner_id="test-user", project_selector=lambda _: "test-project",
    submit_api=submit_api, search_jobs=lambda **_: {"items": []})
'''
    app = AppTest.from_string(script).run()
    prefix = "visual-pipeline-test-project"
    app.button(key=prefix + "-open-" + original["id"]).click().run()
    assert app.session_state[prefix + "-graph"]["id"] == original["id"]
    app.session_state[prefix + "-versions-open"] = True
    app.run()
    app.button(key=prefix + "-archive").click().run()
    assert not app.exception
    assert app.session_state[prefix + "-view"] == "library"
    assert graph.list_definitions("test-user", "test-project") == []
    app.button(key=prefix + "-unarchive").click().run()
    assert not app.exception
    assert graph.list_definitions("test-user", "test-project")[0]["versions"] == 1
    assert app.session_state[prefix + "-graph"]["id"] == original["id"]
