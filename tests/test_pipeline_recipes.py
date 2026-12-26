"""Gallery recipes use the public template, graph and Run setup contracts."""
from pathlib import Path

import pytest

from mn_molecular_design_studio import pipeline_graph as graphs
from mn_molecular_design_studio.ligand_compounds import write_compound_set
from mn_molecular_design_studio.pipeline_execution_review import execution_rows, overview
from mn_molecular_design_studio.pipeline_molecule_inputs import molecular_task
from mn_molecular_design_studio.pipeline_recipes import RECIPES
from mn_molecular_design_studio.pipeline_run_preview import review_pipeline
from mn_molecular_design_studio.pipeline_templates import catalog
from test_api_integrations import api_data, headers


@pytest.fixture
def prepared(tmp_path, monkeypatch):
    monkeypatch.setattr(graphs, "app_home", lambda: tmp_path)
    compounds = tmp_path / "set.json"
    write_compound_set(compounds, name="Test", owner_id="owner", project_id="project", created_at="2026",
                       compounds=[{"compound_id": str(i), "smiles": "CCO"} for i in range(2)])
    inputs = {
        "target": dict(target_pdb=str(Path(__file__).parent / "fixtures/pdl1_p4_ca.pdb"), target_chains="B"),
        "compound_set_input": dict(compound_set_file=str(compounds)),
        "sequence_set_input": dict(sequences=">one\nAAAA\n>two\nGGGG"),
        "structure_set_input": dict(structure_paths=["a.pdb", "b.pdb"]),
        "run_source": dict(run_reference="run:preview"),
        "molecule_source": dict(source_run_dir="selection"),
        "md_source": dict(source_run_dir="md", option_id="one", topology_relative_path="topology.pdb"),
        "ligand_sdf_input": dict(ligand_sdf="example.sdf"),
        "tile_complex_prepare": dict(workflow_parameters={"source_pdb": "sample.pdb"}),
        "tile_md_gromacs": dict(workflow_parameters={"ligand_key": "LIG"}),
        "tile_prepare_library": dict(workflow_parameters=dict(
            source_files=["screen.csv"], library_name="demo", output_directory="prepared")),
        "tile_library_centroids": dict(workflow_parameters={"output_directory": "clusters"}),
        "active_target": dict(target_pdb="receptor.pdb", reference_ligand_sdf="example.sdf"),
        "active_docking": dict(worker_nodes=["preview"]),
    }

    def configure(key):
        graph = graphs.use_shared_pipeline_template(key)
        for node in graph["nodes"]:
            kind, params = node["data"]["kind"], node["data"]["params"]
            params.update(inputs.get(kind, {}))
            if kind == "tile_library_centroids" and key == "reduce_compounds":
                params["workflow_parameters"].update(library_id="demo", feature_manifest="fingerprints.json")
            if kind.startswith("tile_docking_"):
                params["workflow_parameters"].update(center_x=1., center_y=2., center_z=3.)
            if kind == "interaction_reference":
                params.update(analysis_run="test-report", analysis_item="item_000000", profile_digest="a" * 64)
            if kind == "docked_pose_source":
                params["target_contacts"] = [dict(residue="A:10:SER", interaction="hydrogen_bond")]
                if params["pose_input"] != "Docking scores":
                    params.update(source_job="campaign/demo", source_step=node["id"] + "-poses" if
                                  params["pose_input"] == "Saved engine poses" else "output")
                elif any(e["target"] == node["id"] for e in graph["edges"]):
                    params["connected_score_threshold"] = -6.0
                else:
                    params["docking_sources"] = [dict(source_job="campaign/demo", field="vina_score",
                                                      direction="lower", threshold=-6.0)]
            if kind == "tile_complex_prepare" and any(edge["target"] == node["id"] for edge in graph["edges"]):
                params["workflow_parameters"].pop("source_pdb", None)
            if kind in {"tile_pose_redocking", "tile_hybrid_pose_assessment"}:
                options = params["workflow_parameters"]
                options.update(center_x=1., center_y=2., center_z=3., target_numbering_file="map.json",
                               contact_residue="A:10:SER")
                if kind == "tile_pose_redocking":
                    options["pharmacophore_query"] = "features.json"
                    if options["engine"] == "alphafold3":
                        options["accept_alphafold3_terms"] = True
        return graph

    return configure


@pytest.mark.parametrize("key", RECIPES)
def test_recipe_is_connected_ready_and_reusable(key, prepared):
    graph = prepared(key)
    review = review_pipeline(graph)
    assert review.ready, review.issues
    assert review.plan == graphs.validate_graph(graph, require_inputs=True, require_files=False)
    ends = {n["id"] for n in graph["nodes"]} - {edge["source"] for edge in graph["edges"]}
    assert ends and ends == {n["id"] for n in graph["nodes"] if n["data"]["kind"] == "results"
                             or key == "hybrid_library_screen" and n["data"]["kind"] == "active_results"}
    assert len({tuple(n["position"].values()) for n in graph["nodes"]}) == len(graph["nodes"])
    clean = graphs.template_draft(graph)
    original = graphs.get_shared_pipeline_template(key)["graph"]
    assert clean.get("layout_groups") == original.get("layout_groups")
    assert clean["edges"] == original["edges"]
    assert clean["nodes"] == original["nodes"]


@pytest.mark.parametrize("key", RECIPES)
def test_each_recipe_opens_run_setup_and_monitor_without_submitting(key, prepared):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio.pipeline_monitor import monitor_graph
    from mn_molecular_design_studio.pipeline_run_preview import step_labels

    graph = prepared(key)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_run_setup

def unexpected(*args):
    raise AssertionError("Opening Run setup must never submit a job")

_render_pipeline_run_setup("recipe", "project", st.session_state.graph, unexpected, True)
""")
    app.session_state.graph = graph
    app.run()
    assert not app.exception
    assert not app.button(key="recipe-submit-run").disabled
    # A queued controller has its submitted graph before it publishes execution receipts.
    monitor = monitor_graph("campaign/queued", {"status": "queued"}, graph, {})
    assert {card["id"]: card["label"] for card in monitor["cards"]} == step_labels(graph)
    assert all(card["status"] == "Pending" for card in monitor["cards"])
    assert len(monitor["edges"]) == len(graph["edges"])


def _review_rows(graph):
    return execution_rows(review_pipeline(graph), read_path=lambda path, _: Path(path), names={})


def test_mixed_comparison_reuses_both_inputs_and_only_selected_chains(prepared):
    from mn_molecular_design_studio.engine.workflow_engine.workflows import design
    from mn_molecular_design_studio.pipeline_execution_review import connected_sources
    from mn_molecular_design_studio.pipeline_run_preview import step_labels

    graph = prepared("compare_docking_cofolding")
    by_kind = {n["data"]["kind"]: n for n in graph["nodes"]}
    assert len(graph["nodes"]) == 7 and len(graph["edges"]) == 10
    for kind in ("tile_docking_unidock_pro", "tile_docking_rosetta_ligand", "cofold_input"):
        assert {e["targetHandle"]: e["source"] for e in graph["edges"] if e["target"] == by_kind[kind]["id"]} == {
            "target": by_kind["target"]["id"], "compounds": by_kind["compound_set_input"]["id"],
        }
    params = by_kind["cofold_input"]["data"]["params"]
    path = by_kind["compound_set_input"]["data"]["params"]["compound_set_file"]
    task = molecular_task(params, {"target": {"target": by_kind["target"]["data"]["params"]},
                                  "compounds": {"tile_artifact": {"path": path}}}, resolve_path=str)
    sequences = design._sequences_by_chain(Path(task["target_pdb"]))
    assert task["target_protein_sequences"] == sequences["B"] != sequences["A"]
    assert task["compound_set_file"] == path
    rows = _review_rows(graph)
    assert overview(rows) == "7 steps · 3 branches · 1 shared structure input"
    assert {r.data["kind"]: r.inputs for r in rows if r.main} == {
        "tile_docking_unidock_pro": "2 compounds", "tile_docking_rosetta_ligand": "2 compounds",
        "af3": "2 sequence–compound pairs",
    }
    labels = step_labels(graph)
    routes = {key: destinations for key, _, destinations in connected_sources(rows, labels)}
    assert set(routes) == {by_kind[k]["id"] for k in ("target", "compound_set_input")}
    assert set(routes[by_kind["target"]["id"]]) == {
        "Uni-Dock Pro", "RosettaLigand", "AlphaFold3 (sequence from structure)"}
    assert set(routes[by_kind["compound_set_input"]["id"]]) == {"Uni-Dock Pro", "RosettaLigand", "AlphaFold3"}
    compute = {r.data["kind"]: r.compute for r in rows if r.main}
    assert "CPU only" in compute["tile_docking_rosetta_ligand"]
    assert "1 GPU" in compute["tile_docking_unidock_pro"] and "1 GPU" in compute["af3"]


def test_empty_template_points_to_the_input_instead_of_reporting_a_missing_file(monkeypatch, tmp_path):
    from mn_molecular_design_studio.pipeline_execution_review import connected_sources
    from mn_molecular_design_studio.pipeline_run_preview import step_labels

    monkeypatch.setattr(graphs, "app_home", lambda: tmp_path)
    graph = graphs.use_shared_pipeline_template("compare_docking_cofolding")
    rows = _review_rows(graph)
    assert not list(connected_sources(rows, step_labels(graph)))
    dock = next(r for r in rows if r.data["kind"] == "tile_docking_rosetta_ligand")
    assert dock.inputs == "Target Structure + Compound set"
    assert [selection.summary for _, selection in dock.connections] == [
        "Load a target structure before running the pipeline.", "Choose an available compound set."]


def test_collection_counts_and_single_segment_constraint(prepared):
    for key, expected in (("sequence_compound_pairs", "4 sequence–compound pairs"),
                          ("relax_structures", "2 structures"), ("compare_sequence_folds", "2 prediction inputs")):
        rows = [r for r in _review_rows(prepared(key)) if r.main]
        assert rows and all(row.inputs == expected for row in rows)
    graph = prepared("md_segment_review")
    params = graph["nodes"][0]["data"]["params"]
    params["md_selections"] = [dict(source_run_dir="md", option_id=option, topology_relative_path="a.pdb")
                               for option in ("one", "two")]
    assert any("require one trajectory" in issue.message for issue in review_pipeline(graph).issues)


def test_preset_limits_new_comparisons_and_categories_cover_inputs(prepared):
    entries, errors = catalog("owner", None, None)
    assert not errors
    topics = {item.key: item.topics for item in entries}
    assert topics["sequence_compound_pairs"] >= {"Proteins", "Small molecules"}
    assert topics["check_saved_poses"] >= {"Small molecules", "Analysis"}
    assert topics["cluster_structures"] >= {"Proteins", "Analysis"}
    assert topics["md_segment_review"] >= {"Analysis", "MD"}
    nodes = [n["data"]["kind"] for n in prepared("compare_docking")["nodes"]]
    limited, errors = catalog("student", None, {"nodes": nodes})
    assert not errors and {e.key for e in limited} == {"dock_compounds", "compare_docking"}


def test_student_can_preview_and_fork_recipes_without_publishing(api_data):
    client = api_data["client"]
    reader = headers(api_data, "student")
    base = "/api/v1/pipelines/shared-templates"
    listing = {item["id"]: item for item in client.get(base, headers=reader).json()["items"]}
    for key in RECIPES:
        path = base + "/" + key
        record = client.get(path, headers=reader).json()
        assert record["revision"] == listing[key]["revision"]
        draft = client.post(path + "/use", headers=reader).json()["graph"]
        assert draft["id"] != record["graph"]["id"]
        assert {**draft, "id": record["graph"]["id"]} == record["graph"]
    assert client.post(base + "/save", json={"graph": draft, "name": "Student"}, headers=reader).status_code == 403


@pytest.mark.parametrize("key", ["library_to_md_shortlist", "paired_pose_shortlist", "hybrid_counter_screen",
                                "saved_screen_to_shortlist", "reference_hits", "reference_screen_to_shortlist",
                                "target_panel", "library_to_md", "library_to_md_empty"])
def test_screening_outputs_follow_selection_ports(key, prepared, tmp_path, monkeypatch):
    """Run the actual scheduler graph and filters with synthetic worker responses."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from mn_molecular_design_studio import candidate_execution, connected_ligand_screen, docked_pose_shortlist, workspace
    from mn_molecular_design_studio.cluster import candidate_batches
    from mn_molecular_design_studio.engine.workflow_engine.workflows import graph_pipeline as runner
    from mn_molecular_design_studio.ligand_compounds import load_compound_set

    md = key in {"library_to_md", "library_to_md_empty"}
    graph = prepared("library_to_md" if md else key)
    if key in {"reference_hits", "reference_screen_to_shortlist"}:
        from mn_molecular_design_studio import interaction_profile

        model = dict(version=1, numbering="author", sha256="d"*64, types=["hydrogen_bond"],
                     contacts=["A:10:SER"], interactions=[["A:10:SER", "SC", "hydrogen_bond"]])
        receipt = {"run": "test-report", "item": "item_000000", "digest": "a"*64, "profile": model}
        monkeypatch.setattr(interaction_profile, "reference", lambda *args: receipt)
        graph["edges"].reverse()
    if key == "saved_screen_to_shortlist":
        from mn_molecular_design_studio.pipeline_blocks import insert_block
        wire = next(e for e in graph["edges"] if e["source"] == "hits")
        graph, diversity = insert_block(graph, wire["id"], "tanimoto_diversity", "in")
        by_id = {n["id"]: n["data"]["params"] for n in graph["nodes"]}
        by_id["counter-screen"]["workflow_parameters"]["docking_mode"] = "classic"
        by_id["primary-unidock_pro"]["workflow_parameters"]["docking_mode"] = "classic"
        by_id["counter-unidock_pro"]["workflow_parameters"]["docking_mode"] = "hybrid"
    if md:
        from mn_molecular_design_studio import md_sources, md_pipeline, runtime
        from mn_molecular_design_studio.cluster import config
        from mn_molecular_design_studio.cache_provenance import file_digest
        by_id = {node["id"]: node["data"]["params"] for node in graph["nodes"]}
        by_id["receptor-2-poses"]["criterion"] = "Avoid H-bond"
        if key == "library_to_md_empty":
            by_id["md-pick"]["rules"][0]["value"] = 2
        monkeypatch.setattr(config, "identity", lambda: "local")
        monkeypatch.setattr(runtime, "runs_root", lambda: tmp_path)
        redock = tmp_path / "ligand-docking" / "redock"
        refined = redock / "artifacts/assessment/artifacts/steps/rosetta_fastrelax/artifacts/analysis/item_000001"
        refined.mkdir(parents=True)
        md_jobs = []
        monkeypatch.setattr(md_sources, "discover_source_options", lambda job: [
            {"option_id": "production", "topology_paths": [Path(job["run_dir"]) / "top.pdb"]}])
        monkeypatch.setattr(md_pipeline, "source_output", lambda p, **kw: {
            "md_source": {"source_run_dir": p["source_run_dir"], "topology_path": str(tmp_path / "simulate/top.pdb"),
                          "trajectory_path": str(tmp_path / "simulate/production.xtc")}})
    if key == "target_panel":
        by_id = {node["id"]: node["data"]["params"] for node in graph["nodes"]}
        by_id["receptor-1-poses"]["criterion"] = "Engine agreement"
        by_id["receptor-3-poses"]["criterion"] = "Avoid H-bond"
    ligand = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(ligand, randomSeed=42) == 0
    sdf = tmp_path / "example.sdf"
    with Chem.SDWriter(str(sdf)) as writer:
        writer.write(ligand)
    if md:
        pdb = refined / "refined_complex.pdb"
        bound = refined / "refined_ligand.sdf"
        bound.write_bytes(sdf.read_bytes())
        pdb.write_text("\n".join(line[:17] + "LIG X   1" + line[26:] for line in
                                 Chem.MolToPDBBlock(ligand).splitlines() if line.startswith("HETATM")) + "\nEND\n")
    csv = tmp_path / "library.csv"
    csv.write_text("id,smiles\nyes,CCO\nno,CC\nunknown,CO\n")
    for node in graph["nodes"]:
        data = node["data"]
        if data["kind"] == "tile_prepare_library":
            data["params"]["workflow_parameters"].update(source_files=[str(csv)], output_directory=str(tmp_path))
        if data["kind"] == "tile_library_centroids":
            data["params"]["workflow_parameters"]["output_directory"] = str(tmp_path)
        if data["kind"] == "active_target":
            data["params"].update(target_pdb=str(Path(__file__).parent / "fixtures/pdl1_p4_ca.pdb"),
                                  reference_ligand_sdf=str(sdf))
        if data["kind"] == "ligand_sdf_input":
            data["params"]["ligand_sdf"] = str(sdf)
        if "execution" in data:
            data["execution"]["placement"] = "local"
        for field in ("target_numbering_file", "pharmacophore_query"):
            options = data["params"].get("workflow_parameters", {})
            if field in options:
                path = tmp_path / options[field]
                path.write_text("{}")
                options[field] = str(path)

    def poses(engine, counter=False):
        for compound in ("yes", "no", "unknown"):
            metrics = {"pose_engine": engine, "posebusters_passed_all": True, "posebusters_failed_test_count": 0,
                       "shortlist_target_direct_hbond_residues": 1, "target_side_chain_hydrogen_bond": True,
                       "target_side_chain_angle_supported_hydrogen_bond": True}
            if counter:
                metrics["target_residue_hydrogen_bond"] = None if compound == "unknown" else compound == "no"
                if key in {"library_to_md_shortlist", "saved_screen_to_shortlist", "reference_screen_to_shortlist"}:
                    metrics["target_hydrogen_bond_regions"] = 0
                elif compound != "unknown":
                    metrics["target_hydrogen_bond_regions"] = int(compound == "no")
            yield dict(candidate_id=compound, source_tool="pose_redocking", stage="analysis", metrics=metrics,
                       raw_metadata=dict(compound_id=compound, ligand_smiles="CCO", pose_reference_sha256="frame",
                                         pose_geometry=dict(smiles="CCO", xyz=[[0,0,0],[1,0,0],[2,1,0]])))

    def prepare(request, parent, node, **kwargs):
        if md and node["id"] in {"md-prepare", "simulate", "analyze"}:
            from test_md_pipeline import _analysis_child
            settings = request["parameters"]
            md_jobs.append(node["id"])
            child = tmp_path / node["id"]
            child.mkdir()
            runner.write_json(child / "metadata.json", {"status": "completed", "success": True})
            prepared_path = tmp_path / "md-prepare/prepared.pdb"
            if node["id"] == "md-prepare":
                assert Path(settings["source_pdb"]) == pdb
                prepared_path.write_bytes(pdb.read_bytes())
                runner.write_json(child / "result.json", {"success": True, "outputs": {"prepared_complex": str(prepared_path)}})
            elif node["id"] == "simulate":
                assert Path(settings["complex_pdb"]) == prepared_path
                assert Path(settings["ligand_sdf"]) == bound
                assert settings["ligand_key"] == "LIG|X|1|_"
                (child / "production.xtc").write_bytes(b"synthetic")
                (child / "top.pdb").write_bytes(pdb.read_bytes())
                runner.write_json(child / "result.json", {"success": True})
            else:
                assert Path(settings["trajectory_path"]) == tmp_path / "simulate/production.xtc"
                return _analysis_child(tmp_path)
            return child
        field = {"prepare": "feature_manifest", "centroids": "centroid_manifest"}[node["id"]]
        child = tmp_path / node["id"]
        child.mkdir()
        if field == "centroid_manifest":
            assert request["parameters"]["library_id"] == "prepared"
        (child / field).write_text("{}")
        runner.write_json(child / "metadata.json", {"status": "completed", "success": True})
        runner.write_json(child / "result.json", {"success": True, "outputs": {"library_id": "prepared", field: field}})
        return child

    def screen(parent, current, graph, wiring, upstream, *args):
        recipe = connected_ligand_screen.active_recipe(graph, wiring, upstream)
        steps = {n["data"]["kind"]: n["data"]["params"] for n in recipe["nodes"]}
        assert steps["active_seed"]["library_id"] == steps["active_library"]["library_id"] == "prepared"
        assert steps["active_docking"]["docking_mode"] == "hybrid"
        assert steps["active_docking"]["worker_batch_size"] == 10_000
        assert not graphs.screening_graph_issues(recipe)
        return {"screening_run": "campaign/demo"}, {"nodes": {n["id"]: {"status": "completed"} for n in recipe["nodes"]}}

    def collect(params, *args):
        assert params["docking_sources"] == [dict(source_job="campaign/demo", field="vina_score",
                                                   direction="lower", threshold=-6.)]
        rows = list(poses("screen"))
        if key == "saved_screen_to_shortlist":
            for row, smiles in zip(rows, ["CCO", "CCN", "C"], strict=True):
                row["raw_metadata"]["ligand_smiles"] = smiles
        return rows, {}, []

    def simulate(parent, node, current, source, params, fingerprint, settings, **kwargs):
        workflow = params.get("workflow_parameters", {})
        assert settings["batch_size"] == (50 if node["data"]["kind"] == "tile_pose_redocking" else 500)
        if key == "saved_screen_to_shortlist" and node["id"] in {
                "counter-screen", "primary-unidock_pro", "counter-unidock_pro"}:
            assert workflow["docking_mode"] == ("hybrid" if node["id"] == "counter-unidock_pro" else "classic")
        if key in {"library_to_md_shortlist", "saved_screen_to_shortlist", "reference_screen_to_shortlist"} and workflow:
            path = source["workflow_inputs"]["compounds"]["tile_artifact"]["path"]
            assert {row["compound_id"] for row in load_compound_set(Path(path))["compounds"]} == {"yes", "no", "unknown"}
        if node["data"]["kind"] == "tile_pose_redocking":
            assert workflow["export_pose_geometry"]
        rows = list(poses(workflow.get("engine", "screen"), node["id"].startswith(
            ("counter", "receptor-2-" if md else "receptor-3-"))))
        if key == "saved_screen_to_shortlist" and node["id"] == "assess":
            for row, smiles in zip(rows, ["CCO", "CCN", "C"], strict=True):
                row["raw_metadata"]["ligand_smiles"] = smiles
        if key in {"reference_hits", "reference_screen_to_shortlist"} and node["id"] == "assess":
            for row, smiles in zip(rows, ["CCO", "CCN", "C"], strict=True):
                row["raw_metadata"].update(ligand_smiles=smiles, native_interaction_profile=model)
            if key == "reference_hits":
                rows[1]["metrics"]["shortlist_target_direct_hbond_residues"] = 0
                rows[2]["raw_metadata"].pop("native_interaction_profile")
        if md and node["id"].startswith("receptor-1-"):
            current["batches"] = [{"job_run_dir": str(redock), "status": "completed"}]
            for row in rows:
                row["raw_metadata"].update(
                    worker_structure="cluster://local/" + str(pdb.relative_to(tmp_path)),
                    pose_file_digests={"complex": file_digest(pdb), "ligand": file_digest(bound)})
        return runner._local_source(parent, node["id"], rows), "completed"

    monkeypatch.setattr(candidate_execution, "tick", simulate)
    monkeypatch.setattr(candidate_batches, "actor", lambda *args, **kwargs: {})
    monkeypatch.setattr(docked_pose_shortlist, "collect", collect)
    monkeypatch.setattr(connected_ligand_screen, "run_screen", screen)
    monkeypatch.setattr(runner, "_submit", prepare)
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *a, **k: None)
    run = runner.run_graph_pipeline(graph, key, "owner", "project", reuse_completed=False)
    state = runner.read_json(run / "graph_execution.json")
    assert state["status"] == "completed", [step.get("error") for step in state["nodes"].values() if step.get("error")]
    rows = runner.read_json(run / "result.json")["outputs"]["candidates"]
    pairs = [(r["raw_metadata"]["pipeline_result_node"], r["raw_metadata"]["compound_id"]) for r in rows]
    if key in {"reference_hits", "reference_screen_to_shortlist"}:
        import csv

        with (run / "artifacts/pipeline_nodes/similarity/artifacts/reference_interactions.csv").open() as stream:
            scores = {r["compound_id"]: r for r in csv.DictReader(stream)}
        assert scores["yes"]["reference_interaction_similarity"] == "1.0"
        assert set(scores) == {"yes", "no", "unknown"}
        if key == "reference_hits":
            assert scores["unknown"]["reference_interaction_similarity"] == ""
            assert "No native" in scores["unknown"]["issue"]
    if key == "reference_hits":
        assert sorted(pairs) == [("out", "yes"), ("rejected", "no"), ("unresolved", "unknown")]
        winner = next(r for r in rows if r["raw_metadata"]["compound_id"] == "yes")
        assert winner["metrics"]["reference_interaction_similarity"] == 1
        assert winner["raw_metadata"]["interaction_comparison"]["run"] == "test-report"
    elif key != "hybrid_counter_screen":
        assert sorted(pairs) == [("fail", "no"), ("out", "yes"), ("unresolved", "unknown")]
        if md:
            if key == "library_to_md_empty":
                assert not md_jobs
                assert all(state["nodes"][step]["status"] == "skipped" for step in ("md-prepare", "simulate", "analyze"))
            else:
                assert md_jobs == ["md-prepare", "simulate", "analyze"]
                assert state["nodes"]["md-prepare"]["selected_md_pose"]["compound_id"] == "yes"
                assert runner.read_json(run / "result.json")["outputs"]["md_analyses"][0]["kind"] == "md_analysis"
    else:
        assert pairs == [("output", "yes")]


def test_hybrid_templates_are_discoverable_and_start_without_project_choices(prepared):
    entries, errors = catalog("owner", None, None)
    assert not errors
    cards = {e.key: e for e in entries if e.matches("", "Small molecules")}
    for key, count in (("hybrid_library_screen", 13), ("hybrid_counter_screen", 10),
                       ("four_engine_redocking", 8), ("paired_pose_shortlist", 20),
                       ("library_to_md_shortlist", 39)):
        graph = cards[key].graph
        assert len(graph["nodes"]) == count
        assert not review_pipeline(graph).ready
        for node in graph["nodes"]:
            data = node["data"]
            if data["kind"] == "results":
                assert not data["params"]["publish_screening"]
            if data["kind"] == "docked_pose_source":
                assert data["params"]["connected_score_threshold"] is None
                assert not data["params"]["target_contacts"] and not data["params"]["docking_sources"]
            if data["kind"] == "tile_pose_redocking":
                settings = data["params"]["workflow_parameters"]
                assert settings.get("export_pose_geometry", False) == (key == "four_engine_redocking")
                assert settings.keys() - {"export_pose_geometry"} == {"engine"}
    assert cards["library_to_md_shortlist"].matches("hybrid md")
    assert cards["hybrid_counter_screen"].matches("counter-screen")
    assert not graphs.screening_graph_issues(cards["library_to_md_shortlist"].graph)


def test_connected_screen_checks_inputs_before_the_expensive_stages(prepared):
    graph = prepared("library_to_md_shortlist")
    by_kind = {n["data"]["kind"]: n for n in graph["nodes"]}
    by_id = {n["id"]: n["data"]["params"] for n in graph["nodes"]}
    by_kind["active_accumulate"]["data"]["params"]["retained_pose_count"] = 0
    by_kind["active_target"]["data"]["params"]["reference_ligand_sdf"] = ""
    by_id["poses"]["connected_score_threshold"] = None
    by_id["primary-alphafold3"]["workflow_parameters"].pop("accept_alphafold3_terms")
    by_id["counter-screen"]["workflow_parameters"].pop("target_numbering_file")
    by_id["counter-mol1"]["workflow_parameters"].pop("contact_residue")
    issues = {i.node_id: i.message for i in review_pipeline(graph).issues}
    assert "Retain poses" in issues[by_kind["active_accumulate"]["id"]]
    assert "reference ligand" in issues[by_kind["active_target"]["id"]]
    assert "cutoff" in issues["poses"]
    assert "weight terms" in issues["primary-alphafold3"]
    assert "residue map" in issues["counter-screen"]
    assert "contact residue" in issues["counter-mol1"]
    by_id["poses"].update(connected_score_threshold=0, target_contacts=[])
    assert any(i.node_id == "poses" and "primary contact" in i.message for i in review_pipeline(graph).issues)
    # Removing a contact filter removes its input requirement on that branch only.
    by_id["hits"]["rules"] = by_id["hits"]["rules"][1:]
    issues = {i.node_id for i in review_pipeline(graph).issues}
    assert "poses" not in issues and "counter-mol1" in issues


def test_paired_screen_shares_inputs_and_keeps_engine_batches_independent(prepared):
    from mn_molecular_design_studio.candidate_execution import node_policy

    graph = prepared("library_to_md_shortlist")
    plan = graphs.validate_graph(graph)
    nodes = {n["id"]: n["data"] for n in graph["nodes"]}
    nodes["primary-unidock_pro"]["execution"]["batch_size"] = 200
    for side in ("primary", "counter"):
        parents = plan["incoming"][side + "-poses"]
        assert {nodes[key]["params"]["workflow_parameters"]["engine"] for key in parents} == {
            "unidock_pro", "rosetta_ligand", "mol1", "alphafold3"}
        for key in parents:
            assert {e["targetHandle"]: e["source"] for e in plan["incoming_edges"][key]} == {
                "target": side, "reference_ligand": side + "-ligand", "compounds": "selected"}
            assert node_policy(graph, nodes[key])["batch_size"] == (200 if key == "primary-unidock_pro" else 50)
    assert set(plan["incoming"]["counter-screen"]) == {"counter", "counter-ligand", "primary-set"}
