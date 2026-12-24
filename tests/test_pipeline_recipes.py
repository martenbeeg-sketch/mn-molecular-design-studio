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
    }

    def configure(key):
        graph = graphs.use_shared_pipeline_template(key)
        for node in graph["nodes"]:
            kind, params = node["data"]["kind"], node["data"]["params"]
            params.update(inputs.get(kind, {}))
            if kind.startswith("tile_docking_"):
                params["workflow_parameters"].update(center_x=1., center_y=2., center_z=3.)
        return graph

    return configure


@pytest.mark.parametrize("key", RECIPES)
def test_recipe_is_connected_ready_and_reusable(key, prepared):
    graph = prepared(key)
    review = review_pipeline(graph)
    assert review.ready, review.issues
    assert review.plan == graphs.validate_graph(graph, require_inputs=True, require_files=False)
    results, = [node for node in graph["nodes"] if node["data"]["kind"] == "results"]
    assert {edge["source"] for edge in graph["edges"]} == {n["id"] for n in graph["nodes"]} - {results["id"]}
    assert len({tuple(n["position"].values()) for n in graph["nodes"]}) == len(graph["nodes"])
    clean = graphs.template_draft(graph)
    original = graphs.get_shared_pipeline_template(key)["graph"]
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
