"""Review estimates must follow connected inputs and the actual scheduling policy."""
from pathlib import Path

from mn_molecular_design_studio.ligand_compounds import write_compound_set
from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program, connect_blocks
from mn_molecular_design_studio.pipeline_execution_review import execution_rows, overview
from mn_molecular_design_studio.pipeline_graph import new_graph
from mn_molecular_design_studio.pipeline_run_preview import review_pipeline


def _rows(graph):
    return {row.node_id: row for row in execution_rows(
        review_pipeline(graph), read_path=lambda value, _: Path(value), names={})}


def test_mixed_review_distinguishes_inherited_estimate_from_direct_work(tmp_path):
    compounds = tmp_path / "compounds.json"
    write_compound_set(compounds, name="Test", owner_id="owner", project_id="project", created_at="2026-01-01",
                       compounds=[{"compound_id": str(i), "smiles": "CCO"} for i in range(103)])
    graph, library = add_block(blank_program(), "compound_set_input")
    graph["nodes"][-1]["data"]["params"]["compound_set_file"] = str(compounds)
    graph, target = add_block(graph, "target")
    graph["nodes"][-1]["data"]["params"]["target_pdb"] = "test.pdb"
    graph, dock = add_block(graph, "tile_pose_redocking", source=library, target_port="compounds")
    graph["nodes"][-1]["data"]["params"]["workflow_parameters"].update(
        engine="rosetta_ligand", reference_ligand_sdf="test.sdf", target_numbering_file="test.tsv",
        pharmacophore_query="test.json", center_x=1, center_y=1, center_z=1)
    graph["nodes"][-1]["data"]["execution"] = {"mode": "sharded", "batch_size": 50}
    graph = connect_blocks(graph, target, "out", dock, "target")
    graph, evaluate = add_block(graph, "ipsae", source=dock)
    graph, results = add_block(graph, "results", source=evaluate)
    graph = connect_blocks(graph, dock, "out", results, "in")

    assert review_pipeline(graph).ready, review_pipeline(graph).issues
    rows = _rows(graph)
    assert overview(list(rows.values())) == "5 steps · 1 branch"
    assert (rows[dock].inputs, rows[dock].batch, rows[dock].work) == ("103 compounds", "50", "3 batches")
    assert (rows[evaluate].batch, rows[evaluate].work) == ("50 inherited", "≈ 3 batches")
    assert "one eligible candidate per compound" in rows[evaluate].note
    graph["nodes"][-2]["data"]["execution"] = {"mode": "sharded", "batch_size": 100}
    rows = _rows(graph)
    assert (rows[evaluate].batch, rows[evaluate].work) == ("100", "≈ 2 batches")
    assert rows[dock].work == "3 batches"


def test_screening_review_only_estimates_the_initial_round():
    graph = new_graph("unidock_active_learning")
    nodes = {n["data"]["kind"]: n for n in graph["nodes"]}
    nodes["active_seed"]["data"]["params"]["sample_size"] = 10103
    dock = nodes["active_docking"]
    dock["data"]["params"].update(worker_batch_size=10000, worker_nodes=[{"node_id": "test", "cpu_cores": 4}])
    row = _rows(graph)[dock["id"]]
    assert (row.inputs, row.batch, row.work) == ("10,103 compounds", "10,000", "2 batches · round 1")
    assert "Later rounds" in row.note
