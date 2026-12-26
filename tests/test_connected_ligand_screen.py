from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

from mn_molecular_design_studio.connected_ligand_screen import (
    compare_poses, export_compounds, pose_evidence, screen_execution_plan,
)
from mn_molecular_design_studio.docked_pose_shortlist import contact_metrics
from mn_molecular_design_studio.ligand_compounds import load_compound_set
from mn_molecular_design_studio.pipeline_graph import connection_compatibility, new_graph, validate_graph


def test_screen_has_normal_canvas_ports_and_retains_its_round_loop():
    links = (
        ("tile_prepare_library", "active_library", "features"),
        ("tile_library_centroids", "active_seed", "centroids"),
        ("active_results", "docked_pose_source", "screen"),
        ("compound_set_export", "tile_pose_redocking", "compounds"),
        ("ligand_pose_collection", "ligand_pose_consensus", "alpha"),
        ("ligand_pose_collection", "ligand_pose_consensus", "beta"),
    )
    for source, target, inlet in links:
        assert connection_compatibility(source, target, target_handle=inlet)["compatible"]
    assert connection_compatibility("tile_pose_redocking", "ligand_pose_collection",
                                    source_handle="pose_evidence")["compatible"]
    assert not connection_compatibility("candidate_merge", "ligand_pose_consensus",
                                        target_handle="alpha")["compatible"]
    assert not connection_compatibility("tile_pose_redocking", "ligand_pose_collection")["compatible"]
    assert connection_compatibility("tile_pose_redocking", "results")["compatible"]
    graph = new_graph("unidock_active_learning")
    final = next(n["id"] for n in graph["nodes"] if n["data"]["kind"] == "active_results")
    library = next(n["id"] for n in graph["nodes"] if n["data"]["kind"] == "active_library")
    graph["nodes"].extend([
        {"id": "fingerprints", "data": {"kind":"tile_prepare_library"}},
        {"id": "docking", "data": {"kind":"docked_pose_source"}},
        {"id": "results", "data": {"kind":"results"}},
    ])
    graph["edges"].extend([
        {"id":"features", "source":"fingerprints", "target":library, "targetHandle":"features"},
        {"id":"run", "source":final, "target":"docking", "targetHandle":"screen"},
        {"id":"publish", "source":"docking", "target":"results"},
    ])
    plan = validate_graph(graph)
    _, stages = screen_execution_plan(plan)
    assert len(stages) == 10
    assert plan["order"] == ["fingerprints", final, "docking", "results"]
    assert plan["incoming"][final] == ["fingerprints"]
    assert sum(bool(edge.get("loop_back")) for edge in plan["graph"]["edges"]) == 1


def test_filters_can_pass_compound_identity_and_a_measured_zero(tmp_path):
    rule = {"residue":"X:331:ASN", "interaction":"hydrogen_bond", "mode":"prefer"}
    label = {"A:130:ASN": "X:331:ASN"}
    assert contact_metrics([rule], label, [])["target_hydrogen_bond_regions"] == 0
    assert "target_hydrogen_bond_regions" not in contact_metrics([rule], {}, [])
    assert contact_metrics([rule], label, [{"author_residue":"X:331:ASN",
        "protein_atom":"ND2", "protein_region":"SC", "interaction":"hydrogen_bond"}])["target_hydrogen_bond_regions"] == 1
    row = {"candidate_id":"pose-1", "raw_metadata":{"compound_id":"C1","ligand_smiles":"CCO"}}
    path = tmp_path / "set.json"
    assert export_compounds(path, [row,row], owner_id="owner", project_id="project")["compound_count"] == 1
    assert load_compound_set(path)["compounds"][0]["properties"]["selection_pose_id"] == "pose-1"


def test_compares_in_fixed_receptor_frame_with_missing_counter_evidence(tmp_path):
    ligand = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(ligand, randomSeed=42) == 0
    path = tmp_path / "pose.sdf"
    with Chem.SDWriter(str(path)) as writer:
        writer.write(ligand)
    evidence = pose_evidence(path)
    shifted = {**evidence, "xyz": [[x+5,y,z] for x,y,z in evidence["xyz"]]}

    def row(engine, geometry, receptor):
        return {"candidate_id":engine, "metrics":{"pose_engine":engine, "target_side_chain_hydrogen_bond":True,
                "posebusters_passed_all":True}, "raw_metadata":{"compound_id":"X","pose_geometry":geometry,
                "pose_reference_sha256":receptor, "ligand_smiles":"CCO"}}

    settings = {"rmsd_cutoff":2.0,"minimum_agreeing_engines":2}
    one, two = row("one", evidence, "alpha"), row("two", evidence, "alpha")
    first = next(compare_poses([one,two], [], settings))
    assert first["metrics"]["primary_pose_consensus_pass"] == 1
    assert "counter_any_residue_hbond" not in first["metrics"]
    distant = next(compare_poses([one,row("two", shifted, "alpha")], [], settings))
    assert distant["metrics"]["primary_closest_pose_rmsd_angstrom"] > 4.9
    assert distant["metrics"]["primary_pose_consensus_pass"] == 0
    cross_frame = next(compare_poses([one,row("two", evidence, "beta")], [], settings))
    assert "primary_pose_consensus_pass" not in cross_frame["metrics"]
