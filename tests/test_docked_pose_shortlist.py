import pytest

from mn_molecular_design_studio.docked_pose_shortlist import check_selection, passes, rank
from mn_molecular_design_studio.pipeline_graph import new_graph, validate_graph


def test_ranked_csv_is_available_before_pipeline_completion(tmp_path):
    from streamlit.testing.v1 import AppTest

    from mn_molecular_design_studio.docked_pose_shortlist import SHORTLIST_CSV, write_shortlist_csv
    from mn_molecular_design_studio.pipeline_run_results import docked_pose_shortlist_path

    assert docked_pose_shortlist_path(tmp_path) is None
    (tmp_path / SHORTLIST_CSV).parent.mkdir()
    write_shortlist_csv(tmp_path, [{
        "candidate_id": "pose-1", "raw_metadata": {"compound_id": "compound-1"},
        "metrics": {"shortlist_rank": 1, "shortlist_selected": True},
    }])
    path = docked_pose_shortlist_path(tmp_path)
    assert path == tmp_path / SHORTLIST_CSV
    app = AppTest.from_string(f"""
from pathlib import Path
from mn_molecular_design_studio.pipeline_run_results_ui import render_docked_pose_shortlist
render_docked_pose_shortlist(Path({str(path)!r}), 'shortlist-test')
""").run()
    assert not app.exception
    assert app.dataframe[0].value["Compound"].tolist() == ["compound-1"]
    assert app.get("download_button")[0].label == "Download all ranked poses (CSV)"


def test_rank_verification_checks_shared_references_once_per_pass(tmp_path, monkeypatch):
    from mn_molecular_design_studio import cache_provenance

    complex_path = tmp_path / "pose.pdb"
    complex_path.write_text("original")
    manifest = tmp_path / "batch.jsonl"
    manifest.write_text('{"complex_pdb":"pose.pdb"}\n')
    digested = []
    digest_file = cache_provenance.file_digest

    def record_hash(path):
        digested.append(path)
        return digest_file(path)

    monkeypatch.setattr(cache_provenance, "file_digest", record_hash)
    records = ({"manifest": str(manifest)} for _ in range(500))
    result = cache_provenance.referenced_files({"manifest": str(manifest)}, records=records)
    assert digested == [manifest, complex_path]
    complex_path.write_text("changed")
    changed = cache_provenance.referenced_files({"manifest": str(manifest)})
    assert result[str(complex_path)] != changed[str(complex_path)]


def test_template_saves_inputs_before_cutoffs_are_known():
    graph = new_graph("docked_pose_shortlist")
    node = next(node for node in graph["nodes"] if node["id"] == "docked_pose_source")
    sources = [{"source_job": "campaign/hybrid", "field": "vina_score", "direction": "lower", "threshold": None},
               {"source_job": "ligand-docking/gnina", "field": "cnn_affinity", "direction": "higher", "threshold": 7.0}]
    node["data"]["params"]["docking_sources"] = sources
    validate_graph(graph)
    with pytest.raises(ValueError, match="Enter a score cutoff"):
        validate_graph(graph, require_inputs=True)
    sources[0]["threshold"] = -10.0
    check_selection(sources, require_cutoffs=True)
    assert passes(-11, sources[0])
    assert not passes(-9, sources[0])
    assert passes(7, sources[1])
    assert not passes(6, sources[1])


def test_ranking_keeps_exact_poses_and_marks_missing_contact_evidence():
    def row(identifier, **metrics):
        return {"candidate_id": identifier, "metrics": metrics,
                "raw_metadata": {"shortlist_pose_id": identifier,
                                 "pose_shortlist_contact_rules": [{"residue": "A:277:SER"}]}}

    rows = rank([
        ("rosetta_fastrelax", [row("first", rosetta_ligand_interface_reu=-20),
                              row("second", rosetta_ligand_interface_reu=-30),
                              row("third", rosetta_ligand_interface_reu=-40)]),
        ("posebusters", [row("first", posebusters_passed_all=True), row("second", posebusters_passed_all=True),
                         row("third", posebusters_passed_all=False)]),
        ("native_ligand_interactions", [row("first", shortlist_target_contacts_passed=True),
                                        row("third", shortlist_target_contacts_passed=True)]),
        ("pharmit_pose_match", [row("first", pharmit_fraction_matched=.8)]),
    ], 1)
    assert [(row["candidate_id"], row["metrics"]["shortlist_status"], row["metrics"]["shortlist_selected"])
            for row in rows] == [("first", "eligible", True), ("second", "unresolved", False), ("third", "failed", False)]


def test_side_chain_and_backbone_rules_keep_separate_evidence():
    from mn_molecular_design_studio.docked_pose_shortlist import contact_metrics

    labels = {"M:134:SER": "A:277:SER"}
    rows = [
        {"author_residue": "A:277:SER", "protein_atom": "O", "interaction": "hydrogen_bond"},
        {"author_residue": "A:277:SER", "protein_atom": "CB", "interaction": "contact"},
    ]
    preferred = {"residue": "A:277:SER", "region": "side_chain", "mode": "prefer"}
    required = {**preferred, "region": "backbone", "mode": "require", "interaction": "hydrogen_bond"}
    outcomes = contact_metrics([preferred, required], labels, rows)
    assert outcomes["shortlist_preferred_contacts_matched"] == 1
    assert outcomes["shortlist_target_contacts_passed"] is True
    assert outcomes["shortlist_target_direct_hbond_residues"] == 1
    assert contact_metrics([{"residue": "A:277:SER", "atom": "OG", "interaction": "hydrogen_bond"}],
                           labels, rows)["shortlist_target_contacts_passed"] is False
    unknown = [{"author_residue": "A:277:SER", "protein_atom": "", "interaction": "hydrogen_bond"}]
    assert "shortlist_target_contacts_passed" not in contact_metrics([required], labels, unknown)


def test_rank_uses_only_the_chosen_method_for_contact_rules():
    def row(**metrics):
        return {"candidate_id": "pose", "metrics": metrics,
                "raw_metadata": {"shortlist_pose_id": "pose", "pose_shortlist_contact_rules": [
                    {"residue": "A:277:SER", "region": "side_chain", "mode": "require"}]}}

    rows = [("rosetta_fastrelax", [row(rosetta_ligand_interface_reu=-20)]),
            ("posebusters", [row(posebusters_passed_all=True)]),
            ("native_ligand_interactions", [row(shortlist_target_contacts_passed=True)]),
            ("plip", [row(shortlist_target_contacts_passed=False)])]
    preferred = rank(rows, 1)[0]
    alternate = rank(rows, 1, "plip")[0]
    assert preferred["metrics"]["shortlist_selected"] is True
    assert alternate["metrics"]["shortlist_status"] == "failed"
    assert alternate["raw_metadata"]["shortlist_analysis"]["native_ligand_interactions"]["shortlist_target_contacts_passed"] is True
    assert rank(rows, 1, "pandamap")[0]["metrics"]["shortlist_status"] == "unresolved"


def test_pharmit_overlay_uses_verified_reference_coordinates():
    import hashlib
    from mn_molecular_design_studio.ligand_reference_overlay import feature_overlay

    def receptor(offset):
        coordinates = [(3 * (i % 5), 4 * (i // 5), 1.5 * (i % 3)) for i in range(25)]
        return "\n".join(f"ATOM  {index:5d}  CA  ALA A{index:4d}    {x + offset:8.3f}{y:8.3f}{z:8.3f}"
                         "  1.00  0.00           C" for index, (x, y, z) in enumerate(coordinates, 1))

    docked, reference = receptor(8), receptor(0)
    query = {"frame": {"receptor_sha256": hashlib.sha256(docked.encode()).hexdigest(),
                       "reference_receptor_sha256": hashlib.sha256(reference.encode()).hexdigest()},
             "points": [{"name": "Hydrophobic", "x": 10, "y": 2, "z": 1, "radius": 1.2}]}
    assert feature_overlay(query, docked)[0][1] == (10, 2, 1)
    assert feature_overlay(query, reference, docked)[0][1] == pytest.approx((2, 2, 1))
    with pytest.raises(ValueError, match="different receptor frames"):
        feature_overlay(query, receptor(1), docked)


def test_worker_local_shortlist_uses_every_qualifying_pose_by_default():
    graph = new_graph('docked_pose_shortlist')
    nodes = {node['id']: node['data'] for node in graph['nodes']}
    assert nodes['docked_pose_source']['params']['pose_limit_per_run'] == 0
    assert graph['candidate_execution']['batch_size'] == 500
    assert graph['candidate_execution']['max_in_flight'] == 16
    assert set(nodes) == {'docked_pose_source', 'docked_pose_assess', 'docked_pose_rank', 'results'}
    nodes['docked_pose_source']['params']['docking_sources'] = [
        {'source_job': 'campaign/hybrid', 'field': 'vina_score', 'direction': 'lower', 'threshold': -14.154}]
    validate_graph(graph, require_inputs=True)


def test_manual_docking_shortlist_keeps_controller_at_source_workstation():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string('''
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import new_graph
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_run_setup

if "test-graph" not in st.session_state:
    graph = new_graph("docked_pose_shortlist")
    graph["nodes"][0]["data"]["params"]["docking_sources"] = [
        {"source_job": "campaign/hybrid", "field": "vina_score", "direction": "lower", "threshold": -14.154}]
    st.session_state["test-graph"] = graph

def submit_api(path, request):
    st.session_state[path] = request
    if path.endswith("/validate"):
        return {"valid": True, "ready_to_run": True}
    return {"job": {"job_code": "TEST"}}

_render_pipeline_run_setup("test", "project", st.session_state["test-graph"], submit_api, True)
''').run()
    app.button(key="test-preflight").click().run()
    validated = app.session_state["/api/v1/pipelines/validate"]
    assert validated["execution"] == {"placement": "local"}
    assert validated["graph"]["candidate_execution"]["placement"] == "auto"
    app.button(key="test-submit-run").click().run()
    assert not app.exception
    assert app.session_state["/api/v1/pipelines/run"] == validated
