"""Panel graphs use shared compounds, target-specific evidence and explicit missing values."""
import json
from types import SimpleNamespace

import pytest

from mn_molecular_design_studio import job_catalog, pipeline_graph as graphs, screening_panel as panel
from mn_molecular_design_studio import screening_recipes as recipes, screening_stages as stages
from mn_molecular_design_studio.engine.workflow_engine.workflows import graph_pipeline as runner
from mn_molecular_design_studio.runtime import runs_root
from test_api_integrations import api_data
from test_molecular_database_policy import _make_run


@pytest.mark.parametrize("start", recipes.PANEL_STARTS)
def test_all_starting_points_use_registered_steps_and_retain_settings(start):
    targets = [("Reference", ["unidock_pro", "rosetta_ligand"], panel.AGREEMENT),
               ("Alternative", ["mol1"], panel.GEOMETRY),
               ("Control", ["alphafold3"], "Avoid side-chain H-bond")]
    graph = graphs.template_draft(recipes.target_panel(targets, start=start))
    graphs.validate_graph(graph, require_files=False)
    nodes = {n["id"]: n["data"] for n in graph["nodes"]}
    assert nodes["receptor-3-poses"]["params"]["criterion"] == "Avoid side-chain H-bond"
    assert nodes["consensus"]["params"]["comparison_mode"] == panel.PANEL
    fields = {m["field"]: m["label"] for m in graphs.filter_metric_options(graph, "shortlist")}
    assert fields["target_3_contact"].startswith("Control")
    assert fields["panel_pass"] == "All target criteria met"
    assert "counter_t3_pharmit_fraction" not in fields
    assert len({tuple(n["position"].values()) for n in graph["nodes"]}) == len(nodes)
    assert all(not data["params"]["publish_screening"] for data in nodes.values() if data["kind"] == "results")
    if start == stages.EVIDENCE:
        assert all(data["kind"] not in {"tile_pose_redocking", "target"} for data in nodes.values())
        assert len([n for n in nodes.values() if n["params"].get("pose_input") == stages.EVIDENCE]) == 3
    else:
        engines = [key for key, data in nodes.items() if data["kind"] == "tile_pose_redocking"]
        assert len(engines) == 4
        for key in engines:
            target = key.rsplit("-", 1)[0]
            assert {e["source"] for e in graph["edges"] if e["target"] == key} == {
                target, target + "-ligand", "compounds"}
            assert nodes[key]["execution"]["batch_size"] == 50
        assert ("prepare" in nodes) == (start == recipes.LIBRARY)
        assert ("assess" in nodes) == (start in {stages.SCORES, recipes.LIBRARY})
        if start == stages.SHORTLIST:
            assert nodes["poses"]["params"]["pose_input"] == stages.SHORTLIST
            assert "hits" not in nodes


def test_panel_limits_and_legacy_pair_protection():
    graph = graphs.template_draft(recipes.target_panel(
        [(str(i), list(recipes.ENGINES), panel.REPORT) for i in range(10)], start=recipes.LIBRARY))
    assert len(graph["nodes"]) <= 100 and len(graph["edges"]) <= 250
    graphs.validate_graph(graph, require_files=False)
    with pytest.raises(ValueError, match="distinct name"):
        recipes.target_panel([("Name", ["mol1"], panel.REPORT), (" NAME ", ["mol1"], panel.REPORT)])
    graph = graphs.template_draft(recipes.target_panel())
    params = {n["id"]: n["data"]["params"] for n in graph["nodes"]}
    params["consensus"]["comparison_mode"] = panel.PAIR
    with pytest.raises(ValueError, match="more than two"):
        graphs.validate_graph(graph, require_files=False)
    params["consensus"]["comparison_mode"] = panel.PANEL
    params["receptor-3-poses"]["panel_slot"] = 2
    with pytest.raises(ValueError, match="distinct target number"):
        graphs.validate_graph(graph, require_files=False)
    params["receptor-3-poses"].update(panel_slot=3, criterion=panel.AGREEMENT)
    params["consensus"]["minimum_agreeing_engines"] = 3
    with pytest.raises(ValueError, match="more distinct engines"):
        graphs.validate_graph(graph, require_files=False)


def pose(engine, compound, frame, contact=False, smiles="CCO", shift=0.):
    return dict(candidate_id=f"{engine}-{compound}", source_tool="pose_redocking", stage="analysis",
                metrics={"pose_engine": engine, "target_residue_hydrogen_bond": contact, "posebusters_passed_all": True},
                raw_metadata=dict(compound_id=compound, ligand_smiles=smiles, pose_reference_sha256=frame,
                                  pose_geometry=dict(smiles="CCO", xyz=[[shift,0,0],[1+shift,0,0],[2+shift,1,0]])))


def test_reference_and_control_never_share_votes_or_unverified_negatives():
    draft = graphs.template_draft(recipes.target_panel())
    data = {n["id"]: n["data"] for n in draft["nodes"]}
    a, b = data["receptor-1-poses"], data["receptor-2-poses"]
    a["params"]["criterion"], b["params"]["criterion"] = panel.AGREEMENT, "Avoid H-bond"
    params = data["consensus"]["params"]
    left = [pose("A", "1", "same"), pose("A", "2", "same"), pose("B", "2", "same", shift=5.)]
    right = [pose("B", "1", "same"), pose("A", "2", "same"), pose("B", "2", "same")]
    comparisons = [(a, left), (b, right)]
    first, second = list(panel.compare_panel(comparisons, params))
    assert not {"target_1_closest_rmsd", "target_2_contact", "panel_pass"} & first["metrics"].keys()
    assert second["metrics"]["target_1_closest_rmsd"] == pytest.approx(5.)
    assert second["metrics"]["panel_pass"] == 0
    right[1]["raw_metadata"]["ligand_smiles"] = "OCC"
    assert len(list(panel.compare_panel(comparisons, params))) == 2
    right[1]["raw_metadata"]["ligand_smiles"] = "C"
    with pytest.raises(ValueError, match="conflicting"):
        list(panel.compare_panel(comparisons, params))


def test_required_contact_is_visible_in_the_reference_pose():
    data = {n["id"]: n["data"] for n in graphs.template_draft(recipes.target_panel())["nodes"]}
    a, b = data["receptor-1-poses"], data["receptor-2-poses"]
    a["params"]["criterion"] = "Require H-bond"
    rows = [pose("A", "1", "reference", contact=True), pose("B", "1", "reference")]
    groups = [(a, rows), (b, [pose("B", "1", "other")])]
    result, = panel.compare_panel(groups, data["consensus"]["params"])
    assert result["metrics"]["panel_pass"] == 1
    assert result["raw_metadata"]["representative_engine"] == "A"


def test_saved_panel_replays_authorised_engine_outputs_without_new_engine_jobs(api_data, monkeypatch):
    user, project = api_data["student"], api_data["project"]["id"]
    root = _make_run(SimpleNamespace(root=runs_root().parent / "db"), "campaign", "past",
                     owner=user["id"], project=project, tool="visual_pipeline", workflow="visual_pipeline")
    snapshot = graphs.use_shared_pipeline_template("target_panel")
    (root / "graph_snapshot.json").write_text(json.dumps(snapshot))
    draft = graphs.use_shared_pipeline_template("saved_target_panel")
    data = {n["id"]: n["data"] for n in draft["nodes"]}
    for index, criterion in enumerate([panel.AGREEMENT, panel.GEOMETRY, "Avoid H-bond"], 1):
        key = f"receptor-{index}"
        rows = [pose(engine, compound, key, None if compound == "missing" else compound == "no")
                for compound in ["yes", "no", "missing", "absent"] for engine in ("A", "B")
                if not (compound == "absent" and index == 2)]
        runner._local_source(root, key + "-poses", rows)
        data[key]["params"].update(source_job="campaign/past", source_step=key + "-poses")
        data[key + "-poses"]["params"]["criterion"] = criterion
    job_catalog._upsert(runs_root(), root, refresh_artifacts=True)
    data["receptor-2"]["params"]["source_step"] = "receptor-1-poses"
    with pytest.raises(ValueError, match="different saved pose collection"):
        graphs.validate_graph(draft, require_files=False)
    data["receptor-2"]["params"]["source_step"] = "receptor-2-poses"
    draft["edges"].reverse()
    monkeypatch.setattr(runner, "_submit", lambda *a, **k: pytest.fail("No new tool job"))
    run = runner.run_graph_pipeline(draft, "Revisit panel", user["id"], project, reuse_completed=False)
    state = runner.read_json(run / "graph_execution.json")
    assert state["status"] == "completed", [s.get("error") for s in state["nodes"].values()]
    rows = runner.read_json(run / "result.json")["outputs"]["candidates"]
    assert {row["raw_metadata"]["compound_id"]: row["raw_metadata"]["pipeline_result_node"] for row in rows} == {
        "yes": "out", "no": "fail", "missing": "unresolved", "absent": "unresolved"}
    for row in rows:
        meta = row["raw_metadata"]
        assert meta["pose_evidence"]["target_1"][0]["screening_input"]["step"] == "receptor-1-poses"
        assert row["metrics"]["target_3_name"] == "Target 3"
    assert "target_3_contact" in (run / "artifacts/paired_pose_assessment.csv").read_text().splitlines()[0]
