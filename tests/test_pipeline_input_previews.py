import copy
import json

from mn_molecular_design_studio import pipeline_graph, pipeline_input_previews as previews
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import write_json
from test_pipeline_graph import edge, node


def test_reopened_step_previews_latest_matching_run_and_exact_source_port(tmp_path, monkeypatch):
    snapshot = pipeline_graph.new_graph()
    snapshot["nodes"] = [
        node("project_design_source", "saved"), node("filter", "filter"),
        node("results", "results"),
    ]
    failed = {**edge("filter", "results"), "sourceHandle": "fail"}
    snapshot["edges"] = [edge("saved", "filter"), failed]
    paths = {}
    for branch in ("pass", "fail"):
        path = tmp_path / f"{branch}.pdb"
        path.write_text(f"REMARK {branch}\nEND\n")
        manifest = tmp_path / f"{branch}.jsonl"
        manifest.write_text(json.dumps({"candidate_id": branch, "complex_pdb": path.name,
                                       "metrics": {"measured_clashes": 3}}) + "\n")
        paths[branch] = {"run_dir": str(tmp_path), "candidates_jsonl": str(manifest)}
    current = copy.deepcopy(snapshot)
    current["nodes"][1]["position"]["x"] = 100
    current["nodes"][2]["data"]["label"] = "Edited results"
    newer = copy.deepcopy(current)
    newer["nodes"][1]["data"]["params"]["limit"] = 2
    for folder, saved, output in (
        ("older", snapshot, {**paths["pass"], "port_outputs": {"fail": paths["fail"]}}),
        ("newer", newer, paths["pass"]),
    ):
        run = tmp_path / folder
        run.mkdir()
        write_json(run / "graph_snapshot.json", saved)
        write_json(run / "graph_execution.json", {"nodes": {"filter": {"status": "cached", "output": output}}})

    def search_jobs(**query):
        assert query["project_id"] == "project"
        run = "older" if query["cursor"] else "newer"
        return {"items": [{"run_dir": str(tmp_path / run), "job_code": run.upper()}],
                "next_cursor": None if query["cursor"] else "older"}

    monkeypatch.setattr(previews, "readable_input_path", lambda path, formats: path if path and path.is_file() else None)
    matched, = previews.connected_inputs(current["nodes"][-1], current, "project", search_jobs)
    assert matched.run_code == "OLDER"
    assert previews.observed_candidates([matched])[0]["candidate_id"] == "fail"
    assert previews._structures(matched.output, matched.artifact_type) == [
        previews.Structure(tmp_path / "fail.pdb", "fail"),
    ]

    # The newer run has no Fail-port output. Its Pass collection can't substitute.
    matched, = previews.connected_inputs(newer["nodes"][-1], newer, "project", search_jobs)
    assert matched.output is None

    # A changed upstream selection invalidates the historical output regardless of layout.
    current["nodes"][0]["data"]["params"]["selected_candidate_ids"] = ["other"]
    matched, = previews.connected_inputs(current["nodes"][-1], current, "project", search_jobs)
    assert matched.output is None


def test_production_preview_uses_only_the_pdb_recorded_for_that_trajectory(tmp_path):
    from mn_molecular_design_studio.md_sources import production_structure

    report = tmp_path / "artifacts/md"
    report.mkdir(parents=True)
    for name in ("segment.xtc", "another.xtc", "production.pdb"):
        (report / name).touch()
    write_json(report / "result.json", {"output_files": {
        "production_trajectory": "artifacts/md/segment.xtc",
        "production_pdb": "artifacts/md/production.pdb",
    }})
    assert production_structure(tmp_path, report / "segment.xtc", "artifacts/md/result.json") == report / "production.pdb"
    assert production_structure(tmp_path, report / "another.xtc", "artifacts/md/result.json") is None
