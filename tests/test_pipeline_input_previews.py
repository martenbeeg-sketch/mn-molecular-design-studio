import copy
import hashlib
import json

import pytest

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
    paths["fail"]["source_run_dir"] = "cluster://00000000-0000-0000-0000-000000000001/design/original"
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


def test_portable_lineage_matches_staged_inputs_and_detects_changes(tmp_path, monkeypatch):
    from mn_molecular_design_studio.pipeline_preview_transfer import portable_lineage

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    graph = pipeline_graph.new_graph()
    source = node("target", "source")
    graph["nodes"] = [source]
    graph["edges"] = []
    original, staged = tmp_path / "input.pdb", tmp_path / "staged.pdb"
    original.write_text("REMARK original coordinates\nEND\n")
    staged.write_bytes(original.read_bytes())
    source["data"]["params"]["target_pdb"] = str(original)
    signature = portable_lineage(graph, allow_file=lambda path: path == original)("source")

    source["data"]["params"]["target_pdb"] = str(staged)
    assert portable_lineage(graph, allow_file=lambda path: path == staged)("source") == signature
    assert portable_lineage(graph, allow_file=lambda path: False)("source") != signature
    staged.write_text("REMARK modified coordinates\nEND\n")
    assert portable_lineage(graph, allow_file=lambda path: path == staged)("source") != signature


def test_owner_serves_exact_matching_output_and_rechecks_project_access(tmp_path, monkeypatch):
    from mn_molecular_design_studio import job_catalog
    from mn_molecular_design_studio.cluster import candidate_batches, transport
    from mn_molecular_design_studio.engine.workflow_engine.services import local_automation
    from mn_molecular_design_studio.pipeline_preview_transfer import execute, portable_lineage

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    run = tmp_path / "run"
    run.mkdir()
    graph = pipeline_graph.new_graph()
    graph["nodes"] = [node("project_design_source", "saved"), node("filter", "filter")]
    graph["edges"] = [edge("saved", "filter")]
    collections = {}
    for port in ("out", "fail"):
        (run / f"{port}.pdb").write_text(f"REMARK {port}\nEND\n")
        manifest = run / f"{port}.jsonl"
        manifest.write_text(json.dumps({"candidate_id": port, "binder_pdb": f"{port}.pdb"}) + "\n")
        collections[port] = {"run_dir": str(run), "candidates_jsonl": str(manifest)}
    outside = tmp_path / "outside.pdb"
    outside.write_text("REMARK outside the run\nEND\n")
    with (run / "fail.jsonl").open("a") as manifest:
        manifest.write(json.dumps({"candidate_id": "outside", "binder_pdb": str(outside)}) + "\n")
    collections["fail"]["source_run_dir"] = "cluster://00000000-0000-0000-0000-000000000001/design/original"
    write_json(run / "graph_snapshot.json", graph)
    write_json(run / "graph_execution.json", {"nodes": {"filter": {"status": "completed", "output": {
        **collections["out"], "port_outputs": {"fail": collections["fail"]},
    }}}})
    monkeypatch.setattr(local_automation, "resolve_job", lambda *a, **k: {
        "task_group": "campaign", "run_id": "run", "run_dir": str(run), "tool": "visual_pipeline",
    })
    monkeypatch.setattr(candidate_batches, "actor", lambda *a, **k: {"id": "a1", "role": "admin"})
    monkeypatch.setattr(job_catalog, "get_job_access_record", lambda *a: {"project_id": "project", "owner_id": "b1"})
    monkeypatch.setattr(job_catalog, "path_is_within_accessible_job", lambda *a, **k: False)
    uploads = []

    def upload(path, *, binary, method, timeout):
        assert path == "/blobs" and method == "POST"
        uploads.append(json.loads(binary))
        return {"blob_id": hashlib.sha256(binary).hexdigest(), "size_bytes": len(binary)}

    monkeypatch.setattr(transport, "node_request", upload)
    requested = {"step": "filter", "port": "fail", "lineage": portable_lineage(graph, allow_file=lambda _: True)("filter")}
    payload = {"local_reference": "campaign/run", "pipeline": graph["id"], "outputs": [requested]}
    command = {"owner_id": "a1", "project_id": "project", "payload": payload}
    result, = execute(command)["outputs"]
    choice, = result["choices"]
    assert (result["port"], choice["name"]) == ("fail", "fail.pdb")
    assert uploads == []
    receipt = execute({**command, "payload": {**payload, "selection": choice["id"]}})
    assert receipt["name"] == "molview.json"
    assert uploads[0]["coordinates"] == "REMARK fail\nEND\n"

    assert execute({**command, "payload": {**payload, "outputs": [{**requested, "lineage": "b" * 64}]}}) == {"outputs": []}
    with pytest.raises(PermissionError, match="belongs to another project"):
        execute({**command, "project_id": "another-project"})


def test_sequence_only_run_has_no_missing_molview_warning(monkeypatch):
    source = {"kind": "cofold_input", "params": {}, "label": "Sequences"}
    item = previews.ConnectedInput("edge", source, "molecule_task", "Molecules",
                                   output={"molecule_task": {"target_protein_sequences": "ACDE"}})
    calls = []
    monkeypatch.setattr(previews, "_draw_connected_structures", lambda inputs, *a, **kw: calls.append(inputs))
    previews.render_connected_structures([item], key="tool", owner_id="qa", project_id="")
    assert not calls
    item.output["molecule_task"]["target_pdb"] = "run/target.pdb"
    previews.render_connected_structures([item], key="tool", owner_id="qa", project_id="")
    assert calls == [[item]]
