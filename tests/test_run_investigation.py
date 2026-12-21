"""Read-only run investigation and stable job selection."""
import csv
import io
import json

from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import job_catalog
from mn_molecular_design_studio.cluster.ui import _run_summary_csv
from mn_molecular_design_studio.pipeline_run_results import project_steps
from test_database_workspace import _select_rows


def test_catalog_status_totals_use_same_permissions_filters_and_hidden_rows_as_page(tmp_path, monkeypatch):
    for setting in ("HOME", "APP_HOME", "RUN_DIR"):
        monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_" + setting, str(tmp_path / ("runs" if setting == "RUN_DIR" else "workspace")))
    for index, (owner, state) in enumerate([("me", "completed"), ("me", "failed"), ("other", "failed"),
                                             ("me", "failed"), ("me", "running")]):
        run = tmp_path / "runs" / "analysis" / f"test-{index}"
        run.mkdir(parents=True)
        (run / "metadata.json").write_text(json.dumps({"tool": "sample", "campaign_name": "Sample",
            "status": state, "task_group": "analysis", "run_id": run.name, "hidden": index == 4}))
        (run / "molecular_design_studio.json").write_text(json.dumps({"studio_owner_id": owner}))
        job_catalog.update_job_project(run)
    filters = dict(query="Sample", limit=1, access_owner_id="me")
    page = job_catalog.search_jobs(**filters, include_status_counts=True)
    assert page["total"] == 3 and len(page["items"]) == 1
    assert page["status_counts"] == {"completed": 1, "failed": 2}
    assert job_catalog.search_jobs(**filters, statuses=["failed"], include_status_counts=True)["status_counts"] == {"failed": 2}
    assert "status_counts" not in job_catalog.search_jobs(**filters)


def test_local_table_selection_follows_references_and_invalidates_obsolete_confirmations():
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.run_listing_ui import local_job_table, clear_selection
rows = [{"task_group": "analysis", "run_id": identifier} for identifier in st.session_state["order"]]
selected = local_job_table(rows, [{"Job name": item["run_id"]} for item in rows], ["Job name"], lambda _:None)
st.button("Clear selection", on_click=clear_selection)
""")
    app.session_state["order"] = ["a", "b"]
    app.run()
    _select_rows(app, "results-local-table-", [1])
    assert list(app.session_state["results-selected-jobs"]) == ["analysis/b"]
    app.session_state["results-pending-remove-and-purge"] = [{"run_id": "b"}]
    app.session_state["order"] = ["b", "a"]
    app.run()
    assert list(app.session_state["results-selected-jobs"]) == ["analysis/b"]
    _select_rows(app, "results-local-table-", [1])
    assert list(app.session_state["results-selected-jobs"]) == ["analysis/a"]
    assert "results-pending-remove-and-purge" not in app.session_state
    app.button[0].click().run()
    assert not app.exception and not app.session_state["results-selected-jobs"]


def test_campaign_export_preserves_member_identity_and_escapes_spreadsheet_text():
    jobs = [{"cluster_job_id": "first", "status": "completed", "node_id": "a"},
            {"cluster_job_id": "second", "status": "failed", "node_id": "b"}]
    exported = _run_summary_csv([{"root": jobs[0], "members": jobs, "label": "=1+2", "kind": "campaign"}], {}, stale=True)
    row, = csv.DictReader(io.StringIO(exported.decode("utf-8-sig")))
    assert row["Status"] == "Partial" and row["Jobs"] == "2"
    assert row["Run"] == "'=1+2" and row["Job references"] == "first | second"
    assert row["Snapshot"] == "Last synchronized"


def test_step_order_ignores_feedback_and_stale_group_selection_keeps_groups():
    graph = {"nodes": [{"id": name} for name in ("b", "a")],
             "edges": [{"source": "a", "target": "b"}, {"source": "b", "target": "a", "loop_back": True}]}
    result = project_steps("campaign/sample", {}, graph, {})
    assert [step["id"] for step in result["steps"]] == ["a", "b"]
    groups = [{"id": "test", "nodes": {"a": "Example"}}]
    result = project_steps("campaign/sample", {}, graph, {"target_groups": groups}, step_id="removed")
    assert result["target_groups"] == groups and "step" not in result


def test_issue_shortcut_opens_step_and_filter_cannot_keep_unrelated_details():
    app = AppTest.from_string("""
from mn_molecular_design_studio.pipeline_run_results_ui import render_pipeline_steps
nodes = {str(n): {"label":f"Record {n}","status":"completed"} for n in range(5)}
nodes["4"].update(status="failed",error="File missing")
render_pipeline_steps("campaign/test", {"status":"failed"}, {}, {"nodes":nodes}, [])
""").run()
    key = "pipeline-run-step-campaign/test"
    assert not app.exception
    app.button(key=key + "-first-issue").click().run()
    assert app.error[0].value == "File missing"
    app.text_input(key=key + "-search").set_value("Record 0").run()
    assert not app.exception and not app.error
    assert list(app.dataframe[0].value.Step) == ["Record 0"]
    app.button(key=key + "-first-issue").click().run()
    assert not app.exception and app.error[0].value == "File missing"


def test_export_reads_one_snapshot_while_job_visibility_changes(tmp_path, monkeypatch):
    for setting in ("HOME", "APP_HOME", "RUN_DIR"):
        monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_" + setting, str(tmp_path / ("runs" if setting == "RUN_DIR" else "workspace")))
    for index in range(5):
        run = tmp_path / "runs" / "analysis" / f"test-{index}"
        run.mkdir(parents=True)
        (run / "metadata.json").write_text(json.dumps({"tool": "sample", "campaign_name": f"Sample {index}",
            "status": "completed", "task_group": "analysis", "run_id": run.name}))
        (run / "molecular_design_studio.json").write_text(json.dumps({"studio_owner_id": "other" if index == 1 else "me"}))
        job_catalog.update_job_project(run)
    filters = dict(query="Sample", statuses=["completed"], sort_by="name_asc", access_owner_id="me")
    expected = [item["run_id"] for item in job_catalog.search_jobs(**filters)["items"]]
    records = job_catalog.iter_jobs_for_export(**filters)
    assert next(records)["run_id"] == expected[0] == "test-0"
    job_catalog.set_job_hidden("analysis", "test-2")
    assert [row["run_id"] for row in records] == expected[1:] == ["test-2", "test-3", "test-4"]
    assert [row["run_id"] for row in job_catalog.iter_jobs_for_export(**filters)] == ["test-0", "test-3", "test-4"]


def _recorded_input(tmp_path):
    import hashlib

    data = json.dumps({"record_type": "compound_set", "compound_count": 2, "compounds": [
        {"compound_id": "001", "compound_name": "=2+3", "properties": {"value": 0, "missing": None, "Name": "alias"}},
        {"compound_id": "002", "compound_name": "Second", "properties": {"value": -1, "other": ["x", "y"]}},
    ]}).encode()
    file = tmp_path / "artifacts/pipeline_inputs/source" / (hashlib.sha256(data).hexdigest() + ".json")
    file.parent.mkdir(parents=True)
    file.write_bytes(data)
    graph = {"nodes": [{"id": "source", "data": {"kind": "compound_set_input", "label": "Source"}}]}
    state = {"status": "completed", "candidate_count": 0,
             "output": {"tile_artifact": {"path": str(file.relative_to(tmp_path))}}}
    return file, graph, {"nodes": {"source": state}}


def test_saved_input_preview_preserves_identifiers_properties_and_output_counts(tmp_path):
    from mn_molecular_design_studio.pipeline_run_results import saved_input_rows
    from mn_molecular_design_studio.data_browser_table import table_csv

    _, graph, execution = _recorded_input(tmp_path)
    rows = saved_input_rows(tmp_path, execution, "source")
    assert rows[0]["Property · value"] == 0
    assert rows[0]["Name"] == "=2+3" and rows[0]["Property · Name"] == "alias"
    exported = list(csv.DictReader(io.StringIO(table_csv(rows).decode("utf-8-sig"))))
    assert exported[0]["Compound ID"] == "001" and exported[0]["Name"] == "'=2+3"
    assert exported[0]["Property · missing"] == "" and exported[1]["Property · value"] == "-1"
    assert json.loads(exported[1]["Property · other"]) == ["x", "y"]
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_run_results_ui import render_pipeline_steps
render_pipeline_steps("campaign/test", {}, st.session_state.graph, st.session_state.execution, [],
                      run_dir=st.session_state.directory)
""")
    app.session_state["graph"] = graph
    app.session_state["execution"] = execution
    app.session_state["directory"] = tmp_path
    app.run()
    assert not app.exception and len(app.dataframe) == 1
    app.button(key="pipeline-run-step-campaign/test-inputs").click().run()
    assert not app.exception and len(app.dataframe) == 2
    assert list(app.dataframe[1].value["Compound ID"]) == ["001", "002"]
    assert app.dataframe[0].value["Outputs"].tolist() == ["Compound set"]
    assert execution["nodes"]["source"]["candidate_count"] == 0


def test_saved_input_preview_rejects_cross_run_paths_corruption_and_large_files(tmp_path, monkeypatch):
    import pytest
    from mn_molecular_design_studio import pipeline_run_results as results

    file, _, execution = _recorded_input(tmp_path)
    artifact = execution["nodes"]["source"]["output"]["tile_artifact"]
    original = artifact["path"]
    artifact["path"] = "../other/" + original
    with pytest.raises(ValueError, match="unavailable"):
        results.saved_input_rows(tmp_path, execution, "source")
    artifact["path"] = original
    outside = tmp_path / "elsewhere.json"
    file.rename(outside)
    file.symlink_to(outside)
    with pytest.raises(ValueError, match="unavailable"):
        results.saved_input_rows(tmp_path, execution, "source")
    file.unlink()
    file.write_text("{}")
    with pytest.raises(ValueError, match="checksum"):
        results.saved_input_rows(tmp_path, execution, "source")
    monkeypatch.setattr(results, "PREVIEW_BYTES", 1)
    with pytest.raises(ValueError, match="preview limit"):
        results.saved_input_rows(tmp_path, execution, "source")


def test_failure_reason_is_bounded_and_only_for_failed_attempts():
    from mn_molecular_design_studio.result_details_ui import job_failure_reason

    result = {"error": "Process stopped with exit code 139 (segmentation fault).", "process_return_code": 139}
    assert job_failure_reason("failed", {}, result) == result["error"]
    assert "139" in job_failure_reason("failed", {}, {"process_return_code": 139})
    assert job_failure_reason("failed", {"worker_error": "Worker disconnected"}, {}) == "Worker disconnected"
    assert job_failure_reason("failed", {}, {"summary": {"error": "Lost file"}}) == "Lost file"
    assert len(job_failure_reason("failed", {}, {"error": "a" * 9999})) == 1200
    assert not job_failure_reason("running", {"worker_error": "Previous error"}, result)
    assert not job_failure_reason("completed", {}, result)


def test_branch_preview_uses_recorded_sources_and_filters_csv_with_the_table(tmp_path, monkeypatch):
    from mn_molecular_design_studio import pipeline_run_results as results, pipeline_run_results_ui as ui

    graph = {"nodes": [{"id": name, "data": {"label": "Same tool"}} for name in ("left", "right")]}
    path = tmp_path / "candidates.jsonl"
    execution = {"nodes": {"out": {"output": {"candidates_jsonl": str(path)}}}}
    path.write_text("".join(json.dumps({"candidate_id": str(i), "source_tool": "example",
                    "raw_metadata": {"pipeline_source_node": source}}) + "\n"
                    for i, source in enumerate(("left", "right", "left", "unknown", None))))
    assert "source_node" not in results.candidate_preview(tmp_path, execution, "out")["rows"][0]
    observed = {}
    monkeypatch.setattr(ui.st, "pills", lambda label, choices, **kwargs: ["left"])
    monkeypatch.setattr(ui.st, "download_button", lambda label, data, **kwargs: observed.update(csv=data))
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_run_results_ui import _render_candidate_preview
_render_candidate_preview(st.session_state.root, st.session_state.execution, "out", "demo", st.session_state.graph)
""")
    app.session_state["root"] = tmp_path
    app.session_state["execution"] = execution
    app.session_state["graph"] = graph
    app.session_state["demo-collected"] = True
    app.run()
    assert not app.exception
    assert list(app.dataframe[0].value["Candidate"]) == ["0", "2"]
    assert list(csv.DictReader(io.StringIO(observed["csv"].decode("utf-8-sig")))) == app.dataframe[0].value.to_dict("records")
    monkeypatch.setattr(ui.st, "pills", lambda *args, **kwargs: [])
    app.session_state["demo-collected"] = True
    app.run()
    assert list(app.dataframe[0].value["Branch"]) == [
        "Same tool · 1", "Same tool · 2", "Same tool · 1", "Unrecorded source", "Unrecorded source"]
