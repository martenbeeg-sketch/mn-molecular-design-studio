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


def test_repeated_names_keep_canvas_order_in_the_review_and_connections():
    from mn_molecular_design_studio.pipeline_run_preview import step_labels

    graph, structures = add_block(blank_program(), "structure_set_input")
    graph["nodes"][-1]["data"]["params"]["structure_paths"] = ["first.pdb"]
    graph, design = add_block(graph, "esm_if1", source=structures)
    graph, score = add_block(graph, "ipsae", source=design)
    graph["nodes"][-1]["data"]["label"] = graph["nodes"][-2]["data"]["label"] = "Review"
    graph, _ = add_block(graph, "results", source=score)
    graph["nodes"].reverse()
    assert step_labels(graph)[score] == "Review · 1"
    assert step_labels(graph)[design] == "Review · 2"
    assert "← Review · 2 · " in _rows(graph)[score].connections[0][0]
    assert graph["nodes"][1]["data"]["label"] == "Review"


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
    assert rows[dock].resources.endswith(" · CPU only")
    assert rows[evaluate].resources.endswith(" · CPU only")
    assert rows[dock].compute.endswith(" · CPU only")
    assert rows[dock].partition == "2 batches of 50 and a final batch of 3"
    assert not rows[evaluate].partition  # An estimate cannot establish the last batch size.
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
    assert row.partition == "1 batch of 10,000 and a final batch of 103"
    assert "Later rounds" in row.note


def test_workstation_review_excludes_inaccessible_capacity_and_paused_devices():
    from mn_molecular_design_studio.pipeline_run_review_ui import workstation_snapshot

    snapshot = {"accept_jobs": True, "scheduler_online": True,
                "resources": {"free_gpus": [{"gpu_id": 0}, {"gpu_id": 1}], "cpu_free": 12}}
    report = {"name": "worker", "permitted": True, "access_current": True, "availability": "online",
              "paused_gpu_ids": ["1"], "snapshot": snapshot}
    summary, rows = workstation_snapshot([
        report, {**report, "name": "secret", "permitted": False},
        {**report, "name": "offline", "availability": "offline"},
        {**report, "name": "paused", "snapshot": {**snapshot, "accept_jobs": False}},
    ])
    assert summary == "1 workstation accepting jobs · 1 free GPU"
    assert [row["Workstation"] for row in rows] == ["worker", "offline", "paused"]
    assert [row["Free CPU cores"] for row in rows] == [12, None, None]
    assert [row["Status"] for row in rows] == ["Accepting jobs", "Offline", "New jobs paused"]
    assert workstation_snapshot([{**report, "snapshot": {**snapshot, "resources": {}}}])[0] == (
        "1 workstation accepting jobs")


def test_denied_worker_check_opens_exact_step_without_disclosing_worker_or_submitting():
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio.cluster.workstation_access import DENIED

    graph = new_graph("unidock_active_learning")
    docking = next(n for n in graph["nodes"] if n["data"]["kind"] == "active_docking")
    docking["data"]["params"]["worker_nodes"] = [{"node_id": "private-worker"}]
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _open_node_editor
from mn_molecular_design_studio.pipeline_run_review_ui import show_readiness
show_readiness({"error": st.session_state["message"]}, graph=st.session_state["test-graph"],
               prefix="test", open_editor=_open_node_editor)
""", default_timeout=10)
    app.session_state["test-graph"] = graph
    app.session_state["message"] = "Review the selected project."
    app.run()
    assert not app.exception and not app.button
    app.session_state["message"] = DENIED
    app.run()
    assert not app.exception and not any("private-worker" in t.value for t in app.text)
    app.button(key="test-review-workers-" + docking["id"]).click().run()
    assert not app.exception and app.session_state["test-editor"]["node_id"] == docking["id"]


def test_source_list_uses_only_enabled_consumers_and_escapes_selected_names():
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio.pipeline_execution_review import connected_sources
    from mn_molecular_design_studio.pipeline_recipes import RECIPES
    from mn_molecular_design_studio.pipeline_run_preview import step_labels

    graph = RECIPES["compare_sequence_folds"].build()
    nodes = {n["data"]["kind"]: n for n in graph["nodes"]}
    source = nodes["sequence_set_input"]["id"]
    first, second = nodes["prediction_esmfold"]["id"], nodes["af3"]["id"]
    nodes["sequence_set_input"]["data"]["params"]["sequences"] = ">model<1>\nACDE"
    nodes["sequence_set_input"]["data"]["label"] = "Dataset <2>"
    nodes["af3"]["data"]["enabled"] = False
    rows = _rows(graph)
    labels = step_labels(graph)
    assert list(connected_sources(rows.values(), labels)) == [
        (source, "1 sequence · model<1>", [labels[first]])]
    assert rows[second].compute == "—"
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_run_setup
_render_pipeline_run_setup("test", "project", st.session_state["test-graph"], None, True)
""", default_timeout=10)
    app.session_state["test-graph"] = graph
    app.run()
    assert not app.exception
    route, = [item.proto.body for item in app.get("html") if item.proto.body.startswith('<div class="source-route"')]
    assert "model&lt;1&gt;" in route and "Dataset &lt;2&gt;" in route and "ACDE" not in route
    app.button(key="test-source-edit-" + source).click().run()
    assert not app.exception and app.session_state["test-editor"]["node_id"] == source


def test_review_pages_inputs_and_only_exposes_compact_tool_settings():
    from streamlit.testing.v1 import AppTest

    graph, structures = add_block(blank_program(), "structure_set_input")
    graph["nodes"][-1]["data"]["params"]["structure_paths"] = [f"/private/test{i}.pdb" for i in range(13)]
    graph, design = add_block(graph, "esm_if1", source=structures)
    graph, _ = add_block(graph, "results", source=design)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_run_setup
_render_pipeline_run_setup("test", "project", st.session_state["graph"], None, True)
""")
    app.session_state["graph"] = graph
    app.run()
    assert not app.exception
    assert len(app.number_input) == 1
    assert any("1 GPU assigned automatically" in row.value for row in app.caption)
    assert any("test11.pdb" in row.value for row in app.caption)
    assert not any("test12.pdb" in row.value for row in app.caption)
    app.number_input[0].set_value(2).run()
    assert not app.exception
    assert "test12.pdb" in [row.value for row in app.caption]
    assert not any("/private/" in row.value for row in app.caption)
    assert "Num sequences" in app.table[0].value["Setting"].tolist()


def test_reuse_review_requires_matching_upstream_and_local_receipt(monkeypatch, tmp_path):
    from mn_molecular_design_studio import pipeline_graph
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import write_json
    from mn_molecular_design_studio.pipeline_execution_review import reuse_plan

    monkeypatch.setattr(pipeline_graph, "app_home", lambda: tmp_path)
    graph, structures = add_block(blank_program(), "structure_set_input")
    graph["nodes"][-1]["data"]["params"]["structure_paths"] = [str(tmp_path / "first.pdb")]
    graph, design = add_block(graph, "esm_if1", source=structures)
    graph, _ = add_block(graph, "results", source=design)
    previous = tmp_path / "previous"
    previous.mkdir()
    write_json(previous / "graph_snapshot.json", graph)
    state = {"status": "completed", "fingerprint": "a" * 64}
    write_json(previous / "graph_execution.json", {"nodes": {design: state}})
    cache = pipeline_graph.scope_root("owner", "project") / "cache"
    cache.mkdir(parents=True)
    receipt = cache / (state["fingerprint"] + ".json")
    receipt.write_text("{}")
    calls = []

    def search_jobs(**query):
        calls.append(query)
        assert query["project_id"] == "project" and query["limit"] == 20
        return {"items": [{"job_code": "ABC", "run_dir": str(previous)}]}

    def plan(reuse=True, owner="owner"):
        return reuse_plan(list(_rows(graph).values()), graph, reuse=reuse, owner_id=owner,
                          project_id="project", search_jobs=search_jobs)

    graph["nodes"][1]["data"]["label"] = "New label"
    assert plan(False) == ({design: "Compute fresh"}, "1 to compute fresh")
    assert plan(owner="other")[0][design] == "Plan as new"
    assert not calls
    assert plan() == ({design: "Possible reuse · Run ABC"}, "1 possible to reuse")
    graph["nodes"][0]["data"]["params"]["structure_paths"] = ["changed.cif"]
    assert plan()[0][design] == "Plan as new"
    graph["nodes"][0]["data"]["params"]["structure_paths"] = [str(tmp_path / "first.pdb")]
    state["status"] = "partial"
    write_json(previous / "graph_execution.json", {"nodes": {design: state}})
    assert plan()[0][design] == "Plan as new"
    state["status"] = "cached"
    write_json(previous / "graph_execution.json", {"nodes": {design: state}})
    receipt.unlink()
    assert plan()[0][design] == "Plan as new"


def test_reuse_toggle_changes_forecast_without_submitting():
    from streamlit.testing.v1 import AppTest

    graph, structures = add_block(blank_program(), "structure_set_input")
    graph["nodes"][-1]["data"]["params"]["structure_paths"] = ["first.pdb"]
    graph, design = add_block(graph, "esm_if1", source=structures)
    graph, _ = add_block(graph, "results", source=design)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_run_setup
_render_pipeline_run_setup("test", "project", st.session_state["graph"], None, True)
""")
    app.session_state["graph"] = graph
    app.run()
    assert not app.exception
    assert "Check for reuse at start" in [item.value for item in app.caption]
    key = "test-run-reuse-" + graph["id"]
    app.checkbox(key=key).uncheck().run()
    assert not app.exception
    assert {"1 to compute fresh", "Compute fresh"} <= {item.value for item in app.caption}
    app.run()
    assert not app.checkbox(key=key).value
    app.checkbox(key=key).check().run()
    assert "Check for reuse at start" in [item.value for item in app.caption]


def test_readiness_distinguishes_deferred_checks_and_invalidates_old_results():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_run_setup
from mn_molecular_design_studio.scientific_tasks import new_task_graph

if "graph" not in st.session_state:
    st.session_state["graph"] = new_task_graph("molecular_structure_prediction", {
        "inputs": {"target_protein_sequences": "ACDE"}})
    st.session_state["checks"] = []
def submit(path, request):
    assert path.endswith("/validate")
    st.session_state["checks"].append(request["reuse_completed"])
    return st.session_state["response"]

_render_pipeline_run_setup("test", "project", st.session_state["graph"], submit, True)
""")
    app.session_state["response"] = {"valid": True, "ready_to_run": False, "warnings": ["Capacity may be limited."]}
    app.run()
    assert not app.exception
    assert not app.session_state["checks"]
    app.button(key="test-preflight").click().run()
    assert not app.exception
    assert "assigned workstation" in app.info[0].value
    assert app.warning[0].value == "Capacity may be limited."
    assert not app.success
    key = "test-run-reuse-" + app.session_state["graph"]["id"]
    app.checkbox(key=key).uncheck().run()
    assert not app.info and not app.warning
    app.session_state["response"] = {"valid": False}
    app.button(key="test-submit-run").click().run()
    app.run()
    assert not app.exception
    assert app.error[0].value == "The pipeline did not pass validation."
    assert app.session_state["checks"] == [True, False]
    app.session_state["response"] = {"valid": True, "ready_to_run": True}
    app.button(key="test-preflight").click().run()
    assert not app.error and "saved inputs verified" in app.success[0].value
    app.session_state["test-draft-conflict"] = app.session_state["graph"]["id"]
    app.run()
    assert not app.success
    assert "changed in another tab" in app.warning[0].value
    assert app.button(key="test-submit-run").disabled and app.button(key="test-preflight").disabled
    assert app.session_state["checks"] == [True, False, False]


def test_hidden_source_preview_warning_is_advisory(monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import dataset_structure_input

    monkeypatch.setattr(dataset_structure_input, "readable_input_path", lambda *_: None)
    graph, library = add_block(blank_program(), "compound_set_input")
    graph["nodes"][-1]["data"]["params"]["compound_set_file"] = "remote.json"
    graph, inputs = add_block(graph, "cofold_input", source=library, target_port="compounds")
    graph["nodes"][-1]["data"]["params"].update(target_protein_sequences="ACDE", task_type="protein_ligand")
    graph, predictor = add_block(graph, "boltz2", source=inputs)
    graph, _ = add_block(graph, "results", source=predictor)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _render_pipeline_run_setup
_render_pipeline_run_setup("test", "project", st.session_state["graph"], None, True)
""")
    app.session_state["graph"] = graph
    app.run()
    assert not app.exception
    assert len(app.expander) == 1
    assert "Preview unavailable for Compound set" in app.warning[0].value
    assert not app.button(key="test-preflight").disabled
