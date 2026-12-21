"""Only the reviewed record identities may leave My Results."""
import pytest

from mn_molecular_design_studio import result_continuation as cont, result_registration as reg
from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import workflow_schema
from test_result_registration import models
from test_molecular_database_policy import A, B, _make_run, _pdb_efg_acd_complex, database


@pytest.fixture
def designs(database):
    rows = [{"candidate_id": f"design-{i}", "raw_metadata": {"model_index": i if i == 0 else f"model-{i}"},
             "source_tool": "boltz2", "binder_sequence": "ACD", "binder_chains": ["B"], "target_chains": ["A"],
             "complex_pdb": f"complex-{i}.pdb"} for i in range(3)]
    run = _make_run(database, "refolding", "example", candidates=rows)
    for i in range(3):
        (run / f"complex-{i}.pdb").write_text(_pdb_efg_acd_complex() + f"REMARK {i}\n")
    return reg.Source(run, "candidate", reg.read_candidates(run)).subset([2, 0])


def test_native_methods_only_receive_reviewed_ids_and_support_model_zero(database, designs):
    plan = reg.review(designs, A)
    params, methods = cont.analysis(plan, cont.WORKFLOWS)
    assert params == {"source_job": "refolding/example", "candidate_ids": ["design-2", "design-0"]}
    assert "analysis.foldseek" not in methods
    assert "analysis.plip" not in methods
    for workflow in methods:
        schema = workflow_schema(workflow)
        payload = cont.parameters(plan, params, schema)
        assert payload.keys() - {"source_job"} <= {p["name"] for p in schema["parameters"]}
    assert cont.parameters(plan, params, workflow_schema("analysis.biotite_interface"))["selected_model_ids"] == {
        "design-0": "0", "design-2": "model-2"}
    assert cont.parameters(plan, params, workflow_schema("analysis.sequence_qc")) == params
    with pytest.raises(ValueError):
        cont.parameters(plan, params, workflow_schema("analysis.foldseek"))
    with pytest.raises(ValueError):
        cont.analysis(plan, set())
    assert not database.groups(A)


def test_refuse_ambiguous_models(models):
    with pytest.raises(ValueError, match="share"):
        cont.analysis(reg.review(models.subset([0]), A), cont.WORKFLOWS)


def test_recheck_access_and_bytes(designs):
    plan = reg.review(designs, A)
    with pytest.raises((PermissionError, FileNotFoundError)):
        cont.current(designs, plan.revision, B)
    (designs.run_dir / "complex-0.pdb").write_text(_pdb_efg_acd_complex() + "REMARK replaced\n")
    with pytest.raises(ValueError, match="changed"):
        cont.current(designs, plan.revision, A)


@pytest.fixture
def poses(database):
    from mn_molecular_design_studio import docking_results as docking, ligand_compounds

    run = _make_run(database, "ligand-docking", "docking", tool="unidock", workflow="ligand.docking.unidock")
    folder = run / "artifacts/input"
    folder.mkdir()
    (folder / "receptor.pdb").write_text(_pdb_efg_acd_complex())
    ligand_compounds.write_compound_set(folder / "compound_set.json", name="Test",
        compounds=[{"compound_id": "a", "smiles": "CCO"}], owner_id=A["id"],
        project_id="project-1", created_at="2026-01-01T10:00:00+00:00")
    scores = run / "artifacts/docking_scores.csv"
    scores.write_text("compound_id,pose_path,pose_rank\na,artifacts/a.pdbqt,1\nb,,\na,artifacts/c.pdbqt,2\n")
    for name in ("a", "c"):
        (run / "artifacts" / (name + ".pdbqt")).write_text(f"REMARK pose {name}\n")
    with scores.open() as stream:
        rows = docking.pose_rows(stream, lambda raw: docking.local_pose(run, raw))
    return reg.Source(run, "pose", rows).subset([1, 0])


def test_two_poses_for_one_compound_keep_distinct_native_ids(poses):
    from mn_molecular_design_studio.engine.workflow_engine.workflows.quality_ligands import docking_pose_options

    plan = reg.review(poses, A)
    params, methods = cont.analysis(plan, {"analysis.posebusters"})
    options = docking_pose_options(poses.run_dir)
    assert list(methods) == ["analysis.posebusters"]
    assert params["candidate_ids"] == [o["pose_id"] for o in reversed(options) if o["available"]]
    assert len(set(params["candidate_ids"])) == 2
    assert cont.parameters(plan, params, workflow_schema("analysis.posebusters")) == params


def test_private_dataset_preserves_distinct_models_even_for_one_sequence(database, models):
    from mn_molecular_design_studio import datasets, result_input_dataset as inputs

    plan = reg.review(models.subset([2, 0]), A)
    assert inputs.counts(plan) == {"structure": 2, "protein": 1}
    receipt = inputs.create(database, A, plan, "My selection")
    with pytest.raises(PermissionError):
        inputs.inputs(database, B, plan.project, plan, receipt)
    group, choices = inputs.inputs(database, A, plan.project, plan, receipt)
    assert not datasets.catalog(database, B, source="results")
    assert group["visibility"] == "personal" and not group["project_id"]
    assert len(choices["protein"]) == 1
    assert len(choices["structure"]) == 2
    for i, record in zip([2, 0], choices["structure"]):
        assert database.structure_file(A, record["structure_id"]).read_bytes() == (
            models.run_dir / f"model-{i}.pdb").read_bytes()
    with database.connection() as conn:
        assert not conn.execute("SELECT COUNT(*) FROM molecule_observations").fetchone()[0]
        conn.execute("UPDATE molecule_members SET metadata='{}' WHERE group_id=?", (group["id"],))
    with pytest.raises(ValueError):
        inputs.inputs(database, A, plan.project, plan, receipt)


def test_two_poses_create_one_compound_and_the_source_receptor(database, poses):
    from mn_molecular_design_studio import result_input_dataset as inputs

    plan = reg.review(poses, A)
    receipt = inputs.create(database, A, plan, "One compound")
    _, choices = inputs.inputs(database, A, plan.project, plan, receipt)
    assert set(choices) == {"small_molecule", "structure"}
    compound, = choices["small_molecule"]
    assert compound["smiles"] == "CCO" and len(compound["metadata"]["result_inputs"]) == 2
    target, = choices["structure"]
    assert database.structure_file(A, target["structure_id"]).read_bytes() == plan.receptor.read_bytes()


def test_refuse_changed_read_only_and_wrong_dataset(database, designs, monkeypatch):
    from mn_molecular_design_studio import result_input_dataset as inputs

    plan = reg.review(designs, A)
    with monkeypatch.context() as patch:
        patch.setenv("MDS_READ_ONLY_PREVIEW", "1")
        with pytest.raises(PermissionError):
            inputs.create(database, A, plan, "Read only")
    assert not database.groups(A)
    receipt = inputs.create(database, A, plan, "Two inputs")
    with pytest.raises(ValueError):
        inputs.inputs(database, A, plan.project, reg.review(designs.subset([0]), A), receipt)
    (designs.run_dir / "complex-0.pdb").write_text(_pdb_efg_acd_complex() + "REMARK changed\n")
    with pytest.raises(ValueError, match="changed"):
        inputs.create(database, A, plan, "Changed")
    assert len(database.groups(A)) == 1


def test_pose_pipeline_resolves_only_the_exact_rows_on_the_owning_node(poses, monkeypatch):
    from mn_molecular_design_studio import logical_runs, pipeline_graph, result_continuation_ui as ui
    from mn_molecular_design_studio.cluster import config
    from mn_molecular_design_studio.engine.workflow_engine.workflows.quality_ligands import docking_pose_options

    plan = reg.review(poses, A)
    row = {"node_id": config.identity(), "project_id": plan.project, "task_group": poses.run_dir.parent.name,
           "run_id": poses.run_dir.name, "has_docking_results": True, "status": "completed"}
    outputs = [{"reference": "run:example~results", "sources": [row, {**row, "node_id": "elsewhere"}]}]
    monkeypatch.setattr(logical_runs, "catalog", lambda *a, **k: [{"outputs": outputs}])
    params = cont.pose_inputs(plan, A, "")
    reference = logical_runs.reference(row)
    expected = docking_pose_options(poses.run_dir, source_job_reference=reference, source_node_id=row["node_id"])
    assert params["selected_docking_poses"] == [{"source_job_reference": reference, "pose_id": item["pose_id"]}
                                                for item in reversed(expected) if item["available"]]
    graph = ui.pose_graph("Selected", params, "2 poses", "posebusters")
    assert pipeline_graph.validate_graph(graph, require_files=False)["order"] == [
        "run_source", "posebusters", "results"]
    assert graph["nodes"][0]["data"]["params"] == params
    with pytest.raises(ValueError):
        ui.pose_graph("Incompatible", params, "2 poses", "sequence_qc")
    outputs.append(outputs[0])
    with pytest.raises(ValueError):
        cont.pose_inputs(plan, A, "")


def test_canvas_copy_keeps_both_wired_branches_and_does_not_change_original():
    from copy import deepcopy
    from mn_molecular_design_studio import dataset_handoff_ui as handoff, result_continuation_ui as ui

    params = {"run_reference": "run:example~results",
              "selected_docking_poses": [{"source_job_reference": "source", "pose_id": "selected"}]}
    original = ui.pose_graph("Before", params, "Source", "plip")
    before = deepcopy(original)
    added = ui.pose_graph("More", params, "Inputs", "plip")
    after = handoff.with_inputs(original, added)
    assert original == before and after["id"] != original["id"]
    assert after["nodes"][:3] == before["nodes"] and after["edges"][:2] == before["edges"]
    assert len({n["id"] for n in after["nodes"]}) == 6 and len(after["edges"]) == 4
    ids = [node["id"] for node in after["nodes"][3:]]
    assert [(e["source"], e["target"]) for e in after["edges"][2:]] == list(zip(ids, ids[1:]))


def test_dataset_pipeline_keeps_source_order_and_all_files(database, designs):
    from mn_molecular_design_studio import dataset_handoff_ui as handoff, result_input_dataset as inputs
    from pathlib import Path

    plan = reg.review(designs, A)
    receipt = inputs.create(database, A, plan, "Models")
    _, choices = inputs.inputs(database, A, plan.project, plan, receipt)
    graph = handoff.pipeline_inputs(database, A, plan.project, "Selected", choices)
    data = {n["data"]["kind"]: n["data"]["params"] for n in graph["nodes"]}
    assert "ACD" in data["sequence_set_input"]["sequences"]
    assert [Path(file).read_bytes() for file in data["structure_set_input"]["structure_paths"]] == [
        (designs.run_dir / f"complex-{i}.pdb").read_bytes() for i in [2, 0]]


def test_use_results_returns_to_the_matching_selection_only():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio import result_workspace_ui as ui
if ui.section("local/job") == "Use results":
    ui.selection_link("local/job", "/local/job")
""")
    app.session_state["result-selection-source"] = ("/other/job", "pose")
    app.run()
    app.segmented_control[0].set_value("Use results").run()
    assert not app.button
    app.session_state["result-selection-source"] = ("/local/job", "pose")
    app.run()
    app.button[0].click().run()
    assert not app.exception and app.segmented_control[0].value == "Results"


def test_submit_preflight_preserves_order_and_refuses_a_later_replacement(designs):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from unittest.mock import patch
from mn_molecular_design_studio import result_continuation_ui as ui, results_followup_ui as follow
from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import workflow_schema
def submit(schema, workflow, params, project, settings, label):
    st.session_state.setdefault("sent", []).append((workflow, params, project, settings))
    return {"job":{"task_group":"analysis","run_id":"test"}}
with patch.object(ui.tool_presets_ui,"current_preset",return_value=None), patch.object(
    ui.tool_presets_ui, "tile_rows", return_value=([{"workflow_ids":["analysis.biotite_interface"]}], [])):
    follow.render_followup(st.session_state["actor"], workflow_schema=workflow_schema, project_selector=None, submit=submit)
""")
    plan = reg.review(designs, A)
    app.session_state["actor"] = A
    app.session_state["results-followup"] = {"kind": "selection", "selection": {
        "source": designs, "revision": plan.revision, "workflow": "analysis.biotite_interface",
        "title": "Shortlist", "labels": ["Two", "Zero"]}}
    app.run(timeout=10)
    assert not app.exception and "sent" not in app.session_state
    next(b for b in app.button if b.label == "Queue analysis").click().run()
    assert not app.exception
    (workflow, params, project, settings), = app.session_state["sent"]
    assert project == plan.project and workflow == "analysis.biotite_interface"
    assert params["candidate_ids"] == ["design-2", "design-0"]
    assert params["selected_model_ids"]["design-0"] == "0" and settings["_execution"]["idempotency_key"]
    app.button(key="followup-repeat-analysis").click().run()
    (designs.run_dir / "complex-0.pdb").write_text(_pdb_efg_acd_complex() + "REMARK changed\n")
    next(b for b in app.button if b.label == "Queue analysis").click().run()
    assert not app.exception and app.warning and len(app.session_state["sent"]) == 1
