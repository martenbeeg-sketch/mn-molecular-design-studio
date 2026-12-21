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
