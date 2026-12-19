"""Small Molecule Scope contracts over synthetic coordinates, without submitting jobs."""
import json
from pathlib import Path

import pytest

from mn_molecular_design_studio import scope_analysis as analysis
from mn_molecular_design_studio import small_molecule_scope as scope
from mn_molecular_design_studio.complex_analysis_sources import apply_database_analysis_source
from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import (
    validate_workflow_request, workflow_schema,
)
from mn_molecular_design_studio.engine.workflow_engine.workflows.pharmit_pose import stage_reference
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from mn_molecular_design_studio.scientific_admission import submit_database_assessment
from mn_molecular_design_studio.small_molecule_scope_ui import _save, _selections, _thumbnail

USER = {"id": "a" * 32, "role": "user", "_cluster_project_ids": []}
DATA = ("".join(f"ATOM  {i:5d}  CA  ALA A{i:4d}    {3.8*i:8.3f}{0.:8.3f}{0.:8.3f}  1.00 20.00           C  \n"
                for i in range(1, 9)) +
        "HETATM    9  C1  UNL B   1       5.000   3.000   0.000  1.00  0.00           C  \n"
        "HETATM   10  O1  UNL B   1       6.400   3.000   0.000  1.00  0.00           O  \nEND\n").encode()


@pytest.fixture
def database(tmp_path, monkeypatch):
    for key in ("HOME", "APP_HOME", "RUN_DIR"):
        monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_" + key, str(tmp_path))
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    return MolecularDatabase()


def row(**overrides):
    return {**scope.measures({"prediction_best_score_kcal_mol": -3.2}), "identity": ("A", "CO"),
            "name": "", "candidate": "pose-1", "engine": "vina", "run": "one",
            "preferred": False, "target": "Target A", "replicate": 1, "owner": USER["id"], "project": "", **overrides}


def test_exact_identity_missing_checks_and_matching_one_replicate():
    items = [row(Interactions=0, PoseBusters="Pass"), row(Interactions=3, PoseBusters="Fail", Score=-8),
             row(identity=("A", "CC"), Score=None), row(run="two", Score=-1.5)]
    compounds = scope.by_compound(items)
    def project(*filters):
        return scope.project_rows(compounds, ("vina", "one"), ("vina", "two"), filters=filters)
    assert project()[("A", "CO")]["Compare"] == -1.5
    assert project()[("A", "CC")]["Compare"] is None
    assert project()[("A", "CO")]["Score"] == -5.6
    assert project()[("A", "CO")]["PoseBusters"] == "Mixed"
    assert not project("Has contacts", "PoseBusters Pass")
    assert list(project("Has contacts", "PoseBusters Fail")) == [("A", "CO")]
    assert list(project("Missing PoseBusters")) == [("A", "CC")]
    assert list(project("Missing Interactions")) == [("A", "CC")]
    assert scope.ordered(project(), "Score", True) == [("A", "CO"), ("A", "CC")]
    assert scope.measures({"posebusters_passed_all": False})["PoseBusters"] == "Fail"
    assert scope.measures({"pharmit_fraction_matched": "0"})["Pharmit (%)"] == 0
    assert scope.measures({"prediction_iptm": "NaN"})["Score"] is None
    assert scope.measures({"prediction_estimated_dg_reu": "0"})["unit"] == "REU"
    assert scope.representative(items[:2]) is None
    items[1]["preferred"] = True
    assert scope.representative(items[:2]) is items[1]
    assert project()[("A", "CO")]["Score"] == -8


def test_private_lists_restrict_to_visible_exact_identity(tmp_path):
    _save(tmp_path, "../test", [("A", "CO"), ("B", "CC")])
    saved = _selections(tmp_path)
    assert scope.selection_keys([("A", "CC"), ("B", "CC")], saved["../test"]) == {("B", "CC")}
    assert _thumbnail("CC").startswith("data:image/png;base64,")
    assert _thumbnail("invalid") is None


def test_imported_replicates_and_access(database):
    imported = database.import_records(USER, [{"name": "A", "components": [
        {"chain": "L", "type": "small_molecule", "smiles": "CO"}]}])
    group, molecule = imported["group_id"], imported["molecule_ids"][0]
    for i in (1, 2, 3):
        context = dict(task_group="docking", run_id="mnligand-one", is_representative=i == 2,
                       target_label="Test", target_structure_digest="x", row={"compound_id": "id", "replicate": i})
        sid = database.attach_structure(group, molecule, {"content": DATA, "name": "pose.pdb"}, context=context)
        database.add_observation(group, molecule, "rosetta_ligand", "mnligand-one", {"estimated_dg_reu": -i},
                                 context={**context, "representation_id": sid}, source_key=f"test{i}")
    rows = list(scope.library_rows(database, USER, {"scope": "all"}))
    assert len(rows) == 3
    chosen = scope.representative(rows)
    assert chosen["replicate"] == 2 and chosen["Score"] == -2
    assert scope.library_pose(database, USER, chosen)[1].read_bytes() == DATA
    other = {**USER, "id": "b" * 32}
    assert not list(scope.library_rows(database, other, {"scope": "all"}))
    with pytest.raises(PermissionError):
        scope.library_pose(database, other, chosen)


@pytest.mark.parametrize("workflow", list(analysis.METHODS))
def test_pose_submission_and_reuse(database, tmp_path, workflow, monkeypatch):
    prepared = analysis.prepared_pose(DATA, "pose.pdb", None, "CO")
    with pytest.raises(PermissionError):
        analysis.save_input(database, USER, "", row(owner="b" * 32), DATA, prepared)
    selection = analysis.save_input(database, USER, "", row(), DATA, prepared)
    assert selection == analysis.save_input(database, USER, "", row(), DATA, prepared)
    schema = workflow_schema(workflow)
    params = {}
    if workflow == "analysis.pharmit_pose_match":
        query = {"frame": {"receptor_sha256": prepared[3]}, "points": [{"name": "Hydrophobic", "x": 1,"y": 2,"z": 3}]}
        params["pharmacophore_query"] = str(stage_reference(USER["id"], json.dumps(query).encode()))
    payload = dict(workflow=workflow, database_source=selection, parameters=params, schema_version=schema["schema_version"])
    with pytest.raises(PermissionError):
        apply_database_analysis_source(payload, {**USER, "id": "b" * 32}, None)
    with pytest.raises(PermissionError):
        apply_database_analysis_source(payload, USER, "other")
    adapted = apply_database_analysis_source(payload, USER, None)
    request = tmp_path / "request.json"
    request.write_text(json.dumps(adapted))
    validate_workflow_request(request)
    response = {"job": {"run_id": "isolated"}}
    assert submit_database_assessment(USER, None, adapted, lambda: response) == response
    duplicate = apply_database_analysis_source(payload, USER, None)
    assert submit_database_assessment(USER, None, duplicate, lambda: pytest.fail("duplicate admission")) == response
    request.write_text(json.dumps(adapted))
    validate_workflow_request(request)
    candidate = json.loads(Path(adapted["parameters"]["candidates_jsonl"]).read_text())
    assert Path(candidate["complex_pdb"]).read_bytes() == prepared[0]
    assert candidate["raw_metadata"]["complex_analysis_selection"]["ligand_selection"] == selection["ligand_selection"]
    if workflow == "analysis.pharmit_pose_match":
        frozen = Path(adapted["parameters"]["pharmacophore_query"])
        assert frozen.is_relative_to(tmp_path / "scientific-admission") and json.loads(frozen.read_bytes()) == query
    # Exercise the actual QC staging, normalization and Results import. Only
    # container execution and job bookkeeping are substituted here.
    from types import SimpleNamespace
    from mn_molecular_design_studio.engine.workflow_engine.workflows import quality
    from mn_molecular_design_studio.molecular_database_ingest import ingest_run

    tool = workflow.split(".")[1]
    run = tmp_path / "analysis" / "example"
    run.mkdir(parents=True)
    (run / "molecular_design_studio.json").write_text(json.dumps({
        "application": "mn-molecular-design-studio", "studio_owner_id": USER["id"], "project_id": None}))
    (run / "metadata.json").write_text(json.dumps({
        "status": "completed", "tool": tool, "upstream_source_kind": "database",
        "database_collection_policy": "automatic"}))
    (run / "input.json").write_text(json.dumps({"tool": tool, "params": {}}))

    def container(args, **kwargs):
        if args[:2] == ["docker", "run"]:
            output = run / "artifacts/analysis"
            manifest = json.loads((output / "batch_manifest.json").read_text())
            item, = manifest["items"]
            assert not item.get("input_error"), item
            if tool == "pharmit_pose_match":
                assert item["receptor_digest"] == prepared[3]
            if tool == "native_ligand_interactions":
                folder = output / item["id"]
                folder.mkdir()
                (folder / "ligand_atom_pairs.csv").write_text(
                    "interaction,protein_residue,protein_atom,ligand_atom,minimum_distance_angstrom\n")
            if tool == "rosetta_fastrelax":
                folder = output / item["id"]
                folder.mkdir()
                (folder / "refined_ligand.sdf").write_bytes(b"fixture")
                (folder / "refined_receptor.pdb").write_bytes(DATA)
                (folder / "refined_complex.pdb").write_bytes(b"REMARK refined\n" + prepared[0])
            metrics = {m: False if "passed" in m or "all_features" in m else 0 for m in quality.TOOLS[tool]["metrics"]}
            (output / "batch_status.json").write_text(json.dumps({
                "items": [dict(id=item["id"], metrics=metrics, status="completed")]}))
        return SimpleNamespace(returncode=0, stdout="")

    def finish(folder, success, result):
        assert success
        (folder / "result.json").write_text(json.dumps({"success": success, **result}))

    monkeypatch.setattr(quality, "finish_job", finish)
    monkeypatch.setattr(quality, "_analysis_job", lambda *a, **k: SimpleNamespace(run_dir=run))
    monkeypatch.setattr(quality, "subprocess", SimpleNamespace(run=container))
    params = adapted["parameters"]
    getattr(quality, "run_" + tool)(**params)
    assert ingest_run(run, database=database, force=True) == 1
    results = analysis.followups(database, USER, "", analysis.source_ref(row(), DATA))
    assert len(results) == 1 and results[0]["metrics"][quality.TOOLS[tool]["metrics"][0]] == 0
    if tool == "native_ligand_interactions":
        from mn_molecular_design_studio import scope_interactions, scope_reports, analysis_files
        from mn_molecular_design_studio.cluster.config import identity

        assert results[0]["report"]
        with_checksum = row(checksum=analysis_files.sha(DATA))
        saved, obs = scope_interactions.additional([with_checksum], results, database.root, identity())
        assert scope_interactions.recorded(with_checksum, workflow, obs)
        pdb, csv = scope_reports.read_report(*saved["one", "pose-1"])
        assert "ATOM" in pdb and "protein_residue" in csv
    if tool == "rosetta_fastrelax":
        from mn_molecular_design_studio.molecular_database_ingest import _database_relaxation

        normalized = json.loads((run / "artifacts/normalized_candidates/candidates.jsonl").read_text())
        refined = run / "artifacts/analysis/item_000000/refined_complex.pdb"
        assert _database_relaxation(normalized, run)
        refined.write_bytes(b"changed")
        assert _database_relaxation(normalized, run) is None
        with database.connection() as conn:
            derived = conn.execute("SELECT id FROM molecule_structures WHERE label LIKE 'FastRelax%'").fetchone()
        assert results[0]["refined"] == derived["id"]
        assert database.structure_file(USER, derived["id"]).read_bytes() == b"REMARK refined\n" + prepared[0]
    assert not analysis.followups(database, USER, "", analysis.source_ref(row(candidate="b"), DATA))
    assert not analysis.followups(database, {**USER, "id": "b" * 32}, "", analysis.source_ref(row(), DATA))


def test_quick_contact_inspection_is_separate_from_job_submission(database):
    from streamlit.testing.v1 import AppTest

    with database.connection():
        pass
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
from mn_molecular_design_studio.small_molecule_scope_ui import analysis_panel
from test_small_molecule_scope import USER, DATA, row
def no_job(*args, **kwargs):
    raise AssertionError("Inspection must not submit a job")
analysis_panel(ReadOnlyLibrary(), USER, "", row(), (DATA, "pose.pdb", None, True), no_job, no_job, st.container())
""", default_timeout=20).run()
    assert not app.exception
    app.toggle[0].set_value(True).run()
    app.selectbox[0].select("inspect").run()
    assert not app.exception
    assert "Interaction method" in {item.label for item in app.selectbox}
    assert not any("queue" in item.label for item in app.button)
