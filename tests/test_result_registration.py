"""Only the reviewed, authorized identities can be registered."""
import json
from pathlib import Path

import pytest

from mn_molecular_design_studio import result_registration as reg
from test_molecular_database_policy import A, B, _make_run, _pdb_efg_acd_complex, database


@pytest.fixture
def models(database):
    candidates = [{"candidate_id": "same", "raw_metadata": {"model_index": i if i == 0 else f"model-{i}"}, "source_tool": "boltz2",
                   "binder_sequence": "ACD", "binder_chains": ["B"], "target_chains": ["A"],
                   "complex_pdb": f"model-{i}.pdb", "metrics": {"rank": i, "native_pass_filters": False}}
                  for i in range(3)]
    run = _make_run(database, "refolding", "models", candidates=candidates)
    for i in range(3):
        (run / f"model-{i}.pdb").write_text(_pdb_efg_acd_complex() + f"REMARK {i}\n")
    return reg.Source(run, "candidate", reg.read_candidates(run))


def test_exact_models_reuse_identity_and_register_only_selected_files(database, models):
    order = [2, 0]
    plan = reg.preview(models.subset(order), A, database=database)
    assert plan.structures == 2 and not plan.exists
    assert not database.groups(A)
    group = reg.save(plan, A, "Selected", database=database)
    repeated = reg.preview(models.subset([0, 2]), A, database=database)
    assert repeated.exists and repeated.known == 1
    assert reg.save(repeated, A, "Repeat", database=database) == group
    with database.connection() as conn:
        assert conn.execute("SELECT COUNT(*) FROM molecule_members WHERE group_id=?", (group,)).fetchone()[0] == 1
        observations = conn.execute("SELECT * FROM molecule_observations WHERE group_id=?", (group,)).fetchall()
        assert len(observations) == 2
        for obs in observations:
            context = json.loads(obs["context"])
            index = json.loads(obs["metrics"])["rank"]
            assert index in order and context["model_id"] == ("0" if index == 0 else f"model-{index}")
            assert context["target_molecule_id"]
            assert json.loads(obs["metrics"])["native_pass_filters"] is False
            structure = conn.execute("SELECT path FROM molecule_structures WHERE id=?",
                                     (context["representation_id"],)).fetchone()
            file = Path(structure["path"])
            assert file.is_relative_to(database.root) and file.read_bytes() == (
                models.run_dir / f"model-{index}.pdb").read_bytes()
    from mn_molecular_design_studio import database_browser as browser, data_browser
    index = browser.build_browser_index(database, A)
    subject = data_browser.source_collection_scope(index, group)["subject"]
    outcomes = data_browser.saved_results(index, browser.subject_results(database, index, subject))
    assert len(outcomes) == 1 and len(outcomes[0]["originals"]) == 2
    assert len({r["structure_ids"][0] for r in outcomes[0]["originals"]}) == 2
    with pytest.raises(PermissionError):
        database.group(group, B)


def test_refuse_wrong_user_replaced_file_and_repeated_reference(models, database):
    with pytest.raises((PermissionError, FileNotFoundError)):
        reg.preview(models, B, database=database)
    with pytest.raises(ValueError):
        reg.preview(models.subset([1, 1]), A, database=database)
    plan = reg.preview(models, A, database=database)
    file = models.run_dir / "model-0.pdb"
    file.write_text(file.read_text() + "REMARK changed\n")
    with pytest.raises(ValueError, match="changed"):
        reg.save(plan, A, "Changed", database=database)
    file.unlink()
    with pytest.raises(ValueError, match="missing"):
        reg.preview(models, A, database=database)
    assert not database.groups(A)


def test_stale_review_and_readonly_workspace(models, database, monkeypatch):
    plan = reg.preview(models, A, database=database)
    monkeypatch.setenv("MDS_READ_ONLY_PREVIEW", "1")
    with pytest.raises(PermissionError):
        reg.save(plan, A, "Unsafe", database=database)
    models.rows[0]["metrics"]["rank"] = 100
    with pytest.raises(ValueError, match="changed"):
        reg.preview(models, A, database=database)
    assert not database.groups(A)


def test_failure_does_not_leave_partial_collections(models, database, monkeypatch):
    plan = reg.preview(models, A, database=database)
    def failed(*args, **kwargs):
        raise ValueError("invalid result")
    monkeypatch.setattr(reg._Writer, "add_observation", failed)
    with pytest.raises(ValueError, match="invalid result"):
        reg.save(plan, A, "Unfinished", database=database)
    assert not database.groups(A)


def test_exact_docking_rows_keep_one_receptor_and_both_poses(database):
    from mn_molecular_design_studio import docking_results as docking, bound_docking
    run = _make_run(database, "ligand-docking", "docking", tool="unidock", workflow="ligand.docking.unidock")
    folder = run / "artifacts/input"
    folder.mkdir()
    receptor = folder / "receptor.pdb"
    receptor.write_text(_pdb_efg_acd_complex())
    (folder / "compounds.tsv").write_text("compound_id\tsmiles\na\tCCO\nb\tCC\n")
    scores = run / "artifacts/docking_scores.csv"
    scores.write_text("compound_id,pose_path,pose_rank,best_score_kcal_mol\na,a.pdbqt,1,-9\nb,,,\na,c.pdbqt,2,-7\n")
    for name in ("a", "c"):
        (run / (name + ".pdbqt")).write_text(f"REMARK pose {name}\n")
    with scores.open() as stream:
        rows = docking.pose_rows(stream, lambda raw: docking.local_pose(run, raw))
    source = reg.Source(run, "pose", rows)
    plan = reg.preview(source, A, database=database)
    group = reg.save(plan, A, "Docked", database=database)
    with database.connection() as conn:
        poses = [json.loads(row[0]) for row in conn.execute(
            "SELECT context FROM molecule_structures WHERE group_id=?", (group,))]
        assert len(poses) == 2 and all(bound_docking.is_bound_pose({"context": p}) for p in poses)
        assert {p["score_row_index"] for p in poses} == {0, 2}
        assert len({p["target_structure_id"] for p in poses}) == 1
        assert len({p["pose_id"] for p in poses}) == 2
    reviewed = reg.preview(source.subset([1]), A, database=database)
    receptor.write_text(receptor.read_text() + "REMARK changed\n")
    with pytest.raises(ValueError, match="changed"):
        reg.save(reviewed, A, "Wrong receptor", database=database)
    scores.write_text(scores.read_text().replace("-7", "-6"))
    with pytest.raises(ValueError, match="changed"):
        reg.preview(source, A, database=database)


def test_ranked_exact_ids_keep_rank_without_importing_unselected_compounds(database):
    import pyarrow as pa
    import pyarrow.parquet as pq
    from mn_molecular_design_studio import bulk_screening_results as bulk

    run = _make_run(database, "campaign", "ranks", tool="pipeline", workflow="active_learning")
    path = run / bulk.RESULT_DIRECTORY / "docking_scores.parquet"
    path.parent.mkdir()
    rows = [dict(compound_id=str(i), score=-9 + i, smiles=s) for i, s in enumerate(("CCO", "CC", "CCN"))]
    pq.write_table(pa.Table.from_pylist(rows), path)
    source = reg.Source(run, "ranking", [dict(r, _position=i, _total=3) for i, r in enumerate(rows, 1)])
    plan = reg.preview(source.subset([2, 0]), A, database=database)
    assert [entry.identity for entry in plan.entries] == [("2", 3), ("0", 1)]
    group = reg.save(plan, A, "Selected scores", database=database)
    with database.connection() as conn:
        assert {json.loads(row[0])["final_rank"] for row in conn.execute(
            "SELECT metrics FROM molecule_observations WHERE group_id=?", (group,))} == {1, 3}
    assert not (path.parent / "external_results.json").exists()
    with pytest.raises(ValueError, match="1,000"):
        reg.preview(reg.Source(run, "ranking", [{"compound_id": str(i)} for i in range(1001)]), A, database=database)
    pq.write_table(pa.Table.from_pylist(rows[::-1]), path)
    with pytest.raises(ValueError, match="changed"):
        reg.preview(source, A, database=database)
