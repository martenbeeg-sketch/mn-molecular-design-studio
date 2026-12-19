import csv
import hashlib
import json
from pathlib import Path
import sqlite3

import pytest

from scripts.recover_legacy_rosetta import recover
from test_molecular_database import ADMIN, database


def write_json(path, **values):
    path.write_text(json.dumps(values))


def write_table(path, rows):
    with path.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t" if path.suffix == ".tsv" else ",")
        writer.writeheader()
        writer.writerows(rows)


@pytest.fixture
def aggregate(tmp_path, database):
    run = tmp_path / "mnligand-test"
    folder = run / "artifacts/replicates"
    folder.mkdir(parents=True)
    identity = dict(studio_owner_id=ADMIN["id"], project_id="project")
    metadata = dict(**identity, engine="openvs", status="completed", prepared_target_run_id="prep")
    write_json(run / "metadata.json", **metadata, run_id=run.name, pdb_id="TEST")
    write_json(run / "molecular_design_studio.json", **identity, workstation_name="lab", migration_source="MN-Ligand")
    write_json(run / "result.json", success=True)
    write_json(run / "mn_ligand_aggregate.json", tool="RosettaLigand", source_run_ids=["main", "retry"])
    attempts = [dict(run_id=name, attempt_index=i, status="completed", completed_at="2026-01-01")
                for i, name in enumerate(("main", "retry"), 1)]
    write_json(folder / "manifest.json", aggregate_run_id=run.name, attempts=attempts)
    inputs = [dict(compound_id="A", smiles="CCO"), dict(compound_id="excluded", smiles="C")]
    (run / "artifacts/input").mkdir()
    write_table(run / "artifacts/input/compounds.tsv", inputs)
    receptor = b"ATOM  receptor"
    sha = hashlib.sha256(receptor).hexdigest()
    scores = []
    for i in [1, 2]:
        scores.append(dict(compound_id="A", pose_rank="1", engine="openvs", seed=1000+i, replicate=i,
                           pose_file=f"results/A.replicate_{i:03d}.pose_01.complex.pdb", cluster_id=i,
                           protocol="VSH", estimated_dg_reu=-2*i,
                           native_score_file="recovery:retry/first.sc" if i == 1 else "second.sc"))
    for name in ("main", "retry"):
        current = folder / name
        (current / "input").mkdir(parents=True)
        (current / "results").mkdir()
        (current / "input/receptor.pdb").write_bytes(receptor)
        write_json(current / "metadata.json", **metadata, run_id=name)
        write_table(current / "input/compounds.tsv", inputs)
        rows = scores if name == "main" else [dict(scores[0], native_score_file="first.sc", cluster_id="")]
        write_table(current / "openvs_scores.csv", rows)
        for row in rows:
            (current / row["pose_file"]).write_text(f"HEADER\nATOM  receptor\nHETATM pose {row['replicate']}\n")
    write_json(folder / "retry/input/recovery_manifest.json", compound_ids=["A", "excluded"],
               recovery_of_run_id="main", expected_docked_compound_count=1, expected_missing_compound_ids=["excluded"])
    write_json(folder / "main/input.json", parameters=dict(replicates=2, seed_start=1001, protocol="vsh", compound_count=2),
               score_units="REU", target_artifact=dict(run_id="prep", sha256=sha))
    write_table(folder / "main/excluded_compounds.tsv", [dict(compound_id="excluded", reason="parameter error")])
    write_table(folder / "main/openvs_replicate_summary.csv", [dict(compound_id="A", replicate_count=2,
                representative_replicate=1, representative_dg_reu=-2, representative_pose_file=scores[0]["pose_file"])])
    with sqlite3.connect(database.root / "user_access.sqlite3") as conn:
        conn.execute("CREATE TABLE users (id,role,disabled)")
        conn.execute("INSERT INTO users VALUES (?,'admin',0)", (ADMIN["id"],))
    with database.connection() as conn:
        conn.execute("INSERT INTO molecule_groups VALUES ('g','Inputs',?,'project','tool_inputs','{}','{}','','')",
                     (ADMIN["id"],))
        for key in ["ligand", "target"]:
            components = json.dumps([{"type": "small_molecule", "smiles": "CCO"}]) if key == "ligand" else "[]"
            conn.execute("INSERT INTO molecules VALUES (?,?,?,?,'')", (key, key, key, components))
            conn.execute("INSERT INTO molecule_members VALUES ('g',?,?,?,'{}','')", (key, key, components))
        conn.execute("INSERT INTO molecule_structures VALUES ('s','target','g',?,'target','pdb','{}','')",
                     (str(database._store_file("target.pdb", receptor)),))
    database.add_observation("g", "ligand", "vina", "reference", {"score": -1},
                             context=dict(row=dict(compound_id="A"), target_structure_id="s", target_molecule_id="target",
                                          target_pdb_id="TEST", target_structure_digest=sha, prepared_target_run_id="prep"))
    return run


def test_recovery_keeps_each_original_once_and_preserves_choice(database, aggregate, tmp_path):
    args = (database.root, aggregate, "reference", ADMIN["id"])
    plan = recover(*args)
    assert (plan["added"], plan["replicates"], plan["merged_retries"]) == (0, 2, 1)
    assert plan["excluded"] == {"excluded": "parameter error"}
    with database.connection() as conn, sqlite3.connect(tmp_path / "before") as backup:
        assert conn.execute("SELECT COUNT(*) FROM molecule_observations").fetchone()[0] == 1
        conn.backup(backup)
    with pytest.raises(ValueError, match="separate"):
        recover(*args, apply_digest=plan["digest"], backup=database.path)
    with pytest.raises(ValueError, match="Plan changed"):
        recover(*args, apply_digest="stale", backup=tmp_path / "before")
    apply = dict(apply_digest=plan["digest"], backup=tmp_path / "before")
    assert recover(*args, **apply)["added"] == 2
    assert recover(*args, **apply)["added"] == 0
    with database.connection() as conn:
        rows = conn.execute("SELECT context FROM molecule_observations WHERE namespace='rosetta_ligand'").fetchall()
        contexts = sorted((json.loads(row[0]) for row in rows), key=lambda c: c["replicate"])
        assert [c["is_representative"] for c in contexts] == [True, False]
        assert contexts[0]["recovery_run_id"] == "retry"
        for ctx in contexts:
            assert ctx["target_structure_id"] == "s"
            path = conn.execute("SELECT path FROM molecule_structures WHERE id=?", (ctx["representation_id"],)).fetchone()
            assert Path(path[0]).read_bytes() == (aggregate / ctx["row"]["pose_path"]).read_bytes()
        conn.execute("DELETE FROM molecule_observations WHERE id=(SELECT id FROM molecule_observations "
                     "WHERE namespace='rosetta_ligand' LIMIT 1)")
    with pytest.raises(ValueError, match="Partial"):
        recover(*args, **apply)


@pytest.mark.parametrize("conflict", ["retry", "score", "missing", "replica", "smiles", "owner"])
def test_conflicting_inputs_abort(database, aggregate, conflict):
    reps = aggregate / "artifacts/replicates"
    if conflict == "retry":
        next((reps / "retry/results").glob("*.pdb")).write_text("HEADER\nATOM  other\nHETATM ligand")
    elif conflict == "score":
        path = reps / "retry/openvs_scores.csv"
        path.write_text(path.read_text().replace("-2", "-9"))
    elif conflict == "missing":
        path = reps / "main/openvs_scores.csv"
        path.write_text("\n".join(path.read_text().splitlines()[:-1]))
    else:
        with database.connection() as conn:
            if conflict == "replica":
                conn.execute("UPDATE molecule_groups SET origin=?", (json.dumps({"_replica_node": "peer"}),))
            elif conflict == "smiles":
                conn.execute("UPDATE molecule_members SET components=replace(components,'CCO','CCC')")
            else:
                conn.execute("UPDATE molecule_groups SET owner_id='different'")
    with pytest.raises(ValueError):
        recover(database.root, aggregate, "reference", ADMIN["id"])
    with database.connection() as conn:
        assert conn.execute("SELECT COUNT(*) FROM molecule_observations").fetchone()[0] == 1


def test_database_failure_does_not_publish_partial_results(database, aggregate, tmp_path):
    args = (database.root, aggregate, "reference", ADMIN["id"])
    plan = recover(*args)
    with database.connection() as conn, sqlite3.connect(tmp_path / "before") as backup:
        conn.backup(backup)
        conn.execute("""CREATE TRIGGER reject_second_score BEFORE INSERT ON molecule_observations
            WHEN json_extract(NEW.context, '$.replicate')='2'
            BEGIN SELECT RAISE(ABORT, 'interrupted import'); END""")
        revision = conn.execute("SELECT local_revision FROM molecular_database_sync_state").fetchone()[0]
    with pytest.raises(sqlite3.IntegrityError, match="interrupted import"):
        recover(*args, apply_digest=plan["digest"], backup=tmp_path / "before")
    with database.connection() as conn:
        assert conn.execute("SELECT COUNT(*) FROM molecule_observations").fetchone()[0] == 1
        assert conn.execute("SELECT COUNT(*) FROM molecule_structures").fetchone()[0] == 1
        assert conn.execute("SELECT local_revision FROM molecular_database_sync_state").fetchone()[0] == revision
