import hashlib
import json
import shutil
import sqlite3

import pytest

from mn_molecular_design_studio import campaign_evidence
from scripts import recover_legacy_campaigns as recovery
from test_molecular_database import ADMIN, database
from test_recover_legacy_rosetta import aggregate, write_json, write_table


def patch(path, **values):
    path.write_text(json.dumps({**json.loads(path.read_text()), **values}))


@pytest.fixture
def campaign(database, aggregate, tmp_path):
    base = tmp_path / "runs"
    root = database.root
    identity = dict(studio_owner_id=ADMIN["id"], project_id="project")
    (root.parent / "cluster").mkdir(exist_ok=True)
    (root.parent / "cluster/node-id").write_text("lab")
    write_json(root.parent / "cluster/storage-location.json", root=str(base), node_id="lab")
    run = base / "docking" / aggregate.name
    run.parent.mkdir(parents=True)
    aggregate.rename(run)
    folder = run / "artifacts/replicates"
    attempt = json.loads((folder / "manifest.json").read_text())["attempts"][0]
    retry = folder / "retry"
    patch(retry / "metadata.json", status="cancelled")
    second = folder / "second"
    shutil.copytree(folder / "main", second)
    patch(second / "metadata.json", run_id="second")
    for p in (folder / "main", second):
        f = p / "openvs_scores.csv"
        f.write_text(f.read_text().replace("recovery:retry/", ""))
    patch(folder / "manifest.json", attempts=[attempt, dict(attempt, run_id="retry", status="cancelled"),
                                             dict(attempt, run_id="second", attempt_index=3)])
    patch(run / "mn_ligand_aggregate.json", source_run_ids=["main", "retry", "second"],
          campaign_name="lab", pdb_id="TEST")
    with database.connection() as conn:
        conn.execute("UPDATE molecule_observations SET context=json_set(context,'$.status','completed')")
    report = base / "interaction-analysis/mnligand-map"
    r = report / "artifacts/replicates/plip"
    (r / "input/complexes").mkdir(parents=True)
    write_json(report / "molecular_design_studio.json", **identity, migration_source="MN-Ligand")
    write_json(report / "metadata.json", **identity, run_id=report.name, status="completed")
    write_json(report / "result.json", success=True)
    write_json(report / "mn_ligand_aggregate.json", tool="PLIP", source_run_ids=["plip"])
    write_json(report / "artifacts/replicates/manifest.json", aggregate_run_id=report.name,
               attempts=[dict(attempt, run_id="plip")])
    write_json(r / "metadata.json", **identity, run_id="plip", status="completed", parent_run_id="main",
               source_task_group="docking")
    write_json(r / "input.json", source_job=dict(run_id="main", task_group="docking", tool="openvs"))
    source = "results/A.replicate_001.pose_01.complex.pdb"
    pose = "input/complexes/a.pdb"
    shutil.copyfile(folder / "main" / source, r / pose)
    common = dict(pose_id="a", compound_id="A", source_engine="RosettaLigand", replicate="1", prediction="pose 1")
    write_table(r / "input/interaction_inputs.csv", [dict(common, source_artifact_path=source,
                                                         mol_pred="", complex_file=pose)])
    write_table(r / "interaction_summary.csv", [dict(common, interaction_count=1, success="True")])
    write_table(r / "interactions.csv", [dict(common, interaction_type="contact", protein_chain="A",
                                              protein_residue_number="32", protein_residue_name="SER")])
    with sqlite3.connect(root / "job_catalog.sqlite3") as conn:
        conn.execute("CREATE TABLE storage_roots(id,path)")
        conn.execute("INSERT INTO storage_roots VALUES(1,?)", (str(base),))
        conn.execute("CREATE TABLE jobs(run_relative_path,run_id,tool,task_group,storage_root_id,owner_id,project_id,status)")
        for p, tool in [(run, "RosettaLigand"), (report, "PLIP")]:
            conn.execute("INSERT INTO jobs VALUES(?,?,?,?,1,?,'project','completed')",
                         (p.relative_to(base).as_posix(), p.name, tool, p.parent.name, ADMIN["id"]))
    return root, base, "project", ADMIN["id"]


def apply(database, args, backup):
    summary = recovery.recover(*args)
    assert (summary["add"], summary["PLIP"], summary["exact"]) == (4, 1, 1)
    with database.connection() as conn, sqlite3.connect(backup) as copy:
        conn.backup(copy)
    return recovery.recover(*args, apply_digest=summary["digest"], backup=backup)


def test_separate_attempts_retained_once(database, campaign, tmp_path, monkeypatch):
    assert apply(database, campaign, tmp_path / "snapshot")["applied"]
    rerun = recovery.recover(*campaign)
    assert rerun["add"] == rerun["update"] == 0
    with database.connection() as conn:
        choices = conn.execute("""SELECT id,context FROM molecule_observations
            WHERE json_extract(context,'$.campaign_evidence.count') IS NOT NULL""").fetchall()
        assert len(choices) == 1
        oid, raw = choices[0]
        ctx = json.loads(raw)
        assert ctx["legacy_run_id"] == "main" and ctx["row"]["replicate"] == "1"
    monkeypatch.setattr(database, "_visible_ids", lambda user, **kw: ["g"] if user == ADMIN else [])
    path, reports = campaign_evidence.load(database, ADMIN, oid)
    assert reports[0]["contacts"][0]["protein_residue_number"] == "32"
    import zipfile
    with zipfile.ZipFile(path) as archive:
        assert reports[0]["coordinate_storage"] == "representation"
        assert reports[0]["coordinate"] not in archive.namelist()
    assert str(database.root) not in json.dumps(reports)
    assert hashlib.sha256(campaign_evidence.coordinate(path, reports[0])).hexdigest() == ctx["structure_digest"]
    with pytest.raises(PermissionError):
        campaign_evidence.load(database, {"id": "other"}, oid)
    with database.connection() as conn:
        ctx.update(_replica_observation=oid, _replica_node="lab")
        conn.execute("UPDATE molecule_observations SET id='remote',context=? WHERE id=?", (json.dumps(ctx), oid))
    assert campaign_evidence.load(database, ADMIN, "remote")[1] == reports
    with database.connection() as conn:
        conn.execute("UPDATE molecule_groups SET project_id='other'")
    with pytest.raises(PermissionError):
        campaign_evidence.load(database, ADMIN, "remote")


@pytest.mark.parametrize("conflict", ["foreign", "coordinates", "chain", "form", "contacts", "path", "partial"])
def test_bad_provenance_never_publishes(database, campaign, conflict):
    base = campaign[1]
    report = base / "interaction-analysis/mnligand-map/artifacts/replicates/plip"
    if conflict == "foreign":
        patch(report / "metadata.json", project_id="elsewhere")
    if conflict == "coordinates":
        (report / "input/complexes/a.pdb").write_bytes(b"other")
    if conflict == "chain":
        patch(report / "input.json", source_job={"run_id": "unrelated", "task_group": "docking"})
    if conflict == "path":
        path = report / "input/complexes/a.pdb"
        path.unlink()
        path.symlink_to(report / "input.json")
    if conflict == "form":
        with database.connection() as conn:
            conn.execute("UPDATE molecule_members SET components=replace(components,'CCO','CCC')")
    if conflict == "contacts":
        path = report / "interactions.csv"
        path.write_text(path.read_text().replace("a,A,", "a,Z,"))
    if conflict == "partial":
        with database.connection() as conn:
            conn.execute("UPDATE molecule_observations SET run_id='mnligand-test'")
    with pytest.raises(ValueError):
        recovery.recover(*campaign)
    with database.connection() as conn:
        assert conn.execute("SELECT COUNT(*) FROM molecule_observations").fetchone()[0] == 1


def test_atomic_rollback(database, campaign, tmp_path):
    with database.connection() as conn:
        conn.execute("""CREATE TRIGGER stop_import BEFORE INSERT ON molecule_observations
            WHEN json_extract(NEW.context,'$.legacy_run_id')='second'
            BEGIN SELECT RAISE(ABORT,'stop'); END""")
    with pytest.raises(sqlite3.IntegrityError):
        apply(database, campaign, tmp_path / "snapshot")
    with database.connection() as conn:
        assert conn.execute("SELECT COUNT(*) FROM molecule_structures").fetchone()[0] == 1

def test_peer_requires_matching_registration_and_verified_bytes(database, campaign, tmp_path, monkeypatch):
    from mn_molecular_design_studio import analysis_files as files, analysis_sync as sync
    import time
    apply(database, campaign, tmp_path / "snapshot")
    with database.connection() as conn:
        oid, raw = conn.execute("""SELECT id,context FROM molecule_observations
            WHERE json_extract(context,'$.campaign_evidence.count') IS NOT NULL""").fetchone()
        ctx = json.loads(raw)
        ctx.update(_replica_observation=oid, _replica_node="lab")
        conn.execute("UPDATE molecule_observations SET id='remote',context=? WHERE id=?", (json.dumps(ctx), oid))
    bundle = ctx["campaign_evidence"]["bundle"]
    assert bundle not in sync._registered(database.root, "third", [])
    assert bundle in sync._registered(database.root, "lab", [])
    path = files.location(database.root, "lab", bundle)
    info, content = files.receipt(path), path.read_bytes()
    path.unlink()
    path.with_suffix(".json").unlink()
    monkeypatch.setattr(database, "_visible_ids", lambda *a, **kw: ["g"])
    with pytest.raises(ValueError):
        campaign_evidence.load(database, ADMIN, "remote")
    assert sync.pull(database.root, "lab", info, lambda *_: content, time.monotonic() + 5)
    path, reports = campaign_evidence.load(database, ADMIN, "remote")
    assert reports[0]["method"] == "PLIP"
    assert campaign_evidence.coordinate(path, reports[0])
    with database.connection() as conn:
        conn.execute("UPDATE molecule_structures SET path='missing' WHERE id=?", (ctx["representation_id"],))
    with pytest.raises(ValueError, match="Unverified"):
        campaign_evidence.coordinate(path, campaign_evidence.load(database, ADMIN, "remote")[1][0])


def test_report_ui(database, campaign, tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest
    apply(database, campaign, tmp_path / "snapshot")
    with database.connection() as conn:
        oid, = conn.execute("""SELECT id FROM molecule_observations
            WHERE json_extract(context,'$.campaign_evidence.count') IS NOT NULL""").fetchone()
    monkeypatch.setattr(database, "_visible_ids", lambda *a, **kw: ["g"])
    path, reports = campaign_evidence.load(database, ADMIN, oid)
    from mn_molecular_design_studio import analysis_files as files
    data = b"REMARK different analyzed model\n"
    name = files.sha(data) + ".pdb"
    path = files.location(database.root, "lab", files.key("mixed"))
    files.write(path, [(name, data, files.sha(data))])
    reports.append(dict(reports[0], matched=False, method="PoseBusters", coordinate=name,
                        coordinate_storage="archive",
                        summary=dict(reports[0]["summary"], passed_all="False", passed_test_count="20",
                                     failed_test_count="1", failed_checks="Geometry")))
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.campaign_evidence_ui import _show
_show(st.session_state.path, st.session_state.reports, 'evidence')
""")
    app.session_state.path, app.session_state.reports = path, reports
    app.run(timeout=12)
    assert not app.exception
    assert app.dataframe[0].value.iloc[0]["Residue"] == "SER32"
    app.selectbox[0].select("PoseBusters").run()
    assert not app.exception
    assert "Same compound" in app.info[0].value
    assert "Failed" in app.markdown[0].value
