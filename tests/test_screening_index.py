"""Regression checks for the redocking hand-off to Data Browser."""
import csv
import hashlib
import json
from pathlib import Path
import sqlite3

import pytest

from mn_molecular_design_studio import job_catalog, screening_index as index
from mn_molecular_design_studio import molecular_database_ingest as ingest
from mn_molecular_design_studio import scientific_lineage_ingest
from mn_molecular_design_studio.ligand_compounds import write_compound_set
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from mn_molecular_design_studio.workspace import STUDIO_SOURCE_ID

USER = {"id": "owner", "role": "user", "_cluster_project_ids": ["one"]}
ADMIN = {"id": "admin", "role": "admin"}
NODE = "00000000-0000-0000-0000-000000000001"
POSE = b"ATOM 1"
DIGEST = hashlib.sha256(POSE).hexdigest()


def _write(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload))


@pytest.fixture
def database(tmp_path, monkeypatch):
    for name in ("APP_HOME", "HOME"):
        monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_" + name, str(tmp_path))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", str(tmp_path / "runs"))
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    (tmp_path / "cluster").mkdir()
    (tmp_path / "cluster/node-id").write_text(NODE)
    database = MolecularDatabase()
    with database.connection():
        pass
    with sqlite3.connect(job_catalog.catalog_path()) as db:
        db.execute("""CREATE TABLE jobs (storage_root_id, task_group, run_id, run_relative_path,
                      owner_id, project_id, job_type, status, success, hidden, capacity_parent)""")
    return database


def _job(run, group="campaign", project="one"):
    with sqlite3.connect(job_catalog.catalog_path()) as db:
        db.execute("INSERT INTO jobs VALUES (?,?,?,?,?,?,?,?,1,0,0)",
                   (job_catalog._root_id(index.runs_root()), group, run, group + "/" + run, "owner",
                    project, "visual_pipeline", "completed"))
    return index.runs_root() / group / run


def _campaign(run="r2", *, project="one", kind="tile_pose_redocking", target="Target A"):
    path = _job(run, project=project)
    _write(path / "metadata.json", dict(run_id=run, status="completed", job_type="visual_pipeline",
                                       task_group="campaign", studio_owner_id="owner", studio_project_id=project))
    _write(path / "molecular_design_studio.json", dict(application=STUDIO_SOURCE_ID,
           studio_owner_id="owner", project_id=project, database_collection_policy="none"))
    nodes = [{"id": "input", "data": {"kind": "target", "label": target}},
             {"id": "dock", "data": {"kind": kind}},
             {"id": "out", "data": {"kind": "results", "params": {"publish_screening": True}}}]
    _write(path / "graph_snapshot.json", dict(nodes=nodes))
    _write(path / "graph_execution.json", {"nodes": {"out": {"candidate_count": 4}}})
    artifacts = path / "artifacts"
    folder = artifacts / "normalized_candidates"
    folder.mkdir(parents=True)
    compounds = [{"compound_id": name, "smiles": smiles} for name, smiles in [("A", "CO"), ("B", "CC")]]
    write_compound_set(artifacts / "pipeline_inputs/compounds/set.json", name="Final two", compounds=compounds,
                       owner_id="owner", project_id=project, created_at="now")
    candidates, rows = [], []
    for engine in ("method1", "method2"):
        for compound in compounds:
            code = compound["compound_id"]
            key = "out:" + engine + ":" + code
            locator = dict(artifact=f"cluster://{NODE}/ligand-docking/child/artifacts/{code}.pdb",
                           job_reference="ligand-docking/child", workstation_id=NODE, sha256=DIGEST)
            metrics = {"pose_engine": engine, "analysis_status": "measured" if code == "A" else "",
                       "primary_side_chain_hydrogen_bond": code == "A"}
            rows.append({"candidate_id": key, "compound_id": code, **metrics,
                         **{"docking_" + k: v for k, v in locator.items()}})
            smiles = compound["smiles"]
            raw = dict(compound_id=code, ligand_smiles=[smiles] if engine == "method1" else smiles,
                       pipeline_source_node="dock", docking_pose_locator=locator)
            candidates.append(json.dumps(dict(candidate_id=key, source_tool="pose_redocking",
                                              metrics=metrics, raw_metadata=raw)))
    (folder / "candidates.jsonl").write_text("\n".join(candidates))
    with (artifacts / "paired_pose_assessment.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(reversed(rows))
    return path


def test_completion_is_idempotent_and_does_not_admit_results(database, monkeypatch):
    path = _campaign()
    monkeypatch.setattr(ingest, "_record_completed_run", lambda p: None)
    calls = []
    monkeypatch.setattr(scientific_lineage_ingest, "capture_completed_run", calls.append)
    ingest.record_completed_run(path)
    ready, pending, _ = index.campaigns(database.root, USER, {})
    assert not pending
    (item, info), = ready
    assert (info["compounds"], info["expected"], info["measured"], info["poses"]) == (2, 4, 2, 4)
    assert info["engines"] == {"method1": 2, "method2": 2}
    assert info["requested"] == 2
    original = item.index.stat().st_ino
    ingest.record_completed_run(path)
    assert calls == [path, path]
    assert item.index.stat().st_ino == original
    with database.connection() as db:
        assert db.execute("SELECT COUNT(*) FROM molecules").fetchone()[0] == 0
    assert index.compounds(item, "a") == (1, [("A", "CO")])
    assert index.compounds(item, offset=1, limit=1) == (2, [("B", "CC")])
    assert {r["status"] for r in index.comparison(ready, ("B", "CC"))} == {"unknown"}


def test_only_final_compounds_are_browsable_and_evidence_is_separate(database):
    earlier = _campaign("r1", kind="tile_hybrid_pose_assessment")
    assert index.register_campaign(earlier)
    assert not index.register_campaign(_campaign("r0", kind="docked_pose_rank"))
    assert index.register_campaign(_campaign())
    assert index.register_campaign(_campaign("r3", target="Target B"))
    ready, pending, evidence = index.campaigns(database.root, USER, {})
    assert not pending and len(ready) == 2 and len(evidence) == 1
    assert len({info["cohort"] for _, info in ready}) == 1
    rows = index.comparison(ready, ("A", "CO"))
    assert len(rows) == 4 and len({(r["target"], r["engine"]) for r in rows}) == 4
    assert not index.comparison(ready, ("A", "CC"))
    facts = index.earlier_interactions(ready[0][0], evidence, ("A", "CO"))
    assert len(facts) == 2 and all(r["details"]["primary_side_chain_hydrogen_bond"] == "True" for r in facts)
    assert not index.earlier_interactions(ready[0][0], evidence, ("A", "CC"))


@pytest.mark.parametrize("damage", ["duplicate", "count", "identity", "pose", "missing", "score"])
def test_failed_capture_is_visible_atomic_and_recoverable(database, monkeypatch, damage):
    path = _campaign()
    assert index.register_campaign(path)
    item = index.source(path, database.root)
    old = item.index.stat().st_ino
    file = item.files[0]
    content = file.read_text()
    if damage == "missing":
        file.unlink()
    elif damage == "duplicate":
        file.write_text(content + content.splitlines()[1])
    elif damage == "count":
        _write(item.files[2], {"nodes": {"out": {"candidate_count": 5}}})
    elif damage == "score":
        file.write_text(content.replace("measured", "failed", 1))
    elif damage == "identity":
        file.write_text(content.replace(",B,", ",A,", 1))
    else:
        file.write_text(content.replace(DIGEST, "bad", 1))
    monkeypatch.setattr(ingest, "_record_completed_run", lambda p: None)
    calls = []
    monkeypatch.setattr(scientific_lineage_ingest, "capture_completed_run", calls.append)
    ingest.record_completed_run(path)
    assert calls == [path] and item.index.stat().st_ino == old
    assert index.campaigns(database.root, USER, {})[:2] == ([], ["r2"])
    with pytest.raises(ValueError):
        index.compounds(item)
    file.write_text(content)
    _write(item.files[2], {"nodes": {"out": {"candidate_count": 4}}})
    monkeypatch.setattr(ingest, "migrate_legacy_groups", lambda *args: None)
    monkeypatch.setattr(ingest, "ingest_run", lambda *args, **kwargs: None)
    monkeypatch.setattr(job_catalog, "search_jobs", lambda **kwargs: {
        "items": [{"run_dir": str(path), "run_id": "r2"}], "next_cursor": None})
    assert not ingest.sync_workspace(USER, database=database, force=True)
    assert len(index.campaigns(database.root, USER, {})[0]) == 1
    assert item.index.stat().st_ino != old


def test_ownership_revocation_and_personal_scope(database):
    path = _campaign()
    index.register_campaign(path)
    index.register_campaign(_campaign("mine", project=""))

    def visible(user, **filters):
        return {r.run for r, _ in index.campaigns(database.root, user, filters)[0]}

    assert visible(ADMIN) == {"r2", "mine"}
    assert visible(USER, scope="mine") == {"mine"}
    assert visible(USER, project_id="one") == {"r2"}
    assert visible(dict(USER, _cluster_project_ids=[])) == {"mine"}
    assert visible(dict(USER, id="student")) == {"r2"}
    with sqlite3.connect(job_catalog.catalog_path()) as db:
        db.execute("UPDATE jobs SET hidden=1 WHERE run_id='mine'")
        db.execute("UPDATE jobs SET project_id='other' WHERE run_id='r2'")
    assert not visible(ADMIN)
    assert not visible(USER)


def test_pose_hash_access_and_remote_identity(database):
    index.register_campaign(_campaign())
    ready = index.campaigns(database.root, USER, {})[0]
    locator = index.comparison(ready, ("A", "CO"))[0]["pose"]
    file = _job("child", "ligand-docking") / "artifacts/A.pdb"
    file.parent.mkdir(parents=True)
    file.write_bytes(POSE)
    assert index.pose_bytes(USER, locator) == POSE
    with pytest.raises(PermissionError):
        index.pose_bytes(dict(USER, _cluster_project_ids=[]), locator)
    file.write_bytes(b"changed")
    with pytest.raises(ValueError):
        index.pose_bytes(USER, locator)
    with pytest.raises(ValueError):
        index.pose_bytes(USER, dict(locator, artifact=locator["artifact"].replace("A.pdb", "../A.pdb")))
    (Path(index.app_home()) / "cluster/node-id").write_text("another-node")
    assert index.pose_bytes(USER, locator, lambda job, path: POSE if path == "artifacts/A.pdb" else None) == POSE
    with pytest.raises(ValueError):
        index.pose_bytes(USER, locator, lambda *args: b"unrelated")


def test_reconciliation_checks_integrity_without_writing_by_default(database, monkeypatch):
    import sys

    path = _campaign()
    item = index.source(path, database.root)
    monkeypatch.setattr(sys, "argv", ["screening_index"])
    assert index.main() == 1
    assert not item.index.exists()
    monkeypatch.setattr(sys, "argv", ["screening_index", "--apply"])
    assert index.main() == 0
    with sqlite3.connect(item.index) as db:
        db.execute("DELETE FROM candidates WHERE compound='A'")
    assert index.campaigns(database.root, ADMIN, {})[1] == ["r2"]
    assert index.main() == 0
    assert index.summary(item)["compounds"] == 2


def test_connections_follow_only_the_selected_registered_compound(database, monkeypatch):
    from streamlit.testing.v1 import AppTest

    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    index.register_campaign(_campaign())
    app = AppTest.from_string(
        "from mn_molecular_design_studio.data_browser_ui import render_data_browser\n"
        f"render_data_browser({USER!r}, [dict(id='one',name='Study')],start_page='Home')",
        default_timeout=20).run()
    app.text_input(key="home-search").set_value("Study CC").run()
    app.button(key="home-redocking-r2").click().run()
    assert app.text_input(key="screen-query").value == "CC"
    focus = next(w for w in app.selectbox if w.label == "Focus run").value
    app.button(key="scope-links-pose").click().run()
    assert not app.exception
    assert any("Same compound ID and SMILES" in c.value for c in app.caption)
    alternatives = [b for b in app.button if (b.key or "").startswith("link-follow-screen:")]
    assert len(alternatives) == 1
    key = alternatives[0].key.removeprefix("link-follow-")
    app.button(key="link-open-" + key).click().run()
    assert not app.exception
    assert next(w for w in app.selectbox if w.label == "Focus run").value != focus
    assert any(m.value.startswith("**B**") for m in app.markdown)
    app.button(key="data-browser-back").click().run()
    with sqlite3.connect(job_catalog.catalog_path()) as db:
        db.execute("UPDATE jobs SET hidden=1")
    app.run()
    assert not app.exception
    assert not any((b.key or "").startswith("link-open-screen:") for b in app.button)


def test_shortlist_compares_registered_poses_and_rechecks_hidden_runs(database, monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import browser_shortlist as lists, small_molecule_scope as scope

    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    index.register_campaign(_campaign())
    ready, _, _ = index.campaigns(database.root, USER, {})
    picks = [lists.pose(row) for row in scope.screen_rows(ready) if row["identity"][0] == "A"]
    assert len(picks) == 2
    assert not lists.resolve_poses(picks, {"dup": ready * 2}, database, USER, {}, measurements=True)
    app = AppTest.from_string(
        "from mn_molecular_design_studio.data_browser_ui import render_data_browser\n"
        f"render_data_browser({USER!r}, [dict(id='one',name='Study')],start_page='Home')",
        default_timeout=20).run()
    app.session_state["browser-shortlist"] = picks
    app.button(key="browser-shortlist-open").click().run()
    for i in range(2):
        app.checkbox(key=f"browser-shortlist-check-{i}").check().run()
    app.button(key="browser-shortlist-compare").click().run()
    assert not app.exception
    assert app.dataframe[-1].value.shape == (6, 3)
    with sqlite3.connect(job_catalog.catalog_path()) as db:
        db.execute("UPDATE jobs SET hidden=1")
    app.run()
    assert not app.exception
    assert not any(b.key == "browser-shortlist-compare" for b in app.button)
    assert not app.session_state["browser-shortlist-checked"]
    assert any("unavailable" in c.value for c in app.caption)


def test_shortlist_reopens_exact_registered_candidate_and_hides_with_run(database, monkeypatch):
    from streamlit.testing.v1 import AppTest

    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    index.register_campaign(_campaign())
    app = AppTest.from_string(
        "from mn_molecular_design_studio.data_browser_ui import render_data_browser\n"
        f"render_data_browser({USER!r}, [dict(id='one',name='Study')],start_page='Home')",
        default_timeout=20).run()
    app.text_input(key="home-search").set_value("Study CC").run()
    app.button(key="home-redocking-r2").click().run()
    app.button(key="scope-shortlist").click().run()
    app.button(key="browser-shortlist-open").click().run()
    app.button(key="shortlist-view-0").click().run()
    assert app.button(key="scope-shortlist").label == "Shortlisted"
    assert any(m.value.startswith("**B**") for m in app.markdown)
    with sqlite3.connect(job_catalog.catalog_path()) as db:
        db.execute("UPDATE jobs SET hidden=1")
    app.button(key="data-browser-back").click().run()
    assert not app.exception
    assert not any((b.key or "").startswith("shortlist-view-") for b in app.button)
    assert any("unavailable" in c.value for c in app.caption)


def test_browser_search_and_access_change(database, monkeypatch):
    from streamlit.testing.v1 import AppTest

    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    index.register_campaign(_campaign())
    app = AppTest.from_string(
        "import streamlit as st\n"
        "from mn_molecular_design_studio.data_browser_ui import render_data_browser\n"
        f"render_data_browser({USER!r}, [dict(id='one',name='Study')],start_page='Home')",
        default_timeout=20).run()
    assert not app.exception
    app.text_input(key="home-search").set_value("CO").run()
    app.button(key="home-redocking-r2").click().run()
    assert not app.exception
    assert app.text_input(key="screen-query").value == "CO"
    assert app.selectbox(key="screen-set").value == "r2"
    tables = [table.value for table in app.dataframe]
    assert next(t for t in tables if "Compound" in t)["Compound"].tolist() == ["A"]
    assert next(t for t in tables if "Engine" in t)["Engine"].tolist() == ["method1", "method2"]
    with sqlite3.connect(job_catalog.catalog_path()) as db:
        db.execute("UPDATE jobs SET hidden=1")
    app.run()
    assert not app.exception and not app.dataframe
    assert any("No indexed redocking sets" in message.value for message in app.info)


def test_pending_registration_can_be_retried_from_home_by_admin(database, monkeypatch):
    from streamlit.testing.v1 import AppTest

    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    path = _campaign()
    app = AppTest.from_string(
        "from mn_molecular_design_studio.data_browser_ui import render_data_browser\n"
        f"render_data_browser({ADMIN!r}, [], start_page='Home')", default_timeout=20)
    monkeypatch.setenv("MDS_READ_ONLY_PREVIEW", "1")
    app.run()
    assert not app.exception and "screen-retry" not in {b.key for b in app.button}
    assert not index.source(path, database.root).index.exists()
    monkeypatch.delenv("MDS_READ_ONLY_PREVIEW")
    app.run()
    app.button(key="screen-retry").click().run()
    assert not app.exception
    assert index.summary(index.source(path, database.root))["compounds"] == 2
    assert app.button(key="home-redocking-r2")


def test_saved_contact_analysis_requires_exact_pose_for_provenance(database):
    contacts = _campaign("r0", kind="docked_pose_rank")
    paired = _campaign("r1", kind="tile_hybrid_pose_assessment")
    graph = json.loads((contacts / "graph_snapshot.json").read_text())
    graph["nodes"].append({"id": "check", "data": {"kind": "docked_pose_assess",
                           "params": {"target_contacts": [{"residue": "A:2:SER", "region": "side_chain"}]}}})
    _write(contacts / "graph_snapshot.json", graph)
    for path in (contacts, paired):
        table = path / "artifacts/paired_pose_assessment.csv"
        with table.open() as stream:
            rows = list(csv.DictReader(stream))
        normalized = path / "artifacts/normalized_candidates/candidates.jsonl"
        entries = [json.loads(line) for line in normalized.read_text().splitlines()]
        for entry in entries:
            key = entry["candidate_id"]
            row = next(r for r in rows if r["candidate_id"] == key)
            if path == contacts:
                row["candidate_id"] = entry["raw_metadata"]["pipeline_original_candidate_id"] = key[4:]
                entry["raw_metadata"]["shortlist_docking_score"] = -1.5
            else:
                metrics = {"primary_assessment_run": "campaign/r0",
                           "primary_pose_id": key[4:] if "method1" in key else "another-pose"}
                row.update(metrics)
                entry["metrics"].update(metrics)
        normalized.write_text("\n".join(map(json.dumps, entries)))
        if path == contacts:
            table = table.rename(table.with_name("docked_pose_shortlist.csv"))
        with table.open("w") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
        assert index.register_campaign(path)
    assert index.register_campaign(_campaign())
    ready, pending, evidence = index.campaigns(database.root, USER, {})
    assert len(ready) == 1 and len(evidence) == 2 and not pending
    facts = index.earlier_interactions(ready[0][0], evidence, ("A", "CO"))
    assert [link for row in facts for link in row["links"]] == [("campaign/r0", "method1:A")]
    assert all(r["contacts"][0]["residue"] == "A:2:SER" and r["details"]["shortlist_docking_score"] == -1.5
               for r in facts if r["run"] == "r0")
    with sqlite3.connect(job_catalog.catalog_path()) as db:
        db.execute("UPDATE jobs SET hidden=1 WHERE run_id='r0'")
    ready, _, evidence = index.campaigns(database.root, USER, {})
    facts = index.earlier_interactions(ready[0][0], evidence, ("A", "CO"))
    assert all(row["run"] == "r1" and not row["links"] for row in facts)


def test_pipeline_opt_out_is_respected_until_explicit_registration(database, monkeypatch):
    from mn_molecular_design_studio import screening_registration as registration

    def manual(path):
        graph = json.loads((path / "graph_snapshot.json").read_text())
        graph["nodes"][-1]["data"]["params"]["publish_screening"] = False
        _write(path / "graph_snapshot.json", graph)
        assert not index.register_campaign(path, automatic=True)
        return index.source(path, database.root)

    first = manual(_campaign("r1", kind="tile_hybrid_pose_assessment"))
    current = manual(_campaign("r2"))
    other = manual(_campaign("r3", target="Target B"))
    wrong = manual(_campaign("r4", project="two"))
    assert index.campaigns(database.root, ADMIN, {}) == ([], [], [])
    assert registration.choices(USER, current) == ([other], [first])
    with pytest.raises(PermissionError):
        registration.register(dict(USER, id="student"), current, [first])
    with pytest.raises(PermissionError):
        registration.register(ADMIN, current, [wrong])
    monkeypatch.setenv("MDS_READ_ONLY_PREVIEW", "1")
    with pytest.raises(PermissionError):
        registration.register(ADMIN, current, [other])
    monkeypatch.delenv("MDS_READ_ONLY_PREVIEW")
    registration.register(USER, current, [other, first])
    ready, pending, evidence = index.campaigns(database.root, USER, {})
    assert not pending and len(ready) == 2 and len(evidence) == 1
    assert not wrong.index.exists()


def test_training_jobs_cannot_be_automatically_reindexed(database, monkeypatch):
    import mn_molecular_design_studio.collection_policy as policy
    path = _job("training", "ligand-docking")
    _write(path / "metadata.json", dict(active_learning_parent_run="/data/campaign/parent",
                                       active_learning_round=1, status="completed"))
    _write(path / "molecular_design_studio.json", dict(application=STUDIO_SOURCE_ID))
    monkeypatch.setattr(policy, "automatic_collection_allowed", lambda path: True)
    monkeypatch.setattr(ingest, "_run_mode", lambda *args: pytest.fail("training entered ingestion"))
    assert ingest.ingest_run(path, database=database, force=True) == 0


def test_linked_selection_limits_stored_scope_on_registration_refresh_and_replication(database, monkeypatch):
    from mn_molecular_design_studio import screening_sync, screening_registration
    from mn_molecular_design_studio.cluster import config
    earlier = _campaign("r1", kind="tile_hybrid_pose_assessment")
    # Same ID, different SMILES in the earlier run must stay out of both databases.
    normalized = earlier / "artifacts/normalized_candidates/candidates.jsonl"
    normalized.write_text(normalized.read_text().replace('"CC"', '"CCC"'))
    (earlier / "artifacts/pipeline_inputs/compounds/set.json").unlink()
    analysis = index.source(earlier, database.root)
    final = index.source(_campaign(), database.root)
    from mn_molecular_design_studio import import_size
    preview = import_size.campaigns([analysis, final])
    assert preview.rows == 6 and preview.metadata > 0 and preview.unmeasured == 2
    assert not final.index.exists() and not analysis.index.exists()
    screening_registration.register(USER, final, [analysis])
    assert index.summary(analysis)["source_rows"] == 4
    assert index.summary(analysis)["expected"] == 2
    assert index.compounds(analysis) == (1, [("A", "CO")])
    normalized.touch()
    assert index.register_campaign(earlier, automatic=True)
    refreshed = index.source(earlier, database.root)
    assert index.compounds(refreshed) == (1, [("A", "CO")])
    monkeypatch.setattr(config, "load", lambda: dict(mode="peer", peers=[{"id": "test"}]))
    rows = screening_sync.read_page("test", refreshed.run, refreshed.signature, 0)["rows"]
    assert [row[1] for row in rows] == ["A", "A"]
    assert normalized.read_text().count('"CCC"') == 2


def test_manual_cli_matches_earlier_analysis_to_final_results_only(database, monkeypatch):
    import sys
    earlier = _campaign("r1", kind="tile_hybrid_pose_assessment")
    (earlier / "artifacts/pipeline_inputs/compounds/set.json").unlink()
    normalized = earlier / "artifacts/normalized_candidates/candidates.jsonl"
    normalized.write_text(normalized.read_text().replace('"CC"', '"CCC"'))
    _campaign()
    monkeypatch.setattr(sys, "argv", ["screening_index", "--run", "r1", "--run", "r2", "--apply"])
    assert index.main() == 0
    assert index.compounds(index.source(earlier, database.root)) == (1, [("A", "CO")])


def test_analysis_columns_are_preserved_if_only_in_normalized_output():
    fields = {"posebusters_passed_all": "False", "pharmit_features_required": "5.0"}
    index._validate_metrics(fields, {"posebusters_passed_all": False, "pharmit_features_required": 5,
                                     "pharmit_fraction_matched": 0.0, "rosetta_fastrelax_total_reu": -2})
    assert fields["posebusters_passed_all"] == "False"
    assert fields["pharmit_fraction_matched"] == "0.0"
    assert fields["rosetta_fastrelax_total_reu"] == "-2"
    with pytest.raises(ValueError):
        index._validate_metrics(fields, {"pharmit_features_required": 4})
