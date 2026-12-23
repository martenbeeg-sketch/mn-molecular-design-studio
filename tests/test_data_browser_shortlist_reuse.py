"""Private shortlist → exact Results dataset → native editable inputs."""
import hashlib
import json
from pathlib import Path

import pytest

from mn_molecular_design_studio import browser_shortlist as lists
from mn_molecular_design_studio import browser_shortlist_dataset as reuse
from mn_molecular_design_studio import dataset_handoff_ui as handoff, datasets, small_molecule_scope as scope
from mn_molecular_design_studio.browser_home_index import DEFAULT_FILTERS
from mn_molecular_design_studio.browser_selection import model_reference
from mn_molecular_design_studio.database_browser_cache import BrowserCache
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from test_database_browser import OTHER, USER
from test_data_browser_connections import _demo, _items
from test_md_browser import _add_md
from test_molecular_database_policy import _pdb_efg_acd_complex
from test_screening_index import database


def _resolve(db, picks, user=USER, reader=None):
    cache = BrowserCache(db.path)
    try:
        return reuse.resolve(db, user, picks, _items(db), {}, cache, DEFAULT_FILTERS, reader)
    finally:
        cache.close()


def _picks(db):
    _demo(db)
    items = _items(db)
    key, = [k for k, item in items.items() if item.evidence.kind == "Cofolding"]
    cache = BrowserCache(db.path)
    index = cache.get_index(db, USER, **DEFAULT_FILTERS)
    _, versions = lists.selection_entries([lists.result(key[7:])], items, cache, db, index)
    cache.close()
    models = [lists.result(key[7:], model_reference(v, v["structure_id"])) for v in versions.values()]
    poses = [lists.pose(row) for row in scope.library_rows(db, USER, {})]
    assert len(models) == len(poses) == 2
    return models, poses


def _members(db, group, user=USER):
    return datasets.DatasetView(db, group["id"], saved_results=True).list_molecules(user)["items"]


def test_private_mixed_dataset_reuses_exact_files_and_memberships(database):
    models, poses = _picks(database)
    selection = _resolve(database, [*models, poses[1]])
    group = reuse.create(database, USER, "Checked only", selection)
    assert not group["project_id"]
    assert datasets.registration(group)["source_kind"] == "results"
    assert len(datasets.registration(group)["result_sources"]) == 2
    assert not datasets.catalog(database, OTHER, source="results")
    record, = _members(database, group)
    assert set(record["member_origins"]) == {"Prediction", "Docking"}
    assert {s["context"]["source_structure_id"] for s in record["structures"]} == {
        models[0].ref[1], models[1].ref[1], poses[1].ref[2]}
    assert not record["observations"]
    _, options = handoff.inputs(database, USER, "", group["id"])
    assert len(options["structure"]) == 3 and len(options["small_molecule"]) == 1
    with pytest.raises(PermissionError):
        handoff.inputs(database, OTHER, "", group["id"])
    with pytest.raises(PermissionError):
        handoff.inputs(database, USER, "not-my-project", group["id"])
    graph = handoff.pipeline_inputs(database, USER, "", "Exact models", {"structure": options["structure"]})
    node, = graph["nodes"]
    assert node["data"]["kind"] == "structure_set_input"
    assert {Path(p).stem for p in node["data"]["params"]["structure_paths"]} == {
        digest for _, digest in selection.files.values()}
    assert not graph["edges"]


def test_summary_retains_all_models_and_single_target_uses_exact_version(database):
    models, _ = _picks(database)
    all_versions = _resolve(database, [lists.result(models[0].key[7:])])
    assert set(all_versions.files) == {m.ref[1] for m in models}
    chosen = _resolve(database, models[1:])
    group = reuse.create(database, USER, "One version", chosen)
    _, options = handoff.inputs(database, USER, "", group["id"])
    file, = options["structure"]
    node, = handoff.pipeline_inputs(database, USER, "", "Target", {"structure": [file]})["nodes"]
    assert node["data"]["kind"] == "target"
    params = node["data"]["params"]
    assert params["target_source_structure_id"] == file["structure_id"]
    assert Path(params["target_pdb"]).stem == models[1].ref[-1]
    assert params["target_chains"] and not params["hotspots"]


def test_open_library_shortlist_directly_verifies_its_version_without_creating_a_dataset(database, monkeypatch):
    from dataclasses import replace
    from mn_molecular_design_studio import browser_shortlist_reuse, database_ui

    models, _ = _picks(database)
    selection = _resolve(database, [models[0]])
    before = database.groups(USER)
    sid = models[0].ref[1]
    mid, digest = selection.files[sid]

    def open_inputs(scoped, user, projects, ids, **kwargs):
        assert ids == [mid] and kwargs["selected_files"][mid][0]["id"] == sid
        assert scoped.structure_file(user, sid).stem == digest
        return False

    monkeypatch.setattr(database_ui, "render_use_selection", open_inputs)
    assert browser_shortlist_reuse._direct(database, USER, [], selection) is None
    changed = replace(selection, files={sid: (mid, "0"*64)})
    with pytest.raises(ValueError, match="shortlisted version"):
        browser_shortlist_reuse._direct(database, USER, [], changed)
    assert database.groups(USER) == before


def test_recheck_exact_evaluation_digest_and_access_before_any_save(database):
    models, poses = _picks(database)
    wrong = models[0]._replace(ref=(*models[0].ref[:4], "changed", *models[0].ref[5:]))
    with pytest.raises(ValueError, match="changed"):
        _resolve(database, [wrong])
    with pytest.raises(ValueError):
        _resolve(database, poses, OTHER)
    selection = _resolve(database, [models[0], poses[0]])
    sid = models[0].ref[1]
    selection.files[sid] = (models[0].ref[2], "f"*64)
    with pytest.raises(ValueError, match="selected version"):
        reuse.create(database, USER, "Changed", selection)
    with pytest.raises(PermissionError):
        reuse.create(database, OTHER, "Unauthorized", selection, coordinates=False)
    assert not datasets.catalog(database, USER, source="results")
    record, = _members(database, reuse.create(database, USER, "Identity only", selection, coordinates=False))
    assert not record["structures"]
    with pytest.raises(PermissionError):
        reuse.create(MolecularDatabase(database.root.parent / "another"), USER, "Mounted", selection)


def test_registered_poses_keep_two_exact_versions_and_recheck_membership(database):
    from test_screening_index import _campaign, _job, POSE, USER as owner, index

    index.register_campaign(_campaign())
    ready, _, _ = index.campaigns(database.root, owner, {})
    picks = [lists.pose(r) for r in scope.screen_rows(ready) if r["identity"][0] == "A"]
    assert len(picks) == 2
    with pytest.raises(ValueError):
        reuse.resolve(database, OTHER, picks, {}, {}, None, {}, None)
    selection = reuse.resolve(database, owner, picks, {}, {}, None, {}, None)
    file = _job("child", "ligand-docking") / "artifacts/A.pdb"
    file.parent.mkdir(parents=True)
    file.write_bytes(b"changed")
    with pytest.raises(ValueError):
        reuse.create(database, owner, "Mismatch", selection)
    assert not datasets.catalog(database, owner, source="results")
    file.write_bytes(POSE)
    group = reuse.create(database, owner, "Registered", selection)
    member, = _members(database, group, owner)
    assert member["components"][0]["smiles"] == "CO"
    assert {f["context"]["source_screen_key"] for f in member["structures"]} == {p.key for p in picks}
    assert "cluster://" not in json.dumps(member["structures"])


def test_pose_batch_opens_one_archive_and_rejects_an_unavailable_candidate(database, monkeypatch):
    from test_screening_index import _campaign, _job, POSE, USER as owner, index
    from mn_molecular_design_studio import analysis_files

    folder = _campaign()
    files = _job("child", "ligand-docking") / "artifacts"
    files.mkdir(parents=True)
    for code in "AB":
        (files / f"{code}.pdb").write_bytes(POSE)
    index.register_campaign(folder)
    ready, _, _ = index.campaigns(database.root, owner, {})
    requests = [(r["run"], r["candidate"], r["pose"]) for r in index.comparison(ready, ("A", "CO"))]
    original = analysis_files.read_many
    reads = []

    def read_many(path, names):
        reads.append(path)
        return original(path, names)

    monkeypatch.setattr(analysis_files, "read_many", read_many)
    assert index.registered_poses(owner, requests * 500) == [POSE] * 1000
    assert len(reads) == 1
    with pytest.raises(PermissionError):
        index.registered_poses(owner, requests + [(requests[0][0], "missing", requests[0][2])])


def test_mounted_library_cannot_write_and_review_uses_only_checked_picks(database, monkeypatch):
    from test_data_browser_home import _app

    _, poses = _picks(database)
    lists.save(database, USER, "Two", poses)
    app = _app(database, monkeypatch)
    app.button(key="browser-shortlist-open").click().run()
    app.button(key="browser-shortlist-load").click().run()
    assert app.button(key="browser-shortlist-reuse").disabled
    monkeypatch.delenv("MDS_DATA_BROWSER_DATABASE_ROOT")
    monkeypatch.delenv("MDS_READ_ONLY_PREVIEW", raising=False)
    monkeypatch.delenv("MDS_API_BASE_URL", raising=False)
    app.checkbox(key="browser-shortlist-check-1").check().run()
    app.button(key="browser-shortlist-reuse").click().run()
    assert not app.exception
    assert app.checkbox(key="browser-shortlist-coordinates").label == "Include 1 model or pose file"
    # AppTest runs the whole script on a dialog event. Reopen the fragment
    # in the same pass that submits the form.
    app.text_input(key="browser-shortlist-dataset-name").set_value("Review")
    app.button(key="browser-shortlist-reuse").click()
    app.button(key="browser-shortlist-create").click().run()
    assert not app.exception
    group, = datasets.catalog(database, USER, source="results")
    record, = _members(database, group)
    structure, = record["structures"]
    assert structure["context"]["source_structure_id"] == poses[1].ref[2]
    assert lists.load(database, USER)[0]["Two"] == poses


def test_md_shortlist_prefers_the_production_copy_of_a_shared_pose(monkeypatch):
    digest = "a" * 64
    study = {"study_id": "one", "selected_complex_run_id": "input",
             "target_provenance": {"preparations": [{"source_artifact_sha256": digest}]}}
    rows = [{"namespace": kind, "context": study} for kind in ("md.analysis", "md.production")]
    monkeypatch.setattr(reuse.md_browser, "study_observations", lambda *args: rows)

    class Reader:
        def __init__(self, db, user, index, outcome, observation):
            self.observation = observation

        def object(self, *args, **kwargs):
            return {"schema_version": 1, "studies": [study]}

    choices = reuse.snapshots(None, USER, {}, {}, Reader)
    assert choices[digest][1].observation["namespace"] == "md.production"


def test_only_verified_md_snapshot_is_copied_and_multichain_sequences_stay_together(database):
    _add_md(database)
    key, = [k for k, item in _items(database).items() if item.evidence.kind == "Dynamics"]
    study = lists.result(key[7:])
    pdb = _pdb_efg_acd_complex()
    digest = hashlib.sha256(pdb.encode()).hexdigest()

    class Reader:
        def __init__(self, db, user, index, outcome, observation):
            self.observation = observation

        def object(self, *args, **kwargs):
            return {"schema_version": 1, "studies": [{**self.observation["context"], "production_runs": [{
                "run_id": "study-one-production-1", "topology_path": "artifacts/topology.pdb",
                "topology_sha256": digest, "trajectory_path": "trajectory.xtc"}]}]}

        def text(self, path, label, expected):
            assert path == "artifacts/topology.pdb" and expected == digest
            return pdb

    selection = _resolve(database, [study], reader=Reader)
    with pytest.raises(ValueError, match="snapshot"):
        reuse.create(database, USER, "Missing choice", selection)
    group = reuse.create(database, USER, "One snapshot", selection, snapshots={study: digest})
    row, = _members(database, group)
    snapshot, = row["structures"]
    assert snapshot["context"]["content_sha256"] == digest
    assert "trajectory" not in json.dumps(row)
    _, options = handoff.inputs(database, USER, "", group["id"])
    graph = handoff.pipeline_inputs(database, USER, "", "Chain pairs", {"protein": options["protein"]})
    text = graph["nodes"][0]["data"]["params"]["sequences"]
    assert text.count(">") == 1 and ":" in text


def test_invalid_extra_record_rolls_back_sql_members_and_dataset(database):
    models, _ = _picks(database)
    selection = _resolve(database, models)
    with pytest.raises(ValueError, match="contents"):
        datasets.create_dataset(database, USER, "Incomplete", molecule_ids=list(selection.sources),
            source_groups=selection.sources, extra_records=[{"files": [{"path": "/invalid"}]}])
    assert not datasets.catalog(database, USER, source="results")
