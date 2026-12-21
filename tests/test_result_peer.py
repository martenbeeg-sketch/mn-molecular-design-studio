"""Only the owner can release a selected Results subset over the cluster command channel."""
from __future__ import annotations

import hashlib

import pytest

from mn_molecular_design_studio import result_peer as peer, result_registration as reg, result_continuation as cont
from mn_molecular_design_studio.cluster import candidate_batches, config
from mn_molecular_design_studio.cluster.agent import Agent
from mn_molecular_design_studio.cluster.store import Store
from test_result_continuation import designs, poses
from test_molecular_database_policy import A, B, database

USER = {**A, "project_ids": ["project-1"]}


@pytest.fixture
def channel(database, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(database.root.parent / "peer"))
    monkeypatch.setattr(candidate_batches, "actor", lambda *args, **kw: USER)
    clock = [1000.0]
    store = Store(clock=lambda: clock[0])
    node = store.enroll("Owner", config.identity())["node_id"]

    def connect(local):
        root = local.run_dir
        job = {"task_group": root.parent.name, "run_id": root.name, "owner_id": A["id"],
               "project_id": "project-1", "status": "completed", "tool": "example"}
        store.heartbeat(node, {"storage_available": True}, [job])
        jid = config.job_id(node, f"{root.parent.name}/{root.name}")
        row = store.job(jid, USER)
        origin = peer.origin(row)
        assert origin and origin.jid == jid
        return reg.Source(None, local.kind, local.rows, origin)

    files = {}

    def upload(path, *, binary, **kw):
        assert path == "/blobs"
        checksum = hashlib.sha256(binary).hexdigest()
        files[checksum] = binary
        return {"blob_id": checksum}

    monkeypatch.setattr(peer.transport, "node_request", upload)

    def request(path, payload=None, *, token, **kw):
        assert token == "session"
        suffix = path.split("/api/v1/cluster/")[1].split("/")
        if suffix[0] == "jobs":
            if len(suffix) == 2:
                return store.job(suffix[1], USER)
            assert payload["action"] == "result_selection"
            operation = store.action(suffix[1], "result_selection", payload["parameters"], USER)
            command = store.claim(node)
            data, error = Agent().execute(command)
            store.finish(node, command["id"], command["lease_token"], data, error)
            return operation
        assert suffix[0] == "commands"
        reply = store.command(suffix[1], USER)
        if suffix[-1] == "file":
            assert kw["raw"]
            return files[reply["response"]["blob_id"]]
        return reply

    monkeypatch.setattr(peer.transport, "request", request)
    return connect, store, clock


def test_analysis_keeps_exact_owner_model_order_and_never_uses_local_paths(designs, channel, database):
    connect, store, clock = channel
    source = connect(designs)
    plan = peer.review(source, A, "session")
    assert [entry.identity for entry in plan.entries] == [("design-2", "model-2"), ("design-0", "0")]
    params, methods = cont.analysis(plan, {"analysis.sequence_qc"})
    assert params == {"source_job": "cluster:" + source.peer.jid, "candidate_ids": ["design-2", "design-0"]}
    assert list(methods) == ["analysis.sequence_qc"]
    with store.connect() as db:
        command = db.execute("SELECT * FROM commands WHERE kind='result_selection'").fetchone()
        assert str(designs.run_dir) not in command["payload"] + command["response"]
        assert "binder_sequence" not in command["response"] and "sample" not in command["payload"]
    with pytest.raises(LookupError):
        store.command(command["id"], {**USER, "id": B["id"]})
    with pytest.raises(LookupError):
        store.command(command["id"], {**USER, "project_ids": []})
    with pytest.raises(PermissionError):
        store.action(source.peer.jid, "result_selection", {}, {**USER, "id": B["id"]})
    with pytest.raises(ValueError):
        reg.review(source, USER)
    assert not database.groups(USER)
    clock[0] += 90
    with pytest.raises(ValueError, match="offline"):
        cont.current(source, plan.revision, USER, token="session")
    clock[0] += 86400
    store.cleanup_transfers()
    with pytest.raises(LookupError):
        store.command(command["id"], USER)


def test_refuse_substitution_access_loss_and_untrusted_selectors(channel, designs, monkeypatch):
    connect, store, _ = channel
    source = connect(designs)
    plan = peer.review(source, A, "session")
    with pytest.raises(ValueError):
        store.action(source.peer.jid, "result_selection", {"kind": "candidate", "selections": ["0"*64],
                     "local_reference": "different/run"}, USER)
    with pytest.raises(ValueError):
        peer.review(source.subset([0, 0]), A, "session")
    with pytest.raises(PermissionError):
        peer.review(source, B, "session")
    (designs.run_dir / "complex-0.pdb").write_text((designs.run_dir / "complex-2.pdb").read_text())
    with pytest.raises(ValueError):
        cont.current(source, plan.revision, USER, token="session")
    monkeypatch.setattr(candidate_batches, "actor", lambda *a, **k: B)
    with pytest.raises(ValueError):
        peer.review(source, USER, "session")


def test_peer_pose_identity_includes_the_physical_score_row(channel, poses):
    connect, _, _ = channel
    remote = connect(poses)
    plan = peer.review(remote, USER, "session")
    assert [e.identity for e in plan.entries] == [("a", 2), ("a", 0)]
    params, _ = cont.analysis(plan, {"analysis.plip"})
    expected, _ = cont.analysis(reg.review(poses, USER), {"analysis.plip"})
    assert params["candidate_ids"] == expected["candidate_ids"]
    remote.rows[0]["pose_rank"] = "9"
    with pytest.raises(ValueError):
        peer.review(remote, USER, "session")


def test_remote_models_are_verified_and_stored_in_a_private_dataset(database, designs, channel):
    from mn_molecular_design_studio import result_input_dataset as inputs

    connect, store, _ = channel
    plan = peer.review(connect(designs), A, "session")
    assert inputs.counts(plan) == {"structure": 2, "protein": 1}
    with store.connect() as db:
        assert not db.execute("SELECT id FROM commands WHERE json_extract(response, '$.blob_id') IS NOT NULL").fetchone()
    receipt = inputs.create(database, A, plan, "Selected only", token="session")
    group, rows = inputs.inputs(database, A, plan.project, plan, receipt)
    assert group["visibility"] == "personal"
    assert len(rows["structure"]) == 2 and len(rows["protein"]) == 1
    for i, record in zip([2, 0], rows["structure"], strict=True):
        local = database.structure_file(A, record["structure_id"])
        assert local.read_bytes() == (designs.run_dir / f"complex-{i}.pdb").read_bytes()
        assert not local.is_relative_to(designs.run_dir)
    with pytest.raises(PermissionError):
        database.group(receipt[0], B)


def test_docking_transfers_receptor_and_distinct_compounds_without_pose_files(database, channel, poses):
    from mn_molecular_design_studio import result_input_dataset as inputs

    connect, store, _ = channel
    plan = peer.review(connect(poses), A, "session")
    receipt = inputs.create(database, A, plan, "Docked", token="session")
    _, rows = inputs.inputs(database, A, plan.project, plan, receipt)
    assert list(rows) == ["small_molecule", "structure"]
    assert len(rows["small_molecule"]) == 1
    structure, = rows["structure"]
    target = (poses.run_dir / "artifacts/input/receptor.pdb").read_bytes()
    assert database.structure_file(A, structure["structure_id"]).read_bytes() == target
    with store.connect() as db:
        assert db.execute("SELECT SUM(json_extract(response,'$.size_bytes')) FROM commands").fetchone()[0] == len(target)


def test_tampered_transfer_cannot_create_a_partial_dataset(database, channel, designs, monkeypatch):
    from mn_molecular_design_studio import result_input_dataset as inputs

    connect, _, _ = channel
    plan = peer.review(connect(designs), A, "session")
    get = peer.transport.request

    def corrupt(path, *args, **kwargs):
        data = get(path, *args, **kwargs)
        return data[:-1] if path.endswith("/file") else data

    monkeypatch.setattr(peer.transport, "request", corrupt)
    with pytest.raises(ValueError, match="received files"):
        inputs.create(database, A, plan, "Incomplete", token="session")
    assert not database.groups(A)


def test_peer_run_input_keeps_the_qualified_reference_and_cannot_switch_workstations(channel, poses, monkeypatch):
    from mn_molecular_design_studio import logical_runs
    from mn_molecular_design_studio.engine.workflow_engine.workflows.quality_ligands import docking_pose_options

    connect, store, _ = channel
    source = connect(poses)
    plan = peer.review(source, A, "session")
    row = {**store.job(source.peer.jid, USER), "has_docking_results": True}
    output = {"reference": "run:test~results", "sources": [row, {**row, "node_id": "elsewhere"}]}
    monkeypatch.setattr(logical_runs, "catalog", lambda *a, **k: [{"outputs": [output]}])
    params = cont.pose_inputs(plan, USER, "session")
    reference = logical_runs.reference(row)
    expected = docking_pose_options(poses.run_dir, source_job_reference=reference, source_node_id=row["node_id"])
    assert params["selected_docking_poses"] == [{"source_job_reference": reference, "pose_id": item["pose_id"]}
                                                for item in reversed(expected) if item["available"]]
    assert plan.ids != plan.run_ids
    row["cluster_job_id"] = "replacement"
    with pytest.raises(ValueError):
        cont.pose_inputs(plan, USER, "session")


def test_remote_ranking_pages_recheck_exact_ids_and_ranks_before_transfer(database, channel, monkeypatch):
    import pyarrow as pa
    import pyarrow.parquet as pq
    from mn_molecular_design_studio import bulk_screening_results as bulk, result_input_dataset as inputs
    from test_molecular_database_policy import _make_run

    monkeypatch.setattr(peer, "REVIEW_ROWS", 2)
    monkeypatch.setattr(bulk, "REVIEW_ROWS", 2)
    root = _make_run(database, "campaign", "ranks", tool="pipeline", workflow="active_learning")
    path = root / bulk.RESULT_DIRECTORY / "docking_scores.parquet"
    path.parent.mkdir()
    rows = [dict(compound_id=str(i), score=-9 + i, smiles=s, extra="not projected")
            for i, s in enumerate(("CCO", "CC", "CCN", "CCCC", "CCC"))]
    pq.write_table(pa.Table.from_pylist(rows), path, row_group_size=3)
    connect, store, clock = channel
    job = connect(reg.Source(root, "ranking", [])).peer
    with pytest.raises(PermissionError):
        peer.ranking_page(job, B, "session", 2, 5)
    page = peer.ranking_page(job, USER, "session", 2, 5)
    assert [r["compound_id"] for r in page] == ["2", "3"]
    assert all("extra" not in r for r in page)
    assert len(peer.ranking_page(job, USER, "session", 4, 5)) == 1
    source = reg.Source(None, "ranking", [dict(r, _position=i, _total=5)
                                           for i, r in enumerate(page, 3)], job)
    plan = peer.review(source.subset([1, 0]), A, "session")
    assert [e.identity for e in plan.entries] == [("3", 4), ("2", 3)]
    assert not plan.methods
    receipt = inputs.create(database, A, plan, "Ranked subset", token="session")
    group, picked = inputs.inputs(database, A, plan.project, plan, receipt)
    assert group["visibility"] == "personal" and len(picked["small_molecule"]) == 2
    pq.write_table(pa.Table.from_pylist(rows[::-1]), path)
    with pytest.raises(ValueError):
        inputs.create(database, A, plan, "Reordered", token="session")
    assert len(database.groups(A)) == 1


@pytest.mark.parametrize("query", [
    {"kind": "page", "total": 5, "start": -1},
    {"kind": "page", "total": 5, "start": 2},
    {"kind": "page", "total": 5, "start": 0, "inputs": True, "revision": "4" * 64},
    {"kind": "ranking", "selections": ["4" * 64]},
    {"kind": "candidate", "total": 5, "start": 0, "selections": ["4" * 64]},
    {"kind": "pose", "selections": []},
])
def test_query_rejects_mixed_and_unbounded_requests(query):
    with pytest.raises(ValueError):
        peer.Query.model_validate(query)


def test_save_on_owner_reopen_on_viewer_and_forget_without_a_dataset(database, designs, channel):
    from mn_molecular_design_studio import result_selections as saved, result_input_dataset as inputs

    connect, store, _ = channel
    job = connect(designs).peer
    local = reg.review(designs, USER)
    saved.save(local, USER, "Two models", None)
    saved.save(local, USER, "Two models", None)
    remote = (None, job, USER, "session")
    item, = saved.access(*remote)
    assert item["count"] == 2 and item["name"] == "Two models"
    folder = database.root.parent / "result-selections"
    stored, = folder.glob("*/*.json")
    assert str(designs.run_dir) not in stored.read_text() and "design-2" not in stored.read_text()
    assert not stored.stat().st_mode & 0o077
    with pytest.raises(PermissionError):
        saved.access(None, job, B, "session", revision=item["id"])
    assert not saved.access(designs.run_dir, None, {**USER, "id": B["id"], "role": "admin"}, None)
    resumed = saved.access(*remote, revision=item["id"])
    assert [entry.identity for entry in resumed.entries] == [entry.identity for entry in local.entries]
    assert cont.current(resumed.source, resumed.revision, USER, token="session").ids == resumed.ids
    assert not database.groups(USER)
    receipt = inputs.create(database, A, resumed, "From a bookmark", token="session")
    assert receipt[0]
    saved.access(*remote, revision=item["id"], forget=True)
    assert not saved.access(designs.run_dir, None, USER, None)
    assert len(database.groups(USER)) == 1 and designs.run_dir.is_dir()


def test_save_on_viewer_reopen_on_owner_blocks_changed_files(database, channel, poses):
    from mn_molecular_design_studio import result_selections as saved

    connect, store, _ = channel
    source = connect(poses)
    reviewed = peer.review(source, USER, "session")
    saved.save(reviewed, USER, "Selected poses", "session")
    local = (poses.run_dir, None, USER, None)
    item, = saved.access(*local)
    plan = saved.access(*local, revision=item["id"])
    assert [e.identity for e in plan.entries] == [("a", 2), ("a", 0)]
    with pytest.raises(ValueError):
        saved.save(reviewed, USER, "   ", "session")
    with pytest.raises(ValueError):
        saved.access(*local, revision="../other")
    (poses.run_dir / "artifacts/docking_scores.csv").write_text("compound_id,score\n")
    with pytest.raises(ValueError):
        saved.access(*local, revision=item["id"])
    with pytest.raises(ValueError):
        saved.access(None, source.peer, USER, "session", revision=item["id"])
    with pytest.raises(ValueError):
        saved.save(reviewed, USER, "Do not replace", "session")
    assert saved.access(*local) == [item]
