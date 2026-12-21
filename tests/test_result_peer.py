"""Only the owner can release a selected Results subset over the cluster command channel."""
from __future__ import annotations

import json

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
        return store.command(suffix[1], USER)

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
