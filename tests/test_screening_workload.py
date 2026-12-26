import pyarrow as pa
import pyarrow.parquet as pq

from mn_molecular_design_studio import screening_workload as workload


def test_full_archive_inclusive_cutoff_and_missing_poses(tmp_path):
    path = tmp_path / "scores.parquet"
    pq.write_table(pa.table({"score": [-12.] * 65536 + [-10.463, -10.463, -9., float("nan"), None],
                             "pose_path": ["ok"] * 65536 + [None, "", "ok", "ok", None]}), path)
    result = workload.distribution({"table": path, "archival": True}, "vina_score", "lower", -10.463)
    assert (result.numeric, result.invalid, result.passing, result.with_pose) == (65539, 2, 65538, 65536)
    assert sum(result.counts) == 65539


def test_table_cutoff_both_directions_and_updated_file(tmp_path):
    t = tmp_path / "scores.tsv"
    profile = {"table": t, "archival": False}
    t.write_text("score\tid\n-15\ta\n-14.154\tb\nn/a\tc\n-1\td\n")
    for direction in ("higher", "lower"):
        d = workload.distribution(profile, "score", direction, -14.154)
        assert d.passing == 2 and d.invalid == 1
    t.write_text("score\tid\n-15\ta\n")
    assert workload.distribution(profile, "score", "lower", -14.154).passing == 1


def test_workload_respects_cap_and_node_batches(monkeypatch, tmp_path):
    from mn_molecular_design_studio import auth, docked_pose_shortlist as sources

    monkeypatch.setattr(auth, "list_users", lambda: [{"id": "test", "disabled": False}])
    table = tmp_path / "poses.parquet"
    pq.write_table(pa.table({"score": [-10.463] * 30, "pose_path": ["ok"] * 30}), table)
    rule = {"field": "vina_score", "direction": "lower", "threshold": -10.463}
    monkeypatch.setattr(sources, "prepare_sources", lambda *a: [(rule, {"table": table, "mode": "classic",
                                                                      "archival": True})])
    graph = {"nodes": [{"id": "in", "data": {"kind": "docked_pose_source",
             "params": {"docking_sources": [rule], "pose_limit_per_run": 11}}},
             {"id": "job", "data": {"kind": "docked_pose_assess",
             "execution": {"mode": "sharded", "batch_size": 5}}}],
             "edges": [{"source": "in", "target": "job"}]}
    assert "30 of 30 scores pass · up to 11 poses · up to 3 assessment batches of 5" in workload.run_estimate(
        graph, "in", "test", "p")
