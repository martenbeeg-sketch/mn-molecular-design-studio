import hashlib

import pytest

from mn_molecular_design_studio.docking_storage import selected_file
from mn_molecular_design_studio.molecular_database_ingest import _best_docking_pose_indices


def test_replicates_and_attempts_are_independent():
    rows = [dict(compound_id="a", attempt_index=a, replicate=r, pose_rank=p)
            for a in (1, 2) for r in (1, 2, 3) for p in (2, 1)]
    assert _best_docking_pose_indices(rows, ["file"] * len(rows)) == {1, 3, 5, 7, 9, 11}


def test_model_selection_preserves_provenance(tmp_path):
    path = tmp_path / "example.pdbqt"
    first = b"MODEL 1\r\nREMARK ignored\r\nENDMDL\r\n"
    second = b"MODEL 2\r\nREMARK selected\r\nENDMDL\r\n"
    prefix = b"REMARK SMILES IDX 1 1\r\n"
    raw = prefix + first + second
    path.write_bytes(raw)
    item, receipt = selected_file(dict(path=path), dict(pose_selection_criterion="cnn_score",
        cnn_ranked_pose_index="2", empirical_ranked_pose_index=1, rank=7))
    assert item["content"] == prefix + second and "path" not in item
    assert path.read_bytes() == raw
    assert receipt == dict(source_pose_sha256=hashlib.sha256(raw).hexdigest(),
                           selected_model=2, source_model_count=2)
    assert item["validated_content_sha256"] == hashlib.sha256(prefix + second).hexdigest()
    assert selected_file(dict(path=path), dict(rank=2))[0]["content"] == prefix + first
    with pytest.raises(ValueError, match="changed"):
        selected_file(dict(path=path, portable_sha256="wrong"), {})
    for row in [dict(pose_index=3), dict(pose_index=0),
                dict(pose_index=2, pose_selection_criterion="cnn_score", cnn_ranked_pose_index=1)]:
        with pytest.raises(ValueError):
            selected_file(dict(path=path), row)
    for bad in (first + first, first + b"MODEL 2\n"):
        with pytest.raises(ValueError):
            selected_file(dict(name="x.pdbqt", content=bad), {})


def test_sdf_and_single_file():
    item = dict(content=b"one\n$$$$\ntwo\n$$$$\n", name="x.sdf")
    single, _ = selected_file(item, dict(pose_index=2))
    assert single["content"] == b"two\n$$$$\n"
    assert selected_file(single, dict(pose_index=2)) == (single, {})
