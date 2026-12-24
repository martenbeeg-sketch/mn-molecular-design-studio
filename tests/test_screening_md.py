"""Exercise MD transfer boundaries with disposable, non-scientific fixture files."""
from pathlib import Path
import sqlite3

import pytest

from mn_molecular_design_studio import pipeline_graph as graphs, screening_md
from mn_molecular_design_studio.cache_provenance import file_digest
from mn_molecular_design_studio.cluster import candidate_batches, config


def test_md_filter_rejects_multiple_poses_unranked_or_nonpassing_sources():
    graph = graphs.use_shared_pipeline_template("library_to_md")
    params = {node["id"]: node["data"]["params"] for node in graph["nodes"]}
    params["md-pick"]["limit"] = 2
    with pytest.raises(ValueError, match="limit to one"):
        graphs.validate_graph(graph, require_files=False)
    params["md-pick"].update(limit=1, ranking_metric="")
    with pytest.raises(ValueError, match="ranking measurement"):
        graphs.validate_graph(graph, require_files=False)
    params["md-pick"]["ranking_metric"] = "primary_consensus_engine_count"
    edge = next(e for e in graph["edges"] if e["target"] == "md-prepare")
    edge["sourceHandle"] = "fail"
    with pytest.raises(ValueError, match="passing filter"):
        graphs.validate_graph(graph, require_files=False)


def test_remote_pose_requires_matching_project_pair_and_digests(tmp_path, monkeypatch):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    compound = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(compound, randomSeed=42) == 0
    pdb, sdf = tmp_path / "refined_complex.pdb", tmp_path / "refined_ligand.sdf"
    pdb.write_text("\n".join(line[:17] + "LIG X   1" + line[26:] for line in
                             Chem.MolToPDBBlock(compound).splitlines() if line.startswith("HETATM")) + "\nEND\n")
    with Chem.SDWriter(str(sdf)) as writer:
        writer.write(compound)
    db = sqlite3.connect(":memory:")
    db.row_factory = sqlite3.Row
    db.execute("CREATE TABLE jobs (id TEXT, node_id TEXT, local_ref TEXT)")
    db.execute("INSERT INTO jobs VALUES ('job', 'worker', 'ligand-docking/selected')")
    transfers = []

    class Store:
        def connect(self):
            return db

        def job(self, key, user):
            assert key == "job" and user == {"id": "student"}
            return {"project_id": "project"}

    def fetch(state, key, relative, user, directory, **kwargs):
        assert key == "job" and user["id"] == "student"
        assert Path(relative).parent.name == "item_000003"
        transfers.append(Path(relative).name)
        return tmp_path / Path(relative).name if len(transfers) > 2 else None

    monkeypatch.setattr(candidate_batches, "Store", Store)
    monkeypatch.setattr(candidate_batches, "_artifact", fetch)
    monkeypatch.setattr(config, "identity", lambda: "coordinator")
    uri = ("cluster://worker/ligand-docking/selected/artifacts/assessment/artifacts/steps/"
           "rosetta_fastrelax/artifacts/analysis/item_000003/refined_complex.pdb")
    row = {"raw_metadata": {"selection": {"status": "pass", "selected": True, "routed_to": "out"},
                            "compound_id": "hit", "worker_structure": uri,
                            "pose_file_digests": {"complex": file_digest(pdb), "ligand": file_digest(sdf)}}}
    state = {}

    def select(project="project"):
        return screening_md.select_pose([row], tmp_path, state, {"id": "student"}, project, [], lambda: None)

    with pytest.raises(PermissionError):
        select("other")
    assert transfers == []
    assert select() is None
    pose = select()
    assert set(transfers) == {sdf.name, pdb.name}
    assert screening_md.ligand_inputs({"md_pose": pose, "path": str(pdb)}) == {
        "ligand_key": "LIG|X|1|_", "ligand_sdf": str(sdf)}
    sdf.write_bytes(b"changed")
    with pytest.raises(ValueError, match="changed"):
        select()
    with pytest.raises(ValueError, match="changed"):
        screening_md.ligand_inputs({"md_pose": pose, "path": str(pdb)})
    row["raw_metadata"]["selection"]["selected"] = False
    with pytest.raises(ValueError, match="passing decision"):
        select()
    db.close()
