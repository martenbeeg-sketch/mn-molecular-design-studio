"""Only registered, correctly bound atom pairs can travel with the screen."""
import json
import shutil
import sqlite3

import pytest

from mn_molecular_design_studio import analysis_files as files, analysis_sync, scope_reports as reports
from mn_molecular_design_studio import screening_index as index, job_catalog
from mn_molecular_design_studio.ligand_pose_contacts import pose_atoms, pose_contacts
from test_screening_index import _campaign, _job, _write, database, NODE, USER

PDB = ("ATOM     11  OG  SER A   4       0.000   0.000   0.000  1.00 10.00           O\n"
       "HETATM   29  O1  LIG L   1       3.100   0.000   0.000  1.00 10.00           O\n")
HEADER = "interaction,protein_residue,protein_atom,ligand_atom,protein_atom_index,ligand_atom_index,minimum_distance_angstrom"
PAIR = "hydrogen_bond,A:4:SER,OG,O52,0,1,3.10"
CSV = HEADER + "\n" + PAIR + "\n"
REFINED = "artifacts/assessment/artifacts/steps/rosetta_fastrelax/artifacts/analysis/item_000002/refined_complex.pdb"


def fixture(mismatch=""):
    path = _campaign()
    child = _job("child", "ligand-docking")
    campaign = index.source(path, index.app_home() / "database")
    location = campaign.files[1]
    items = list(map(json.loads, location.read_text().splitlines()))
    record = items[0]
    raw = record["raw_metadata"]
    raw.update(shortlist_pose_id="original", worker_structure=f"cluster://{NODE}/ligand-docking/child/{REFINED}")
    record["metrics"].update(native_ligand_contact_residues=0, native_ligand_hydrogen_bond_residues=1)
    location.write_text("".join(json.dumps(r) + "\n" for r in items))
    output = dict(record, candidate_id="pose_" + reports.METHOD,
                  raw_metadata=dict(raw, refined_complex_pdb="runs:///ligand-docking/child/" + REFINED,
                                    structure_digest=files.sha(PDB.encode())))
    if mismatch == "locator":
        output["raw_metadata"]["docking_pose_locator"]["sha256"] = "0"*64
    ar = child / "artifacts/assessment/artifacts/steps" / reports.METHOD / "artifacts"
    _write(ar / "analysis/batch_manifest.json", {"items": [
        dict(id="item_000003", candidate_id="pose", structure_digest=files.sha(PDB.encode()), smiles="CO")]})
    _write(ar / "normalized_candidates/candidates.jsonl", output)
    directory = ar / "analysis/item_000003"
    directory.mkdir()
    (directory / "ligand_atom_pairs.csv").write_text(CSV)
    (directory / "author_contacts.csv").write_text(
        HEADER + ",analysis_residue,author_residue,author_reference,author_reference_sha256\n" +
        PAIR + ",A:4:SER,X:15:SER,Author," + "1"*64 + "\n")
    pdb = ar / "input/item_000003/analyzed_complex.pdb"
    pdb.parent.mkdir(parents=True)
    pdb.write_text(PDB if mismatch != "digest" else "unexpected")
    if mismatch == "owner":
        with sqlite3.connect(job_catalog.catalog_path()) as db:
            db.execute("UPDATE jobs SET owner_id='other' WHERE run_id='child'")
    return path, child


def test_portable_report_preserves_source_numbering_and_geometry(database):
    path, child = fixture()
    assert index.register_campaign(path)
    group = index.campaigns(database.root, USER, {})[0]
    c, info = group[0]
    assert set(reports.keys(c, info)) <= analysis_sync._registered(database.root, NODE, [(index.Campaign(
        c.path, c.index, c.owner, c.project, c.title, (), c.signature, c.kind, NODE), info)])
    shutil.rmtree(child)
    shutil.rmtree(path)
    archive, = reports.archives(database.root, c, info, NODE)
    file, _, candidates = archive
    assert candidates == {"out:method1:A"}
    entry, = json.loads(files.read(file, "reports.json")).values()
    assert entry["labels"] == {"A:4:SER": "X:15:SER"}
    assert entry["hits"] == [["A:4:SER", "hydrogen_bond", "SC"]]
    assert reports.read_report(file, entry) == (PDB, CSV)
    with pytest.raises(ValueError):
        reports.read_report(file, dict(entry, digest="0"*64))
    atoms = pose_atoms(PDB)
    assert pose_contacts(reports.METHOD, CSV, atoms)[0].endpoints == (11, 29)
    assert not pose_contacts(reports.METHOD, CSV.replace("3.10", "4.30"), atoms)[0].endpoints
    assert not index.campaigns(database.root, dict(USER, _cluster_project_ids=[]), {})[0]


@pytest.mark.parametrize("reason", ["locator", "digest", "owner"])
def test_mismatched_detail_does_not_replace_or_invalidate_summary(database, reason):
    path, _ = fixture(reason)
    assert index.register_campaign(path)
    group = index.campaigns(database.root, USER, {})[0]
    assert not list(reports.archives(database.root, *group[0], NODE))
    assert index.comparison(group, ("A", "CO"))[0]["details"]["native_ligand_hydrogen_bond_residues"] == "1"


def test_evaluation_shares_only_the_exact_portable_file(tmp_path, monkeypatch):
    from mn_molecular_design_studio.cluster import config
    import zipfile
    root = tmp_path / "db"
    data, pairs = b"REMARK pose", b"pair,atom"
    digest, pair = files.sha(data), files.sha(pairs)
    path = root / "molecular_files" / digest[:2] / (digest + ".pdb")
    path.parent.mkdir(parents=True)
    path.write_bytes(data)
    original = files.key("evaluation")
    info = dict(digest=digest, pairs=pair)
    monkeypatch.setattr(reports, "evaluation_files", lambda *_: (original, info, data, pairs))
    monkeypatch.setattr(config, "identity", lambda: "lab")
    identifier = reports.retain_evaluation(root, None, None, representation=path, expected=original)
    bundle = files.location(root, "lab", identifier)
    with zipfile.ZipFile(bundle) as archive:
        assert set(archive.namelist()) == {"report.json", pair}
    raw = json.loads(files.read(bundle, "report.json"))
    assert reports.read_report(bundle, files.Report(raw, root, path)) == ("REMARK pose", "pair,atom")
    for wrong in (None, tmp_path / path.name):
        with pytest.raises(ValueError):
            reports.read_report(bundle, files.Report(raw, root, wrong))
    path.write_bytes(b"other")
    with pytest.raises(ValueError):
        reports.read_report(bundle, files.Report(raw, root, path))
    assert reports.retain_evaluation(root, None, None, representation=path) == original
    assert reports.read_report(files.location(root, "lab", original), info)[0] == "REMARK pose"
