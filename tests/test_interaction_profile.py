import hashlib
import json

import pytest

from mn_molecular_design_studio import interaction_profile as ip, molecular_database_results as database_results
from mn_molecular_design_studio.docked_pose_shortlist import rank
from mn_molecular_design_studio.pose_diversity import select


def analysis(root, rows, *, author=True):
    stage = root / "artifacts/analysis"
    folder = stage / "item_000000"
    folder.mkdir(parents=True)
    item = dict(candidate_id="control", id=folder.name, receptor_digest="a"*64, ligand_pose_digest="b"*64)
    inputs = root / "artifacts/input" / folder.name
    inputs.mkdir(parents=True)
    (inputs / "analyzed_complex.pdb").write_bytes(b"pose")
    item["structure_digest"] = hashlib.sha256(b"pose").hexdigest()
    (stage / "batch_manifest.json").write_text(json.dumps({"items": [item], "tool": ip.TOOL}))
    metrics = {"native_ligand_contact_residues": len({r for kind, r, _ in rows if kind == "contact"})}
    (stage / "batch_status.json").write_text(json.dumps({"items": [dict(id=folder.name, status="completed", metrics=metrics)]}))
    (folder / "ligand_interactions.json").write_text(json.dumps(
        dict(input_type="pose", method_version=1, methods=dict(contact=True, hydrogen_bond=True, hydrophobic=True))))
    base = "interaction,protein_residue,protein_atom,ligand_atom"
    table = base + ",analysis_residue,author_residue,author_reference_sha256,author_reference\n"
    raw = base + "\n"
    for kind, position, atom in rows:
        raw += f"{kind},{position},{atom},C1\n"
        table += f"{kind},{position},{atom},C1,{position},{position}," + "d"*64 + ",example\n"
    (folder / "ligand_atom_pairs.csv").write_text(raw)
    if author:
        (folder / "author_contacts.csv").write_text(table)
    return item


CONTACTS = [("contact", "B:27:SER", "OG"), ("contact", "B:27:SER", "CB"), ("contact", "B:35:VAL", "CG1"),
            ("hydrogen_bond", "B:27:SER", "OG"), ("hydrophobic", "B:35:VAL", "CG1")]


def test_author_profile_matches_region_and_type_without_counting_atom_pairs_twice(tmp_path):
    ref = tmp_path / "ref"
    test = tmp_path / "other"
    reference = ip.read_profile(ref, analysis(ref, CONTACTS))
    assert reference["contacts"] == ["B:27:SER", "B:35:VAL"]
    item = analysis(test, [CONTACTS[2], ("hydrophobic", "B:35:VAL", "CG2"), ("hydrogen_bond", "B:27:SER", "O")])
    meta = {"shortlist_pose_id": "pose1"}
    ip.capture(test, item, meta)
    anchor = {"candidate_id": "id", "metrics": {}, "raw_metadata": {"shortlist_pose_id": "pose1"}}
    merged = rank([("rosetta_fastrelax", [anchor]), (ip.TOOL, [{**anchor, "raw_metadata": meta}])], 0)
    receipt = dict(profile=reference, digest="1"*64, run="example", item=item["id"])
    row = next(ip.compare(merged, receipt))
    assert row["candidate_id"] == "id"
    assert row["metrics"]["reference_contact_coverage"] == .5
    assert row["metrics"]["reference_interaction_similarity"] == pytest.approx(1/3)
    assert row["metrics"]["reference_hbond_recovery"] == 0
    assert row["raw_metadata"]["interaction_comparison"]["missing_interactions"] == [
        ("B:27:SER", "SC", "hydrogen_bond")]


def test_missing_or_unrelated_evidence_never_inherits_a_score(tmp_path):
    item = analysis(tmp_path, CONTACTS, author=False)
    ref = ip.read_profile(tmp_path, item)
    receipt = dict(profile=ref, digest="1"*64, run="example", item=item["id"])
    for other in (None, {**ref, "sha256": "c"*64}, {**ref, "types": []}, {**ref, "numbering": "author"}):
        row = dict(raw_metadata={ip.PROFILE: other}, metrics={"reference_interaction_similarity": 1})
        compared = next(ip.compare([row], receipt))
        assert not compared["metrics"]
        assert compared["raw_metadata"]["interaction_comparison"]["issue"]
    # A true zero is measurable and differs from an unavailable file.
    row = dict(raw_metadata={ip.PROFILE: {**ref, "contacts": [], "interactions": []}}, metrics={})
    assert next(ip.compare([row], receipt))["metrics"]["reference_interaction_similarity"] == 0
    (tmp_path / "artifacts/analysis/item_000000/ligand_atom_pairs.csv").unlink()
    ip.capture(tmp_path, item, row["raw_metadata"])
    assert ip.PROFILE not in row["raw_metadata"]


def test_access_and_reference_pin_rechecked_on_every_load(tmp_path, monkeypatch):
    item = analysis(tmp_path, CONTACTS)
    def authorize(path, user):
        if user != "owner":
            raise PermissionError
        return tmp_path, "analysis", "run", "owner", "project"

    monkeypatch.setattr(database_results, "_authorized_run", authorize)
    params = dict(analysis_run="run", analysis_item=item["id"])
    saved = ip.reference(params, "owner", "project")
    params["profile_digest"] = saved["digest"]
    assert ip.reference(params, "owner", "project") == saved
    with pytest.raises(PermissionError):
        ip.reference(params, "student", "project")
    with pytest.raises(PermissionError):
        ip.reference(params, "owner", "other")
    with pytest.raises(ValueError):
        ip.reference({**params, "analysis_run": "../bad"}, "owner", "project")
    with pytest.raises(ValueError):
        ip.reference({**params, "analysis_item": "item_000001"}, "owner", "project")
    table = tmp_path / "artifacts/analysis/item_000000/author_contacts.csv"
    table.write_text(table.read_text().replace(",B:27:SER," + "d"*64, ",B:17:SER," + "d"*64))
    with pytest.raises(ValueError, match="changed"):
        ip.reference(params, "owner", "project")


def test_no_hydrogen_bonds_in_reference_has_no_fraction(tmp_path):
    model = ip.read_profile(tmp_path, analysis(tmp_path, [CONTACTS[0], CONTACTS[-1]]))
    receipt = dict(profile=model, digest="1"*64, run="run", item="item_000000")
    row = dict(raw_metadata={ip.PROFILE: model}, metrics={"pharmit_fraction_matched": .7})
    scores = next(ip.compare([row], receipt))["metrics"]
    assert scores["pharmit_fraction_matched"] == .7
    assert scores["reference_interaction_similarity"] == 1
    assert "reference_hbond_recovery" not in scores


def test_diverse_representatives_use_energy_only_to_break_similarity_ties():
    rows = [dict(metrics={"reference_interaction_similarity": similarity, "rosetta_ligand_interface_reu": energy},
                 raw_metadata={"compound_id": name, "ligand_smiles": smiles})
            for name, smiles, similarity, energy in (
                ("low energy", "CCO", .1, -12), ("first", "CCCO", .8, -5), ("winner", "CCCCO", .8, -6))]
    selected = list(select(rows, dict(ranking_metric="reference_interaction_similarity", higher_is_better=True,
                                     energy_tiebreak=True, members_per_cluster=1, cluster_limit=1,
                                     similarity_threshold=.01)))
    assert [row["raw_metadata"]["compound_id"] for row in selected if row["raw_metadata"]["selection"]["selected"]] == ["winner"]


def test_restore_saved_measurements_joins_verified_worker_report_only(tmp_path, monkeypatch):
    from mn_molecular_design_studio.cluster import config

    run = tmp_path / "analysis/run"
    step = run / "artifacts/steps" / ip.TOOL
    item = analysis(step, CONTACTS)
    refined = "artifacts/steps/rosetta_fastrelax/artifacts/analysis/item_000021/refined_complex.pdb"
    locator = {"sha256": "c" * 64}
    record = dict(candidate_id=item["candidate_id"] + "_" + ip.TOOL,
                  metrics={"native_ligand_contact_residues": 2},
                  raw_metadata=dict(shortlist_pose_id="pose", structure_digest=item["structure_digest"],
                                    docking_pose_locator=locator, refined_complex_pdb="runs:///analysis/run/" + refined))
    path = step / "artifacts/normalized_candidates/candidates.jsonl"
    path.parent.mkdir()
    path.write_text(json.dumps(record))
    monkeypatch.setattr(config, "identity", lambda: "here")
    monkeypatch.setattr(database_results, "_authorized_run", lambda path, user: (run, "analysis", "run", "u", "p"))

    def restore(*, peer="here", project="p", digest="c"):
        meta = dict(shortlist_pose_id="pose", screening_input={"step": "hits"},
                    worker_structure=f"cluster://{peer}/analysis/run/{refined}",
                    docking_pose_locator={"sha256": digest * 64})
        ip.restore_profiles([dict(raw_metadata=meta, metrics=record["metrics"])], {}, project)
        return meta.get(ip.PROFILE)

    assert restore()["contacts"] == ["B:27:SER", "B:35:VAL"]
    assert restore(project="different") is None
    assert restore(peer="elsewhere") is None
    assert restore(digest="d") is None
    (step / "artifacts/input/item_000000/analyzed_complex.pdb").write_bytes(b"changed")
    assert restore() is None
