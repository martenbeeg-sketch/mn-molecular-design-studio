"""Paired evidence, batch eligibility and interactive exploration."""
from pathlib import Path

import pytest

from mn_molecular_design_studio import scope_interactions as sx, scope_batch_ui as batch
from mn_molecular_design_studio import small_molecule_scope as sm, scope_analysis as analysis
from test_small_molecule_scope import USER, row, DATA, database

SITE = ("author", "ref", "A:277:SER")
METHOD = "analysis.native_ligand_interactions"


def description(*hits, reference="ref"):
    return Path(), dict(reference=reference, labels={"A:7:SER": "A:277:SER"}, hits=hits)


def test_frequency_and_paired_losses_require_verified_same_reference():
    rows = [row(candidate=str(i), identity=(str(i), "CO")) for i in range(6)]
    rows.append(row(candidate="6", identity=rows[0]["identity"]))
    sc = ("A:7:SER", "hydrogen_bond", "SC")
    saved = {("one", "0"): description(sc, sc), ("one", "1"): description(("A:7:SER", "hydrogen_bond", "BB")),
             ("one", "2"): description(("A:7:SER", "contact", "SC")),
             ("one", "3"): description(sc, reference="other"), ("one", "4"): description(("A:7:UNK", "contact", "BB")),
             ("one", "6"): description()}
    fp, n = sx.fingerprints(rows, saved, "hydrogen_bond", "SC")
    assert n[SITE] == 1 and len(fp) == 6
    states = sx.states(rows, fp, SITE, saved)
    assert states == {("0", "CO"): "Mixed", ("1", "CO"): "Absent", ("2", "CO"): "Absent"}
    assert sx.overlap(states, {("1", "CO"): "Present", ("5", "CO"): "Absent"}) == {
        ("1", "CO"): ("Absent", "Present")}


def test_cross_collection_matches_exact_id_and_smiles_only():
    left = sm.by_compound([row(), row(identity=("X", "CC"))])
    right = sm.by_compound([row(run="two"), row(identity=("X", "CO"), run="two")])
    merged = sx.merge_collections(left, right)
    assert list(merged) == [("A", "CO")] and len(merged["A", "CO"]) == 2
    with pytest.raises(ValueError):
        sx.merge_collections(left, left)


def test_plan_excludes_zero_and_failed_checks_but_not_failed_assessments():
    rows = [row(candidate=str(i), checksum="a"*64) for i in range(4)] + [row(candidate="missing")]
    rows[0].update(Interactions=0, PoseBusters="Fail")
    rows[2].update(issue="failed refinement")
    observed = {("one", "1"): [dict(method="native_ligand_interactions", metrics={"native_ligand_contact_residues": 0})]}
    counts, pending = sx.plan(rows, METHOD, observed)
    assert counts == {"recorded": 2, "missing": 3, "unlinked": 1}
    assert [r["candidate"] for r in pending] == ["2", "3"]
    assert sx.plan(rows, "analysis.posebusters", observed)[0]["recorded"] == 1
    assert len(sx.plan(rows, METHOD, observed, missing_only=False)[1]) == 4


def test_batch_blocks_wrong_frame_and_stops_after_unconfirmed_submission(database, monkeypatch):
    prepared = analysis.prepared_pose(DATA, "pose.pdb", None, "CO")
    candidates = [row(candidate=str(i)) for i in range(3)]
    monkeypatch.setattr(batch, "resolve", lambda *args: (DATA, prepared))
    assert len(batch.assess(database, USER, [], candidates, "wrong")[1]) == 3
    verified, blocked = batch.assess(database, USER, [], candidates, prepared[3])
    assert not blocked
    seen = []

    def queue(schema, method, params, project, settings, label):
        assert schema == method == METHOD and not project
        seen.append(params["database_source"]["structure_id"])
        return {"job": {"run_id": "job1"}} if len(seen) == 1 else None

    jobs = batch.enqueue(database, USER, verified, METHOD, {}, str, queue)
    assert len(jobs) == 2 and "Error" in jobs[-1] and jobs[0]["Job"] == "job1"
    assert len(set(seen)) == 2
