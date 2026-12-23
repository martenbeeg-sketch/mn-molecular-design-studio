"""Recover a completed MN-Ligand OpenVS aggregate alongside a verified docking run.

Run on the source workstation. The default is a read-only check. To apply, pass
the printed digest and a verified pre-import library snapshot. No jobs are run.
"""
import argparse
from contextlib import closing
import csv
import hashlib
import json
import math
from pathlib import Path
import sqlite3

from mn_molecular_design_studio.library_curation import encoded
from mn_molecular_design_studio.molecular_database import MolecularDatabase, _id
from mn_molecular_design_studio.molecular_database_ingest import _legacy_attempt_target_context


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(content):
    return hashlib.sha256(content).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def table(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream, delimiter="\t" if path.suffix == ".tsv" else ","))


def indexed(rows, *fields):
    result = {tuple(row[key] for key in fields): row for row in rows}
    check(len(result) == len(rows), f"Duplicate source identities for {fields}")
    return result


def compounds(folder):
    rows = indexed(table(folder / "input/compounds.tsv"), "compound_id")
    return {key: value["smiles"] for (key,), value in rows.items()}


def pose(folder, row):
    expected = f"{row['compound_id']}.replicate_{int(row['replicate']):03d}.pose_01.complex.pdb"
    path = folder / row["pose_file"]
    check(row["pose_file"] == "results/" + expected and path.resolve() == path
          and path.parent == folder / "results", "Unsafe or mismatched pose path")
    data = path.read_bytes()
    check(b"\nATOM  " in data and b"\nHETATM" in data, "Missing protein or ligand in complex")
    return path, digest(data)


def attempts(run, meta):
    folder = run / "artifacts/replicates"
    manifest = read(folder / "manifest.json")
    aggregate = read(run / "mn_ligand_aggregate.json")
    rows = indexed(manifest["attempts"], "run_id")
    check(manifest["aggregate_run_id"] == run.name and aggregate["tool"] == "RosettaLigand"
          and set(aggregate["source_run_ids"]) == {key for key, in rows}, "Inconsistent aggregate")
    primary, retries = [], []
    for (key,), attempt in rows.items():
        path = folder / key
        check(path.parent == folder and path.resolve() == path, "Unsafe attempt directory")
        info = read(path / "metadata.json")
        check(info["run_id"] == key and info["status"] == attempt["status"]
              and all(info[k] == meta[k] for k in ("engine", "prepared_target_run_id", "project_id", "studio_owner_id")),
              "Conflicting attempt metadata")
        scores = indexed(table(path / "openvs_scores.csv"), "compound_id", "replicate")
        if attempt["status"] == "failed" and not scores:
            continue
        check(attempt["status"] == "completed" and scores, "Unresolved attempt")
        if (path / "input/recovery_manifest.json").is_file():
            retries.append((path, scores))
        else:
            primary.append((path, scores, attempt))
    check(len(primary) == 1, "Expected exactly one completed parent attempt")
    return primary[0], retries


def verified_scores(run, meta):
    (folder, scores, attempt), retries = attempts(run, meta)
    return check_attempt(run, meta, folder, scores, attempt, retries)


def check_attempt(run, meta, folder, scores, attempt, retries, *, campaign=False):
    """Check one attempt. A campaign verifies its own inputs against independent saved evidence."""
    inputs = read(folder / "input.json")
    settings = inputs["parameters"]
    ligands = compounds(folder)
    check((campaign or ligands == compounds(run / "artifacts")) and len(ligands) == settings["compound_count"],
          "Compound lists disagree")
    exclusions = ({} if campaign and not (folder / "excluded_compounds.tsv").exists()
                  else indexed(table(folder / "excluded_compounds.tsv"), "compound_id"))
    excluded = {cid: row["reason"] for (cid,), row in exclusions.items()}
    active = set(ligands) - excluded.keys()
    summary = indexed(table(folder / "openvs_replicate_summary.csv"), "compound_id")
    count = int(settings["replicates"])
    check(excluded.keys() <= ligands.keys() and {key for key, in summary} == active and count > 0
          and set(scores) == {(cid, str(i + 1)) for cid in active for i in range(count)},
          "Incomplete or unexpected compound/replicate coverage")
    for (cid,), stats in summary.items():
        chosen = scores[cid, stats["representative_replicate"]]
        check(int(stats["replicate_count"]) == count and chosen["pose_file"] == stats["representative_pose_file"]
              and float(chosen["estimated_dg_reu"]) == float(stats["representative_dg_reu"]),
              "Representative pose or score mismatch")
    receptor = _legacy_attempt_target_context(run, folder.name, meta)
    check((campaign or receptor["target_artifact_sha256_matches_input"]) and
          receptor["prepared_target_run_id"] == meta["prepared_target_run_id"], "Receptor mismatch")
    poses = {key: pose(folder, row) for key, row in scores.items()}
    recovered = {}
    for retry, subset in retries:
        receipt = read(retry / "input/recovery_manifest.json")
        supplied = compounds(retry)
        check(receipt["recovery_of_run_id"] == folder.name and supplied.items() <= ligands.items()
              and set(receipt["compound_ids"]) == set(supplied)
              and len(subset) == receipt["expected_docked_compound_count"]
              and set(supplied) - {cid for cid, rep in subset} == set(receipt["expected_missing_compound_ids"])
              and digest((retry / "input/receptor.pdb").read_bytes()) == receptor["target_structure_digest"],
              "Recovery manifest mismatch")
        for key, row in subset.items():
            parent = scores.get(key)
            check(parent and key[0] in supplied and key not in recovered
                  and parent["native_score_file"] == f"recovery:{retry.name}/" + row["native_score_file"]
                  and {k: v for k, v in parent.items() if k not in ("cluster_id", "native_score_file")}
                  == {k: v for k, v in row.items() if k not in ("cluster_id", "native_score_file")}
                  and poses[key][1] == pose(retry, row)[1], "Conflicting recovery row or coordinates")
            recovered[key] = retry.name
    check(recovered.keys() == {k for k, row in scores.items() if row["native_score_file"].startswith("recovery:")},
          "Unverified recovery rows")
    return dict(scores=scores, poses=poses, summary=summary, excluded=excluded, recovered=recovered,
                receptor=receptor, attempt=attempt, inputs=inputs, ligands={k: ligands[k] for k in active})


def references(conn, reference_run, meta, source):
    rows = conn.execute("""
        SELECT o.group_id, o.molecule_id, o.context, m.components, g.origin
        FROM molecule_observations o JOIN molecule_members m USING (group_id,molecule_id)
        JOIN molecule_groups g ON g.id=o.group_id
        WHERE o.run_id=? AND g.project_id=? AND g.owner_id=? AND g.import_method='tool_inputs'
    """, (reference_run, meta["project_id"], meta["studio_owner_id"]))
    matches, targets = {}, set()
    for row in rows:
        ctx = json.loads(row["context"])
        cid = ctx["row"]["compound_id"]
        if cid not in source["ligands"]:
            continue
        check(not json.loads(row["origin"]).get("_replica_node") and not ctx.get("_replica_node")
              and ctx["target_structure_digest"] == source["receptor"]["target_structure_digest"]
              and ctx["prepared_target_run_id"] == meta["prepared_target_run_id"]
              and ctx["target_pdb_id"] == meta["pdb_id"], "Foreign group or receptor")
        components = json.loads(row["components"])
        check(len(components) == 1 and components[0]["smiles"] == source["ligands"][cid],
              "Compound identity mismatch")
        check(matches.setdefault(cid, row["molecule_id"]) == row["molecule_id"], "Ambiguous compound")
        targets.add((row["group_id"], ctx["target_molecule_id"], ctx["target_structure_id"]))
    check(matches.keys() == source["ligands"].keys() and len(targets) == 1, "Incomplete or ambiguous reference")
    group, target, structure = targets.pop()
    saved = conn.execute("SELECT path FROM molecule_structures WHERE group_id=? AND molecule_id=? AND id=?",
                         (group, target, structure)).fetchone()
    check(saved and digest(Path(saved[0]).read_bytes()) == source["receptor"]["target_structure_digest"],
          "Stored receptor mismatch")
    return group, matches, dict(source["receptor"], target_molecule_id=target, target_structure_id=structure,
                                target_path=saved[0])


def records(database, run, workstation, source, links):
    group, members, target = links
    attempt = source["attempt"]
    legacy_id = attempt["run_id"]
    stamp = attempt["completed_at"]
    settings = source["inputs"]["parameters"]
    common = dict(type="job", task_group="docking", tool="rosetta_ligand", run_id=run.name,
                  workstation=workstation, legacy_run_id=legacy_id, attempt_index=str(attempt["attempt_index"]),
                  database_structure_policy="best_docking_pose", **target)
    for (cid, rep), row in sorted(source["scores"].items()):
        path, sha = source["poses"][cid, rep]
        summary = source["summary"][cid,]
        metrics = {k: float(v) for k, v in row.items() if k.endswith("_reu") or k in
                   ("replicate", "seed", "pose_rank", "cluster_id", "ligand_rmsd_angstrom", "runtime_seconds")}
        check(row["engine"] == "openvs" and row["pose_rank"] == "1"
              and row["protocol"].lower() == settings["protocol"].lower()
              and int(row["seed"]) == settings["seed_start"] + int(rep) - 1
              and "estimated_dg_reu" in metrics and all(math.isfinite(x) for x in metrics.values()),
              "Unknown or invalid score row")
        key = encoded([group, members[cid], run.name, legacy_id, cid, rep, row["pose_rank"]])
        sid = _id("structure-", key)
        identity = dict(id=_id("pose-", key), compound_id=cid, replicate=rep, pose_rank=row["pose_rank"],
                        legacy_run_id=legacy_id, attempt_index=common["attempt_index"], structure_digest=sha)
        original = dict(row, pose_path=str(path.relative_to(run)), attempt_status=attempt["status"],
                        legacy_run_id=legacy_id, attempt_index=common["attempt_index"])
        context = dict(common, compound_id=cid, replicate=rep, pose_rank=row["pose_rank"], pose_digest=sha,
                       structure_digest=sha, pose_id=identity["id"], pose_identity=identity, row=original,
                       is_representative=rep == summary["representative_replicate"])
        if (cid, rep) in source["recovered"]:
            context["recovery_run_id"] = source["recovered"][cid, rep]
        destination = database.root / "molecular_files" / sha[:2] / (sha + ".pdb")
        label = f"RosettaLigand · {cid} · replicate {rep}"
        structure = (sid, members[cid], group, str(destination), label, "pdb",
                     encoded(dict(context, portable=True, portable_sha256=sha, content_sha256=sha)), stamp)
        observation = (_id("score-", key), members[cid], group, "rosetta_ligand", run.name, encoded(metrics),
                       encoded(dict(context, representation_id=sid, settings=settings, run_dir=str(run),
                                    status="completed", workflow_role="docking", replicate_summary=summary,
                                    primary_ranking_metric="estimated_dg_reu", ranking_direction="min",
                                    units=source["inputs"]["score_units"])), stamp)
        yield structure, observation


def connect(path, mode="ro"):
    conn = sqlite3.connect(path.resolve().as_uri() + "?mode=" + mode, uri=True, timeout=30)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")
    return closing(conn)


def already_present(conn, run, pairs):
    actual = [tuple(row) for row in conn.execute(
        "SELECT * FROM molecule_observations WHERE run_id=?", (run.name,))]
    poses = [tuple(row) for row in conn.execute(
        "SELECT * FROM molecule_structures WHERE json_extract(context, '$.run_id')=?", (run.name,))]
    if not actual and not poses:
        return False
    check(sorted(actual) == sorted(o for s, o in pairs) and sorted(poses) == sorted(s for s, o in pairs),
          "Partial or conflicting import already exists")
    check(all(digest(Path(s[3]).read_bytes()) == json.loads(s[6])["content_sha256"] for s in poses),
          "Existing pose content mismatch")
    return True


def recover(root, run, reference_run, admin_id, *, apply_digest=None, backup=None):
    run = run.resolve()
    marker, meta = read(run / "molecular_design_studio.json"), read(run / "metadata.json")
    with connect(root / "user_access.sqlite3") as conn:
        admin = conn.execute("SELECT id FROM users WHERE id=? AND role='admin' AND disabled=0",
                             (admin_id,)).fetchone()
    check(admin and admin_id == marker["studio_owner_id"] == meta["studio_owner_id"]
          and meta["project_id"] and marker["project_id"] == meta["project_id"]
          and marker["migration_source"] == "MN-Ligand", "Require the enabled source admin and project")
    check(run.name.startswith("mnligand-") and run.name == meta["run_id"] and meta["status"] == "completed"
          and meta["engine"] == "openvs" and read(run / "result.json")["success"] is True,
          "Not a completed OpenVS aggregate")
    check((root / "molecular_library.sqlite3").is_file(), "Missing library")
    database = MolecularDatabase(root.resolve())
    source = verified_scores(run, meta)
    with connect(database.path) as conn:
        links = references(conn, reference_run, meta, source)
        pairs = list(records(database, run, marker["workstation_name"].upper(), source, links))
        present = already_present(conn, run, pairs)
    report = dict(run=run.name, compounds=len(source["ligands"]), excluded=source["excluded"],
                  replicates=len(pairs), merged_retries=len(source["recovered"]), added=0, present=present,
                  digest=digest(encoded(pairs).encode()))
    if present or not apply_digest:
        return report
    check(apply_digest == report["digest"], "Plan changed")
    check(backup and not backup.samefile(database.path), "Require separate pre-import snapshot")
    with connect(backup) as conn:
        check(conn.execute("PRAGMA quick_check").fetchone()[0] == "ok"
              and references(conn, reference_run, meta, source) == links
              and not already_present(conn, run, pairs), "Invalid recovery snapshot")
    for path, sha in source["poses"].values():
        content = path.read_bytes()
        check(digest(content) == sha, "Pose changed after planning")
        database._store_file(path.name, content)
    with connect(database.path, "rw") as conn, conn:
        conn.execute("BEGIN IMMEDIATE")
        check(references(conn, reference_run, meta, source) == links and not already_present(conn, run, pairs),
              "Reference or import changed during recovery")
        conn.executemany("INSERT INTO molecule_structures VALUES (?,?,?,?,?,?,?,?)", (s for s, o in pairs))
        conn.executemany("INSERT INTO molecule_observations VALUES (?,?,?,?,?,?,?,?)", (o for s, o in pairs))
    return dict(report, added=len(pairs), present=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True, help="Studio database directory")
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--reference-run", required=True, help="Registered docking run for the same inputs")
    parser.add_argument("--admin-id", required=True)
    parser.add_argument("--apply-digest")
    parser.add_argument("--backup", type=Path)
    print(encoded(recover(**vars(parser.parse_args()))))


if __name__ == "__main__":
    main()
