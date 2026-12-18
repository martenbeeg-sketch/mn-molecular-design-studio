"""Narrow, set-based removal of accidental automatic bulk-run indexing.

Callers must back up the Database and preserve external results/pose archives
before applying this maintenance operation. This module never deletes files.
"""
from __future__ import annotations

from collections import Counter
import csv
import json
from pathlib import Path

from mn_molecular_design_studio.molecular_database import MolecularDatabase, _now


# Keep canonical identities if any collection, review or import still needs them.
_UNREFERENCED = """
    NOT EXISTS(SELECT 1 FROM molecule_members WHERE molecule_id=molecules.id)
    AND NOT EXISTS(SELECT 1 FROM molecule_sources WHERE molecule_id=molecules.id)
    AND NOT EXISTS(SELECT 1 FROM molecule_structures WHERE molecule_id=molecules.id)
    AND NOT EXISTS(SELECT 1 FROM molecule_observations WHERE molecule_id=molecules.id)
    AND NOT EXISTS(SELECT 1 FROM molecule_import_rows WHERE molecule_id=molecules.id)
    AND NOT EXISTS(SELECT 1 FROM complex_review_annotations WHERE subject_id=molecules.id)
    AND NOT EXISTS(SELECT 1 FROM complex_reference_contexts
                   WHERE source_molecule_id=molecules.id OR reference_molecule_id=molecules.id)
"""


def _training_scores(references, parent_run, owner_id, project_id):
    from .runtime import runs_root
    from .workspace import STUDIO_SOURCE_ID

    scores = {}
    for task, run in references:
        path = runs_root() / task / run
        if task != "ligand-docking" or path.resolve() != path or not parent_run:
            raise ValueError("Select local training workers from one campaign.")
        meta = json.loads((path / "metadata.json").read_text())
        marker = json.loads((path / "molecular_design_studio.json").read_text())
        parent = Path(meta.get("active_learning_parent_run") or "")
        if (parent.name != parent_run or parent.parent.name != "campaign" or not meta.get("active_learning_round")
                or meta.get("status") != "completed" or meta.get("run_id") != run or meta.get("task_group") != task
                or marker.get("application") != STUDIO_SOURCE_ID or marker.get("studio_owner_id") != owner_id
                or marker.get("project_id") != project_id or not (path / "result.json").is_file()):
            raise ValueError("Training campaign, owner, project or completion mismatch.")
        with (path / "artifacts/docking_scores.csv").open(newline="", encoding="utf-8-sig") as stream:
            scores[run] = Counter(json.dumps(row, sort_keys=True) for row in csv.DictReader(stream))
        if not scores[run]:
            raise ValueError("Missing original training scores.")
    return scores


def _verify_training(c, scores):
    actual = {run: Counter() for run in scores}
    for run, row in c.execute("""
        SELECT o.run_id,json_extract(o.context,'$.row') FROM cleanup_sources s
        JOIN molecule_groups g ON g.id=s.group_id
        JOIN molecules m ON m.id=s.molecule_id
        JOIN molecule_observations o ON o.molecule_id=s.molecule_id AND o.group_id=s.group_id
        WHERE json_extract(g.origin,'$.collection_kind')='inputs' AND json_extract(g.origin,'$.type')='job'
          AND m.type='small_molecule' AND o.run_id=json_extract(s.provenance,'$.run_id')
          AND json_extract(o.context,'$.run_id')=o.run_id AND json_extract(o.context,'$.task_group')='ligand-docking'
          AND json_extract(o.context,'$.saved_selection') IS NOT 1
        """):
        actual[run][json.dumps(json.loads(row or "null"), sort_keys=True)] += 1
    if actual != scores:
        raise ValueError("Training observations do not match the saved score tables.")
    expected = sum(sum(rows.values()) for rows in scores.values())
    for table in ("molecule_members", "molecule_sources", "molecule_observations",
                  "molecule_structures", "molecule_import_rows"):
        rows, unique = c.execute(f"SELECT count(*),count(DISTINCT molecule_id) FROM {table} "
                                 "WHERE molecule_id IN (SELECT molecule_id FROM cleanup_pairs)").fetchone()
        required = 0 if table in ("molecule_structures", "molecule_import_rows") else expected
        if rows != required or unique != required:
            raise ValueError("Training identities were reused or have additional saved data. Nothing was removed.")


def remove_automatic_bulk_records(references, user, *, owner_id, project_id="", database=None, dry_run=True,
                                  training_parent=None, expected_count=None):
    from mn_molecular_design_studio.auth import require_job_access
    require_job_access(user, {"owner_id": owner_id, "project_id": project_id})
    references = sorted(set(tuple(str(part) for part in reference) for reference in references))
    if not references or any(len(r) != 2 or any(not p or p in {".", ".."} or "/" in p or "\\" in p for p in r) for r in references):
        raise ValueError("Provide explicit job references for this campaign.")
    training = None
    if expected_count is not None and not training_parent:
        raise ValueError("Specify the training campaign to check the expected count.")
    if training_parent is not None:
        if user.get("role") != "admin":
            raise PermissionError("An administrator must review training cleanup.")
        scores = _training_scores(references, training_parent, owner_id, project_id)
        training = {run: sum(rows.values()) for run, rows in scores.items()}
        if expected_count != sum(training.values()):
            raise ValueError("Training count changed. Check the original Results before retrying.")
    database = database or MolecularDatabase()
    if training is not None and not dry_run:
        from .database_actions_ui import read_only_workspace
        if read_only_workspace():
            raise PermissionError("This preview cannot change training records.")
    with database.connection() as c:
        c.execute("CREATE TEMP TABLE cleanup_runs (task TEXT,run TEXT,PRIMARY KEY(task,run)) WITHOUT ROWID")
        c.executemany("INSERT INTO cleanup_runs VALUES (?,?)", references)
        c.execute("CREATE TEMP TABLE cleanup_sources AS SELECT s.* FROM molecule_sources s "
                  "JOIN molecule_groups g ON g.id=s.group_id JOIN cleanup_runs r "
                  "ON r.task=json_extract(s.provenance,'$.task_group') AND r.run=json_extract(s.provenance,'$.run_id') "
                  "WHERE json_extract(s.provenance,'$.saved_selection') IS NOT 1 "
                  "AND json_extract(g.origin,'$._replica_node') IS NULL AND g.owner_id=? AND g.project_id=?",
                  (owner_id, project_id))
        if training is not None:
            # Training workers also recorded the common receptor under the same run ID.
            # Never include those sources or any explicit selections in the plan.
            c.execute("""DELETE FROM cleanup_sources WHERE molecule_id NOT IN
                         (SELECT id FROM molecules WHERE type='small_molecule')
                         OR group_id NOT IN (SELECT id FROM molecule_groups
                           WHERE json_extract(origin,'$.collection_kind')='inputs')""")
        groups = [r[0] for r in c.execute("SELECT DISTINCT group_id FROM cleanup_sources")]
        for group in groups:
            database.group(group, user, write=True)
        c.execute("CREATE TEMP TABLE cleanup_pairs (group_id TEXT,molecule_id TEXT,PRIMARY KEY(group_id,molecule_id)) WITHOUT ROWID")
        c.execute("INSERT INTO cleanup_pairs SELECT DISTINCT group_id,molecule_id FROM cleanup_sources")
        result = {"run_count": len(references), "automatic_sources": c.execute("SELECT count(*) FROM cleanup_sources").fetchone()[0],
                  "affected_entries": c.execute("SELECT count(*) FROM cleanup_pairs").fetchone()[0],
                  "dry_run": dry_run, "preserved_saved_selections": True}
        if training is not None:
            result["training_by_run"] = training
            if result["affected_entries"] == 0:
                return result
            _verify_training(c, scores)
        if dry_run:
            return result
        c.execute("DELETE FROM molecule_sources WHERE source_key IN (SELECT source_key FROM cleanup_sources)")
        for table in ("molecule_observations", "molecule_structures"):
            removed = c.execute(f"DELETE FROM {table} WHERE (group_id,molecule_id) IN (SELECT group_id,molecule_id FROM cleanup_pairs) "
                "AND json_extract(context,'$.saved_selection') IS NOT 1 AND EXISTS "
                "(SELECT 1 FROM cleanup_runs r WHERE r.task=json_extract(context,'$.task_group') AND r.run=json_extract(context,'$.run_id'))").rowcount
            result["removed_" + table.removeprefix("molecule_")] = removed
        c.execute("CREATE TEMP TABLE cleanup_members AS SELECT m.group_id,m.molecule_id FROM molecule_members m "
                  "JOIN cleanup_pairs p ON p.group_id=m.group_id AND p.molecule_id=m.molecule_id "
                  "JOIN molecule_groups g ON g.id=m.group_id WHERE json_extract(g.origin,'$.type')='job' "
                  "AND (json_extract(g.origin,'$.collection_kind')='inputs' OR EXISTS "
                  "(SELECT 1 FROM cleanup_runs r WHERE r.task=json_extract(g.origin,'$.task_group') AND r.run=json_extract(g.origin,'$.run_id'))) "
                  "AND json_extract(g.origin,'$.collection_kind') IS NOT 'curated' "
                  "AND NOT EXISTS(SELECT 1 FROM molecule_sources s WHERE s.group_id=m.group_id AND s.molecule_id=m.molecule_id) "
                  "AND NOT EXISTS(SELECT 1 FROM molecule_structures s WHERE s.group_id=m.group_id AND s.molecule_id=m.molecule_id) "
                  "AND NOT EXISTS(SELECT 1 FROM molecule_observations o WHERE o.group_id=m.group_id AND o.molecule_id=m.molecule_id)")
        result["removed_members"] = c.execute("DELETE FROM molecule_members WHERE (group_id,molecule_id) IN (SELECT group_id,molecule_id FROM cleanup_members)").rowcount
        # Chemical identities shared with any curated group, import report or
        # unrelated job survive. Only affected, fully unreferenced identities go.
        result["removed_identities"] = c.execute(
            "DELETE FROM molecules WHERE id IN (SELECT molecule_id FROM cleanup_pairs) AND " + _UNREFERENCED
        ).rowcount
        if training is not None and (result["removed_structures"] or any(
                result[key] != expected_count for key in ("removed_observations", "removed_members", "removed_identities"))):
            raise ValueError("Training cleanup counts changed. Rolling back.")
        for group in groups:
            c.execute("UPDATE molecule_groups SET updated_at=? WHERE id=?", (_now(), group))
        return result


def capture_bulk_deletions(replica, *, database=None, node_id):
    """Publish existing replica entry tombstones with one clock allocation.

    Avoid recapturing hundreds of thousands of removed molecules. Never create
    records for entries that have not previously entered peer replication.
    """
    database = database or MolecularDatabase()
    with replica.db() as peer, database.connection() as c:
        removed = []
        for row in peer.execute("SELECT key,value FROM records WHERE kind='molecule_entry' AND author=? AND value!='null'", (node_id,)):
            value = json.loads(row["value"])
            if value and not c.execute("SELECT 1 FROM molecule_members WHERE group_id=? AND molecule_id=?",
                                      (value["group_id"], value["molecule"]["id"])).fetchone():
                removed.append(row["key"])
        maximum = peer.execute("SELECT coalesce(max(counter),0),coalesce(max(seq),0) FROM records").fetchone()
        clock = replica.state("clock", 0)
        counter, seq = max(maximum[0], int(clock)), maximum[1]
        peer.executemany("INSERT OR REPLACE INTO records VALUES (?, 'molecule_entry', ?, ?, 'null', ?)",
                         [(key, node_id, counter + i, seq + i) for i, key in enumerate(removed, 1)])
        peer.execute("INSERT OR REPLACE INTO state VALUES ('clock',?)", (str(counter + len(removed)),))
    return len(removed)
