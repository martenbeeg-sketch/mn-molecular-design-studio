"""Invalidate browser snapshots on real data edits, not unrelated SQL bookkeeping."""
from __future__ import annotations

TABLES = (
    "molecules", "molecule_groups", "molecule_members", "molecule_sources", "molecule_structures",
    "molecule_observations", "molecule_evaluations", "complex_review_annotations", "complex_reference_contexts",
    "entity_names", "entity_name_details", "dataset_project_links",
)


def install_schema(connection):
    connection.execute("CREATE TABLE IF NOT EXISTS molecular_browser_revision (singleton INTEGER PRIMARY KEY CHECK(singleton=1), revision INTEGER NOT NULL)")
    connection.execute("INSERT OR IGNORE INTO molecular_browser_revision VALUES (1,0)")
    # Keep one counter per affected molecule, independent of local vs peer capture.
    # The generation separates independently initialized libraries.
    connection.execute("CREATE TABLE IF NOT EXISTS molecular_browser_changes "
                       "(molecule_id TEXT PRIMARY KEY, version INTEGER NOT NULL) WITHOUT ROWID")
    connection.execute("INSERT OR IGNORE INTO molecular_browser_changes VALUES ('', random())")
    present = {row[0] for row in connection.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    for table in TABLES:
        if table not in present:
            continue
        columns = [row[1] for row in connection.execute(f'PRAGMA table_info("{table}")')]
        changed = " OR ".join(f'OLD."{column}" IS NOT NEW."{column}"' for column in columns)
        for action in ("insert", "update", "delete"):
            condition = " WHEN " + changed if action == "update" else ""
            connection.execute(f'CREATE TRIGGER IF NOT EXISTS browser_revision_v1_{table}_{action} '
                f'AFTER {action.upper()} ON "{table}"{condition} BEGIN '
                "UPDATE molecular_browser_revision SET revision=revision+1 WHERE singleton=1; END")
            if table not in {"molecules", "molecule_members", "molecule_sources", "molecule_structures",
                              "molecule_observations", "molecule_evaluations"}:
                continue
            field = "id" if table == "molecules" else "molecule_id"
            row = "OLD" if action == "delete" else "NEW"
            bump = ("INSERT INTO molecular_browser_changes SELECT {},1 WHERE {} "
                    "ON CONFLICT(molecule_id) DO UPDATE SET version=version+1; ")
            sql = bump.format(f"{row}.{field}", "1")
            if action == "update":
                sql += bump.format(f"OLD.{field}", f"OLD.{field} IS NOT NEW.{field}")
            connection.execute(f'CREATE TRIGGER IF NOT EXISTS browser_changes_v1_{table}_{action} '
                               f'AFTER {action.upper()} ON "{table}"{condition} BEGIN {sql}END')


def generation(connection):
    """Read-only databases created before change tracking can still be browsed."""
    if not connection.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='molecular_browser_changes'").fetchone():
        return None
    row = connection.execute("SELECT version FROM molecular_browser_changes WHERE molecule_id=''").fetchone()
    return row[0] if row else None


def revision(connection):
    if not connection.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='molecular_browser_revision'").fetchone():
        return None
    row = connection.execute("SELECT revision FROM molecular_browser_revision WHERE singleton=1").fetchone()
    return row[0] if row else None
