"""Audit or retain pre-portability structures on their source workstation."""
import argparse
from contextlib import closing
import hashlib
import json
from pathlib import Path
import sqlite3

from mn_molecular_design_studio.molecular_database import MolecularDatabase


def scan(database, conn):
    rows = conn.execute("""
        SELECT s.id,s.path,s.context,s.group_id,g.owner_id,g.project_id
        FROM molecule_structures s JOIN molecule_groups g ON s.group_id=g.id
        WHERE json_extract(g.origin,'$._replica_node') IS NULL
          AND json_extract(s.context,'$._replica_node') IS NULL
          AND json_extract(s.context,'$.portable') IS NOT 1 ORDER BY s.id
    """)
    result = []
    for row in rows:
        path = Path(row["path"])
        content = database._verified_structure_content(row, path)
        result.append((dict(row), hashlib.sha256(content).hexdigest()))
    return result


def retain(folder, *, backup=None, apply_digest=None):
    if not (folder / "molecular_library.sqlite3").is_file():
        raise FileNotFoundError("Missing library")
    database = MolecularDatabase(folder.resolve())
    with closing(sqlite3.connect(database.path.as_uri() + "?mode=ro", uri=True)) as conn:
        conn.row_factory = sqlite3.Row
        rows = scan(database, conn)
    digest = hashlib.sha256(json.dumps(rows, sort_keys=True).encode()).hexdigest()
    report = {"structures": len(rows), "digest": digest, "retained": 0}
    if not rows or not apply_digest:
        return report
    if digest != apply_digest or not backup or backup.samefile(database.path):
        raise ValueError("An unchanged plan and separate verified snapshot are required.")
    with closing(sqlite3.connect(backup.resolve().as_uri() + "?mode=ro", uri=True)) as conn:
        conn.row_factory = sqlite3.Row
        if conn.execute("PRAGMA quick_check").fetchone()[0] != "ok" or scan(database, conn) != rows:
            raise ValueError("The snapshot does not match the reviewed structures.")
    changes = []
    for row, sha in rows:
        path = Path(row["path"])
        data = database._verified_structure_content(row, path)
        if hashlib.sha256(data).hexdigest() != sha:
            raise ValueError("Source changed during retention")
        dest = database._store_file(path.name, data)
        context = dict(json.loads(row["context"]), portable=True, portable_sha256=sha)
        changes.append((str(dest), json.dumps(context, sort_keys=True), row["id"]))
    with closing(sqlite3.connect(database.path.as_uri() + "?mode=rw", uri=True, timeout=30)) as conn, conn:
        conn.row_factory = sqlite3.Row
        conn.execute("BEGIN IMMEDIATE")
        if scan(database, conn) != rows:
            raise ValueError("Library changed during retention")
        conn.executemany("UPDATE molecule_structures SET path=?,context=? WHERE id=?", changes)
    return dict(report, retained=len(changes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Studio database directory")
    parser.add_argument("--backup", type=Path)
    parser.add_argument("--apply-digest")
    print(json.dumps(retain(**vars(parser.parse_args()))))
