"""Pull verified import histories for replicated groups from their original workstation.

Only the revision travels in ordinary group metadata. Original uploads use the
same content-addressed store as local imports. No alternate source paths or
second archive are kept. Row visibility stays with MolecularDatabase.
"""
from contextlib import closing
import hashlib
import json
import logging
from pathlib import Path
import re
import sqlite3

from . import molecule_imports
from .cluster import config, transport
from .molecular_database import MolecularDatabase
from .screening_sync import _allowed

FEATURE = "dataset-import-history.v1"
_PAGE = 128
_CHUNK = 4 * 1024**2
_LOG = logging.getLogger(__name__)


def _header(row):
    # Absolute paths belong only to the owner's workstation.
    return {**dict(row), "source_path": bool(row["source_path"])}


def _revision(batch, rows):
    state = hashlib.sha256()

    def add(item):
        state.update(json.dumps(item, sort_keys=True, separators=(",", ":"), allow_nan=False).encode())
        state.update(b"\n")

    add(batch)
    for row in rows:
        add(dict(row))
    return state.hexdigest()


def manifest(connection, group):
    result = {}
    for batch in connection.execute("SELECT * FROM molecule_import_batches WHERE group_id=?", (group,)):
        rows = connection.execute("SELECT * FROM molecule_import_rows WHERE batch_id=? ORDER BY row_number",
                                  (batch["id"],))
        result[batch["id"]] = _revision(_header(batch), rows)
    return result


def reconcile(connection, group, prior, incoming):
    """Invalidate only mirrored batches whose source changed or was removed."""
    if not isinstance(incoming, dict) or any(
            not re.fullmatch(r"import-batch-[a-zA-Z0-9_-]{1,100}", key)
            or not isinstance(digest, str) or not re.fullmatch("[a-f0-9]{64}", digest)
            for key, digest in incoming.items()):
        raise ValueError("Invalid dataset import inventory")
    for key, digest in prior.items():
        if incoming.get(key) != digest:
            connection.execute("DELETE FROM molecule_import_batches WHERE group_id=? AND id=?", (group, key))


def _read(database):
    conn = sqlite3.connect(database.path.resolve().as_uri() + "?mode=ro", uri=True, timeout=15)
    conn.row_factory = sqlite3.Row
    conn.execute("BEGIN")
    return closing(conn)


def page(actor, batch_id, kind, number, *, database=None):
    if not _allowed(actor):
        raise PermissionError("Dataset synchronization is disabled")
    database = database or MolecularDatabase()
    with _read(database) as conn:
        batch = conn.execute("""
            SELECT b.* FROM molecule_import_batches b JOIN molecule_groups g ON g.id=b.group_id
            WHERE b.id=? AND json_extract(g.origin,'$._replica_node') IS NULL
              AND NOT coalesce(json_extract(g.origin,'$.project_deleted'),0)
        """, (batch_id,)).fetchone()
        if not batch or number < 0:
            raise ValueError("No locally owned import")
        if kind == "rows" and number * _PAGE < molecule_imports.MAX_ROWS:
            rows = conn.execute("SELECT * FROM molecule_import_rows WHERE batch_id=? ORDER BY row_number LIMIT ? OFFSET ?",
                                (batch_id, _PAGE, number * _PAGE))
            return dict(header=_header(batch), rows=[dict(r) for r in rows],
                        count=conn.execute("SELECT count(*) FROM molecule_import_rows WHERE batch_id=?",
                                           (batch_id,)).fetchone()[0])
        if kind != "source" or not batch["source_path"]:
            raise ValueError("No retained upload")
        path = database._import_source_path(batch["source_name"], batch["source_sha256"])
        if (Path(batch["source_path"]).name != path.name or not path.is_file()
                or not number * _CHUNK <= path.stat().st_size <= molecule_imports.MAX_BYTES):
            raise ValueError("Invalid upload reference")
        with path.open("rb") as stream:
            stream.seek(number * _CHUNK)
            return stream.read(_CHUNK)


def _source(database, header, fetch):
    if not header["source_path"]:
        return ""
    sha = header["source_sha256"]
    name = header["source_name"]
    path = database._import_source_path(name, sha)
    if path.is_file() and path.stat().st_size <= molecule_imports.MAX_BYTES:
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() == sha:
                return str(path)
    content = bytearray()
    while len(content) <= molecule_imports.MAX_BYTES:
        block = fetch("source", len(content) // _CHUNK)
        if not isinstance(block, bytes) or len(block) > _CHUNK:
            raise ValueError("Invalid upload chunk")
        content.extend(block)
        if len(block) < _CHUNK:
            break
    if len(content) > molecule_imports.MAX_BYTES or hashlib.sha256(content).hexdigest() != sha:
        raise ValueError("Source upload checksum mismatch")
    return str(database._store_import_source(name, content))


def _pull(database, node, group, original, batch_id, revision, fetch):
    part = fetch("rows", 0)
    header, count = part["header"], part["count"]
    if (header["group_id"] != original or header["id"] != batch_id
            or type(header["source_path"]) is not bool or type(count) is not int
            or not re.fullmatch("[a-f0-9]{64}", header["source_sha256"])
            or not 0 <= count <= molecule_imports.MAX_ROWS
            or Path(header["source_name"]).name != header["source_name"]):
        raise ValueError("Wrong upload identity")
    rows = []
    for i in range(max(1, (count + _PAGE - 1) // _PAGE)):
        if i:
            part = fetch("rows", i)
        if (part["header"] != header or part["count"] != count
                or len(part["rows"]) != min(count - len(rows), _PAGE)
                or any(r["batch_id"] != batch_id for r in part["rows"])):
            raise ValueError("Incomplete import history")
        rows.extend(part["rows"])
    if _revision(header, rows) != revision:
        raise ValueError("Import history changed during transfer")
    source = _source(database, header, fetch)
    with database.connection() as conn:
        conn.execute("BEGIN IMMEDIATE")
        current = conn.execute("SELECT origin FROM molecule_groups WHERE id=?", (group,)).fetchone()
        origin = json.loads(current[0]) if current else {}
        if (origin.get("_replica_node") != node or origin.get("_replica_group") != original
                or origin.get("_replica_imports", {}).get(batch_id) != revision or origin.get("project_deleted")):
            raise ValueError("Source dataset changed during transfer")
        existing = conn.execute("SELECT group_id FROM molecule_import_batches WHERE id=?", (batch_id,)).fetchone()
        if existing:
            if existing[0] != group:
                raise ValueError("Import identity collision")
            return
        batch = dict(header, group_id=group, source_path=source)
        for table, records in (("molecule_import_batches", [batch]), ("molecule_import_rows", rows)):
            fields = [r[1] for r in conn.execute(f"PRAGMA table_info({table})")]
            conn.executemany(f"INSERT INTO {table} VALUES ({','.join('?' for _ in fields)})",
                             ([r[field] for field in fields] for r in records))


def sync_peer(peer, *, database=None):
    node = peer["id"]
    if not _allowed(node):
        return
    database = database or MolecularDatabase()
    if not database.path.is_file():
        return
    with _read(database) as conn:
        pending = conn.execute("""
            SELECT g.id, json_extract(g.origin,'$._replica_group'), history.key, history.value, b.source_path
            FROM molecule_groups g JOIN json_each(g.origin,'$._replica_imports') history
            LEFT JOIN molecule_import_batches b ON b.group_id=g.id AND b.id=history.key
            WHERE json_extract(g.origin,'$._replica_node')=?
              AND NOT coalesce(json_extract(g.origin,'$.project_deleted'),0)
        """, (node,)).fetchall()
    for group, original, key, revision, saved in pending:
        if saved is not None and (not saved or Path(saved).is_file()):
            continue

        def fetch(kind, number):
            return transport.node_request(f"/peer/dataset-imports/{key}/{kind}/{number}",
                                          base_url=peer["url"], raw=kind == "source", timeout=30)
        try:
            _pull(database, node, group, original, key, revision, fetch)
        except (sqlite3.Error, KeyError, TypeError, OSError, ValueError, transport.ClusterUnavailable):
            _LOG.exception("Could not verify dataset import on this workstation. Will retry after synchronization.")
