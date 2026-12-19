"""Synchronise registered screening analyses between authenticated Studio peers.

Only the parent workstation publishes. Each authenticated page contains rows,
never a SQLite file or a path to load. Rebuild a local index before exposing it.
"""
from __future__ import annotations

from contextlib import closing
import hashlib
import json
import logging
from pathlib import Path
import re
import sqlite3
import time
import uuid

from . import auth, screening_index as index
from .cluster import config, transport
from .runtime import app_home

FEATURE = "screening-analyses.v1"
_PAGE = 256
_MAX_BYTES = 2 * 1024 * 1024
_LOG = logging.getLogger(__name__)


def _encoded(rows):
    return json.dumps(rows, separators=(",", ":"), ensure_ascii=False, allow_nan=False, sort_keys=True).encode()


def _digest(rows):
    data = _encoded(rows)
    if len(data) > _MAX_BYTES:
        raise ValueError("Screening page exceeds transfer limit")
    return hashlib.sha256(data).hexdigest()


def page_hashes(db):
    cursor = db.execute("SELECT * FROM candidates ORDER BY rowid")
    pages = []
    while rows := cursor.fetchmany(_PAGE):
        pages.append(_digest(rows))
    return pages


def _entry(item, facts):
    entry = dict(run=item.run, title=item.title, owner=item.owner, project=item.project,
                 signature=item.signature, kind=item.kind, facts=facts)
    if not item.files:
        entry["retained"] = True
    return entry


def _allowed(actor):
    settings = config.load()
    if settings.get("mode") != "peer" or actor not in {p["id"] for p in settings["peers"]}:
        raise PermissionError("Unknown screening peer")
    return settings.get("share_molecular_database", True)


def inventory(actor):
    items = []
    if _allowed(actor):
        root = app_home() / "database"
        ready, _, evidence = index.campaigns(root, {"role": "admin"}, {}, include_peers=False)
        items = [_entry(item, facts) for item, facts in ready + evidence]
    return {"node": config.identity(), "items": items}


def read_page(actor, run, signature, number):
    if number < 0 or not _allowed(actor):
        raise PermissionError("Database sharing is disabled")
    ready, _, evidence = index.campaigns(app_home() / "database", {"role": "admin"}, {}, include_peers=False)
    item = next((item for item, _ in ready + evidence if item.run == run and item.signature == signature), None)
    if not item or not re.fullmatch(r"[a-zA-Z0-9_-]+", run):
        raise LookupError("Screening publication changed")
    with index._open(item) as db:
        index._check(db, item)
        rows = [list(row) for row in db.execute(
            "SELECT * FROM candidates WHERE rowid>? ORDER BY rowid LIMIT ?", (number * _PAGE, _PAGE))]
    return {"node": config.identity(), "rows": rows}


def _item(root, node, entry):
    run, signature, facts = entry["run"], entry["signature"], entry["facts"]
    if (not re.fullmatch(r"[a-zA-Z0-9_-]{1,160}", run) or not re.fullmatch("[a-f0-9]{64}", signature)
            or not entry["owner"] or entry["kind"] not in {"redocking", "contacts", "paired"}
            or not all(isinstance(entry[k], str) for k in ("project", "owner", "title"))
            or not isinstance(facts.get("pages"), list) or not 0 < facts["expected"] <= 10_000_000
            or len(facts["pages"]) != (facts["expected"] + _PAGE-1) // _PAGE
            or not all(re.fullmatch("[a-f0-9]{64}", v) for v in facts["pages"])):
        raise ValueError("Invalid screening publication")
    folder = Path(root) / "screening" / "peers" / str(uuid.UUID(node))
    # Bind the materialized file to its owner and ACL as well as its contents.
    stamp = hashlib.sha256(_encoded({k: v for k, v in entry.items() if k != "retained"})).hexdigest()
    return index.Campaign(Path(run), folder / (stamp + ".sqlite3"), entry["owner"], entry["project"],
                          entry["title"], (), signature, entry["kind"], peer=node)


def _validate_rows(rows, digest, expected):
    if not isinstance(rows, list) or len(rows) != expected or _digest(rows) != digest:
        raise ValueError("Incomplete or corrupt screening page")
    for row in rows:
        if (len(row) != 8 or not all(isinstance(v, str) or (i == 2 and v is None) for i, v in enumerate(row))
                or not row[0] or not row[1] or not row[3]
                or not isinstance(json.loads(row[6]), dict) or not isinstance(json.loads(row[7]), dict)):
            raise ValueError("Invalid screening result row")


def _pull(item, facts, fetch, deadline):
    if index.summary(item):
        return True
    partial = item.index.with_suffix(".partial")
    with closing(sqlite3.connect(partial)) as db:
        partial.chmod(0o600)
        if not db.execute("SELECT 1 FROM sqlite_master WHERE name='candidates'").fetchone():
            db.executescript(index._SCHEMA)
        received = db.execute("SELECT COUNT(*) FROM candidates").fetchone()[0]
        for number in range((received + _PAGE-1) // _PAGE, len(facts["pages"])):
            if time.monotonic() > deadline:
                return False
            page = fetch(f"/peer/screening/{item.run}/{item.signature}/{number}")
            if page["node"] != item.peer:
                raise ValueError("Wrong screening workstation")
            _validate_rows(page["rows"], facts["pages"][number], min(_PAGE, facts["expected"]-number*_PAGE))
            with db:
                db.executemany("INSERT INTO candidates VALUES (?,?,?,?,?,?,?,?)", page["rows"])
        if page_hashes(db) != facts["pages"]:
            raise ValueError("Screening receipt does not match transferred results")
        with db:
            db.execute("CREATE INDEX IF NOT EXISTS by_compound ON candidates(compound, smiles)")
            db.execute("INSERT OR REPLACE INTO receipt VALUES (?,?)", (item.signature, json.dumps(facts)))
    partial.replace(item.index)
    return True


def sync_peer(peer, *, seconds=4):
    """Refresh the peer's inventory first. Withdrawn or incomplete runs are inaccessible."""
    if not _allowed(peer["id"]):
        return

    def fetch(path):
        return transport.node_request(path, base_url=peer["url"], timeout=12)

    response = fetch("/peer/screening")
    if response["node"] != peer["id"] or not isinstance(response["items"], list):
        raise ValueError("Screening source mismatch")
    root = app_home() / "database"
    folder = root / "screening" / "peers" / str(uuid.UUID(peer["id"]))
    items = [(_item(root, peer["id"], entry), entry["facts"]) for entry in response["items"]]
    if not items and not folder.exists():
        return
    folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    inventory_path = folder / "inventory.json"
    if not inventory_path.is_file() or index._json(inventory_path) != response:
        config.atomic_json(inventory_path, response)
    active = {item.index.stem for item, _ in items}
    for path in folder.iterdir():
        if path.suffix in (".sqlite3", ".partial") and path.stem not in active and re.fullmatch("[a-f0-9]{64}", path.stem):
            path.unlink(missing_ok=True)
    deadline = time.monotonic() + seconds
    for item, facts in items:
        try:
            if not _pull(item, facts, fetch, deadline):
                break
        except (ValueError, KeyError, TypeError, sqlite3.Error):
            item.index.with_suffix(".partial").unlink(missing_ok=True)
            _LOG.exception("Cannot verify screening publication %s on %s", item.run, item.peer)


def visible_replicas(root, user, filters):
    """Require a matching, visible job in the local coordinator on every browser read."""
    if Path(root).resolve() != (app_home() / "database").resolve() or not (root / "screening/peers").is_dir():
        return
    settings = config.load()
    catalog = config.home() / "coordinator.sqlite3"
    if not catalog.is_file() or settings.get("mode") != "peer" or not settings.get("share_molecular_database", True):
        return
    projects = auth.accessible_project_ids(user) if user.get("role") != "admin" else []
    with closing(sqlite3.connect(catalog.as_uri() + "?mode=ro", uri=True, timeout=2)) as db:
        db.row_factory = sqlite3.Row
        for peer in settings["peers"]:
            node = peer["id"]
            file = root / "screening/peers" / str(uuid.UUID(node)) / "inventory.json"
            if not file.is_file():
                continue
            payload = index._json(file)
            if payload["node"] != node:
                continue
            for entry in payload["items"]:
                item = _item(root, node, entry)
                if filters.get("project_id") and item.project != filters["project_id"]:
                    continue
                if filters.get("scope") == "mine" and (item.project or item.owner != user["id"]):
                    continue
                job = db.execute("""SELECT owner_id,project_id,data_state,json_extract(payload,'$.status') AS status,
                    json_extract(payload,'$.hidden') AS hidden FROM jobs
                    WHERE node_id=? AND local_ref=?""", (node, "campaign/" + item.run)).fetchone()
                if job and (job["owner_id"], job["project_id"] or "") != (item.owner, item.project):
                    continue
                if job and (job["hidden"] or job["status"] != "completed"):
                    continue
                if (not job or job["data_state"] != "present") and entry.get("retained") is not True:
                    continue
                if not job:
                    job = dict(owner_id=item.owner, project_id=item.project)
                if user.get("role") != "admin" and not auth.job_in_scope(dict(job), user["id"], projects):
                    continue
                info = index.summary(item)
                if info and info == entry["facts"]:
                    yield item, info
