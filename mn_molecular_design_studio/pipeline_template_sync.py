"""Portable template records for the trusted workstation journal.

The audience index is the same one used by the local gallery. No remote
record supplies a filesystem path. A deletion stays in the journal so an
offline peer cannot re-import an old publication from its JSON file.
"""
from __future__ import annotations

import fcntl
import hashlib
import json
import logging
import os
import re
from contextlib import contextmanager

from .cluster import config

KIND = "pipeline_template"
FEATURE = "pipeline-templates.v1"
_HASH = r"[a-f0-9]{64}"
_ID = r"[a-f0-9]{32}"


def enabled():
    from . import auth

    return (config.is_peer() and not auth.is_development_mode()
            and os.getenv("MDS_READ_ONLY_PREVIEW") != "1"
            and os.getenv("MDS_API_BASE_URL", "").rstrip("/") != "http://127.0.0.1:1")


def first_sequence(replica):
    """Bound a one-time catch-up for clients upgrading from an older release."""
    with replica.db() as db:
        rows = db.execute("SELECT seq FROM records WHERE key GLOB ?", (KIND + ":*",))
        return min((row[0] for row in rows), default=None)


def _prefix(root):
    if root.name == "shared-templates":
        return KIND + ":lab:"
    if root.name == "templates":
        # Old personal templates used a hash of both account and project.
        return KIND + ":legacy:" + root.parent.name + ":"
    return f"{KIND}:{root.parent.name}:{root.name}:"


def _portable(key, record):
    """Check identity and keep only the fields needed to open a fresh copy."""
    from . import pipeline_graph as graphs, pipeline_template_library as library

    parts = key.split(":")
    if len(parts) == 3 and parts[:2] == [KIND, "lab"]:
        if (parts[-1] not in graphs.SHARED_TEMPLATE_STARTERS and parts[-1] not in graphs._PROTEIN_DESIGN_NAMES
                and not re.fullmatch(_ID, parts[-1])):
            raise ValueError("Invalid lab template identifier.")
    elif (len(parts) != 4 or parts[0] != KIND or parts[1] not in {"project", "personal", "legacy"}
          or not re.fullmatch(_HASH, parts[2]) or not re.fullmatch(_ID, parts[3])):
        raise ValueError("Invalid template audience or identifier.")
    if record is None:
        return None
    if not isinstance(record, dict) or record.get("id") != parts[-1]:
        raise ValueError("Template identity mismatch.")
    scope, name = parts[1], record.get("name")
    if not isinstance(name, str) or not 1 <= len(name.strip()) <= 160:
        raise ValueError("Invalid template name.")
    fields = ("created_at",) if scope == "legacy" else ("revision", "saved_at")
    if scope in {"personal", "project"}:
        fields += ("owner_id",)
    if any(not isinstance(record.get(k), str) or not record[k] or len(record[k]) > 160 for k in fields):
        raise ValueError("Invalid template metadata.")
    if scope == "personal" and library._digest(record["owner_id"]) != parts[2]:
        raise ValueError("Wrong personal template owner.")
    graph = library.preview(record["graph"])
    # Preserve the publication identity, never the ID of an author's draft.
    identifier = parts[-1]
    graph.update(id=identifier if re.fullmatch(_ID, identifier) else hashlib.sha256(identifier.encode()).hexdigest()[:32],
                 name=name)
    if scope != "legacy" and not re.fullmatch(_HASH, record["revision"]):
        # Early lab files used short revision labels. Never forward a free-form label.
        record = dict(record, revision=graphs._template_revision(graph))
    return dict(id=parts[-1], name=name, graph=graph, **{k: record[k] for k in fields})


def validate(key, value):
    try:
        if _portable(key, value) != value:
            raise ValueError("Template contains non-portable fields.")
    except (KeyError, TypeError, AttributeError, IndexError, OverflowError, RecursionError) as exc:
        raise ValueError("Invalid template record.") from exc


def _write(replica, db, key, value, *, legacy=False):
    from .cluster.replication import metadata_record_limit
    from .cluster.store import encoded

    if len(encoded(value).encode()) + 512 > metadata_record_limit(KIND):
        raise ValueError("This template is too large to synchronize.")
    # Imported copies always precede an explicit edit or withdrawal.
    replica._write(db, key, KIND, value, counter=1 if legacy else None)


def _import(replica, path, key):
    from .cluster.replication import locked

    value = _portable(key, json.loads(path.read_text(encoding="utf-8")))
    if value is None:
        raise ValueError("Empty template record.")
    with locked(), replica.db() as db:
        if not db.execute("SELECT 1 FROM records WHERE key=?", (key,)).fetchone():
            _write(replica, db, key, value, legacy=True)


def migrate_local(replica):
    """Import earlier publications without altering the originals or scanning draft data."""
    from .runtime import app_home

    marker = FEATURE + ":imported"
    if not enabled() or replica.state(marker):
        return
    root = app_home() / "pipelines"
    failed = False
    for pattern in ("shared-templates/*.json", "template-library/personal/*/*.json",
                    "template-library/project/*/*.json", "*/templates/*.json"):
        for path in root.glob(pattern):
            key = _prefix(path.parent) + path.stem
            try:
                with replica.db() as db:
                    if db.execute("SELECT 1 FROM records WHERE key=?", (key,)).fetchone():
                        continue
                _import(replica, path, key)
            except (OSError, ValueError, TypeError, LookupError, AttributeError, OverflowError, RecursionError):
                failed = True
                logging.getLogger(__name__).warning("Could not import a saved pipeline template. Will retry.")
    if not failed:
        replica.set_state(marker, True)


class Gallery:
    """Use one durable store per installation. Callers authorize the audience first."""

    def __init__(self, root):
        self.root = root
        self.prefix = _prefix(root)
        self.replica = None
        self._index = None
        if enabled():
            from .cluster.replication import Replica
            self.replica = Replica()

    @contextmanager
    def edit(self):
        if self.replica:
            from .cluster.replication import locked
            with locked():
                yield
        else:
            self.root.mkdir(parents=True, exist_ok=True)
            with (self.root / ".templates.lock").open("a") as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                yield

    def ids(self):
        ids = {p.stem for p in self.root.glob("*.json")}
        if self.replica:
            # One request-scoped snapshot for the gallery, including overrides
            # and withdrawals. Avoid opening a database for every starter card.
            with self.replica.db() as db:
                self._index = dict(db.execute("SELECT key,value FROM records WHERE key GLOB ?", (self.prefix + "*",)))
            for key, value in self._index.items():
                identifier = key.removeprefix(self.prefix)
                if value == "null":
                    ids.discard(identifier)
                else:
                    ids.add(identifier)
        return sorted(ids)

    def read(self, path):
        if not self.replica:
            return json.loads(path.read_text(encoding="utf-8"))
        key = self.prefix + path.stem
        if self._index is not None:
            value = self._index.get(key)
        else:
            with self.replica.db() as db:
                row = db.execute("SELECT value FROM records WHERE key=?", (key,)).fetchone()
                value = row[0] if row else None
        if value is None:
            _import(self.replica, path, key)
            with self.replica.db() as db:
                value = db.execute("SELECT value FROM records WHERE key=?", (key,)).fetchone()[0]
        if value == "null":
            raise FileNotFoundError("Template no longer available.")
        return json.loads(value)

    def write(self, path, record):
        if not self.replica:
            if record is None:
                path.unlink()
            else:
                config.atomic_json(path, record)
            return
        key = self.prefix + path.stem
        value = _portable(key, record)
        with self.replica.db() as db:
            _write(self.replica, db, key, value)
        self._index = None
