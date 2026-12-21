"""Private, immutable Data Browser snapshots in the trusted peer journal.

Only the list name and portable result references travel. The receiving
workstation still resolves every reference against its own visible inventory.
"""
from __future__ import annotations

import hashlib
import json
import logging
import os
import re
import sqlite3
import uuid

from .cluster import config

KIND = "browser_shortlist"
FEATURE = "browser-shortlists.v2"

# The same original identifiers are used by molecular_database_peer.apply_record.
_FIELDS = {
    "group": ("molecule_groups", "origin", "_replica_group", "peer-"),
    "structure": ("molecule_structures", "context", "_replica_structure", "peer-structure-"),
    "observation": ("molecule_observations", "context", "_replica_observation", "peer-score-"),
}
# Positions in [key, *ref] on each type of bookmark.
_LINKS = {"model": {2: "structure", 4: "group", 6: "observation"},
          "pose": {0: "observation", 2: "group", 3: "structure"}, "screen": {}, "result": {}}
_LENGTH = {"model": 8, "pose": 5, "screen": 3, "result": 1}
_OPTIONAL = {"model": {2, 5, 6, 7}, "pose": {3, 4}, "screen": set(), "result": set()}


def enabled(database):
    from . import auth
    from .runtime import app_home

    return (config.is_peer() and not auth.is_development_mode()
            and not os.getenv("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip()
            and os.getenv("MDS_READ_ONLY_PREVIEW") != "1"
            and os.getenv("MDS_API_BASE_URL", "").rstrip("/") != "http://127.0.0.1:1"
            and database.root.resolve() == (app_home() / "database").resolve())


def _prefix(user):
    if not user.get("id") or user.get("disabled"):
        raise PermissionError("Sign in to use your saved shortlists.")
    return KIND + ":" + hashlib.sha256(user["id"].encode()).hexdigest() + ":"


def _identifier(value):
    return isinstance(value, str) and 0 < len(value) <= 512 and value.isprintable() and "/" not in value and "\\" not in value


def details(project, question):
    if (not isinstance(project, str) or (project and not _identifier(project))
            or not isinstance(question, str) or len(question) > 240 or not question.isprintable()):
        raise ValueError("Check the project and enter a question of up to 240 characters.")
    return {k: v for k, v in (("project", project), ("question", question)) if v}


def validate(key, value):
    if not re.fullmatch(KIND + r":[0-9a-f]{64}:[0-9a-f]{32}", key):
        raise ValueError("Invalid shortlist identity.")
    if value is None:
        return
    if not isinstance(value, dict) or not {"name", "items"} <= value.keys() <= {"name", "items", "project", "question"}:
        raise ValueError("Invalid shortlist.")
    details(value.get("project", ""), value.get("question", ""))
    name, items = value["name"], value["items"]
    if (not isinstance(name, str) or not name.strip() or name.strip() != name or len(name) > 80
            or not name.isprintable() or not isinstance(items, list) or not items):
        raise ValueError("Invalid shortlist name or contents.")
    for item in items:
        if (not isinstance(item, list) or not item or not isinstance(item[0], str)
                or item[0] not in _LENGTH or len(item) != _LENGTH[item[0]] + 1):
            raise ValueError("Invalid shortlist reference.")
        kind, *fields = item
        for i, field in enumerate(fields):
            if field in (None, "") and i in _OPTIONAL[kind]:
                continue
            if i in _LINKS[kind]:
                if (not isinstance(field, list) or len(field) != 2 or not _identifier(field[1])
                        or not isinstance(field[0], str) or str(uuid.UUID(field[0])) != field[0]):
                    raise ValueError("Invalid source workstation or record.")
            elif not _identifier(field):
                raise ValueError("Invalid shortlist identifier.")


def _originals(database, picks):
    """Batch the lookups, including models stored in another result's group."""
    wanted = {kind: set() for kind in _FIELDS}
    for pick in picks:
        values = (pick.key, *pick.ref)
        for i, kind in _LINKS[pick.kind].items():
            if values[i]:
                wanted[kind].add(values[i])
    originals = {}
    if not any(wanted.values()) or not database.path.is_file():
        return originals
    with database.connection() as db:
        for kind, ids in wanted.items():
            if not ids:
                continue
            table, column, field, _ = _FIELDS[kind]
            rows = db.execute(f"""SELECT id, json_extract({column},'$._replica_node'),
                json_extract({column},'$.{field}') FROM {table}
                WHERE id IN (SELECT value FROM json_each(?))""", (json.dumps(sorted(ids)),))
            for local, owner, original in rows:
                if owner and original:
                    originals[kind, local] = [owner, original]
    return originals


def _encode(database, name, picks):
    from .data_browser import _identifier as entry_id

    here = config.identity()
    originals = _originals(database, picks)
    items = []
    for pick in dict.fromkeys(picks):
        fields = [pick.key, *pick.ref]
        if pick.kind == "model" and fields[2] and fields[1] == entry_id(pick.key.removeprefix("result:"), fields[2]):
            fields[1] = "version"
        for i, kind in _LINKS[pick.kind].items():
            if fields[i]:
                fields[i] = originals.get((kind, fields[i]), [here, fields[i]])
        items.append([pick.kind, *fields])
    return {"name": name, "items": items}


def _decode(items, here):
    from .browser_shortlist import Pick
    from .data_browser import _identifier as entry_id
    from .molecular_database import _id

    picks = []
    for kind, *fields in items:
        for i, entity in _LINKS[kind].items():
            if fields[i]:
                node, original = fields[i]
                fields[i] = original if here == node else _id(_FIELDS[entity][3], node + ":" + original)
        if kind == "model" and fields[1] == "version":
            fields[1] = entry_id(fields[0].removeprefix("result:"), fields[2])
        picks.append(Pick(kind, fields[0], tuple(fields[1:])))
    return picks


def local_models(picks, items):
    """A run imported on a different node can have a different outcome hash.

    Only repair the navigation key when the exact model has a unique match
    in the viewer's current inventory. Keep every digest and evaluation ID.
    """
    from .data_browser import _identifier as entry_id

    missing = {p.ref[1] for p in picks if p.kind == "model" and p.ref[1] and p.key not in items}
    if not missing:
        return picks
    candidates = {sid: [] for sid in missing}
    for item in items.values():
        if item.category == "results" and item.evidence:
            for sid in item.evidence.structures.intersection(missing):
                candidates[sid].append(item)
    localized = []
    for pick in picks:
        if pick.kind == "model" and pick.key not in items:
            entry, sid, molecule, group, _, observation, _ = pick.ref
            matches = [item.key for item in candidates.get(sid, ())
                       if molecule in item.evidence.molecules and group in item.evidence.groups
                       and (not observation or observation in item.evidence.observations)]
            if len(matches) == 1:
                key = matches[0]
                outcome = key.removeprefix("result:")
                if entry == pick.key.removeprefix("result:"):
                    pick = pick._replace(key=key, ref=(outcome, *pick.ref[1:]))
                elif entry == entry_id(pick.key.removeprefix("result:"), sid):
                    pick = pick._replace(key=key, ref=(entry_id(outcome, sid), *pick.ref[1:]))
        localized.append(pick)
    return localized


def _write(replica, db, key, value):
    from .cluster.replication import metadata_record_limit
    from .cluster.store import encoded

    validate(key, value)
    if len(encoded(value).encode()) + 512 > metadata_record_limit(KIND):
        raise ValueError("This shortlist exceeds the peer transfer limit. Save smaller selections.")
    replica._write(db, key, KIND, value)


def _entries(db, prefix):
    # A new key for every save keeps concurrent, same-name lists intact.
    # Display suffixes are local to the picker and never change a stored name.
    entries = {}
    used = set()
    for key, raw in db.execute("SELECT key,value FROM records WHERE key GLOB ? AND value!='null' ORDER BY key",
                               (prefix + "*",)):
        value = json.loads(raw)
        name = value["name"]
        label = name
        number = 1
        while label.casefold() in used:
            number += 1
            label = f"{name} ({number})"
        used.add(label.casefold())
        entries[label] = (key, value)
    return entries


def _migrate(replica, database, user):
    from . import browser_shortlist as lists
    from .cluster.replication import locked

    paths = list(lists._folder(database, user).glob("*.json"))
    if not paths:
        return 0
    prefix = _prefix(user)
    here = uuid.UUID(config.identity())
    # A deterministic key also finds a deletion received while this computer
    # was offline. Old JSON files must never recreate a deleted list.
    keys = {path: prefix + uuid.uuid5(here, path.stem).hex for path in paths}
    with replica.db() as db:
        pending = [path for path, key in keys.items() if not db.execute(
            "SELECT 1 FROM records WHERE key=?", (key,)).fetchone()]
    metadata = {}
    legacy, invalid = lists._local_lists(database, user, paths=pending, metadata=metadata)
    for name, picks in legacy.items():
        key = keys[lists._file(database, user, name)]
        try:
            meta = metadata[name]
            value = _encode(database, name, picks) | details(meta.get("project", ""), meta.get("question", ""))
            with locked(), replica.db() as db:
                if not db.execute("SELECT 1 FROM records WHERE key=?", (key,)).fetchone():
                    _write(replica, db, key, value)
        except ValueError:
            invalid += 1
    return invalid


def migrate_local_lists(replica):
    """Include older lists even when their owner next signs in on a different peer."""
    if not (config.home() / "data-browser-shortlists").is_dir():
        return
    from . import auth
    from .molecular_database import MolecularDatabase

    try:
        database = MolecularDatabase()
        if enabled(database):
            for user in auth.list_users():
                if not user["disabled"]:
                    _migrate(replica, database, user)
    except (OSError, sqlite3.Error, ValueError):
        logging.getLogger(__name__).warning("Could not import previous Data Browser shortlists. Will retry.")


def load(database, user, *, metadata=None):
    from .cluster.replication import Replica

    prefix = _prefix(user)
    replica = Replica()
    here = config.identity()
    invalid = _migrate(replica, database, user)
    with replica.db() as db:
        entries = _entries(db, prefix)
    if metadata is not None:
        for label, (key, value) in entries.items():
            metadata[label] = dict(details(value.get("project", ""), value.get("question", "")), revision=key)
    return ({label: _decode(value["items"], here) for label, (_, value) in entries.items()}, invalid,
            {label: key for label, (key, _) in entries.items()})


def save(database, user, name, picks, metadata, original, expected, duplicate):
    from .cluster.replication import Replica, locked

    prefix = _prefix(user)
    value = _encode(database, name, picks) if picks is not None else None
    replica = Replica()
    _migrate(replica, database, user)
    with locked(), replica.db() as db:
        entries = _entries(db, prefix)
        if original:
            key, old = entries.get(original, (None, None))
            if not key or key != expected:
                raise ValueError("This list changed on another workstation. Reopen it before editing.")
            if value is None:
                value = {"name": name, "items": old["items"]}
        if any(label.casefold() == name.casefold() for label in entries if duplicate or label != original):
            raise FileExistsError(name)
        # Fork and retire within one transaction. Two offline edits preserve
        # both versions when the peers reconnect, even under the same name.
        _write(replica, db, prefix + uuid.uuid4().hex, value | metadata)
        if original and not duplicate:
            _write(replica, db, key, None)


def delete(user, name, expected):
    from .cluster.replication import Replica, locked

    prefix = _prefix(user)
    replica = Replica()
    with locked(), replica.db() as db:
        key, _ = _entries(db, prefix).get(name, (None, None))
        if not key or (expected and key != expected):
            raise ValueError("Your saved lists changed. Refresh and check the selection before deleting.")
        _write(replica, db, key, None)
