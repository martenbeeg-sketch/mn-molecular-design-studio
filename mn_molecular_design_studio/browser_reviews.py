"""Private decision history, separate from scientific measurements and dataset sharing."""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import re
import uuid

from . import browser_shortlist_sync as sync
from .cluster import config

KIND = "browser_review"
DECISIONS = ("Unrated", "Promising", "Uncertain", "Rejected")


def _text(value, limit, multiline=False):
    return isinstance(value, str) and len(value) <= limit and all(
        c.isprintable() or (multiline and c == "\n") for c in value)


def validate(key, value):
    if not re.fullmatch(KIND + r":[a-f0-9]{64}:[a-f0-9]{64}:[a-f0-9]{32}", key):
        raise ValueError("Invalid review identity.")
    if value is None:
        return
    if (not isinstance(value, dict) or set(value) != {"decision", "note", "criteria", "tags", "at"}
            or value["decision"] not in DECISIONS or not _text(value["note"], 2000, True)
            or not _text(value["criteria"], 360) or not isinstance(value["tags"], list)
            or len(value["tags"]) > 12 or not all(t and _text(t, 40) for t in value["tags"])
            or not _text(value["at"], 40)):
        raise ValueError("Use up to 12 tags of 40 characters each and check the text lengths.")
    if datetime.fromisoformat(value["at"]).tzinfo is None:
        raise ValueError("Missing review time zone.")


def review(decision, note="", tags="", criteria=""):
    tags = list(dict.fromkeys(t.strip() for t in tags.split(",") if t.strip()))
    if decision == "Unrated" and not (note.strip() or tags or criteria.strip()):
        raise ValueError("Choose a decision or add a note, tag or criterion.")
    return dict(decision=decision, note=note.strip(), tags=tags, criteria=criteria.strip(),
                at=datetime.now(timezone.utc).isoformat())


def _ids(database, picks):
    picks = list(dict.fromkeys(picks))
    if sync.enabled(database):
        refs = sync._encode(database, "", picks)["items"]
    else:
        refs = [[p.kind, p.key, *p.ref] for p in picks]
    result = {}
    for pick, ref in zip(picks, refs, strict=True):
        # The same model opens via an outcome summary and a version row.
        # Keep the exact structure, molecule, group, evaluation, observation and digest.
        if pick.kind == "model" and pick.ref[1]:
            ref = ["model", *ref[3:]]
        result[pick] = hashlib.sha256(json.dumps(ref).encode()).hexdigest()
    return result


def _prefix(user):
    return sync._prefix(user).replace(sync.KIND + ":", KIND + ":", 1)


def _events(db, prefix, ids):
    rows = db.execute("""SELECT key,value FROM records WHERE key GLOB ? AND value!='null'
        AND substr(key,?,64) IN (SELECT value FROM json_each(?))
        ORDER BY counter DESC,author DESC,key DESC""", (prefix + "*", len(prefix)+1, json.dumps(list(ids))))
    events = {}
    for key, raw in rows:
        digest, token = key[len(prefix):].split(":")
        events.setdefault(digest, []).append((token, json.loads(raw)))
    return events


def _path(database, user):
    from .browser_shortlist import _folder

    return _folder(database, user) / "reviews" / "entries.json"


def _local(path, prefix):
    if not path.exists():
        return {}
    values = json.loads(path.read_text())
    if not isinstance(values, dict):
        raise ValueError("Unreadable review file.")
    for digest, entries in values.items():
        if not isinstance(entries, list):
            raise ValueError("Unreadable review history.")
        for entry in entries:
            if not isinstance(entry, list) or len(entry) != 2 or not isinstance(entry[1], dict):
                raise ValueError("Unreadable review entry.")
            validate(f"{prefix}{digest}:{entry[0]}", entry[1])
    return values


def histories(database, user, visible):
    """Call only for the already resolved, current access scope."""
    from .cluster.replication import Replica

    if not visible:
        return {}
    prefix = _prefix(user)
    ids = _ids(database, visible)
    if sync.enabled(database):
        with Replica().db() as db:
            events = _events(db, prefix, ids.values())
    else:
        events = _local(_path(database, user), prefix)
    return {p: events[d] for p, d in ids.items() if events.get(d)}


def change(database, user, pick, value, *, expected):
    """Append an immutable review or explicitly clear every known revision."""
    from .cluster.replication import Replica, locked

    prefix = _prefix(user)
    digest = _ids(database, [pick])[pick]
    base = prefix + digest + ":"
    token = uuid.uuid4().hex
    validate(base + token, value)

    def check(previous):
        if (previous[0][0] if previous else None) != expected:
            raise ValueError("Your review changed elsewhere. Reopen this item before saving.")

    with locked():
        if sync.enabled(database):
            replica = Replica()
            with replica.db() as db:
                previous = _events(db, prefix, [digest]).get(digest, [])
                check(previous)
                if value is None:
                    for old, _ in previous:
                        replica._write(db, base + old, KIND, None)
                else:
                    replica._write(db, base + token, KIND, value)
        else:
            path = _path(database, user)
            values = _local(path, prefix)
            check(values.get(digest))
            if value is None:
                values.pop(digest, None)
            else:
                values.setdefault(digest, []).insert(0, (token, value))
            path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
            config.atomic_json(path, values)
