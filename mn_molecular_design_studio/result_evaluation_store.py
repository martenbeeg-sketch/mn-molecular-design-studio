"""Private, immutable evaluations on the viewing workstation.

A snapshot addresses positions in one exact, ordered result projection. It is
never an artifact locator or a substitute for opening the authorized run.
Only an explicitly saved filter preset can be offered in another view.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import fcntl
import hashlib
import json

from .cluster.config import atomic_json
from .result_evaluation import Criterion
from .runtime import app_home


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()


def _folder(user, source):
    if not isinstance(user, str) or not user.strip():
        raise ValueError("Sign in to save evaluations.")
    return app_home() / "result-evaluations" / digest(user) / (digest(source) if source else "presets")


@dataclass(frozen=True)
class Snapshot:
    name: str
    created: str
    rules: list[Criterion]
    match_any: bool
    numeric_fields: list[str]
    note: str = ""
    matches: tuple[int, ...] = ()
    shortlist: tuple[int, ...] = ()
    excluded: tuple[int, ...] = ()
    choice: str = "Matches"

    @property
    def selected(self):
        if self.choice == "Shortlist":
            return self.shortlist
        excluded = set(self.excluded)
        return tuple(i for i in self.matches if i not in excluded)

    def validate(self, size, fields, numeric):
        if (type(self.match_any) is not bool or self.choice not in ("Matches", "Shortlist")
                or not isinstance(self.note, str) or len(self.note) > 500):
            raise ValueError("Invalid evaluation settings.")
        if not isinstance(self.name, str) or not self.name.strip() or len(self.name) > 80:
            raise ValueError("Give this selection a name of up to 80 characters.")
        datetime.fromisoformat(self.created)
        for group in (self.matches, self.shortlist, self.excluded):
            if (any(type(i) is not int or not 0 <= i < size for i in group)
                    or tuple(sorted(set(group))) != group):
                raise ValueError("The selection does not match these records.")
        if set(self.shortlist).intersection(self.excluded):
            raise ValueError("A shortlisted record cannot also be excluded.")
        if sorted({r.field for r in self.rules if r.field in numeric}) != self.numeric_fields:
            raise ValueError("Measurement types do not match.")
        for rule in self.rules:
            rule.validate(fields, numeric)


def save(user, source, name, rules, match_any, fields, numeric, *, size=0, note="", matches=(),
         decisions=None, choice="Matches"):
    folder = _folder(user, source)
    decisions = decisions or {}
    if source is None and (not rules or size or decisions or note or matches):
        raise ValueError("A preset must contain filters only.")
    if source is not None and (not source or not size):
        raise ValueError("Open a result before saving.")
    item = Snapshot(name.strip(), datetime.now(timezone.utc).isoformat(), rules, match_any,
                    sorted({r.field for r in rules if r.field in numeric}), note.strip(), tuple(matches),
                    tuple(sorted(i for i, v in decisions.items() if v == "Shortlist")),
                    tuple(sorted(i for i, v in decisions.items() if v == "Exclude")), choice)
    item.validate(size, fields, numeric)
    path = folder / (digest(item.name.casefold()) + ".json")
    folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    with (folder / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if path.exists():
            raise ValueError("That name is already saved. Choose a new name to keep both versions.")
        atomic_json(path, {"version": 1, "scope": digest([user, source]), "snapshot": asdict(item)})
    return item


def available(user, source, fields, numeric, *, size=0):
    """Read only matching source snapshots or explicitly reusable, compatible presets."""
    if not user:
        return []
    folder = _folder(user, source)
    items = []
    for path in folder.glob("*.json"):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            if data["version"] != 1 or data["scope"] != digest([user, source]):
                continue
            record = data["snapshot"]
            record["rules"] = [Criterion(**rule) for rule in record["rules"]]
            for group in ("matches", "shortlist", "excluded"):
                record[group] = tuple(record[group])
            item = Snapshot(**record)
            item.validate(size, fields, numeric)
            if path.stem == digest(item.name.casefold()):
                items.append(item)
        except (KeyError, TypeError, ValueError, RecursionError):
            continue
    return sorted(items, key=lambda x: x.created, reverse=True)


def comparison(first, second):
    left, right = set(first.selected), set(second.selected)
    return {"Both": sorted(left & right), "Only A": sorted(left - right),
            "Only B": sorted(right - left), "Either": sorted(left | right)}
