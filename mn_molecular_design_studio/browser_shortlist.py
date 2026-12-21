"""Private bookmarks for exact results. Resolve against current access on every visit."""
from __future__ import annotations

from collections import defaultdict
import hashlib
import json
import os
from tempfile import NamedTemporaryFile
from typing import NamedTuple

from . import browser_screen_links, small_molecule_scope as scope
from .cluster import config


class Pick(NamedTuple):
    kind: str
    key: str
    ref: tuple = ()


class Row(NamedTuple):
    label: str
    detail: str
    view: str
    # Arguments for the same validated routes as Connections
    route: tuple

    @property
    def scope(self):
        return "small" if self.view in {"screen", "docking"} else self.view or "other"


def matching(rows, category, query):
    terms = query.casefold().split()
    return {pick: row for pick, row in rows.items()
            if (category == "all" or row.scope == category)
            and all(term in f"{row.label} {row.detail}".casefold() for term in terms)}


def table_poses(compounds, selected, lane, *, checks=(), contacts=None):
    """Keep each exact pose, never the displayed median or a different run."""
    from .scope_interactions import row_id

    for identity in selected:
        for row in compounds[identity].get(lane, ()):
            if contacts is not None and row_id(row) not in contacts:
                continue
            if not all(scope.matches(row, check) for check in checks):
                continue
            if row.get("molecule_id") and row.get("group_id"):
                if row.get("structure_id"):
                    yield pose(row)
            elif row.get("owner") and row.get("checksum"):
                yield pose(row)


def result(identifier, reference=None):
    if reference:
        return Pick("model", "result:" + identifier, tuple(reference))
    return Pick("result", "result:" + identifier)


def pose(row):
    if row.get("molecule_id") and row.get("group_id"):
        return Pick("pose", row["candidate"], (row["molecule_id"], row["group_id"],
                                                row.get("structure_id"), row.get("checksum")))
    ref = browser_screen_links.reference(row)
    return Pick("screen", browser_screen_links.key_for(ref), (row["run"], row["candidate"]))


def _docking_row(row, pick):
    screen = pick.kind == "screen"
    view = "screen" if screen else "docking"
    ref = browser_screen_links.reference(row) if screen else (*pick.ref[:2], pick.key)
    engine = scope.ENGINES.get(row["engine"], row["engine"])
    label = row["identity"][0] + " · " + engine
    replica = row.get("replicate")
    version = f"Replicate {replica:g}" if replica is not None else "Pose " + str(row["candidate"])[-8:]
    detail = " · ".join(filter(None, (row["target"], version, row["run"])))
    return Row(label, detail, view, ("", view, None, ref, ""))


def resolve(picks, items, groups, database, user, filters):
    """Use only the visible inventory, including non-representative poses in a screen."""
    found = {}
    imported = set()
    registered = defaultdict(set)
    for pick in picks:
        if pick.kind == "screen":
            registered[pick.ref[0]].add(pick.ref[1])
            continue
        if pick.kind == "pose":
            imported.add(pick.key)
            continue
        item = items.get(pick.key)
        if not item or item.category != "results":
            continue
        evidence = item.evidence
        ref = pick.ref
        detail = item.detail
        if ref:
            if (ref[2] not in evidence.molecules or ref[3] not in evidence.groups or
                    (ref[1] and ref[1] not in evidence.structures)):
                continue
            if ref[1]:
                detail += f" · Structure {evidence.versions.index(ref[1])+1} of {len(evidence.versions)}"
        view = "ensemble" if "ensemble" in item.views else "protein" if "protein" in item.views else ""
        found[pick] = Row(item.label, detail, view, (item.key, view, ref or evidence.reference, None, ""))
    wanted = set(picks)
    ambiguous = set()

    def include(row):
        pick = pose(row)
        if pick not in wanted:
            return
        if pick in found:
            ambiguous.add(pick)
        found[pick] = _docking_row(row, pick)

    if imported:
        for row in scope.library_rows(database, user, filters, observations=sorted(imported)):
            include(row)
    if registered:
        for row in browser_screen_links.candidates(groups, registered):
            include(row)
    return {pick: found[pick] for pick in picks if pick in found and pick not in ambiguous}


def _folder(database, user):
    owner = json.dumps([user["id"], str(database.path.resolve())]).encode()
    return config.home() / "data-browser-shortlists" / hashlib.sha256(owner).hexdigest()


def _file(database, user, name):
    return _folder(database, user) / (hashlib.sha256(name.casefold().encode()).hexdigest() + ".json")


def save(database, user, name, picks):
    name = name.strip()
    if not name or len(name) > 80 or not picks or not name.isprintable():
        raise ValueError("Enter a name of up to 80 characters for a nonempty shortlist.")
    path = _file(database, user, name)
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    # Publish a complete snapshot without replacing a list from another tab.
    with NamedTemporaryFile(mode="w", dir=path.parent) as tmp:
        json.dump({"name": name, "items": list(dict.fromkeys(picks))}, tmp)
        tmp.flush()
        os.link(tmp.name, path)


def load(database, user):
    saved = {}
    invalid = 0
    for path in _folder(database, user).glob("*.json"):
        try:
            payload = json.loads(path.read_text())
            name = payload["name"]
            if not isinstance(name, str) or path != _file(database, user, name):
                raise ValueError
            picks = []
            for kind, key, ref in payload["items"]:
                if (not isinstance(key, str) or not isinstance(ref, list) or
                        len(ref) != {"result": 0, "model": 7, "screen": 2, "pose": 4}[kind] or
                        not all(v is None or isinstance(v, str) for v in ref)):
                    raise ValueError
                picks.append(Pick(kind, key, tuple(ref)))
            saved[name] = picks
        except (OSError, ValueError, KeyError, TypeError):
            invalid += 1
    return saved, invalid


def delete(database, user, name):
    _file(database, user, name).unlink(missing_ok=True)
