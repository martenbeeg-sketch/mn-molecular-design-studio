"""Private bookmarks for exact results. Resolve against current access on every visit."""
from __future__ import annotations

from collections import defaultdict
import hashlib
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import NamedTuple

from . import browser_screen_links, browser_shortlist_sync as sync, small_molecule_scope as scope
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


def matching(rows, category, query, *, histories=None, decision="All decisions"):
    terms = query.casefold().split()
    matched = {}
    for pick, row in rows.items():
        if category != "all" and row.scope != category:
            continue
        history = (histories or {}).get(pick)
        current = history[0][1] if history else {}
        if decision != "All decisions" and decision != current.get("decision", "Unrated"):
            continue
        extra = " ".join((current.get("note", ""), current.get("criteria", ""), *current.get("tags", [])))
        if all(term in f"{row.label} {row.detail} {extra}".casefold() for term in terms):
            matched[pick] = row
    return matched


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
    found = {pick: _docking_row(row, pick)
             for pick, row in resolve_poses(picks, groups, database, user, filters).items()}
    for pick in picks:
        if pick.kind in {"screen", "pose"}:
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
    return {pick: found[pick] for pick in picks if pick in found}


def resolve_poses(picks, groups, database, user, filters, *, measurements=False):
    imported = {pick.key for pick in picks if pick.kind == "pose"}
    registered = defaultdict(set)
    for pick in picks:
        if pick.kind == "screen":
            registered[pick.ref[0]].add(pick.ref[1])
    found = {}
    wanted = set(picks)
    ambiguous = set()

    def include(row):
        pick = pose(row)
        if pick not in wanted:
            return
        if pick in found:
            ambiguous.add(pick)
        found[pick] = row

    if imported:
        for row in scope.library_rows(database, user, filters, observations=sorted(imported)):
            include(row)
    if registered:
        for row in browser_screen_links.candidates(groups, registered, measurements=measurements):
            include(row)
    return {pick: found[pick] for pick in picks if pick in found and pick not in ambiguous}


def comparison_kind(checked, rows, items):
    """Only enable comparisons that can open the entire selection."""
    if not 2 <= len(checked) <= 4 or len(set(checked)) != len(checked):
        return ""
    kinds = {rows[pick].scope for pick in checked}
    if kinds == {"small"}:
        return "poses"
    if kinds == {"ensemble"} and all(items[p.key].evidence.kind == "Dynamics" for p in checked):
        if len({p.key for p in checked}) == len(checked):
            return "studies"
    if kinds == {"protein"} and all(p.ref and p.ref[1] for p in checked):
        if len({p.ref[1] for p in checked}) == len(checked):
            return "models"
    return ""


def selection_entries(checked, items, cache, database, index):
    """Fetch summaries and every exact version for just the requested outcomes."""
    from .data_browser import _subject, listed_results, scientific_inventory

    subject = _subject(index, set(index["groups"]))
    cohorts = [items[p.key].cohort for p in checked]
    if all(cohorts):
        ids = set().union(*cohorts)
        subject.update(molecule_ids=ids, direct_molecule_ids=ids)
    wanted = {p.key for p in checked}
    outcomes = [o for o in scientific_inventory(cache.get_saved_results(database, index, subject))
                if "result:" + o["id"] in wanted]
    summaries = {e["id"]: e for e in listed_results(outcomes)}
    versions = {(e["outcome"]["id"], e["structure_id"]): e for e in listed_results(outcomes, structures=True)}
    return summaries, versions


def comparison_models(checked, items, cache, database, index):
    """Recheck the exact model and evaluation, even for two versions of one outcome."""
    from .browser_selection import model_reference

    summaries, versions = selection_entries(checked, items, cache, database, index)
    models = []
    for pick in checked:
        identifier = pick.key.removeprefix("result:")
        sid = pick.ref[1]
        version = versions.get((identifier, sid))
        if not version:
            return []
        source = summaries[identifier] if pick.ref[0] == identifier else version
        if model_reference(source, sid) != pick.ref or model_reference(version, sid)[1:] != pick.ref[1:]:
            return []
        models.append(version)
    return models


def _folder(database, user):
    owner = json.dumps([user["id"], str(database.path.resolve())]).encode()
    return config.home() / "data-browser-shortlists" / hashlib.sha256(owner).hexdigest()


def _file(database, user, name):
    return _folder(database, user) / (hashlib.sha256(name.casefold().encode()).hexdigest() + ".json")


def save(database, user, name, picks, *, project="", question="", original=None, expected=None, duplicate=False):
    """Edit a specific saved revision. None keeps every link, including unavailable ones."""
    from .cluster.replication import locked

    name, question = name.strip(), question.strip()
    if not name or len(name) > 80 or not name.isprintable() or (not picks and not (original and picks is None)):
        raise ValueError("Enter a name of up to 80 characters for a nonempty shortlist.")
    if original and not expected:
        raise ValueError("Reopen the shortlist before editing it.")
    details = sync.details(project, question)
    if sync.enabled(database):
        return sync.save(database, user, name, picks, details, original, expected, duplicate)
    path = _file(database, user, name)
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with locked():
        previous = _file(database, user, original) if original else None
        if previous:
            raw = _current(previous, expected)
        replace = previous == path and not duplicate
        if path.exists() and not replace:
            raise FileExistsError(name)
        items = json.loads(raw)["items"] if picks is None else list(dict.fromkeys(picks))
        with NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as tmp:
            temporary = Path(tmp.name)
            try:
                json.dump({"name": name, "items": items, **details}, tmp)
                tmp.flush()
                if replace:
                    os.replace(temporary, path)
                else:
                    os.link(temporary, path)
                    if previous and not duplicate:
                        previous.unlink()
            finally:
                temporary.unlink(missing_ok=True)


def _current(path, expected):
    if path.exists():
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() == expected:
            return raw
    raise ValueError("The saved list changed. Reopen it before making changes.")


def _local_lists(database, user, *, paths=None, metadata=None):
    saved = {}
    invalid = 0
    if paths is None:
        paths = _folder(database, user).glob("*.json")
    for path in paths:
        try:
            raw = path.read_bytes()
            payload = json.loads(raw)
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
            if metadata is not None:
                metadata[name] = dict(sync.details(payload.get("project", ""), payload.get("question", "")),
                                      revision=hashlib.sha256(raw).hexdigest())
            saved[name] = picks
        except (OSError, ValueError, KeyError, TypeError):
            invalid += 1
    return saved, invalid


def snapshots(database, user, *, metadata=None):
    if sync.enabled(database):
        return sync.load(database, user, metadata=metadata)
    saved, invalid = _local_lists(database, user, metadata=metadata)
    return saved, invalid, {}


def load(database, user):
    return snapshots(database, user)[:2]


def delete(database, user, name, *, expected=None):
    if sync.enabled(database):
        return sync.delete(user, name, expected)
    from .cluster.replication import locked

    with locked():
        path = _file(database, user, name)
        if expected:
            _current(path, expected)
        path.unlink(missing_ok=True)
