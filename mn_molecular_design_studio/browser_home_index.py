"""Derived, private Home search index. No result payloads or access grants."""
from __future__ import annotations

from dataclasses import fields
import hashlib
import json
import logging
import os
from tempfile import NamedTemporaryFile
import threading
import zlib

from . import browser_revision
from .browser_connections import Evidence
from .browser_home import Shortcut, VIEWS, _batches
from .cluster import config

_LOG = logging.getLogger(__name__)
# Bump when Home's admission, grouping or search semantics change.
_FORMAT = 3
DEFAULT_FILTERS = dict(scope="all", project_id="", collection="library", hide_smoke_test=False,
                       include_related=True, hide_pipeline_batches=True)
_LOCKS = [threading.Lock() for _ in range(16)]


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=sorted, separators=(",", ":")).encode()).hexdigest()


def _path(database, user):
    owner = _digest((user["id"], str(database.path.resolve())))
    return config.home() / "data-browser-index" / (owner + ".json.z")


def _encode(item):
    evidence = item.evidence
    return [item.key, item.category, item.label, item.detail, item.search, item.date, item.views,
            item.cohort, item.linked, [getattr(evidence, f.name) for f in fields(Evidence)]]


def _decode(values, cohorts):
    key, category, label, detail, search, date, views, members, linked, data = values
    if members:
        members = tuple(members)
        if members not in cohorts:
            cohorts[members] = frozenset(members)
    # Only Home shortcuts are persisted. Registered screening rows resolve live.
    evidence = Evidence(**{f.name: (frozenset(map(tuple, v)) if f.name == "compounds" else
                                   frozenset(v) if isinstance(f.default, frozenset) else
                                   tuple(v) if isinstance(f.default, tuple) else v)
                           for f, v in zip(fields(Evidence), data, strict=True)})
    return Shortcut(key, category, label, detail, search, date, tuple(views),
                    cohorts.get(members), linked, evidence)


def _load(path, profile, access):
    try:
        with path.open("rb") as source:
            if source.readline(80) != (profile + "\n").encode():
                return None
            previous = json.loads(source.readline())
            if not set(previous).issubset(access):
                return None
            payload = json.loads(zlib.decompress(source.read()))
        cohorts = {}
        items = {}
        for record in payload["items"]:
            item = _decode(record, cohorts)
            items[item.key] = item
        counts = {key: payload["counts"][key] for key in VIEWS}
        revision = payload["revision"] if access == previous else None
        return revision, items, counts, payload["docking"], payload["blocks"]
    except (OSError, ValueError, KeyError, TypeError, zlib.error):
        return None


def _store(path, profile, access, revision, items, counts, docking, blocks):
    payload = json.dumps(dict(revision=revision, items=[_encode(i) for i in items.values()],
                              counts=counts, docking=docking, blocks=blocks),
                         default=sorted, separators=(",", ":")).encode()
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    out = NamedTemporaryFile(dir=path.parent, delete=False)
    try:
        with out:
            out.write((profile + "\n").encode())
            out.write((json.dumps(access) + "\n").encode())
            out.write(zlib.compress(payload, 1))
        os.replace(out.name, path)
    finally:
        if os.path.exists(out.name):
            os.unlink(out.name)


class Blocks:
    """Reuse a whole projection batch or none of it. Never split a design family."""

    def __init__(self, connection, index, previous):
        self.index = index
        self.versions = dict(connection.execute("SELECT molecule_id,version FROM molecular_browser_changes"))
        self.prior, self.items = (previous[4], previous[1]) if previous else ({}, {})
        self.saved = {}
        self.shared = _digest([index.get("entity_names"), index.get("target_reference_names"),
                               index.get("pipeline_batch_run_keys")])
        self.groups = {gid: _digest([g.get(k) for k in (
            "owner_id", "project_id", "name", "origin", "collection_kind", "import_method", "updated_at")])
                       for gid, g in index["groups"].items()}

    def batches(self, cohorts, size):
        # A new ID may sort before every existing record. Keep populated batches
        # together unless a deletion or a merged family changes their membership.
        remaining = dict(cohorts)
        for _, _, _, members in self.prior.values():
            if len(members) * 2 < size:
                continue
            ids = set(members)
            if ids <= remaining.keys() and all(family <= ids for family in {remaining[mid] for mid in ids}):
                for mid in ids:
                    del remaining[mid]
                yield ids
        yield from _batches(remaining, size)

    def _signature(self, ids, targets):
        # Runs, labels and referenced targets can change outside the batch.
        molecules = self.index["molecules"]
        groups, runs, versions = set(), set(), []
        for mid in sorted(ids | set(targets)):
            m = molecules.get(mid)
            if m:
                groups.update(m["group_ids"])
                runs.update(m["run_keys"])
            versions.append((mid, self.versions.get(mid), bool(m), m and m.get("target_record"),
                             m and m.get("target_names"), m and m.get("output_record")))
        methods = [(key, self.index["runs"][key]["tools"], self.index["runs"][key]["workstations"])
                   for key in sorted(runs)]
        return _digest([self.shared, versions, methods, [(k, self.groups[k]) for k in sorted(groups)]])

    def lookup(self, ids):
        key = _digest(ids)
        if key in self.prior:
            signature, targets, keys, _ = self.prior[key]
            if signature == self._signature(ids, targets) and all(k in self.items for k in keys):
                self.saved[key] = self.prior[key]
                return {k: self.items[k] for k in keys}
        return None

    def remember(self, ids, projected, rows):
        targets = sorted({row["target_id"] for row in rows if row.get("target_id")})
        self.saved[_digest(ids)] = (self._signature(ids, targets), targets, list(projected), sorted(ids))


def _docking(index):
    return any(r.get("task_group") == "docking" and str(r.get("run_id")).startswith("mnligand-")
               for r in index["runs"].values())


def open_home(cache, database, user, projects):
    """Check current access before every hit, including searches and navigation."""
    from .database_browser_cache import project_labels
    from .scientific_browser_tree import scientific_scopes

    names = {p["id"]: p["name"] for p in projects}
    labels = project_labels(projects)
    owner = _digest((str(cache.path), user["id"]))
    with _LOCKS[int(owner[0], 16)]:
        for _ in range(2):
            key = cache.access_key(database, user, **DEFAULT_FILTERS)
            if not key:
                continue
            if cache.landing and cache.landing[:2] == (key, labels):
                return cache.landing[2:]
            token = key[0]
            current = token[-1][1]
            generation = browser_revision.generation(cache.connection)
            path = None
            previous = None
            if token[-1][0] == "browser":
                profile = _digest((_FORMAT, owner, token[:2], generation, key[1:4], labels))
                # Never deserialize a prior view after a grant was removed. Newly
                # granted collections may only reuse unchanged projection batches.
                access = [_digest((kind, gid)) for kind, ids in enumerate(key[4:]) for gid in ids]
                try:
                    path = _path(database, user)
                    previous = _load(path, profile, access)
                except OSError:
                    _LOG.warning("Home index is unavailable on this workstation.")
            if previous and previous[0] == current:
                items, counts, docking = previous[1:4]
            else:
                index = cache.get_index(database, user, **DEFAULT_FILTERS)
                if cache.index_key != key:
                    continue
                index["project_names"] = names
                index["project_labels"] = labels
                scopes = scientific_scopes(index, projects, expand_projects=False)
                blocks = Blocks(cache.connection, index, previous) if generation is not None else None
                items, counts = cache.home_catalogue(database, index, scopes, blocks=blocks)
                docking = _docking(index)
                if path and cache._token() == token:
                    try:
                        _store(path, profile, access, current, items, counts, docking, blocks.saved if blocks else {})
                    except OSError:
                        _LOG.warning("Could not save the private Home index.")
            if cache._token() == token:
                cache.landing = (key, labels, items, counts, docking)
                return items, counts, docking
    raise ValueError("The library changed while opening Home. Refresh to see the latest saved data.")
