"""Resolve a registered screen one compound at a time in the current access scope."""
from __future__ import annotations

import json

from . import screening_index as screening
from .browser_connections import Evidence
from .browser_home import Shortcut
from .small_molecule_scope import ENGINES, digest, measures


def reference(row):
    compound = (row["owner"], row["project"] or "", *row["identity"])
    return compound, row["run"], row["candidate"], row["checksum"]


def key_for(ref):
    return "screen:" + digest(ref)


def candidates(groups, requested, *, measurements=False):
    """Look up a shortlist in one bounded query per authorized run."""
    for group in groups.values():
        for item, info in group:
            if item.run not in requested:
                continue
            with screening._open(item) as db:
                screening._check(db, item)
                extra = ", pose, details, status" if measurements else ""
                sql = f"""SELECT compound, smiles, candidate, engine, json_extract(pose,'$.sha256') AS checksum{extra}
                         FROM candidates WHERE candidate IN (SELECT value FROM json_each(?))"""
                for row in db.execute(sql, (json.dumps(sorted(requested[item.run])),)):
                    if row["checksum"]:
                        values = {}
                        if measurements:
                            values = dict(pose=json.loads(row["pose"]), status=row["status"],
                                          **measures(json.loads(row["details"])))
                        yield dict(owner=item.owner, project=item.project, identity=(row["compound"], row["smiles"]),
                                   run=item.run, candidate=row["candidate"], checksum=row["checksum"],
                                   target=info["target"] or item.title, engine=row["engine"], **values)


def poses(groups, compound):
    owner, project, code, smiles = compound
    for group in groups:
        for item, info in group:
            if (item.owner, item.project or "") != (owner, project):
                continue
            for row in screening.comparison([(item, info)], (code, smiles)):
                if not isinstance(row.get("pose"), dict) or not row["pose"].get("sha256"):
                    continue
                yield dict(owner=owner, project=project, identity=(code, smiles), run=item.run,
                           candidate=row["candidate"], checksum=row["pose"]["sha256"],
                           target=row["target"], engine=row["engine"])


def registered_pose(sources, ref):
    """Recheck the original candidate, pose checksum, scope and exact identity at open."""
    compound, run, _, _ = ref
    found = []
    for key, (group, _, _) in sources.items():
        if group and any(item.run == run for item, _ in group):
            found.extend((key, row) for row in poses([group], compound) if reference(row) == ref)
    return found[0] if len(found) == 1 else None


def shortcuts(groups, compounds):
    """Build ephemeral shortcuts only for one selected compound per collection."""
    items = {}
    ambiguous = set()
    for compound in compounds:
        for row in poses(groups.values(), compound):
            ref = reference(row)
            key = key_for(ref)
            if key in items:
                ambiguous.add(key)
            engine = ENGINES.get(row["engine"], row["engine"])
            label = row["identity"][0] + " · " + engine
            detail = row["target"] + " · " + row["run"]
            terms = (label, detail, row["candidate"], row["identity"][1])
            items[key] = Shortcut(key, "results", label, detail, " ".join(terms).casefold(),
                                  views=("small",), evidence=Evidence(
                                      kind="Binding/docking", compounds=frozenset({compound}), screen=ref))
    return {k: v for k, v in items.items() if k not in ambiguous}
