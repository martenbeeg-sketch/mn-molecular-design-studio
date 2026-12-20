"""One-hop relationships from the current authorized browser projection.

A shared molecule is a useful way to explore, but is never evidence that
one calculation consumed a particular pose from another calculation.
"""
from __future__ import annotations

from dataclasses import dataclass

from .browser_selection import model_reference, saved_models


@dataclass(frozen=True, slots=True)
class Evidence:
    molecules: frozenset = frozenset()
    groups: frozenset = frozenset()
    runs: frozenset = frozenset()
    targets: frozenset = frozenset()
    pdb: str = ""
    structures: frozenset = frozenset()
    sources: frozenset = frozenset()
    reference: tuple = ()
    kind: str = ""
    observations: tuple = ()
    reports: tuple = ()


def result_evidence(index, row):
    """Keep identifiers only. No raw outcomes, access decisions or coordinate files."""
    originals = row["originals"]
    target = row.get("target_id")
    models = saved_models(row, distinct=False)
    sources = frozenset(r["source_structure_id"] for r in originals
                        if r.get("source_structure_id") in r.get("model_digests", {}))
    ref = model_reference({"id": row["id"], "result": row["primary"]}, "")
    reports = tuple(title for tool, title in (
        ("md.analysis", "Analysis"), ("md.mmgbsa.gb", "MM/GBSA"), ("md.mmgbsa.pb", "MM/PBSA")
    ) if tool in row["origin_tools"])
    return Evidence(
        molecules=frozenset(r["molecule_id"] for r in originals),
        groups=frozenset(r["group_id"] for r in originals),
        runs=frozenset(r["run_key"] for r in originals if r.get("run_key")),
        targets=frozenset([target]) if target and target in index["molecules"] else frozenset(),
        pdb=row.get("target_pdb_id", ""), structures=frozenset(models), sources=sources,
        reference=ref, kind=row["outcome_kind"],
        observations=tuple(dict.fromkeys(r["observation_id"] for r in originals if r.get("observation_id"))),
        reports=reports)


def folder_evidence(category, subject):
    if category == "projects":
        return Evidence(groups=frozenset(subject["group_ids"]))
    if category == "campaigns":
        return Evidence(runs=frozenset(subject["run_keys"]))
    if category == "collections":
        return Evidence(molecules=frozenset(subject["molecule_ids"]), groups=frozenset(subject["group_ids"]))
    if category == "ligands":
        return Evidence(molecules=frozenset(subject.get("direct_molecule_ids", ())))
    if category == "targets":
        return Evidence(targets=frozenset(subject.get("target_record_ids", ())),
                        pdb=subject.get("target_pdb_id", ""))
    return Evidence()


def relation(a, b):
    """Explain a direct match. Never walk through another result or a shared project."""
    if a.key == b.key or not a.evidence or not b.evidence:
        return ""
    if a.category != "results" and b.category == "results":
        a, b = b, a
    x, y = a.evidence, b.evidence
    if a.category == "results":
        if b.category == "results":
            if x.sources & (y.structures - y.sources):
                return "Recorded source structure"
            if y.sources & (x.structures - x.sources):
                return "Uses this structure"
            if x.structures & y.structures:
                return "Shared structure ID"
            if x.molecules & y.molecules:
                return "Same molecule"
            if x.targets & y.molecules or y.targets & x.molecules:
                return "Recorded target"
        if b.category == "targets":
            if y.pdb:
                return "Target PDB reference" if x.pdb == y.pdb else ""
            if y.targets & (x.targets | x.molecules):
                return "Recorded target"
        if b.category == "campaigns" and x.runs & y.runs:
            return "Recorded run"
        if b.category == "collections" and y.molecules & x.targets:
            return "Contains the target"
    if "projects" in (a.category, b.category) and x.groups & y.groups:
        return "Project membership"
    if "collections" in (a.category, b.category) and x.molecules & y.molecules:
        return "Dataset membership"
    if "ligands" in (a.category, b.category) and x.molecules & y.molecules:
        return "Compound record"
    return ""


def connections(items, key):
    """Resolve both ends again on every visit, including Back and favourites."""
    anchor = items.get(key)
    if not anchor:
        return {}
    return {item.key: reason for item in items.values() if (reason := relation(anchor, item))}
