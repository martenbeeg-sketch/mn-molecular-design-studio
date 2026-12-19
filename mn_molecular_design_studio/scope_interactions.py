"""Pose-level interaction fingerprints. Missing evidence is never a negative hit."""
from __future__ import annotations

from collections import Counter, defaultdict
import json

from . import analysis_files as files, scope_analysis as analysis, scope_reports as reports
from . import small_molecule_scope as scope


def row_id(row):
    return row["run"], row["candidate"]


def saved_reports(group, root, local, load):
    saved = {}
    for item, facts in group:
        for path, digest, allowed in reports.archives(root, item, facts, local):
            for candidate, description in load(path, digest).items():
                if candidate in allowed:
                    saved[item.run, candidate] = (path, description)
    return saved


def additional(rows, followups, root, local):
    """Match new measurements to exact source bytes. Never replace imported values."""
    indexed = defaultdict(list)
    for result in followups:
        indexed[result["ref"]].append(result)
    if not indexed:
        return {}, {}
    saved, observations = {}, defaultdict(list)
    for row in rows:
        if not row.get("checksum"):
            continue
        key = row_id(row)
        for result in indexed.get(analysis.source_digest(row, row["checksum"]), ()):
            observations[key].append(result)
            if result.get("report") and key not in saved and result["method"] == reports.METHOD:
                path = files.location(root, result["node"] or local, result["report"])
                data = files.read(path, "report.json")
                if data:
                    saved[key] = (path, dict(json.loads(data), evaluation=result["run"]))
    return saved, observations


def residue_key(info, residue, run):
    # Never match a prepared model's sequential residue numbers to an author number.
    if residue in info["labels"] and info["reference"]:
        return "author", info["reference"], info["labels"][residue]
    return "model", run, residue


def fingerprints(rows, saved, kind="", region=""):
    """Deduplicate atom pairs per pose. Include assessed poses with zero hits."""
    frequencies = Counter()
    fingerprints = {}
    for row in rows:
        key = row_id(row)
        if key not in saved:
            continue
        _, info = saved[key]
        hits = {residue_key(info, residue, row["run"]) for residue, interaction, part in info["hits"]
                if (not kind or interaction == kind) and (not region or region == part)}
        fingerprints[key] = hits
        frequencies.update(hits)
    return fingerprints, frequencies


def states(rows, fingerprints, residue, saved):
    """Collapse replicates only at the compound boundary. Never count unknowns as losses."""
    result = defaultdict(list)
    for row in rows:
        key = row_id(row)
        if key not in fingerprints:
            continue
        info = saved[key][1]
        if residue[0] == "author":
            if info["reference"] != residue[1]:
                continue
            if residue not in fingerprints[key] and any(r not in info["labels"] for r, _, _ in info["hits"]):
                continue
        elif row["run"] != residue[1]:
            continue
        result[row["identity"]].append(residue in fingerprints[key])
    return {k: "Present" if all(v) else "Mixed" if any(v) else "Absent" for k, v in result.items()}


def overlap(first, second):
    return {k: (first[k], second[k]) for k in first.keys() & second.keys()}


def merge_collections(compounds, other):
    """Keep only exact overlap across visible collections. Preserve each run and replicate."""
    result = {}
    for identity in compounds.keys() & other.keys():
        first, second = compounds[identity], other[identity]
        if first.keys() & second.keys():
            raise ValueError("Runs overlap ambiguously")
        result[identity] = {**first, **second}
    return dict(sorted(result.items()))


def recorded(row, method, observations):
    field = analysis.METHODS[method][1]
    if row[field] is not None:
        return True
    return any(result["method"].removeprefix("analysis.") == method.removeprefix("analysis.")
               and scope.measures(result["metrics"])[field] is not None
               for result in observations.get(row_id(row), ()))


def plan(rows, method, observations, *, missing_only=True):
    counts, eligible = Counter(), []
    for row in rows:
        if recorded(row, method, observations):
            counts["recorded"] += 1
            if missing_only:
                continue
        else:
            counts["missing"] += 1
        if not row.get("checksum") and not row.get("structure_id"):
            counts["unlinked"] += 1
        else:
            eligible.append(row)
    return counts, eligible
