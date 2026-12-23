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
        linked = (result for ref in analysis.source_digests(row, row["checksum"]) for result in indexed.get(ref, ()))
        for result in linked:
            observations[key].append(result)
            if result.get("report") and key not in saved and result["method"] == reports.METHOD:
                path = files.location(root, result["node"] or local, result["report"])
                data = files.read(path, "report.json")
                if data:
                    report = dict(json.loads(data), evaluation=result["run"])
                    saved[key] = (path, files.Report(report, root, result.get("coordinate")))
    return saved, observations


def residue_key(info, residue, run):
    # Never match a prepared model's sequential residue numbers to an author number.
    if residue in info["labels"] and info["reference"]:
        return "author", info["reference"], info["labels"][residue]
    return "model", run, residue


class ContactProfile:
    """One run, one source. Resolve numbering before counting unique pose hits."""

    def __init__(self, rows, saved, kind="", region=""):
        self.hits = {}
        self.counts = Counter()
        self.by_type = defaultdict(Counter)
        self.complete = Counter()
        self.partial = Counter()
        self.partial_by_type = defaultdict(Counter)
        for row in rows:
            key = row_id(row)
            if key not in saved or key in self.hits:
                continue
            info = saved[key][1]
            reference = info["reference"]
            unmapped = False
            sites = defaultdict(set)
            for name, interaction, part in info["hits"]:
                site = residue_key(info, name, row["run"])
                unmapped |= site[0] == "model"
                if (not region or region == part) and (not kind or interaction == kind):
                    sites[site].add(interaction)
            self.hits[key] = dict(sites)
            self.complete["model", row["run"]] += 1
            if reference and not unmapped:
                self.complete["author", reference] += 1
            for site, types in sites.items():
                self.counts[site] += 1
                self.by_type[site].update(types)
                # With incomplete numbering we can establish a hit but not an absence.
                if unmapped and site[0] == "author":
                    self.partial[site] += 1
                    self.partial_by_type[site].update(types)

    def frequency(self, site, kind=""):
        """Return the numerator and assessable denominator for this exact reference."""
        hits = self.by_type[site][kind] if kind else self.counts[site]
        extra = self.partial_by_type[site][kind] if kind else self.partial[site]
        return hits, self.complete[site[:2]] + extra


def fingerprints(rows, saved, kind="", region=""):
    """Deduplicate atom pairs per pose. Include assessed poses with zero hits."""
    profile = ContactProfile(rows, saved, kind, region)
    return {key: set(hits) for key, hits in profile.hits.items()}, profile.counts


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


def paired_groups(first, second):
    """Partition only compounds with verified results on both sides."""
    groups = defaultdict(set)
    labels = {("Present", "Present"): "Both", ("Present", "Absent"): "Focus only",
              ("Absent", "Present"): "Comparison only", ("Absent", "Absent"): "Neither"}
    for identity, pair in overlap(first, second).items():
        groups[labels.get(pair, " → ".join(pair))].add(identity)
    return dict(groups)


def consensus(states_by_run):
    """Unanimous contacts only, restricted to fully paired compounds."""
    if not states_by_run:
        return set(), set()
    common = set.intersection(*(set(states) for states in states_by_run.values()))
    return common, {identity for identity in common
                    if all(states[identity] == "Present" for states in states_by_run.values())}


def matching_pose(rows, saved, site, kind, region):
    """Prefer a measured, matching pose over a non-matching representative."""
    measured = [r for r in rows if row_id(r) in saved]
    profile = ContactProfile(measured, saved, kind, region)
    matches = [r for r in measured if site in profile.hits[row_id(r)] or
               (not site and profile.hits[row_id(r)])]
    choices = matches or measured
    return (scope.representative(choices) or choices[0]) if choices else None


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
