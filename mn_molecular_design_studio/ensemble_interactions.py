"""Link recorded MD interaction labels to one verified snapshot for display."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import re

from .md_residue_numbering import protein_residue_name
from .target_residue_numbering import protein_residue_inventory

REGIONS = {"": "Whole residue", "sidechain": "Side chain", "backbone": "Backbone"}


@dataclass(frozen=True)
class InteractionSelection:
    key: str
    sites: tuple[str, ...]
    selected: str
    axis: list | None


def frequency_band(values, cutoff):
    """Classify replica occupancies, never infer continuous residence time."""
    if not values or None in values:
        return "Incomplete"
    if not any(values):
        return "Zero"
    if min(values) >= cutoff:
        return "Frequent"
    if max(values) < cutoff:
        return "Occasional"
    return "Mixed"


def _site(label):
    if not isinstance(label, str):
        return None
    match = re.fullmatch(r"([A-Z0-9]{3})(-?\d+[A-Za-z]?) · chain ([^:\s^]+)", label)
    if match:
        name, number, chain = match.groups()
    else:
        match = re.fullmatch(r"([^:\s^]+):(-?\d+[A-Za-z]?):([A-Z0-9]{3})", label)
        if not match:
            return None
        chain, number, name = match.groups()
    return chain, number, protein_residue_name(name)


@dataclass(frozen=True)
class SnapshotLinks:
    matches: dict[str, str]
    residues: tuple = ()
    repeated: tuple = ()
    error: str = ""


def snapshot_links(text, filename, sites, axis):
    """Use exact identities or a complete matching single-chain protein axis.

    Partial contact lists must never be treated as an ordered protein sequence.
    If the saved axis contradicts the coordinates, even a coincident residue
    number could refer to the wrong residue.
    """
    try:
        chains = protein_residue_inventory(text.encode(), filename)
    except (RuntimeError, ValueError, UnicodeError):
        return SnapshotLinks({}, error="The protein residues could not be read from this snapshot.")
    labels = [label for chain in chains.values() for label, _ in chain]
    if axis and isinstance(axis, list) and len(labels) < len(axis) and filename.lower().endswith(".pdb"):
        # Some MD protonation variants are absent from Gemmi's amino-acid table.
        # Require all standard sites plus only recognized variants, in protein order.
        extra = []
        for line in text.splitlines():
            if line.startswith("ATOM  ") and len(line) >= 27 and line[12:16].strip() == "CA":
                extra.append(f"{line[21].strip() or '_'}:{line[22:27].strip()}:{line[17:20].strip()}")
        known = set(labels)
        if ([s for s in extra if s in known] == labels
                and all(protein_residue_name(s.split(":")[-1]) != s.split(":")[-1] for s in extra if s not in known)):
            labels = extra
    actual = [_site(label) for label in labels]
    if not actual or None in actual or len({site[:2] for site in actual}) != len(actual):
        return SnapshotLinks({}, error="The snapshot has missing or ambiguous residue identifiers.")
    lookup = dict(zip(actual, labels))
    repeated = ()
    if axis is not None:
        if not isinstance(axis, list) or len(axis) != len(labels):
            return SnapshotLinks({}, error="The report and snapshot contain different numbers of protein residues.")
        source = [_site(label) for label in axis]
        if None in source:
            return SnapshotLinks({}, error="Some report labels lack a readable chain, number or residue name.")
        if set(source) != set(actual):
            if len({site[0] for site in actual}) != 1 or len({site[0] for site in source}) != 1:
                return SnapshotLinks({}, error="Chain and residue identities differ between the report and snapshot.")
            differences = sum(a[2] != b[2] for a, b in zip(source, actual))
            if differences:
                return SnapshotLinks({}, error=f"Residue names disagree at {differences} of {len(actual)} positions "
                                               "between the report and snapshot. Check the original numbering.")
            counts = Counter(source)
            repeated = tuple(site for site in sites if counts[_site(site)] > 1)
            lookup = {site: label for site, label in zip(source, labels) if counts[site] == 1}
    matches = {site: lookup[key] for site in sites if (key := _site(site)) in lookup}
    if len(set(matches.values())) != len(matches):
        return SnapshotLinks({}, error="Multiple report labels point to the same snapshot residue.")
    return SnapshotLinks(matches, tuple(actual), repeated)


def snapshot_sites(text, filename, sites, axis):
    return snapshot_links(text, filename, sites, axis).matches


def snapshot_atoms(text, label):
    """Get camera and stick atom IDs only from this exact PDB site."""
    ids, seen = [], set()
    for line in text.splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or len(line) < 54:
            continue
        if not line[6:11].strip().isdigit():
            return []
        serial = int(line[6:11])
        if serial in seen:
            return []
        seen.add(serial)
        if f"{line[21].strip() or '_'}:{line[22:27].strip()}:{line[17:20].strip()}" != label:
            continue
        if line[76:78].strip() not in {"H", "D"}:
            ids.append(serial)
    return ids


def distance_traces(series, site):
    """A missing trace for the chosen site is never replaced with a nearby one."""
    traces = {}
    for replica, row in series.items():
        distances = row.get("contact_distance_series_angstrom")
        if isinstance(distances, dict) and site in distances:
            traces[f"Replica {replica}"] = row.get("time_ns"), distances[site]
    return traces
