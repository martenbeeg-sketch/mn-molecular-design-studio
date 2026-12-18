"""Read-only checks on the coordinates of one Datasets representation."""
from __future__ import annotations

import math
import re
from bisect import bisect_left, bisect_right
from collections import defaultdict

from Bio.PDB.Polypeptide import is_aa, is_nucleic

from mn_molecular_design_studio.coordinate_coverage import model_coverage
from mn_molecular_design_studio.molecule_imports import read_coordinate_file
from mn_molecular_design_studio.preparation_findings import BACKBONE, missing_protein_atoms


def inspect_structure(data, filename, *, annotation_source=None, ranges=None, deposited=None):
    """Keep author IDs, including insertion codes. Never infer a sequence from a numbering jump."""
    structure, metadata = read_coordinate_file(data, filename)
    coverage = model_coverage(structure, metadata, filename, annotation_source=annotation_source, ranges=ranges,
                              deposited=deposited)
    model = next(structure.get_models())
    findings = defaultdict(list)
    sites, marks, components = {}, {}, set()
    for chain in model:
        cid = chain.id.strip() or "_"
        previous = None
        for residue in chain:
            number, insertion = residue.id[1], residue.id[2].strip()
            label = f"{cid} · {residue.resname} {number}{insertion}"
            if residue.resname in {"HOH", "DOD", "WAT"}:
                continue
            if residue.is_disordered():
                findings["alternate"].append(label)
            if any(not all(math.isfinite(float(x)) for x in atom.coord) for atom in residue.get_unpacked_list()):
                findings["invalid"].append(label)
            protein = is_aa(residue)
            if not (protein or is_nucleic(residue)):
                findings["components"].append(label)
                components.add(residue.resname.strip())
                continue
            site = (cid, number, insertion)
            sites[site] = residue.resname
            if not protein:
                previous = None
                continue
            if not is_aa(residue, standard=True):
                findings["modified"].append(label)
                marks[site] = "modified"
            missing = sorted(BACKBONE.difference(residue.child_dict))
            if missing:
                marks[site] = "incomplete"
                findings["backbone"].append(f"{label} lacks {', '.join(missing)}")
            elif sidechain := missing_protein_atoms(residue.resname, residue.child_dict):
                marks[site] = "incomplete"
                findings["sidechain"].append(f"{label} lacks {', '.join(sidechain)}")
            if previous is not None and 0 <= number - previous.id[1] <= 1 and "C" in previous and "N" in residue:
                distance = previous["C"] - residue["N"]
                if distance > 2.2:
                    left = f"{previous.id[1]}{previous.id[2].strip()}"
                    findings["break"].append(f"{cid} · {left}–{number}{insertion} ({distance:.1f} Å)")
            previous = residue
    _mark_segments(sites, coverage["segments"], marks)
    return {**coverage, "sites": sites, "marks": marks, "components": sorted(components),
            "findings": dict(findings), "models": len(structure)}


def _author_site(chain, label):
    number, insertion = re.fullmatch(r"(-?\d+)(.*)", label).groups()
    return chain, int(number), insertion


def _mark_segments(sites, segments, marks):
    # Missing residues have no loci in Mol*. Mark only the nearest actual
    # flanks in the same chain, never synthetic positions or sequence offsets.
    ordered = sorted(sites)
    for row in segments:
        if row["kind"] == "numbering_jump":
            continue
        chain = row["chain"]
        left = bisect_left(ordered, _author_site(chain, row["first"]))
        right = bisect_right(ordered, _author_site(chain, row["last"]))
        if row["kind"] == "zero_occupancy":
            for site in ordered[left:right]:
                marks[site] = "incomplete"
        else:
            for index in (left - 1, right):
                if 0 <= index < len(ordered) and ordered[index][0] == chain:
                    marks.setdefault(ordered[index], "gap")


def viewer_marks(report):
    return [(*site, report["sites"][site], kind) for site, kind in report["marks"].items()]
