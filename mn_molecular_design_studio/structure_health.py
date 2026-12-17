"""Read-only checks on the coordinates of one Datasets representation."""
from __future__ import annotations

import math
from collections import defaultdict

from Bio.PDB.Polypeptide import is_aa, is_nucleic

from mn_molecular_design_studio.coordinate_coverage import model_coverage
from mn_molecular_design_studio.molecule_imports import read_coordinate_file


def inspect_structure(data, filename, *, annotation_source=None, ranges=None):
    """Keep author IDs, including insertion codes. Never infer a sequence from a numbering jump."""
    structure, metadata = read_coordinate_file(data, filename)
    coverage = model_coverage(structure, metadata, filename, annotation_source=annotation_source, ranges=ranges)
    model = next(structure.get_models())
    findings = defaultdict(list)
    sites = {}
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
                continue
            sites[cid, number, insertion] = residue.resname
            if not protein:
                previous = None
                continue
            if not is_aa(residue, standard=True):
                findings["modified"].append(label)
            missing = sorted({"N", "CA", "C", "O"} - set(residue.child_dict))
            if missing:
                findings["backbone"].append(f"{label} lacks {', '.join(missing)}")
            if previous is not None and 0 <= number - previous.id[1] <= 1 and "C" in previous and "N" in residue:
                distance = previous["C"] - residue["N"]
                if distance > 2.2:
                    left = f"{previous.id[1]}{previous.id[2].strip()}"
                    findings["break"].append(f"{cid} · {left}–{number}{insertion} ({distance:.1f} Å)")
            previous = residue
    return {**coverage, "sites": sites, "findings": dict(findings), "models": len(structure)}
