"""Display-only alignment of the observed protein chains in saved comparison snapshots."""
from __future__ import annotations

from dataclasses import dataclass

import gemmi
from Bio.Align import PairwiseAligner

from .complex_analysis_placement import fit_ca_atom_superimposer

# Bound traceback memory and the number of interactive residues sent to one browser.
MAX_CELLS = 8_000_000
MAX_COLUMNS = 6000


@dataclass
class Site:
    letter: str
    label: str
    serials: list[int]
    ca: int | None
    xyz: list[float] | None

    def get_coord(self):
        return self.xyz


def read_chains(model):
    """Use exactly the same atom serials as the viewer, with original chain names for labels."""
    if not model.get("pdb"):
        return {}
    chains = {}
    for chain in gemmi.read_pdb_string(model["pdb"])[0]:
        label = model.get("chain_names", {}).get(chain.name, chain.name) or "(blank)"
        sites = []
        for residue in chain:
            info = gemmi.find_tabulated_residue(residue.name)
            if not info.is_amino_acid():
                continue
            ca = residue.find_atom("CA", "*")
            sites.append(Site((info.one_letter_code.strip() or "X").upper(),
                              f"{label} · {residue.name} {residue.seqid}",
                              [atom.serial for atom in residue], ca.serial if ca else None,
                              ca.pos.tolist() if ca else None))
        if sites:
            chains.setdefault(label, []).extend(sites)
    return chains


def _pair(reference, other):
    """Map observed residues onto the reference, retaining insertions at each boundary."""
    a, b = ("".join(site.letter for site in row) for row in (reference, other))
    if a == b:
        return list(range(len(a))), {}, False
    if len(a) * len(b) > MAX_CELLS:
        raise ValueError("These chains are too large for interactive alignment. Choose shorter chains.")
    aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                              open_gap_score=-4, extend_gap_score=-1)
    alignments = iter(aligner.align(a, b))
    columns = next(alignments).indices.T.tolist()
    ambiguous = next(alignments, None) is not None
    paired, insertions = [], {}
    for left, right in columns:
        if left < 0:
            insertions.setdefault(len(paired), []).append(right)
        else:
            paired.append(None if right < 0 else right)
    return paired, insertions, ambiguous


def _fit(model, reference, sites, paired):
    fixed, moving = [], []
    for left, right in zip(reference, paired):
        if right is not None and left.ca is not None and sites[right].ca is not None:
            fixed.append(left)
            moving.append(sites[right])
    try:
        fitter, matrix = fit_ca_atom_superimposer(fixed, moving, require_non_collinear=True)
    except ValueError as exc:
        return {"error": str(exc)}
    transform = gemmi.Transform()
    transform.mat.fromlist([row[:3] for row in matrix[:3]])
    transform.vec.fromlist([row[3] for row in matrix[:3]])
    copy = gemmi.read_pdb_string(model["pdb"])
    copy[0].transform_pos_and_adp(transform)
    return {"pdb": copy.make_minimal_pdb(), "pairs": len(fixed), "rmsd": float(fitter.rms)}


def aligned_models(models, chains, reference, *, overlay):
    """Align each selected chain to one reference. Insertions do not define additional fit pairs."""
    if len(chains) != len(models) or not chains[reference][1]:
        raise ValueError("Choose a reference with a saved protein chain.")
    fixed = chains[reference][1]
    if any(len(sites) > MAX_COLUMNS for _, sites in chains):
        raise ValueError("This chain is too long to display. Choose another chain.")
    mapped = [_pair(fixed, sites) if sites else ([None] * len(fixed), {}, False) for _, sites in chains]
    spaces = [max(len(insertions.get(i, [])) for _, insertions, _ in mapped) for i in range(len(fixed) + 1)]
    if len(fixed) + sum(spaces) > MAX_COLUMNS:
        raise ValueError("The combined alignment is too long to display. Choose fewer models.")
    output = []
    for i, (model, (name, sites), (paired, gaps, ambiguous)) in enumerate(zip(models, chains, mapped)):
        row = {**model, "chain": name, "ambiguous": ambiguous, "columns": [],
               "sites": [{"aa": s.letter, "label": s.label, "ca": s.ca, "serials": s.serials} for s in sites]}
        for pos, width in enumerate(spaces):
            inserts = gaps.get(pos, [])
            row["columns"].extend(inserts + [None] * (width - len(inserts)))
            if pos < len(fixed):
                row["columns"].append(paired[pos])
        if not sites:
            row["error"] = model.get("error") or "No observed protein chain."
        elif overlay and i != reference:
            row.update(_fit(model, fixed, sites, paired))
        if row.get("error"):
            row["pdb"] = ""
        output.append(row)
    return {"models": output, "reference": reference, "overlay": overlay}
