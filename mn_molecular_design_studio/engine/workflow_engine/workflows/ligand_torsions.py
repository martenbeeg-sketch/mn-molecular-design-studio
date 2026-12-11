"""Evaluate saved dihedrals against the experimental torsion terms shipped by RDKit."""
from __future__ import annotations

from functools import lru_cache
import math


MAX_PENALTY = "rdkit_etkdg_max_torsion_penalty"


@lru_cache(maxsize=2048)
def _profile(coefficients):
    from numpy.polynomial.chebyshev import Chebyshev

    # RDKit's CrystalFF M6 potential is a cosine series. Its constant term
    # cancels when we subtract the global minimum of the same profile.
    # https://github.com/rdkit/rdkit/blob/Release_2023_03_3/Code/GraphMol/ForceFieldHelpers/CrystalFF/TorsionAngleM6.cpp
    potential = Chebyshev((0.0, *coefficients))
    candidates = [-1.0, 1.0]
    candidates.extend(float(root.real) for root in potential.deriv().roots()
                      if abs(root.imag) < 1e-10 and -1.0 < root.real < 1.0)
    values = [(float(potential(cosine)), cosine) for cosine in candidates]
    minimum = min(value for value, _ in values)
    preferred = sorted(math.degrees(math.acos(cosine)) for value, cosine in values
                       if math.isclose(value, minimum, rel_tol=1e-10, abs_tol=1e-10))
    return potential, minimum, preferred


def assess_torsions(ligand_file):
    """Return per-bond ETKDG penalties and explicit rule coverage for one SDF."""
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdDistGeom, rdMolTransforms

    supplier = Chem.SDMolSupplier(str(ligand_file), removeHs=False)
    if len(supplier) != 1 or supplier[0] is None:
        raise ValueError("Torsion assessment requires one chemically typed ligand SDF.")
    source = supplier[0]
    if source.GetNumConformers() != 1 or not source.GetConformer().Is3D():
        raise ValueError("Torsion assessment requires one 3D ligand conformation.")
    for atom in source.GetAtoms():
        atom.SetIntProp("studio_sdf_index", atom.GetIdx() + 1)
    molecule = Chem.RemoveHs(source)
    conformer = molecule.GetConformer()
    if not all(math.isfinite(value) for point in conformer.GetPositions() for value in point):
        raise ValueError("Torsion assessment requires finite ligand coordinates.")
    index = {atom.GetIdx(): atom.GetIntProp("studio_sdf_index") for atom in molecule.GetAtoms()}
    eligible = {}
    for bond in molecule.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        left, right = bond.GetBeginAtom(), bond.GetEndAtom()
        if all(atom.GetAtomicNum() > 1 and sum(nbr.GetAtomicNum() > 1 for nbr in atom.GetNeighbors()) >= 2
               for atom in (left, right)):
            eligible[bond.GetIdx()] = [index[left.GetIdx()], index[right.GetIdx()]]

    parameters = rdDistGeom.ETKDGv3()
    parameters.ETversion = 2
    parameters.useBasicKnowledge = False
    parameters.useMacrocycleTorsions = False
    parameters.useSmallRingTorsions = False
    rules = {int(row["bondIndex"]): row for row in rdDistGeom.GetExperimentalTorsions(molecule, parameters)}
    measurements = []
    for bond_index, atoms in eligible.items():
        row = {"bond_sdf_atoms": atoms, "status": "no_matching_profile"}
        if rule := rules.get(bond_index):
            indices = [int(atom) for atom in rule["atomIndices"]]
            coefficients = tuple(float(v) * int(sign) for v, sign in zip(rule["V"], rule["signs"]))
            if len(coefficients) != 6 or not all(math.isfinite(value) for value in coefficients):
                raise ValueError("RDKit returned an invalid ETKDG torsion profile.")
            row.update(sdf_atoms=[index[i] for i in indices], rule_smarts=str(rule["smarts"]))
            if any(coefficients):
                angle = rdMolTransforms.GetDihedralDeg(conformer, *indices)
                if not math.isfinite(angle):
                    row["status"] = "undefined_dihedral"
                else:
                    potential, minimum, preferred = _profile(coefficients)
                    penalty = max(0.0, float(potential(math.cos(math.radians(angle)))) - minimum)
                    row.update(status="measured", angle_degrees=float(angle),
                               preferred_absolute_angles_degrees=preferred, penalty=penalty)
            else:
                row["status"] = "flat_profile"
        measurements.append(row)
    measured = [row["penalty"] for row in measurements if row["status"] == "measured"]
    return {
        "method": "RDKit ETKDGv2 experimental torsion profiles",
        "rdkit_version": rdBase.rdkitVersion,
        "scope": "Acyclic nonterminal heavy-atom single bonds",
        "penalty_units": "ETKDG potential units above the minimum of the matching profile",
        "eligible_bonds": len(eligible),
        "profiled_bonds": len(measured),
        "unmeasured_bonds": len(eligible) - len(measured),
        "max_penalty": max(measured, default=None),
        "torsions": measurements,
    }
