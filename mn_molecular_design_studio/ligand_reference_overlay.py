"""Display saved Pharmit features in a verified contact-view coordinate frame."""

import hashlib

from mn_molecular_design_studio.engine.workflow_engine.workflows.pharmit_pose import points


FEATURE_COLORS = {
    "HydrogenDonor": "#2873cb", "HydrogenAcceptor": "#ca4f63", "Hydrophobic": "#ad831d",
    "PositiveIon": "#6158ad", "NegativeIon": "#e06429", "Aromatic": "#148075",
}


def feature_overlay(query, receptor, query_receptor=None):
    """Project feature coordinates onto the original, identity-matched reference."""
    features = points(query)
    frame = query["frame"]
    expected = frame["receptor_sha256"]
    digest = hashlib.sha256(receptor.encode()).hexdigest()
    if digest == expected:
        return features
    if (digest != frame.get("reference_receptor_sha256") or not query_receptor
            or hashlib.sha256(query_receptor.encode()).hexdigest() != expected):
        raise ValueError("This interaction result and pharmacophore have different receptor frames.")

    import numpy as np
    from Bio.SVDSuperimposer import SVDSuperimposer

    fixed, moving = _heavy_atom_coordinates(receptor), _heavy_atom_coordinates(query_receptor)
    common = list(fixed.keys() & moving.keys())
    if len(common) < 20:
        raise ValueError("The reference structures have too few matching receptor atoms to place the pharmacophore.")
    alignment = SVDSuperimposer()
    alignment.set(np.array([fixed[key] for key in common]), np.array([moving[key] for key in common]))
    alignment.run()
    if alignment.get_rms() > 0.1:
        raise ValueError("The saved coordinate frames could not be reconciled for the pharmacophore overlay.")
    rotation, translation = alignment.get_rotran()
    return [(kind, tuple(np.array(position) @ rotation + translation), radius) for kind, position, radius in features]


def _heavy_atom_coordinates(pdb):
    atoms = {}
    for line in pdb.splitlines():
        if line.startswith("ATOM  ") and len(line) >= 54 and line[76:78].strip() not in {"H", "D"}:
            identity = (line[12:16], line[17:27])
            if identity in atoms:
                raise ValueError("The receptor has duplicate atom labels. Choose a prepared reference with one conformation.")
            atoms[identity] = [float(line[start:start + 8]) for start in (30, 38, 46)]
    return atoms


def feature_marker_pdb(features):
    """Render independent feature centers as small marker atoms in Mol*."""
    markers = []
    for index, (_, (x, y, z), _) in enumerate(features, 1):
        markers.append(f"HETATM{index:5d}  C   FTR Z{index:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C")
    return "\n".join([*markers, "END", ""])
