"""Adapt saved single-pose interaction reports for the 2D and Mol* views."""

import csv
import io
import json
import math
from collections import defaultdict
from dataclasses import dataclass
from itertools import islice

from mn_molecular_design_studio.md_atom_interactions import INTERACTIONS


PROTEIN_REGIONS = {"BB": "Backbone (BB)", "SC": "Side chain (SC)", "unassigned": "Unassigned"}
_BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT", "OT1", "OT2", "H", "HN", "H1", "H2", "H3",
                   "1H", "2H", "3H", "HA", "HA1", "HA2", "HA3", "1HA", "2HA", "3HA"}


def protein_atom_region(name):
    """Classify a reported protein atom using the shared contact-view convention."""
    atom = str(name or "").strip().upper()
    return ("BB" if atom in _BACKBONE_ATOMS else "SC") if atom else "unassigned"


POSE_METHODS = {
    "native_ligand_interactions": "Native Ligand Interactions",
    "plip": "PLIP",
    "pandamap": "PandaMap",
}


@dataclass(frozen=True)
class PoseAtom:
    serial: int
    residue: str
    name: str
    position: tuple[float, float, float]
    pdb_line: str
    ligand: bool


@dataclass(frozen=True)
class PoseContact:
    kind: str
    label: str
    residue: str
    protein_atom: str
    ligand_atom: str
    distance: float | None
    evidence: str
    endpoints: tuple[int, int] | None = None
    protein_region: str = "unassigned"


def pose_atoms(pdb):
    """Resolve atom serials only within the exact saved, single-model PDB."""
    atoms = {}
    for line in pdb.splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or len(line) < 54:
            continue
        try:
            serial = int(line[6:11])
            position = tuple(float(line[start:start + 8]) for start in (30, 38, 46))
        except ValueError:
            continue
        if serial in atoms or not all(math.isfinite(value) for value in position):
            return {}
        name, component = line[12:16].strip(), line[17:20].strip()
        residue = f"{line[21].strip() or '_'}:{line[22:27].strip()}:{component}"
        atoms[serial] = PoseAtom(serial, residue, name, position, line,
                                line.startswith("HETATM") and component == "LIG")
    if len({atom.residue for atom in atoms.values() if atom.ligand}) != 1:
        return {}
    return atoms


def _finite_distance(value):
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) and result >= 0 else None


def _external_kind(label):
    name = label.casefold()
    if "hydrogen" in name:
        return "hydrogen_bond"
    if "hydrophobic" in name:
        return "hydrophobic"
    if "salt" in name:
        return "salt_bridge"
    if "water" in name:
        return "water_bridge"
    if "halogen" in name:
        return "halogen_bond"
    if "pi" in name.split():
        return "pi"
    return "other"


def _plip_atom_ids(kind, fields):
    if kind == "hydrophobic":
        protein, ligand = fields.get("protcarbonidx"), fields.get("ligcarbonidx")
    elif kind == "hydrogen_bond":
        donor, acceptor = fields.get("donoridx"), fields.get("acceptoridx")
        role = str(fields.get("protisdon") or "").casefold()
        protein, ligand = (donor, acceptor) if role == "true" else (acceptor, donor) if role == "false" else (None, None)
    elif kind == "halogen_bond":
        protein, ligand = fields.get("acc_idx"), fields.get("don_idx")
    else:
        return None
    try:
        return int(protein), int(ligand)
    except (TypeError, ValueError):
        return None


def reported_residue(method, row):
    if method == "native_ligand_interactions":
        return row.get("protein_residue") or ""
    number, component = row.get("protein_residue_number"), row.get("protein_residue_name")
    if not number or not component:
        return ""
    return f"{row.get('protein_chain') or '_'}:{number}:{component}"


def author_contact_csv(method, data, labels, reference_label, reference_sha256):
    """Retain the native engine fields and add explicit author provenance."""
    source = csv.DictReader(io.StringIO(data))
    output = io.StringIO()
    columns = ["analysis_residue", "author_residue", "author_reference", "author_reference_sha256"]
    writer = csv.DictWriter(output, fieldnames=[*(source.fieldnames or []), *columns])
    writer.writeheader()
    for row in source:
        native = reported_residue(method, row)
        author = labels.get(native, "")
        writer.writerow({**row, "analysis_residue": native, "author_residue": author,
                         "author_reference": reference_label if author else "",
                         "author_reference_sha256": reference_sha256 if author else ""})
    return output.getvalue()


def pose_contacts(method, data, atoms, *, limit=20000):
    """Retain group contacts with unknown endpoints and verify atom pairs against the PDB."""
    native_names = defaultdict(list)
    ligand_names = defaultdict(list)
    for atom in atoms.values():
        lookup, key = (ligand_names, atom.name) if atom.ligand else (native_names, (atom.residue, atom.name))
        lookup[key].append(atom)
    contacts = []
    for row in islice(csv.DictReader(io.StringIO(data)), limit):
        residue = reported_residue(method, row)
        reported_sidechain = ""
        if method == "native_ligand_interactions":
            kind = row.get("interaction")
            if kind not in INTERACTIONS:
                continue
            label = INTERACTIONS[kind][0]
            protein, ligand = row.get("protein_atom") or "", row.get("ligand_atom") or ""
            evidence = (row.get("evidence") or "").replace("_", " ")
            distance = _finite_distance(row.get("minimum_distance_angstrom"))
            ids = None
        else:
            label = row.get("interaction_type") or ""
            kind = _external_kind(label)
            if not label:
                continue
            try:
                raw = json.loads(row.get("native_fields_json") or "{}")
            except ValueError:
                raw = {}
            fields = raw if isinstance(raw, dict) else {}
            protein = str(fields.get("protein_atom") or "")
            ligand = str(fields.get("ligand_atom") or "")
            evidence = POSE_METHODS[method]
            distance = _finite_distance(row.get("distance_angstrom"))
            ids = _plip_atom_ids(kind, fields) if method == "plip" else None
            reported_sidechain = str(fields.get("sidechain", "")).casefold() if method == "plip" else ""
        if not residue:
            continue
        if ids:
            protein_point, ligand_point = (atoms.get(serial) for serial in ids)
            if kind == "halogen_bond" and protein_point and protein_point.ligand:
                protein_point, ligand_point = ligand_point, protein_point
            if (protein_point and ligand_point and not protein_point.ligand and ligand_point.ligand
                    and protein_point.residue == residue):
                protein, ligand = protein_point.name, ligand_point.name
        left, right = native_names[residue, protein], ligand_names[ligand]
        endpoints = None
        # Reported distances for bridges and group contacts are not direct atom-pair distances.
        if len(left) == len(right) == 1 and distance is not None and kind != "water_bridge":
            if abs(math.dist(left[0].position, right[0].position) - distance) <= 0.06:
                endpoints = (left[0].serial, right[0].serial)
        region = "unassigned"
        if len(left) == 1:
            region = protein_atom_region(left[0].name)
        elif reported_sidechain in {"true", "false"}:
            region = "SC" if reported_sidechain == "true" else "BB"
        contacts.append(PoseContact(kind, label, residue, protein, ligand, distance, evidence, endpoints, region))
    return contacts


def contact_diagram_data(contacts):
    """Project reported contacts onto the existing single-pose drawing."""
    residues = {}
    ordered = sorted(contacts, key=lambda contact: (contact.endpoints is None,
                    contact.distance if contact.distance is not None else math.inf))
    for contact in ordered:
        row = residues.setdefault(contact.residue, {"residue": contact.residue, "atom_endpoints": {}, "protein_regions": set()})
        row["protein_regions"].add(contact.protein_region)
        row[INTERACTIONS[contact.kind][1]] = 1.0
        row["atom_endpoints"].setdefault(contact.kind, {
            "ligand_atom": contact.ligand_atom, "protein_atom": contact.protein_atom, "evidence": contact.evidence,
        })
    for row in residues.values():
        row["protein_regions"] = " / ".join(region for region in ("BB", "SC", "Unassigned")
            if ("unassigned" if region == "Unassigned" else region) in row["protein_regions"])
    return {"input_type": "pose", "contacts": {"residues": list(residues.values())}}
