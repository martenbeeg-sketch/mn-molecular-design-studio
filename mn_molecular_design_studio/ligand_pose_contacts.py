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
class ChargedGroups:
    protein_atoms: tuple[PoseAtom, ...]
    ligand_atoms: tuple[PoseAtom, ...]
    centers: tuple[tuple[float, float, float], tuple[float, float, float]]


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
    groups: ChargedGroups | None = None


def native_display_coordinates(pdb, pairs):
    """Repair duplicate PDB serials for display only when native contacts use input-order indices."""
    lines = pdb.splitlines()
    atoms = [line for line in lines if line.startswith(("ATOM  ", "HETATM"))]
    if (len(atoms) > 99999 or len({line[6:11] for line in atoms}) == len(atoms)
            or sum(line.startswith("MODEL ") for line in lines) > 1):
        return pdb
    rows = list(csv.DictReader(io.StringIO(pairs)))
    if not rows or any(row.get("protein_atom_serial") or row.get("ligand_atom_serial")
                       or not all(str(row.get(k, "")).isdigit() and int(row[k]) < len(atoms)
                                  for k in ("protein_atom_index", "ligand_atom_index")) for row in rows):
        return pdb
    # Serial-based connectivity records cannot be carried across an ambiguous renumbering.
    displayed = "\n".join(f"{line[:6]}{i:5d}{line[11:]}" for i, line in enumerate(atoms, 1)) + "\nEND\n"
    mapped = pose_atoms(displayed)
    if len(mapped) != len(atoms):
        return pdb
    names = {}
    for row in rows:
        first, second = (mapped[int(row[k]) + 1] for k in ("protein_atom_index", "ligand_atom_index"))
        if (first.ligand or not second.ligand or first.residue != row.get("protein_residue")
                or first.name != row.get("protein_atom")):
            return pdb
        label = row.get("ligand_atom") or ""
        if label:
            element = second.pdb_line[76:78].strip().upper()
            if (not label.isalnum() or len(label) > 4 or label.upper().rstrip("0123456789") != element
                    or names.setdefault(second.serial, label) != label):
                return pdb
    # Some archived ligand blocks have element names only. Use the verified
    # report labels for contacted atoms, leaving unreported positions unlinked.
    ligands = [a for a in mapped.values() if a.ligand]
    if len({a.name for a in ligands}) < len(ligands) and len(set(names.values())) == len(names):
        rows = displayed.splitlines()
        for i, atom in enumerate(ligands, 1):
            name = names.get(atom.serial, f"X{i}")
            if len(name) > 4 or (atom.serial not in names and name in names.values()):
                return displayed
            line = atom.pdb_line
            rows[atom.serial - 1] = line[:12] + name.center(4) + line[16:]
        displayed = "\n".join(rows) + "\n"
    return displayed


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


def _plip_charged_group(fields, ids_key, center_key, atoms):
    ids, center = fields.get(ids_key), fields.get(center_key)
    if not isinstance(ids, list) or not ids or not isinstance(center, dict):
        return None
    try:
        members = tuple(atoms[int(serial)] for serial in ids)
        point = tuple(float(center[axis]) for axis in "xyz")
    except (KeyError, TypeError, ValueError, OverflowError):
        return None
    centroid = tuple(sum(coordinates) / len(members) for coordinates in zip(*(atom.position for atom in members)))
    if len(set(members)) != len(members) or not all(math.isfinite(value) for value in point):
        return None
    if math.dist(centroid, point) > 0.06:
        return None
    return members, point


def _plip_salt_bridge(fields, atoms, residue, distance):
    protein = _plip_charged_group(fields, "prot_idx_list", "protcoo", atoms)
    ligand = _plip_charged_group(fields, "lig_idx_list", "ligcoo", atoms)
    if not protein or not ligand or distance is None:
        return None
    protein_atoms, protein_center = protein
    ligand_atoms, ligand_center = ligand
    if (any(atom.ligand or atom.residue != residue for atom in protein_atoms)
            or any(not atom.ligand for atom in ligand_atoms)
            or abs(math.dist(protein_center, ligand_center) - distance) > 0.06):
        return None
    return ChargedGroups(protein_atoms, ligand_atoms, (protein_center, ligand_center))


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


def pose_contacts(method, data, atoms, *, limit=20000, plip_archive_order=False):
    """Retain group contacts with unknown endpoints and verify atom pairs against the PDB."""
    # Trajectory PLIP scores consecutive atom IDs in archive order. Map them
    # back to the original frame serials, where stripping TER can leave gaps.
    plip_order = dict(enumerate(atoms.values(), start=1)) if method == "plip" else {}
    plip_atoms = plip_order if plip_archive_order else atoms
    atom_order = list(atoms.values())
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
        if method == "plip" and kind == "salt_bridge":
            groups = _plip_salt_bridge(fields, plip_atoms, residue, distance)
            if groups is None and not plip_archive_order:
                # Archived static poses can have PDB serial gaps that PLIP closes.
                groups = _plip_salt_bridge(fields, plip_order, residue, distance)
            regions = {protein_atom_region(atom.name) for atom in groups.protein_atoms} if groups else set()
            region = next(iter(regions)) if len(regions) == 1 else "unassigned"
            contacts.append(PoseContact(kind, label, residue, "", "", distance, evidence,
                                        protein_region=region, groups=groups))
            continue
        if ids:
            protein_point, ligand_point = (plip_atoms.get(serial) for serial in ids)
            if kind == "halogen_bond" and protein_point and protein_point.ligand:
                protein_point, ligand_point = ligand_point, protein_point
            if (protein_point and ligand_point and not protein_point.ligand and ligand_point.ligand
                    and protein_point.residue == residue and (not plip_archive_order or (
                        distance is not None and abs(math.dist(protein_point.position, ligand_point.position) - distance) <= 0.06
                    ))):
                protein, ligand = protein_point.name, ligand_point.name
        left, right = native_names[residue, protein], ligand_names[ligand]
        if method == "native_ligand_interactions" and row.get("protein_atom_serial") and row.get("ligand_atom_serial"):
            try:
                first, second = (atoms.get(int(row[field])) for field in ("protein_atom_serial", "ligand_atom_serial"))
                left = [first] if first and not first.ligand and (first.residue, first.name) == (residue, protein) else []
                right = [second] if second and second.ligand and second.name == ligand else []
            except ValueError:
                left, right = [], []
        elif method == "native_ligand_interactions" and row.get("protein_atom_index") and row.get("ligand_atom_index"):
            # Native reports use zero-based input indices. SDF names can differ
            # from PDB names (F20 vs F2). Require matching atoms AND geometry.
            try:
                i, j = int(row["protein_atom_index"]), int(row["ligand_atom_index"])
                first, second = atom_order[i], atom_order[j]
                element = second.pdb_line[76:78].strip().upper()
                if (0 <= i < j and not first.ligand and second.ligand
                        and (first.residue, first.name) == (residue, protein)
                        and element and ligand.upper().rstrip("0123456789") == element
                        and distance is not None and kind != "water_bridge"
                        and abs(math.dist(first.position, second.position) - distance) <= 0.06):
                    left, right, ligand = [first], [second], second.name
            except (ValueError, IndexError):
                pass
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


def contact_diagram_data(contacts, selected_contact=None):
    """Project reported contacts onto the existing single-pose drawing."""
    residues = {}
    ordered = sorted(contacts, key=lambda contact: (contact != selected_contact, not (contact.endpoints or contact.groups),
                    contact.distance if contact.distance is not None else math.inf))
    for contact in ordered:
        row = residues.setdefault(contact.residue, {"residue": contact.residue, "atom_endpoints": {},
                                                    "protein_regions": set(), "pose_links": {}})
        row["protein_regions"].add(contact.protein_region)
        row[INTERACTIONS[contact.kind][1]] = 1.0
        if contact.groups:
            protein = tuple(atom.name for atom in contact.groups.protein_atoms)
            ligand = tuple(atom.name for atom in contact.groups.ligand_atoms)
            row["pose_links"].setdefault((contact.kind, contact.protein_region, protein, ligand), {
                "protein_group": protein, "ligand_group": ligand, "kind": contact.kind,
                "protein_region": contact.protein_region, "selected": contact == selected_contact,
            })
            continue
        water_bridge = contact.kind == "water_bridge" and contact.evidence in {"bonded hydrogen", "distance only"}
        if not (contact.protein_atom and contact.ligand_atom and (contact.endpoints or water_bridge)):
            continue
        pair = {
            "ligand_atom": contact.ligand_atom, "protein_atom": contact.protein_atom, "evidence": contact.evidence,
            "protein_region": contact.protein_region, "kind": contact.kind, "selected": contact == selected_contact,
        }
        # A geometric search can return hundreds of pairs. Show the closest
        # pair in each region, with priority for the selected pair.
        key = (contact.kind, contact.protein_region)
        if contact.kind != "contact":
            key += (contact.protein_atom, contact.ligand_atom)
        row["pose_links"].setdefault(key, pair)
        row["atom_endpoints"].setdefault(contact.kind, pair)
    for row in residues.values():
        row["pose_links"] = list(row["pose_links"].values())
        row["protein_regions"] = " / ".join(region for region in ("BB", "SC", "Unassigned")
            if ("unassigned" if region == "Unassigned" else region) in row["protein_regions"])
    return {"input_type": "pose", "contacts": {"residues": list(residues.values())}}
