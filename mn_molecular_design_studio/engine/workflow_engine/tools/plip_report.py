"""Import PLIP XML while retaining the atoms and centers of charged groups."""
from __future__ import annotations

import csv
import io
import json
from pathlib import Path
import sys
from xml.etree import ElementTree


_GROUP_FIELDS = ("prot_idx_list", "lig_idx_list", "protcoo", "ligcoo")


def read_plip_report(xml):
    rows = []
    for interactions in ElementTree.fromstring(xml).findall(".//bindingsite/interactions"):
        for group in interactions:
            kind = group.tag.replace("_", " ").rstrip("s")
            for item in group:
                fields = {child.tag: (child.text or "").strip() for child in item}
                if kind == "salt bridge":
                    for key in ("prot_idx_list", "lig_idx_list"):
                        fields[key] = [child.text for child in item.findall(f"{key}/idx")]
                    for key in ("protcoo", "ligcoo"):
                        fields[key] = {child.tag: child.text for child in item.findall(f"{key}/*")}
                rows.append({
                    "interaction_type": kind,
                    "protein_chain": fields.get("reschain") or fields.get("protchain", ""),
                    "protein_residue_name": fields.get("restype") or fields.get("resname", ""),
                    "protein_residue_number": fields.get("resnr") or fields.get("resnum", ""),
                    "distance_angstrom": next((fields[key] for key in ("dist", "distance", "dist_a-w", "dist_d-a")
                                               if fields.get(key)), ""),
                    "angle_degree": next((fields[key] for key in ("angle", "don_angle", "acc_angle")
                                          if fields.get(key)), ""),
                    "native_fields_json": json.dumps(fields, sort_keys=True),
                })
    return rows


def _salt_bridge_signature(fields):
    return tuple(str(fields.get(key, "")) for key in ("reschain", "resnr", "restype", "reschain_lig",
                                                     "resnr_lig", "restype_lig", "dist", "protispos", "lig_group"))


def restore_plip_salt_bridges(pair_csv, load_xml):
    """Restore nested group fields in older CSVs using the exact saved report."""
    reader = csv.DictReader(io.StringIO(pair_csv))
    rows = list(reader)
    missing = []
    for row in rows:
        if (row.get("interaction_type") or "").casefold() != "salt bridge":
            continue
        try:
            fields = json.loads(row.get("native_fields_json") or "{}")
        except ValueError:
            continue
        if isinstance(fields, dict) and fields.get("dist") and not all(fields.get(key) for key in _GROUP_FIELDS):
            missing.append((row, fields))
    if not missing:
        return pair_csv
    try:
        xml = load_xml()
        if not xml:
            return pair_csv
        reported = read_plip_report(xml)
    except (OSError, ElementTree.ParseError):
        return pair_csv

    groups = {}
    for row in reported:
        if row["interaction_type"] != "salt bridge":
            continue
        fields = json.loads(row["native_fields_json"])
        signature = _salt_bridge_signature(fields)
        geometry = {key: fields[key] for key in _GROUP_FIELDS}
        if signature in groups and groups[signature] != geometry:
            groups[signature] = None
        else:
            groups[signature] = geometry

    changed = False
    for row, fields in missing:
        geometry = groups.get(_salt_bridge_signature(fields))
        if geometry and all(geometry.values()):
            row["native_fields_json"] = json.dumps({**fields, **geometry}, sort_keys=True)
            changed = True
    if not changed:
        return pair_csv
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=reader.fieldnames)
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def score_plip(path):
    from plip.exchange.report import StructureReport
    from plip.structure.preparation import PDBComplex

    molecule = PDBComplex()
    molecule.output_path = str(path.parent) + "/"
    molecule.load_pdb(str(path))
    ligands = [ligand for ligand in molecule.ligands if ligand.hetid == "LIG"]
    if len(ligands) != 1:
        raise ValueError("PLIP could not identify the selected ligand.")
    molecule.characterize_complex(ligands[0])
    StructureReport(molecule).write_xml()
    return read_plip_report((path.parent / "report.xml").read_bytes())


if __name__ == "__main__":
    score_plip(Path(sys.argv[1]))
