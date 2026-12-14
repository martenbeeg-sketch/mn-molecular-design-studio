"""Shared CCD ligand handling for BioEmu-2 starting coordinates."""

from __future__ import annotations

import re


_CCD_CODE = re.compile(r"[A-Z0-9]{1,5}")
LIGAND_CCD_HELP = (
    "Use the CCD residue name in the starting structure, or map a custom label to its CCD code. "
    "For example, LIG=T3 identifies liothyronine. Separate multiple mappings with commas. "
    "Keep the ligand atom names from the CCD entry."
)


def parse_ligand_ccd_overrides(value: str, mode: str) -> dict[str, str]:
    text = value.strip().upper()
    if not text:
        return {}
    if mode != "propagate":
        raise ValueError("Ligand CCD overrides apply to Propagate Structure.")
    overrides = {}
    for pair in re.split(r"[,\n]", text):
        label, separator, code = (item.strip() for item in pair.partition("="))
        if not separator or not _CCD_CODE.fullmatch(label) or not _CCD_CODE.fullmatch(code):
            raise ValueError("Enter ligand CCD overrides in the form LIG=T3, with commas between mappings.")
        if label in overrides:
            raise ValueError(f"Choose one CCD code for ligand label {label}.")
        overrides[label] = code
    return overrides


def rename_ligand_residues(structure, overrides: dict[str, str]) -> None:
    import gemmi

    for chain in structure[0]:
        for residue in chain:
            if residue.entity_type != gemmi.EntityType.NonPolymer:
                continue
            original = residue.name.upper()
            code = overrides.get(original, original)
            if (original in {"LIG", "UNL", "UNX"} and original not in overrides) or not _CCD_CODE.fullmatch(code):
                raise ValueError(f"Ligand {original} at {chain.name}:{residue.seqid} needs a CCD override, such as {original}=T3.")
            residue.name = code


def annotate_ligand_entities(structure, block) -> None:
    """Record CCD identities explicitly so BioEmu-2 can reconstruct the system."""
    import gemmi

    records = {"entity_id": [], "name": [], "comp_id": []}
    for entity in structure.entities:
        if entity.entity_type != gemmi.EntityType.NonPolymer:
            continue
        codes = {residue.name for subchain in entity.subchains for residue in structure[0].get_subchain(subchain)}
        if len(codes) != 1:
            raise ValueError(f"Unable to determine a single CCD code for ligand entity {entity.name}.")
        code = codes.pop()
        records["entity_id"].append(entity.name)
        records["name"].append(code)
        records["comp_id"].append(code)
    if records["entity_id"]:
        block.set_mmcif_category("_pdbx_entity_nonpoly.", records)


def read_coordinate_cif(source):
    """Complete the fields needed to reopen BioEmu-2 coordinates in Studio."""
    import gemmi

    document = gemmi.cif.read_file(str(source))
    block = document.sole_block()
    atoms = block.get_mmcif_category("_atom_site.")
    if atoms and ({"B_iso_or_equiv", "occupancy"} - atoms.keys()):
        atoms.setdefault("B_iso_or_equiv", ["0"] * len(atoms["id"]))
        atoms.setdefault("occupancy", ["1"] * len(atoms["id"]))
        block.set_mmcif_category("_atom_site.", atoms)
    if "non-polymer" in block.find_values("_entity.type") and not block.find_values("_pdbx_entity_nonpoly.comp_id"):
        annotate_ligand_entities(gemmi.make_structure_from_block(block), block)
    return document
