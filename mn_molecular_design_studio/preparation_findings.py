"""Contract between Datasets and the bundled MN-Ligand preparation adapter."""
from __future__ import annotations

import re

from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB.ic_data import residue_atom_bond_state

from mn_molecular_design_studio.protein_modelling import MAX_MODELED_GAP, parse_options


BACKBONE = frozenset({"N", "CA", "C", "O"})


def missing_protein_atoms(name, observed):
    """Expected heavy atoms for a standard residue, excluding hydrogens and terminal OXT."""
    code = protein_letters_3to1.get(name)
    if not code:
        return []
    expected = BACKBONE.union(residue_atom_bond_state.get(code, {}))
    if code != "G":
        expected = expected.union({"CB"})
    return sorted(expected.difference(observed))


def _validate_sites(sites):
    if (not isinstance(sites, list) or len(sites) > 500 or
            not all(isinstance(site, str) and re.fullmatch(r"[A-Z0-9]{1,3}\|[A-Za-z0-9_]\|-?\d{1,4}\|[A-Za-z0-9_]", site)
                    for site in sites) or len(set(sites)) != len(sites)):
        raise ValueError("Choose at most 500 distinct sites per finding type.")


def parse_preparation_options(parameters):
    """Legacy jobs retain their settings. A checklist must never imply global repair."""
    value = parameters.get("modelling_options")
    if isinstance(value, dict) and "openmm_ligands" in value:
        if not parameters.get("repair", True) or not parameters.get("refine_rebuilt_positions", True):
            raise ValueError("Ligand context requires OpenMM refinement.")
        rest = dict(value)
        sites = rest.pop("openmm_ligands")
        _validate_sites(sites)
        options = parse_preparation_options({**parameters, "modelling_options": rest or None})
        return {**options, "openmm_ligands": sites}
    if not isinstance(value, dict) or "findings" not in value:
        return parse_options(value)
    selected = value["findings"]
    if (set(value) - {"findings", "gaps", "ligand_references"} or not isinstance(selected, dict)
            or set(selected) - {"atoms", "modified", "ligands"}):
        raise ValueError("Choose only supported findings for this preparation.")
    for sites in selected.values():
        _validate_sites(sites)
    options = parse_options({"gaps": value["gaps"]}) if "gaps" in value else {}
    refs = value.get("ligand_references", {})
    if not isinstance(refs, dict) or set(refs) - set(selected.get("ligands", [])):
        raise ValueError("Provide ligand references only for selected sites.")
    if any(not isinstance(ref, str) or not re.fullmatch(r"[!-~]{1,4096}", ref) for ref in refs.values()):
        raise ValueError("Enter one reference SMILES per selected ligand.")
    if refs:
        options["ligand_references"] = refs
    if not options and not any(selected.values()):
        raise ValueError("Select at least one repair.")
    if (parameters.get("repair") is not bool(selected.get("atoms"))
            or parameters.get("map_modified_residues") is not False
            or parameters.get("max_internal_gap") != 0
            or parameters.get("preserve_original_backbone") is not True
            or parameters.get("extension_sequence") or parameters.get("trim_ranges_json")):
        raise ValueError("Selected findings cannot be combined with automatic repairs or other edits.")
    return {**options, "findings": selected}


def site_key(line):
    return "|".join((line[17:20].strip(), line[21].strip() or "_", line[22:26].strip(), line[26].strip() or "_"))


def catalogue(source):
    """Run inside the bundled ligand runtime only. No repair, job creation or network calls."""
    from Bio.PDB.Polypeptide import is_aa, is_nucleic
    from mn_ligand.workflows.bound_ligand_md import MODIFIED_RESIDUE_MAPPINGS
    from mn_ligand.workflows.protein_preparation import (
        CANONICAL_AMINO_ACIDS, coordinate_gap_candidates, detect_noncanonical_residues, structure_ligands,
    )

    observed = {}
    for line in source.splitlines():
        if line.startswith("ATOM  ") and len(line) >= 27 and line[17:20].strip() in CANONICAL_AMINO_ACIDS:
            observed.setdefault(site_key(line), set()).add(line[12:16].strip())
    atoms = {key: missing for key, names in observed.items()
             if (missing := missing_protein_atoms(key.split("|")[0], names))}
    modified = {}
    for site in detect_noncanonical_residues(source):
        target = site["suggested_target"]
        if not target and site["evidence"] == "unresolved":
            target = MODIFIED_RESIDUE_MAPPINGS.get(site["resname"], {}).get("target", "")
        modified[site["key"]] = target
    gaps = [row for row in coordinate_gap_candidates(source) if row["numbering_gap_length"] <= MAX_MODELED_GAP]
    ligands = {row["key"]: {"ccd": row["ccd_id"]} for row in structure_ligands(source, "pdb")
               if not is_aa(row["resname"]) and not is_nucleic(row["resname"])}
    return {"atoms": atoms, "modified": modified, "gaps": gaps, "ligands": ligands}


def validate_selection(options, available):
    for key in options.get("openmm_ligands", []):
        if key not in available["ligands"]:
            raise ValueError(f"{key} is not a bound ligand in this trim. Review the OpenMM selection.")
    if "findings" not in options:
        return
    selected = options["findings"]
    for kind, keys in selected.items():
        for key in keys:
            if not available[kind].get(key):
                raise ValueError(f"{key} is not a supported {kind} finding in this trim.")
    for key in selected.get("ligands", []):
        if not available["ligands"][key]["ccd"] and not options.get("ligand_references", {}).get(key):
            raise ValueError(f"Enter a reference SMILES for {key.split('|')[0]} or leave this ligand unchecked.")
    remaining = set(available["modified"]) - set(selected.get("modified", []))
    if options.get("gaps") and remaining:
        raise ValueError("MN-Ligand needs all modified sites resolved before rebuilding gaps. "
                         "Select their replacements or leave the gap unchecked.")
    candidates = {(row["chain"], row["left_resseq"], row["right_resseq"]) for row in available["gaps"]}
    for gap in options.get("gaps", []):
        pair = gap["chain"], gap["left_resseq"], gap["right_resseq"]
        if pair not in candidates:
            raise ValueError("Choose a gap between distinct observed flanks in the retained structure.")
        candidates.remove(pair)


def selected_atom_output(source, repaired, selected, available):
    """PDBFixer operates on the protein. Only publish additions at explicitly chosen sites."""
    wanted = {key: set(available["atoms"][key]) for key in selected}
    additions = {key: {} for key in selected}
    for line in repaired.splitlines():
        if not line.startswith("ATOM  "):
            continue
        key = site_key(line)
        if key in wanted and line[12:16].strip() != "OXT" and line[76:78].strip() not in {"H", "D"}:
            name = line[12:16].strip()
            if name in wanted[key]:
                additions[key][name] = line
    lines = source.splitlines()
    existing, last = {key: set() for key in selected}, {}
    for i, line in enumerate(lines):
        if line.startswith("ATOM  ") and (key := site_key(line)) in wanted:
            existing[key].add(line[12:16].strip())
            last[key] = i
    insert = {}
    for key in selected:
        if key not in last or not wanted[key] <= additions[key].keys():
            raise ValueError(f"PDBFixer did not return the requested heavy atoms at {key}.")
        insert[last[key]] = [line for name, line in additions[key].items() if name not in existing[key]]
    result, serial = [], 0
    for i, line in enumerate(lines):
        for record in (line, *insert.get(i, [])):
            if record.startswith(("ATOM  ", "HETATM", "TER   ")):
                serial += 1
                if serial > 99999:
                    raise ValueError("Prepared complex exceeds the PDB 99,999-atom serial limit.")
                record = f"{record[:6]}{serial:5d}{record[11:]}"
            if not record.startswith("CONECT"):
                result.append(record)
    return "\n".join(result) + "\n"


def retain_modres(content, deposition):
    """PDBIO drops MODRES. Carry only exact, retained author-site matches into the job."""
    if b"MODRES" not in deposition:
        return content
    sites = {site_key(line) for line in content.decode().splitlines()
             if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 27}
    records = []
    for line in deposition.decode("utf-8", errors="replace").splitlines():
        if line.startswith("MODRES") and len(line) >= 27:
            key = "|".join((line[12:15].strip(), line[16].strip() or "_", line[18:22].strip(), line[22].strip() or "_"))
            if key in sites:
                records.append(line + "\n")
    return "".join(records).encode() + content
