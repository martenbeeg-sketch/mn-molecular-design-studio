"""Explain SMILES import failures without guessing a chemical structure."""
from __future__ import annotations

import re

_INVISIBLE = re.compile("[\u200b\u200c\u200d\u2060\ufeff]")


def _parse_error(text):
    """Report a likely syntax problem only after the actual parser failed."""
    if re.search(r"\s", text):
        return "Extra text in the SMILES field. Put the name in a separate column and check for spaces."
    if text.startswith(("InChI=", "InChIKey=")):
        return "Different identifier format. Supply a SMILES string for this compound."
    if ">" in text and "->" not in text:
        return "Possible reaction SMILES. Supply one compound per row."
    if text.count("[") != text.count("]"):
        return "Unmatched square bracket. Check the opening and closing brackets around each atom."
    backbone = re.sub(r"\[[^]]*\]", "", text)
    if backbone.count("(") != backbone.count(")"):
        return "Unmatched parenthesis. Check where each branch begins and ends."
    open_rings = set()
    for match in re.finditer(r"%\(\d+\)|%\d\d|\d", backbone):
        label = match.group()
        if label in open_rings:
            open_rings.remove(label)
        else:
            open_rings.add(label)
    if open_rings:
        label = next(iter(open_rings))
        return f"Unpaired ring label. Check both ends of ring {label} against the original structure."
    return "Unrecognized SMILES. Check the column, atom symbols, capitalization and bond notation."


def _chemistry_error(text, params):
    from rdkit import Chem

    # Inspect the unsanitized graph only to explain the rejection. Never import it.
    params.sanitize = params.removeHs = False
    mol = Chem.MolFromSmiles(text, params)
    if mol is None:
        return _parse_error(text)
    for problem in Chem.DetectChemistryProblems(mol):
        if problem.GetType() == "AtomValenceException":
            index = problem.GetAtomIdx()
            symbol = mol.GetAtomWithIdx(index).GetSymbol()
            return f"Invalid valence. Check the bonds and formal charge on atom {index + 1} ({symbol})."
        if "Kekulize" in problem.GetType():
            return "Inconsistent aromaticity. Check aromatic atoms, ring bonds and explicit hydrogens."
    return "RDKit could not sanitize this structure. Check the atoms, charges and bond orders."


def validated_compound_smiles(smiles):
    from rdkit import Chem, rdBase

    if not smiles.strip():
        raise ValueError("Blank SMILES. Supply a structure or keep this row in the report only.")
    if _INVISIBLE.search(smiles):
        raise ValueError("Invisible character. Check the copied text for hidden formatting.")
    if any(c in smiles for c in "\n\r\x00"):
        raise ValueError("Unexpected line break or control character. Use one SMILES per cell.")
    # RDKit can accept a trailing name after a CXSMILES block even with
    # parseName disabled. Only the list reader may split off a name.
    if "|" in smiles and not re.fullmatch(r"[^\s|]+[ \t]+\|[^|]*\|", smiles):
        raise ValueError("Check the CXSMILES block. End the structure at the closing | and put names in a separate field.")
    if not smiles.partition(" |")[0].isascii():
        raise ValueError("Unexpected character. Check for typographic quotes or nonstandard symbols.")
    params = Chem.SmilesParserParams()
    # By default RDKit accepts arbitrary trailing text as a molecule name.
    # A name has its own field by the time we validate an import row.
    params.parseName = False
    with rdBase.BlockLogs():
        molecule = Chem.MolFromSmiles(smiles, params)
        if molecule is None:
            raise ValueError(_chemistry_error(smiles, params))
    if any(atom.GetAtomicNum() == 0 for atom in molecule.GetAtoms()):
        raise ValueError("Placeholder atom. Replace dummy or query atoms with the intended elements.")
    if molecule.GetNumHeavyAtoms() < 1:
        raise ValueError("No heavy atoms. Check that the SMILES describes the intended compound.")
    return molecule


def _annotation_stripped_candidate(source_smiles: str) -> str:
    """Suggest removal of known vendor dot-annotations without changing input."""
    parts = []
    current = []
    bracket_depth = 0
    for character in source_smiles:
        if character == "[":
            bracket_depth += 1
        elif character == "]" and bracket_depth:
            bracket_depth -= 1
        if character == "." and bracket_depth == 0:
            parts.append("".join(current))
            current = []
        else:
            current.append(character)
    parts.append("".join(current))
    retained = []
    for part in parts:
        token = part.strip()
        if re.fullmatch(
            r"\[(?:Z|E|Rotation|\(\+\)|\(-\)|\+|-|"
            r"(?:\d+(?:\.\d+)?|\d+/\d+)"
            r"(?:\s+[A-Za-z0-9+\-]+)?)\]",
            token,
            flags=re.IGNORECASE,
        ):
            continue
        retained.append(part)
    return ".".join(retained) if len(retained) < len(parts) else ""


def cleanup_candidate(text):
    """Offer one explainable, validated edit. Never join tokens or remove arbitrary fragments."""
    candidate, reason = "", ""
    if _INVISIBLE.search(text):
        candidate = _INVISIBLE.sub("", text)
        reason = "Remove invisible formatting"
    elif len(text) > 2 and text[0] + text[-1] in {'""', "''", "“”", "‘’"}:
        candidate = text[1:-1].strip()
        reason = "Remove surrounding quotes"
    else:
        candidate = _annotation_stripped_candidate(text)
        reason = "Remove vendor annotation"
    if candidate and candidate != text:
        try:
            validated_compound_smiles(candidate)
        except ValueError:
            pass
        else:
            return candidate, reason
    return "", ""
