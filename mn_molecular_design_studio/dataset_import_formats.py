"""Conservative suggestions for the import wizard. Parsers still validate every row."""
from __future__ import annotations

import re
from pathlib import Path

from mn_molecular_design_studio import molecule_imports as imports


def _normalized(name):
    return re.sub(r"[\s-]+", "_", name.strip().casefold())


def column_kind(name):
    name = _normalized(name)
    if name in {"smiles", "canonical_smiles", "isomeric_smiles", "canonicalsmiles", "isomericsmiles", "smi"}:
        return "small_molecule"
    if name in {"dna", "dna_sequence", "rna", "rna_sequence"}:
        return name[:3]
    if name in {"sequence", "seq", "protein", "protein_sequence", "amino_acid_sequence", "binder_sequence",
                "target_sequence", "heavy", "light", "vh", "vl", "heavy_chain", "light_chain"}:
        return "protein"
    return None


def molecular_columns(columns):
    """Several SMILES encodings may describe one molecule, not separate chains."""
    matches = [column for column in columns if column_kind(column)]
    if sum(column_kind(name) == "small_molecule" for name in matches) > 1:
        return []
    return matches


def text_format(text):
    """Inspect a bounded sample. A short sequence may itself be valid SMILES."""
    sample = text[:32768].lstrip("\ufeff")
    lines = [line.strip() for line in sample.splitlines() if line.strip() and not line.lstrip().startswith("#")][:10]
    if not lines:
        return None
    if lines[0].startswith(">"):
        return "Paste sequences"
    if re.fullmatch(r"\S+ +\|[^|]*\|(?:\s+.*)?", lines[0]):
        return "SMILES"
    fields = [name.strip('" ') for name in re.split(r"[\t;,]", lines[0])]
    if any(column_kind(name) for name in fields) and (len(lines) > 1 or len(fields) > 1):
        return "Table"
    if len(fields) > 1:
        if any(_normalized(name) in {"id", "name", "compound_id", "molecule_id", "structure"} for name in fields):
            return "Table"
        # Delimiters alone cannot tell whether the first row is a header.
        return None
    if any(re.search(r"[0-9()\[\]=@#\\/+.]", line.split()[0]) for line in lines):
        return "SMILES"
    if any(len(line.split()) > 1 for line in lines):
        return "SMILES"
    if all(re.fullmatch(r"[a-zA-Z:*]+", line) for line in lines):
        # CCO, CCN and similar plain strings can also be sequences. Leave
        # these undecided until the user chooses the intended interpretation.
        if all(re.fullmatch(r"(?:[BCNOPSFIbcnops]|Cl|Br)+", line) for line in lines):
            return None
        return "Paste sequences"
    return None


def sequence_kind(text, filename=""):
    """Never infer DNA vs RNA vs protein solely from a shared alphabet."""
    if Path(filename).suffix.lower() == ".faa":
        return "protein"
    symbols = set()
    for line in text[:32768].upper().splitlines():
        if not line.lstrip().startswith(">"):
            symbols.update(c for c in line if "A" <= c <= "Z")
    possible = [kind for kind, alphabet in imports.ALPHABETS.items() if symbols and symbols <= alphabet]
    if filename.lower().endswith(".fna"):
        possible = [kind for kind in possible if kind != "protein"]
    return possible[0] if len(possible) == 1 else None


def identifier_provider(value):
    accession = value.strip().upper()
    if re.fullmatch(r"[0-9][A-Z0-9]{3}", accession):
        return "PDB"
    if re.fullmatch(r"[A-Z0-9]{6,10}(?:-[0-9]+)?", accession):
        return "UniProt"
    return None
