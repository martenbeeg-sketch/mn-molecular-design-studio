"""Verified author residue correspondence for an exact protein coordinate artifact."""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path
import re


SCHEMA = "studio.target_residue_numbering.v1"
FIELD = "target_residue_numbering"
_DIGEST = re.compile(r"[0-9a-f]{64}")
_LABEL = re.compile(r"[^:\s]+:-?\d+[^:\s]?:[^:\s]+")


def protein_residue_inventory(content: bytes, filename: str) -> dict[str, list[tuple[str, str]]]:
    """Return each chain's ordered coordinate labels and amino-acid identities."""
    import gemmi

    filename = filename.lower()
    if filename.endswith(".gz"):
        filename = filename.removesuffix(".gz")
        content = gzip.decompress(content)
    if filename.endswith((".cif", ".mmcif")):
        document = gemmi.cif.read_string(content.decode())
        structure = gemmi.make_structure_from_block(document.sole_block())
    else:
        structure = gemmi.read_pdb_string(content.decode())
    if len(structure) != 1:
        raise ValueError("Residue mapping requires a single coordinate model.")
    chains = {}
    seen = set()
    seen_labels = set()
    for chain in structure[0]:
        chain_id = chain.name.strip() or "_"
        for residue in chain:
            name = residue.name.strip().upper()
            info = gemmi.find_tabulated_residue(name)
            if not info.is_amino_acid():
                continue
            insertion = residue.seqid.icode.strip().strip("\x00")
            identity = (chain_id, residue.seqid.num, insertion)
            if identity in seen:
                raise ValueError("The structure contains duplicate protein residue identifiers.")
            seen.add(identity)
            label = f"{chain_id}:{residue.seqid.num}{insertion}:{name}"
            if label in seen_labels:
                raise ValueError("The structure contains ambiguous rendered residue IDs.")
            seen_labels.add(label)
            chains.setdefault(chain_id, []).append((label, info.one_letter_code.upper()))
    if not chains:
        raise ValueError("No protein residues were found in the structure.")
    return chains


def _subsequence_positions(model: str, reference: str) -> list[int]:
    """Find a unique exact mapping, allowing residues absent from the model."""
    def earliest(query, target):
        positions, start = [], 0
        for letter in query:
            if letter in {"X", " ", "?"}:
                raise ValueError("An unknown amino acid cannot verify a residue correspondence.")
            position = target.find(letter, start)
            if position < 0:
                raise ValueError("The model chain sequence does not match the selected reference chain.")
            positions.append(position)
            start = position + 1
        return positions

    # A unique contiguous construct is stronger evidence than a match that
    # requires deletions. If the construct has deletions, all order-preserving
    # exact mappings must agree at every position.
    first = reference.find(model)
    if first != -1:
        if reference.find(model, first + 1) != -1:
            raise ValueError("The selected reference chain contains repeated matches.")
        if not set(model) & {"X", " ", "?"}:
            return list(range(first, first + len(model)))
    left = earliest(model, reference)
    right = [len(reference) - 1 - index for index in reversed(earliest(model[::-1], reference[::-1]))]
    if left != right:
        raise ValueError("The selected reference chain has ambiguous residue correspondence.")
    return left


def build_target_residue_numbering(model: bytes, model_filename: str, reference: bytes, reference_filename: str,
                                   chain_pairs: dict[str, str], *, reference_label: str) -> dict:
    """Map explicit model chains to explicit author chains with sequence validation."""
    if not chain_pairs or len(set(chain_pairs.values())) != len(chain_pairs):
        raise ValueError("Select distinct author chains for the model target chains.")
    model_chains = protein_residue_inventory(model, model_filename)
    author_chains = protein_residue_inventory(reference, reference_filename)
    residues = {}
    for model_chain, author_chain in chain_pairs.items():
        native, author = model_chains.get(model_chain), author_chains.get(author_chain)
        if not native or not author:
            raise ValueError("One of the selected target chains is absent from the coordinates.")
        if model == reference and model_chain == author_chain:
            residues.update({label: label for label, _ in native})
            continue
        model_sequence = "".join(letter for _, letter in native)
        author_sequence = "".join(letter for _, letter in author)
        positions = _subsequence_positions(model_sequence, author_sequence)
        residues.update({entry[0]: author[index][0] for entry, index in zip(native, positions, strict=True)})
    return {
        "schema": SCHEMA, "model_sha256": hashlib.sha256(model).hexdigest(),
        "reference_sha256": hashlib.sha256(reference).hexdigest(),
        "reference_label": reference_label, "residues": residues,
    }


def author_labels(mapping, model_sha256: str) -> dict[str, str]:
    """Read a frozen map only for its declared coordinate digest."""
    if not isinstance(mapping, dict) or mapping.get("schema") != SCHEMA:
        raise ValueError("The saved target residue map is invalid.")
    if not _DIGEST.fullmatch(model_sha256) or mapping.get("model_sha256") != model_sha256:
        raise ValueError("The saved target residue map belongs to different coordinates.")
    if (not isinstance(mapping.get("reference_sha256"), str) or not _DIGEST.fullmatch(mapping["reference_sha256"])
            or not isinstance(mapping.get("reference_label"), str) or not mapping["reference_label"].strip()):
        raise ValueError("The saved target residue map is missing its author reference.")
    residues = mapping.get("residues")
    if (not isinstance(residues, dict) or not residues
            or any(not isinstance(value, str) or not _LABEL.fullmatch(value)
                   for pair in residues.items() for value in pair)
            or len(set(residues.values())) != len(residues)):
        raise ValueError("The saved target residue map contains invalid or ambiguous residue IDs.")
    return residues


def transfer_target_residue_numbering(mapping, original: Path, changed: Path) -> dict:
    """Carry a verified map through an operation that preserves its residue IDs."""
    return rebind_target_residue_numbering(mapping, original.read_bytes(), original.name,
                                           changed.read_bytes(), changed.name)


def rebind_target_residue_numbering(mapping, original: bytes, original_name: str,
                                   changed: bytes, changed_name: str) -> dict:
    labels = author_labels(mapping, hashlib.sha256(original).hexdigest())
    digest = hashlib.sha256(changed).hexdigest()
    if digest == mapping["model_sha256"]:
        return mapping
    before = protein_residue_inventory(original, original_name)
    after = protein_residue_inventory(changed, changed_name)
    # Map only when the mapped chain inventory is unchanged, with the same
    # order, identifiers and residue identities. A simple overlap can yield
    # wrong labels for models that have been renumbered after truncation.
    chains = {label.split(":", 1)[0] for label in labels}
    if any(not before.get(chain) or before[chain] != after.get(chain) for chain in chains):
        raise ValueError("The preparation changed mapped residue IDs and requires a new correspondence.")
    return {**mapping, "model_sha256": digest}
