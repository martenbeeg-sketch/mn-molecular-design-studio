"""One molecule per line, with an optional label on either side."""
from __future__ import annotations

import csv
import io
import re
from itertools import islice


def entries(text):
    for number, line in enumerate(io.StringIO(text, newline=None), 1):
        if line.strip() and not line.lstrip().startswith("#"):
            yield number, line


def _fields(line, separator, label_first=False):
    if separator:
        try:
            fields = next(csv.reader([line], delimiter=separator, strict=True))
        except csv.Error as exc:
            raise ValueError(f"Check the quotes around the SMILES or name. {exc}") from exc
        if len(fields) > 2:
            raise ValueError("This line has more than two fields. Use a table with headers to keep extra columns.")
        return [v.strip() for v in fields]
    # Spaces and punctuation inside an extended SMILES belong to the
    # structure. Only split the optional name outside that block.
    if " |" in line:
        before, _, suffix = line.strip().partition(" |")
        block, end, after = suffix.partition("|")
        if end:
            if label_first and not after:
                fields = before.rsplit(None, 1)
                fields[-1] += " |" + block + "|"
                return fields
            if len(before.split()) == 1 and (not after or after[0].isspace()):
                return [before + " |" + block + "|"] + ([after.strip()] if after else [])
    return line.rsplit(None, 1) if label_first else line.split(None, 1)


def layout_hint(text):
    """Use a recognized header or a sample of unambiguous pairs to suggest a layout."""
    from mn_molecular_design_studio.molecule_imports import validated_compound_smiles

    sample = list(islice(entries(text), 12))
    if not sample:
        raise ValueError("Enter at least one SMILES string.")
    outside_cx = re.sub(r" \|[^|]*\|", "", sample[0][1])
    separator = next((s for s in ("\t", ";", ",") if s in outside_cx), "")
    header = False
    label_first = False
    first = [re.sub(r"[ -]", "_", v.strip().casefold()) for v in _fields(sample[0][1], separator)]
    names = {"smiles", "smi", "canonical_smiles", "isomeric_smiles"}
    labels = {"name", "id", "title", "compound_id", "compound_name", "label"}
    if first[0] in names and (len(first) == 1 or first[1] in labels):
        header = True
    elif len(first) == 2 and first[0] in labels and first[1] in names:
        header = label_first = True

    def valid(value):
        try:
            validated_compound_smiles(value.strip())
        except ValueError:
            return False
        return True

    pairs = []
    for _, line in sample[int(header):]:
        fields = _fields(line, separator)
        if len(fields) == 2:
            pairs.append((fields[0], _fields(line, separator, True)[-1]))
    if pairs and not header:
        label_first = any(valid(b) for _, b in pairs) and not any(valid(a) for a, _ in pairs)
    return separator, header, label_first, bool(pairs or len(first) == 2)


def read_entries(text, *, separator="", header=False, label_first=False):
    lines = entries(text)
    if header:
        next(lines, None)
    for number, line in lines:
        try:
            fields = _fields(line, separator, label_first)
        except ValueError as exc:
            raise ValueError(f"Line {number}. {exc}") from exc
        if len(fields) == 1:
            yield number, fields[0].strip(), ""
        else:
            smiles, name = reversed(fields) if label_first else fields
            yield number, smiles.strip(), name.strip()
