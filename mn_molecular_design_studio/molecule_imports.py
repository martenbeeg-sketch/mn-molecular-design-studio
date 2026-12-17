"""Validated molecular imports shared by the Database UI and API."""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
import re
import zipfile
import zlib
from pathlib import Path
from urllib.request import Request, urlopen

MAX_ROWS = 100_000
MAX_COMPOUND_ROWS = 10_000
MAX_BYTES = 100 * 1024 * 1024
KINDS = ("protein", "small_molecule", "dna", "rna")
ALPHABETS = {
    "protein": set("ACDEFGHIKLMNPQRSTVWYXBZJUO"),
    "dna": set("ACGTRYSWKMBDHVN"),
    "rna": set("ACGURYSWKMBDHVN"),
}


def canonical_component(component: dict) -> dict:
    kind = str(component.get("type") or "protein").lower()
    if kind not in KINDS:
        raise ValueError(f"Unknown chain type: {kind}.")
    result = {"type": kind, "chain": str(component.get("chain") or "A"),
              "role": str(component.get("role") or "")}
    if kind == "small_molecule":
        smiles = str(component.get("smiles") or "").strip()
        if smiles:
            from rdkit import Chem
            molecule = Chem.MolFromSmiles(smiles)
            if molecule is None:
                raise ValueError(f"Invalid SMILES for chain {result['chain']}.")
            result["smiles"] = Chem.MolToSmiles(molecule, isomericSmiles=True)
        elif component.get("ccd") and re.fullmatch(r"[A-Za-z0-9_-]{1,20}", str(component["ccd"])):
            result["ccd"] = str(component["ccd"]).upper()
        else:
            raise ValueError("A small molecule needs valid SMILES or a CCD component code.")
    else:
        sequence = re.sub(r"\s+", "", str(component.get("sequence") or "")).upper().rstrip("*")
        invalid = sorted(set(sequence) - ALPHABETS[kind])
        if not sequence or invalid:
            raise ValueError(f"Invalid {kind} sequence for chain {result['chain']}" +
                             (f": {', '.join(invalid)}." if invalid else "."))
        result["sequence"] = sequence
    if component.get("residue_key"):
        result["residue_key"] = str(component["residue_key"])
    return result


def canonical_components(components: list[dict]) -> tuple[list[dict], str, str]:
    if not components:
        raise ValueError("A molecule must have at least one chain.")
    rows = [canonical_component(row) for row in components]
    if len({row["chain"] for row in rows}) != len(rows):
        raise ValueError("Chain IDs must be unique within a molecule.")
    identities = sorted((row["type"], row.get("sequence") or row.get("smiles") or "ccd:" + row["ccd"])
                        for row in rows)
    fingerprint = hashlib.sha256(json.dumps(identities, separators=(",", ":")).encode()).hexdigest()
    types = {row["type"] for row in rows}
    kind = next(iter(types)) if len(types) == 1 else "complex"
    return rows, fingerprint, kind


def _reject(issues, source, location, error):
    if issues is None:
        raise ValueError(f"{source} · {location}: {error}") from error
    issues.append({"Source": source, "Location": location, "Issue": str(error)})


def parse_sequences(text: str, *, kind: str = "protein", source_name="Sequences", issues=None) -> list[dict]:
    records, current, parts = [], None, []
    for line_no, raw in enumerate(str(text).splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current is not None:
                records.append((*current, "".join(parts)))
            current, parts = (line_no, line[1:].strip() or f"Molecule {len(records) + 1}"), []
        elif current is None:
            records.append((line_no, f"Molecule {len(records) + 1}", line))
        else:
            parts.append(line)
    if current is not None:
        records.append((*current, "".join(parts)))
    if not records:
        raise ValueError("Enter at least one sequence.")
    if len(records) > MAX_ROWS:
        raise ValueError("An import can contain at most 100,000 molecules.")
    result = []
    for line_no, name, sequence in records:
        try:
            components = [canonical_component({"type": kind, "chain": chr(65 + index) if index < 26 else f"C{index+1}",
                                               "sequence": value}) for index, value in enumerate(sequence.split(":"))]
        except ValueError as exc:
            _reject(issues, source_name, f"Line {line_no} · {name}", exc)
            continue
        result.append({"name": name, "components": components, "metadata": {},
                       "import_source": {"source_name": source_name, "source_id": name, "source_line": line_no}})
    return result


def check_compound_import_size(count: int) -> None:
    if count > MAX_COMPOUND_ROWS:
        raise ValueError(f"SQL compound imports support up to {MAX_COMPOUND_ROWS:,} rows per import. "
                         "Use Library preparation for larger files.")


def parse_smiles(text: str, *, source_name="SMILES") -> list[dict]:
    rows = []
    for line_number, line in enumerate(str(text).splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        check_compound_import_size(len(rows) + 1)
        values = line.strip().split(maxsplit=1)
        identifier = values[1] if len(values) > 1 else ""
        try:
            component = canonical_component({"type": "small_molecule", "chain": "L", "smiles": values[0]})
        except ValueError as exc:
            raise ValueError(f"{source_name} · line {line_number}: {exc}") from exc
        rows.append({"name": identifier or f"Compound {len(rows)+1}", "components": [component], "metadata": {},
                     "import_source": {"source_name": source_name, "source_id": identifier, "source_line": line_number}})
    if not rows:
        raise ValueError("Enter at least one SMILES string.")
    return rows


def _table_separator(data, suffix):
    """Prefer the file convention, but recognize single-delimiter spreadsheet exports."""
    preferred = "\t" if suffix in {".tsv", ".txt"} else ","
    with io.TextIOWrapper(io.BytesIO(data), encoding="utf-8-sig") as text:
        header = next((line for line in text if line.strip()), "")
    try:
        candidates = [sep for sep in (preferred, ",", "\t", ";")
                      if len(next(csv.reader([header], delimiter=sep))) > 1]
    except csv.Error:
        return preferred
    return candidates[0] if candidates else preferred


def read_table(data: bytes, filename: str, *, sheet_name: str = "", string_values=False, compounds=False,
               text_columns=()):
    import pandas as pd
    if len(data) > MAX_BYTES:
        raise ValueError("The table exceeds 100 MB.")
    limit = MAX_COMPOUND_ROWS if compounds else MAX_ROWS
    # Keep identifiers (including 0 and leading zeros) verbatim, but preserve
    # numerical types for metadata such as measured values.
    dtype = str if string_values else {column: str for column in text_columns if column}
    options = {"nrows": limit + 1, "keep_default_na": False, "dtype": dtype or None}
    header_options = {"nrows": 1, "header": None, "keep_default_na": False, "dtype": str}
    suffix = Path(filename).suffix.lower()
    if suffix in {".xlsx", ".xls", ".xlsm"}:
        try:
            with pd.ExcelFile(io.BytesIO(data)) as book:
                header = book.parse(sheet_name=sheet_name or 0, **header_options)
                table = book.parse(sheet_name=sheet_name or 0, **options)
        except (ImportError, OSError, ValueError, zipfile.BadZipFile) as exc:
            raise ValueError(f"Excel workbook could not be read: {exc}") from exc
    else:
        sep = _table_separator(data, suffix)
        header = pd.read_csv(io.BytesIO(data), sep=sep, **header_options)
        table = pd.read_csv(io.BytesIO(data), sep=sep, **options)
        if not isinstance(table.index, pd.RangeIndex):
            raise ValueError("A data row has more fields than the header. Check the delimiter and quote text containing it.")
    # Pandas automatically renames duplicate columns, which otherwise hides
    # ambiguous mappings before the user has a chance to correct the file.
    if header.empty:
        raise ValueError("The table has no header row.")
    names = [str(value).strip() for value in header.iloc[0] if str(value).strip()]
    if len(set(names)) != len(names):
        raise ValueError("Table columns must have unique names. Rename repeated headers before importing.")
    if compounds:
        check_compound_import_size(len(table))
    table.columns = [str(value) for value in table.columns]
    if len(set(table.columns)) != len(table.columns):
        raise ValueError("Table columns must have unique names.")
    if len(table) > MAX_ROWS:
        raise ValueError("An import can contain at most 100,000 molecules.")
    return table


def table_sheets(data: bytes, filename: str) -> tuple[str, ...]:
    """List worksheet names for supported Excel workbooks."""
    import pandas as pd
    if len(data) > MAX_BYTES:
        raise ValueError("The table exceeds 100 MB.")
    if Path(filename).suffix.lower() not in {".xlsx", ".xls", ".xlsm"}:
        return ()
    try:
        return tuple(str(name) for name in pd.ExcelFile(io.BytesIO(data)).sheet_names)
    except Exception as exc:
        raise ValueError(f"Excel workbook could not be read: {exc}") from exc


def _source_lines(data, filename, count):
    """Keep the original file locations alongside the stable one-based data row IDs."""
    suffix = Path(filename).suffix.lower()
    if suffix in {".xlsx", ".xls", ".xlsm"}:
        return list(range(2, count + 2))
    stream = io.StringIO(data.decode("utf-8-sig"), newline="")
    reader = csv.reader(stream, delimiter=_table_separator(data, suffix))
    starts = []
    try:
        while len(starts) <= count:
            start = reader.line_num + 1
            offset = stream.tell()
            row = next(reader)
            if row and (len(row) > 1 or stream.getvalue()[offset:stream.tell()].strip()):
                starts.append(start)
    except (StopIteration, csv.Error):
        # Never invent a physical line if the two CSV parsers disagree.
        return [None] * count
    return starts[1:]


def parse_table(
    data: bytes,
    filename: str,
    *,
    chain_columns: dict[str, dict],
    name_column: str = "",
    id_column: str = "",
    sheet_name: str = "",
    issues=None,
) -> list[dict]:
    compounds = bool(chain_columns) and all(spec.get("type") == "small_molecule" for spec in chain_columns.values())
    table = read_table(data, filename, sheet_name=sheet_name, compounds=compounds,
                       text_columns=(id_column, name_column, *chain_columns))
    if not chain_columns:
        raise ValueError("Map at least one chain column.")
    if (
        any(column not in table.columns for column in chain_columns)
        or (name_column and name_column not in table.columns)
        or (id_column and id_column not in table.columns)
    ):
        raise ValueError("A mapped column is missing from the table.")
    result = []
    locations = _source_lines(data, filename, len(table))
    for index, source in enumerate(table.to_dict("records"), 1):
        location = locations[index - 1]
        try:
            components = []
            for column, mapping in chain_columns.items():
                value = str(source[column]).strip()
                if not value:
                    continue
                field = "smiles" if mapping["type"] == "small_molecule" else "sequence"
                try:
                    components.append(canonical_component({**mapping, field: value}))
                except ValueError as exc:
                    raise ValueError(f"Row {index}, column {column}: {exc}") from exc
            if not components:
                raise ValueError(f"Row {index} has no molecular chains.")
            canonical_components(components)
        except ValueError as exc:
            _reject(issues, filename, f"Line {location}" if location else f"Row {index}", exc)
            continue
        molecule_id = str(source.get(id_column) or "").strip() if id_column else ""
        molecule_name = str(source.get(name_column) or "").strip() if name_column else ""
        molecule_name = molecule_name or molecule_id or f"Molecule {index}"
        metadata = {
            key: value for key, value in source.items()
            if key not in chain_columns and key not in {name_column, id_column}
        }
        if molecule_id:
            if any(component["type"] == "small_molecule" for component in components):
                metadata["compound_id"] = molecule_id
            else:
                metadata["external_id"] = molecule_id
        result.append({"name": molecule_name, "components": components, "metadata": metadata,
                       "import_source": {"source_name": filename, "sheet": sheet_name, "source_id": molecule_id,
                                         "source_row": index, "source_line": location}})
    if not result and (issues is None or not len(table)):
        raise ValueError("The table contains no molecules.")
    return result


def _small_molecule_analysis_row(molecule):
    """Describe a sanitized RDKit molecule without changing its chemistry."""
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors

    canonical = Chem.MolToSmiles(molecule, isomericSmiles=True)
    connectivity = Chem.Mol(molecule)
    Chem.RemoveStereochemistry(connectivity)
    connectivity_smiles = Chem.MolToSmiles(connectivity, isomericSmiles=False)
    fragments = len(Chem.GetMolFrags(molecule))
    charge = int(Chem.GetFormalCharge(molecule))
    component_molecules = Chem.GetMolFrags(molecule, asMols=True)
    centers = Chem.FindMolChiralCenters(molecule, includeUnassigned=True)
    warnings = []
    if fragments > 1:
        warnings.append(f"Contains {fragments} disconnected fragments; salts and mixtures are retained.")
    if charge:
        warnings.append(f"Net formal charge is {charge:+d}; no neutralization was applied.")
    unspecified = sum(label == "?" for _, label in centers)
    if unspecified:
        warnings.append(f"{unspecified} stereocenter(s) have unspecified stereochemistry.")
    if any(Chem.GetFormalCharge(component) for component in component_molecules) and not charge:
        warnings.append("One or more disconnected components are charged, although the net molecular charge is zero.")
    descriptors = {
        "formula": rdMolDescriptors.CalcMolFormula(molecule),
        "molecular_weight": round(float(Descriptors.MolWt(molecule)), 4),
        "exact_mass": round(float(rdMolDescriptors.CalcExactMolWt(molecule)), 4),
        "heavy_atoms": int(molecule.GetNumHeavyAtoms()),
        "clogp": round(float(Crippen.MolLogP(molecule)), 4),
        "tpsa": round(float(rdMolDescriptors.CalcTPSA(molecule)), 4),
        "hbd": int(Lipinski.NumHDonors(molecule)),
        "hba": int(Lipinski.NumHAcceptors(molecule)),
        "rotatable_bonds": int(Lipinski.NumRotatableBonds(molecule)),
        "ring_count": int(Lipinski.RingCount(molecule)),
        "formal_charge": charge,
        "fraction_csp3": round(float(rdMolDescriptors.CalcFractionCSP3(molecule)), 4),
        "qed": round(float(QED.qed(molecule)), 4),
        "fragment_count": fragments,
        "components": [{
            "component": index,
            "smiles": Chem.MolToSmiles(component, canonical=True, isomericSmiles=True),
            "formula": rdMolDescriptors.CalcMolFormula(component),
            "molecular_weight": round(float(Descriptors.MolWt(component)), 4),
            "heavy_atoms": int(component.GetNumHeavyAtoms()),
            "formal_charge": int(Chem.GetFormalCharge(component)),
            "contains_carbon": any(atom.GetAtomicNum() == 6 for atom in component.GetAtoms()),
        } for index, component in enumerate(component_molecules, 1)],
    }
    if any(isinstance(value, float) and not math.isfinite(value) for value in descriptors.values()):
        raise ValueError("RDKit produced a non-finite molecular descriptor")
    return canonical, connectivity_smiles, fragments, charge, warnings, descriptors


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
        retained.append(token)
    return ".".join(retained)


def validated_compound_smiles(smiles):
    from rdkit import Chem, rdBase

    with rdBase.BlockLogs():
        molecule = Chem.MolFromSmiles(smiles, sanitize=True)
    if molecule is None:
        raise ValueError("RDKit could not parse and sanitize the SMILES")
    if molecule.GetNumHeavyAtoms() < 1:
        raise ValueError("SMILES contains no heavy atoms")
    if any(atom.GetAtomicNum() == 0 for atom in molecule.GetAtoms()):
        raise ValueError("SMILES contains dummy or query atoms")
    return molecule


def analyze_small_molecule_table(
    data: bytes,
    filename: str,
    *,
    smiles_column: str,
    name_column: str = "",
    id_column: str = "",
    sheet_name: str = "",
    corrections: dict[int, str] | None = None,
    input_lines=None,
) -> dict:
    """Validate every row of a one-SMILES-per-row table and report exact duplicates.

    SMILES are parsed and sanitized with RDKit, then written back in canonical
    isomeric form. The source structure is never desalted, neutralized, or
    stripped of stereochemistry. Exact structure duplicates are represented by
    their first valid source row in ``records``; every source row remains in the
    accompanying audit report.
    """
    from rdkit import Chem, rdBase

    table = read_table(data, filename, sheet_name=sheet_name, string_values=True, compounds=True)
    columns = set(table.columns)
    if smiles_column not in columns or (name_column and name_column not in columns) or (id_column and id_column not in columns):
        raise ValueError("A mapped SMILES, name, or ID column is missing from the table.")
    if not table.shape[0]:
        raise ValueError("The table contains no molecule rows.")
    corrections = corrections or {}
    locations = input_lines or _source_lines(data, filename, len(table))
    row_ids = input_lines or range(1, len(table) + 1)
    valid_rows = set(row_ids)
    if any(not isinstance(number, int) or number not in valid_rows or not value.strip()
           for number, value in corrections.items()):
        raise ValueError("Each correction needs an existing row number and a replacement SMILES.")

    batch_id = hashlib.sha256(
        Path(filename).name.encode("utf-8") + b"\0" + data + b"\0" +
        json.dumps({"smiles_column": smiles_column, "name_column": name_column,
                    "id_column": id_column, "sheet_name": sheet_name,
                    **({"corrections": corrections} if corrections else {})}, sort_keys=True).encode("utf-8")
    ).hexdigest()[:32]
    result_records = []
    report_rows = []
    canonical_first = {}
    connectivity_first = {}
    # Reserve literal IDs before allocating suffixes. A later source row may
    # already be named e.g. A__2, or match a generated ID for a blank row.
    reserved_ids = set(table[id_column].str.strip()) if id_column else set()
    used_ids = set()
    next_suffix = {}
    counts = {"rows": len(table), "valid_rows": 0, "unique_structures": 0, "invalid_rows": 0,
              "empty_rows": 0, "duplicate_rows": 0, "stereo_variants": 0,
              "multi_fragment_rows": 0, "charged_rows": 0, "charged_component_rows": 0,
              "duplicate_id_rows": 0}

    excluded = {smiles_column}
    excluded.update(value for value in (name_column, id_column) if value)
    for row_number, line, source in zip(row_ids, locations, table.to_dict("records"), strict=True):
        original = str(source.get(smiles_column, "") or "").strip()
        raw = corrections.get(row_number, original).strip()
        source_id = str(source.get(id_column, "") or "").strip() if id_column else ""
        base_id = source_id or f"compound_{row_number:07d}"
        compound_id = base_id
        if base_id in used_ids or (not source_id and base_id in reserved_ids):
            suffix = next_suffix.get(base_id, 2)
            while f"{base_id}__{suffix}" in used_ids or f"{base_id}__{suffix}" in reserved_ids:
                suffix += 1
            compound_id = f"{base_id}__{suffix}"
            next_suffix[base_id] = suffix + 1
            counts["duplicate_id_rows"] += 1
        used_ids.add(compound_id)
        name = str(source.get(name_column, "") or "").strip() if name_column else ""
        name = name or compound_id
        row = {
            "row_number": row_number, "source_line": line,
            "source_id": source_id,
            "compound_id": compound_id,
            "name": name,
            "raw_smiles": original,
            **({"corrected_smiles": raw} if row_number in corrections else {}),
            "canonical_smiles": "",
            "connectivity_smiles": "",
            "status": "invalid",
            "duplicate_of_row": None,
            "stereo_variant_of_row": None,
            "warnings": [],
            "errors": [],
            "descriptors": {},
            "annotation_stripped_candidate": "",
            "candidate_status": "",
            "source_data": {},
            "molecule_id": None,
            "matched_existing": False,
        }
        if not raw:
            row["status"] = "empty"
            row["errors"].append("SMILES is blank.")
            row["source_data"] = source
            counts["empty_rows"] += 1
            report_rows.append(row)
            continue

        try:
            molecule = validated_compound_smiles(raw)
            canonical, connectivity, fragment_count, charge, warnings, descriptors = _small_molecule_analysis_row(molecule)
            if not canonical:
                raise ValueError("RDKit could not generate canonical SMILES")
            row.update(canonical_smiles=canonical, connectivity_smiles=connectivity,
                       warnings=warnings, descriptors=descriptors, status="valid")
            counts["valid_rows"] += 1
            if row_number in corrections:
                row["warnings"].append("Validated the user-supplied replacement for this row.")
            if fragment_count > 1:
                counts["multi_fragment_rows"] += 1
            if charge:
                counts["charged_rows"] += 1
            fragment_molecules = Chem.GetMolFrags(molecule, asMols=True)
            if any(Chem.GetFormalCharge(fragment) for fragment in fragment_molecules):
                counts["charged_component_rows"] += 1
            if compound_id != base_id:
                row["warnings"].append("Duplicate compound ID renamed for a unique source identity.")
            if canonical in canonical_first:
                row["status"] = "duplicate"
                row["duplicate_of_row"] = canonical_first[canonical]
                row["source_data"] = source
                counts["duplicate_rows"] += 1
            else:
                canonical_first[canonical] = row_number
                counts["unique_structures"] += 1
                if connectivity in connectivity_first:
                    row["stereo_variant_of_row"] = connectivity_first[connectivity]
                    row["warnings"].append(
                        f"Same connectivity as row {connectivity_first[connectivity]}, but a different isomeric SMILES; retained as a separate structure."
                    )
                    counts["stereo_variants"] += 1
                else:
                    connectivity_first[connectivity] = row_number
                metadata = {key: value for key, value in source.items() if key not in excluded}
                metadata["compound_id"] = compound_id
                result_records.append({
                    "name": name,
                    "components": [{"type": "small_molecule", "chain": "L", "smiles": canonical}],
                    "metadata": metadata,
                    "source_key": f"import-row:{batch_id}:{row_number}",
                    "source_row_number": row_number,
                })
        except Exception as exc:
            row["errors"].append(str(exc))
            candidate = _annotation_stripped_candidate(raw)
            if candidate and candidate != raw:
                try:
                    with rdBase.BlockLogs():
                        candidate_molecule = Chem.MolFromSmiles(candidate, sanitize=True)
                    candidate_valid = (
                        candidate_molecule is not None
                        and candidate_molecule.GetNumHeavyAtoms() > 0
                        and not any(atom.GetAtomicNum() == 0 for atom in candidate_molecule.GetAtoms())
                    )
                except Exception:
                    candidate_valid = False
                if candidate_valid:
                    row["annotation_stripped_candidate"] = candidate
                    row["candidate_status"] = "Review required; vendor annotation removed"
                    row["warnings"].append("A possible annotation-stripped candidate is available; it was not imported or substituted automatically.")
        if row["errors"]:
            row["status"] = "invalid"
            row["source_data"] = source
            counts["invalid_rows"] += 1
        report_rows.append(row)

    import pandas as pd
    weights = [row["descriptors"]["molecular_weight"] for row in report_rows if row["status"] in {"valid", "duplicate"}]
    extra_fields = [column for column in table.columns if column not in excluded]
    numeric_columns = []
    for field in extra_fields:
        values = table[field].astype(str).str.strip()
        nonempty_count = int(values.ne("").sum())
        numeric_values = pd.to_numeric(values.where(values.ne("")), errors="coerce").dropna()
        numeric_values = numeric_values[numeric_values.map(math.isfinite)]
        if numeric_values.empty:
            continue
        numeric_columns.append({
            "column": field,
            "numeric_count": int(len(numeric_values)),
            "nonempty_count": nonempty_count,
            "numeric_fraction": round(len(numeric_values) / max(nonempty_count, 1), 4),
            "missing_count": int(len(table) - nonempty_count),
            "minimum": float(numeric_values.min()),
            "median": float(numeric_values.median()),
            "mean": float(numeric_values.mean()),
            "maximum": float(numeric_values.max()),
        })
    counts.update(
        source_row_count=counts["rows"],
        valid_count=counts["valid_rows"],
        invalid_count=counts["invalid_rows"] + counts["empty_rows"],
        duplicate_structure_count=counts["duplicate_rows"],
        molecular_weight_min=min(weights) if weights else None,
        molecular_weight_mean=sum(weights) / len(weights) if weights else None,
        molecular_weight_max=max(weights) if weights else None,
        numeric_source_column_count=len(numeric_columns),
        numeric_columns=numeric_columns,
    )
    return {
        "batch_id": batch_id,
        "source_name": Path(filename).name,
        "source_sha256": hashlib.sha256(data).hexdigest(),
        "mapping": {"smiles_column": smiles_column, "name_column": name_column,
                    "id_column": id_column, "sheet_name": sheet_name,
                    **({"corrections": corrections} if corrections else {})},
        "summary": counts,
        "rows": report_rows,
        "records": result_records,
    }


def analyze_smiles_text(text: str, *, corrections=None) -> dict:
    """Row-wise SMILES validation for pasted text or SMI files."""
    import pandas as pd
    if len(str(text).encode("utf-8")) > MAX_BYTES:
        raise ValueError("The SMILES input exceeds 100 MB.")
    lines, positions = [], []
    for line_no, raw_line in enumerate(str(text).splitlines(), 1):
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        values = line.split(maxsplit=1)
        positions.append(line_no)
        lines.append({"SMILES": values[0], "Name": values[1] if len(values) > 1 else ""})
        check_compound_import_size(len(lines))
    if not lines:
        raise ValueError("Enter at least one SMILES string.")
    table_bytes = io.BytesIO()
    pd.DataFrame(lines).to_csv(table_bytes, index=False)
    audit = analyze_small_molecule_table(
        table_bytes.getvalue(), "pasted-smiles.csv", smiles_column="SMILES", name_column="Name",
        corrections=corrections, input_lines=positions
    )
    audit.update(source_name="pasted-smiles.smi", source_sha256=hashlib.sha256(text.encode("utf-8")).hexdigest())
    return audit


def read_mol2(data: bytes):
    """Read one MOL2 molecule while preserving the original file for tools."""
    from rdkit import Chem

    if len(data) > MAX_BYTES:
        raise ValueError("The structure file exceeds 100 MB.")
    if data.count(b"@<TRIPOS>MOLECULE") != 1:
        raise ValueError("Choose one molecule per MOL2 file.")
    molecule = Chem.MolFromMol2Block(data.decode("utf-8-sig"), removeHs=False)
    if molecule is None or not molecule.GetNumAtoms() or not molecule.GetNumConformers():
        raise ValueError("Could not read the MOL2 coordinates.")
    if not all(math.isfinite(value) for xyz in molecule.GetConformer().GetPositions() for value in xyz):
        raise ValueError("The MOL2 coordinates must be finite.")
    return molecule


def parse_sdf(data: bytes, filename: str = "molecules.sdf", *, issues=None) -> list[dict]:
    from rdkit import Chem
    if len(data) > MAX_BYTES:
        raise ValueError("The structure file exceeds 100 MB.")
    supplier = Chem.ForwardSDMolSupplier(io.BytesIO(data), removeHs=False)
    result = []
    for index, molecule in enumerate(supplier, 1):
        check_compound_import_size(index)
        if molecule is None:
            _reject(issues, filename, f"Record {index}", ValueError(f"Could not read molecule {index} in {filename}."))
            continue
        try:
            name = molecule.GetProp("_Name").strip() if molecule.HasProp("_Name") else ""
            smiles = Chem.MolToSmiles(Chem.RemoveHs(molecule), isomericSmiles=True)
            block = Chem.MolToMolBlock(molecule) + "\n$$$$\n"
            result.append({"name": name or f"{Path(filename).stem} {index}",
                           "components": [canonical_component({"type": "small_molecule", "chain": "L", "smiles": smiles})],
                           "metadata": molecule.GetPropsAsDict(),
                           "files": [{"name": f"molecule-{index}.sdf", "content": block.encode(), "label": "Imported structure",
                                      "dimensions": 3 if molecule.GetNumConformers() and molecule.GetConformer().Is3D() else 2}]})
            result[-1]["import_source"] = {"source_name": filename, "source_row": index, "source_id": name}
            result[-1]["files"][0].update(source_filename=filename, source_row=index)
        except (RuntimeError, ValueError) as exc:
            _reject(issues, filename, f"Record {index}", exc)
    if not result and (issues is None or not issues):
        raise ValueError("No molecules were found in this file.")
    return result


def read_coordinate_structure(data: bytes, filename: str):
    return read_coordinate_file(data, filename)[0]


def read_coordinate_file(data: bytes, filename: str):
    """Read coordinates and their deposited annotations together."""
    from Bio.PDB import MMCIFParser, PDBParser

    suffix = Path(filename).suffix.lower()
    if suffix in {".cif", ".mmcif"}:
        class _OptionalAtomSiteFieldsMMCIFParser(MMCIFParser):
            def _build_structure(self, structure_id):
                # Generated mmCIFs may omit these optional atom-site fields.
                # Occupancy's mmCIF default is 1.0; absent B factors are
                # unknown, so retain that as NaN rather than inventing a value.
                atom_count = len(self._mmcif_dict.get("_atom_site.id", []))
                self._mmcif_dict.setdefault("_atom_site.occupancy", ["1.0"] * atom_count)
                self._mmcif_dict.setdefault("_atom_site.B_iso_or_equiv", ["nan"] * atom_count)
                return super()._build_structure(structure_id)

        parser = _OptionalAtomSiteFieldsMMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)
    structure = parser.get_structure("molecule", io.StringIO(data.decode("utf-8")))
    return structure, parser._mmcif_dict if suffix in {".cif", ".mmcif"} else structure.header


def parse_structure(data: bytes, filename: str, *, include_ligands: bool = True, chains: list[str] | None = None,
                    model_id: str | int | None = None, require_model_selection: bool = False) -> list[dict]:
    if filename.lower().endswith(".gz"):
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as handle:
            data = handle.read(MAX_BYTES + 1)
        filename = filename[:-3]
    if len(data) > MAX_BYTES:
        raise ValueError("The structure exceeds 100 MB.")
    suffix = Path(filename).suffix.lower()
    if suffix in {".sdf", ".mol"}:
        return parse_sdf(data, filename)
    if suffix == ".mol2":
        from rdkit import Chem

        molecule = read_mol2(data)
        name = molecule.GetProp("_Name").strip() if molecule.HasProp("_Name") else ""
        smiles = Chem.MolToSmiles(Chem.RemoveHs(molecule), isomericSmiles=True)
        return [{"name": name or Path(filename).stem,
                 "components": [canonical_component({"type": "small_molecule", "chain": "L", "smiles": smiles})],
                 "files": [{"name": Path(filename).name, "content": data, "label": "Imported structure",
                            "dimensions": 3 if molecule.GetConformer().Is3D() else 2}]}]
    try:
        structure, document = read_coordinate_file(data, filename)
        models = list(structure.get_models())
        if not models:
            raise ValueError("No coordinate models were found.")
        if model_id is None:
            if require_model_selection and len(models) != 1:
                raise ValueError("The structure contains multiple models and no exact model was selected.")
            model = models[0]
        else:
            requested_model = str(model_id)
            model = next((candidate for candidate in models if str(candidate.id) == requested_model), None)
            if model is None and requested_model.isdigit():
                index = int(requested_model)
                if 0 <= index < len(models):
                    model = models[index]
                elif 1 <= index <= len(models):
                    model = models[index - 1]
        if model is None:
            if require_model_selection:
                raise ValueError(f"Model {requested_model!r} is not present in the structure.")
            model = models[0]
    except Exception as exc:
        raise ValueError(f"Could not read {filename}: {exc}") from exc
    return _coordinate_record(data, filename, model, document, include_ligands, chains)


def _coordinate_record(data, filename, model, document, include_ligands=True, chains=None):
    suffix = Path(filename).suffix.lower()
    try:
        from Bio.Data.PDBData import protein_letters_3to1_extended
    except ImportError:
        # Biopython <1.80 exposed the canonical table from IUPACData instead.
        # Normalize its title-case keys because the parser compares residue
        # names in uppercase. MSE is common in crystallographic structures and
        # is represented as methionine in the polymer sequence.
        from Bio.Data.IUPACData import protein_letters_3to1_extended as _protein_letters

        protein_letters_3to1_extended = {key.upper(): value for key, value in _protein_letters.items()}
        protein_letters_3to1_extended.setdefault("MSE", "M")
    for atom in model.get_atoms():
        if not all(math.isfinite(float(value)) for value in atom.coord):
            raise ValueError("The selected coordinate model contains nonfinite atom coordinates.")
    components = []
    saw_nonpolymer = saw_protein = False
    for chain in model:
        chain_id = chain.id.strip() or "_"
        if chains is not None and chain_id not in chains:
            continue
        protein, dna, rna = [], [], []
        for residue in chain:
            code = residue.resname.strip().upper()
            if code in {"HOH", "WAT", "DOD"}:
                continue
            if code in protein_letters_3to1_extended:
                protein.append(protein_letters_3to1_extended[code])
            elif code in {"DA", "DC", "DG", "DT", "DI", "DN"}:
                dna.append(code[-1].replace("I", "N"))
            elif code in {"A", "C", "G", "U", "I", "N"}:
                rna.append(code.replace("I", "N"))
            elif len(residue):
                saw_nonpolymer |= residue.id[0].startswith("H_") and len(residue) > 1
                if include_ligands:
                    locator = f"{chain_id}:{residue.id[1]}{residue.id[2].strip()}"
                    components.append({"type": "small_molecule", "chain": f"{chain_id}_{residue.id[1]}{residue.id[2].strip()}",
                                       "ccd": code, "residue_key": locator})
        saw_protein |= bool(protein)
        for kind, letters in (("protein", protein), ("dna", dna), ("rna", rna)):
            if letters:
                identifier = chain_id if not any(row["chain"] == chain_id for row in components) else f"{chain_id}_{kind}"
                components.append({"type": kind, "chain": identifier, "sequence": "".join(letters)})
    if not components:
        raise ValueError("No supported molecular chains were found in the structure.")
    components, _, _ = canonical_components(components)
    accession = document.get("_entry.id") if suffix in {".cif", ".mmcif"} else document.get("idcode")
    if isinstance(accession, list):
        accession = accession[0] if len(accession) == 1 else None
    reference = {"pdb_id": accession.upper()} if isinstance(accession, str) and re.fullmatch(r"[0-9][A-Za-z0-9]{3}", accession) else {}
    return [{"name": Path(filename).stem, "components": components, "metadata": {}, "model_id": str(model.id),
             "files": [{"name": Path(filename).name, "source_filename": Path(filename).name,
                        "content": data, "label": "Imported structure", "dimensions": 3, **reference,
                        **({"coordinate_partner_type": "protein_ligand"} if saw_protein and saw_nonpolymer else {})}]}]


def archive_sources(data: bytes, *, issues=None, filename="ZIP"):
    """Check archive-wide limits and preparation evidence before any filtering."""

    from mn_molecular_design_studio.preparation_history import (
        COORDINATE_SUFFIXES, MANIFEST, MAX_MANIFEST_BYTES, sha256, validate_history,
    )

    total = 0
    try:
        archive_file = zipfile.ZipFile(io.BytesIO(data))
    except zipfile.BadZipFile as exc:
        raise ValueError("This is not a readable ZIP archive.") from exc
    with archive_file as archive:
        entries = [entry for entry in archive.infolist() if not entry.is_dir() and
                   entry.filename.lower().endswith((".pdb", ".ent", ".cif", ".mmcif", ".sdf", ".mol", ".mol2"))]
        if not entries or len(entries) > 500:
            raise ValueError("A ZIP must contain between 1 and 500 structure files.")
        manifests = [entry for entry in archive.infolist() if entry.filename == MANIFEST]
        if manifests and (len(manifests) != 1 or len(entries) != 1 or manifests[0].file_size > MAX_MANIFEST_BYTES):
            raise ValueError("A preparation bundle must contain one coordinate file and one preparation manifest.")
        for entry in entries:
            total += entry.file_size
            if total > MAX_BYTES:
                raise ValueError("The uncompressed archive exceeds 100 MB.")
        for entry in entries:
            try:
                content = archive_file.read(entry)
                history = None
                if manifests:
                    if Path(entry.filename).suffix.lower() not in COORDINATE_SUFFIXES:
                        raise ValueError("A preparation bundle requires PDB or mmCIF coordinates.")
                    history = json.loads(archive_file.read(manifests[0]))
                    validate_history(history, sha256(content))
                    history = {**history, "imported_from_bundle": True}
            except (zipfile.BadZipFile, RuntimeError, OSError, EOFError, zlib.error) as exc:
                _reject(issues, filename, entry.filename, ValueError(f"Could not read archive member. {exc}"))
                continue
            yield entry.filename, content, history


def parse_archive(data: bytes, *, include_ligands=True, model_numbers=None, filename="ZIP") -> list[dict]:
    from mn_molecular_design_studio.dataset_imports import record_source, structure_records

    records = []
    for name, content, history in archive_sources(data, filename=filename):
        rows = structure_records(content, name, history=history, include_ligands=include_ligands,
                                 model_number=(model_numbers or {}).get(name))
        records.extend(record_source(rows, filename, member=name))
    return records


def fetch_identifier(identifier: str, source: str, *, structure_format="cif") -> tuple[str, bytes]:
    identifier = identifier.strip().upper()
    if source == "PDB" and re.fullmatch(r"[0-9][A-Z0-9]{3}", identifier):
        if structure_format not in {"pdb", "cif"}:
            raise ValueError("Choose PDB or mmCIF coordinates.")
        filename = f"{identifier.lower()}.{structure_format}"
        url = f"https://files.rcsb.org/download/{identifier}.{structure_format}"
    elif source == "UniProt" and re.fullmatch(r"[A-Z0-9]{6,10}(?:-[0-9]+)?", identifier):
        filename, url = f"{identifier}.fasta", f"https://rest.uniprot.org/uniprotkb/{identifier}.fasta"
    else:
        raise ValueError("Enter a valid PDB accession or UniProt accession for the selected source.")
    with urlopen(Request(url, headers={"User-Agent": "MolecularDesignStudio/1.0"}), timeout=30) as response:
        data = response.read(MAX_BYTES + 1)
    if len(data) > MAX_BYTES:
        raise ValueError("The fetched file exceeds 100 MB.")
    return filename, data


def csv_bytes(rows: list[dict]) -> bytes:
    columns = list(dict.fromkeys(key for row in rows for key in row))
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=columns)
    writer.writeheader()
    for row in rows:
        writer.writerow({key: json.dumps(value, ensure_ascii=False) if isinstance(value, (list, dict)) else value for key, value in row.items()})
    return buffer.getvalue().encode("utf-8")
