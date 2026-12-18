"""Read reusable inputs without changing the model defaults used by historical result readers."""
from __future__ import annotations

import gzip
import io
import zlib
from pathlib import Path

from mn_molecular_design_studio import molecule_imports as imports
from mn_molecular_design_studio.molecular_preparation import cropped_record
from mn_molecular_design_studio.preparation_history import COORDINATE_SUFFIXES, sha256


def structure_records(data, filename, *, include_ligands=True, model_number=None, choose_model=None, history=None, issues=None):
    """Model numbers are one-based file positions. Keep unmodified coordinates byte-for-byte."""
    name = Path(filename).name
    if name.lower().endswith(".gz"):
        try:
            with gzip.GzipFile(fileobj=io.BytesIO(data)) as handle:
                data = handle.read(imports.MAX_BYTES + 1)
        except (OSError, EOFError, zlib.error) as exc:
            raise ValueError(f"Could not decompress {name}. Check the gzip file and try again.") from exc
        name = name[:-3]
    if len(data) > imports.MAX_BYTES:
        raise ValueError("The structure exceeds 100 MB.")
    if Path(name).suffix.lower() not in COORDINATE_SUFFIXES:
        if Path(name).suffix.lower() in {".mol", ".sdf"}:
            return imports.parse_sdf(data, name, issues=issues)
        if Path(name).suffix.lower() != ".mol2":
            raise ValueError("Choose a PDB, mmCIF, SDF, MOL or MOL2 structure.")
        record, = imports.parse_structure(data, name)
        record["import_source"] = {"source_name": filename, "source_sha256": sha256(data)}
        return [record]
    try:
        structure, document = imports.read_coordinate_file(data, name)
    except Exception as exc:
        raise ValueError(f"Could not read {name}: {exc}") from exc
    models = list(structure.get_models())
    if not models:
        raise ValueError(f"No coordinate models found in {name}.")
    if len(models) > 1 and choose_model:
        model_number = choose_model(filename, sha256(data), [model.serial_num for model in models])
    if model_number is None:
        if len(models) > 1:
            raise ValueError(f"{name} has {len(models)} models. Choose a model number (1–{len(models)}).")
        model_number = 1
    if type(model_number) is not int or not 1 <= model_number <= len(models):
        raise ValueError(f"Model {model_number} is not available in {name}.")
    model = models[model_number - 1]
    record, = imports._coordinate_record(data, name, model, document)
    if history:
        record["files"][0]["preparation_history"] = history
    keep = [row["chain"] for row in record["components"] if include_ligands or row["type"] != "small_molecule"]
    if not keep:
        raise ValueError(f"{name} contains only ligands. Include bound ligands to import it.")
    subset = len(keep) != len(record["components"])
    if subset or len(models) > 1:
        selected = cropped_record(record, keep, model=model, model_number=model_number if len(models) > 1 else None,
                                  select_components=subset, document=document)
        record = {**selected, "name": record["name"]}
    record["import_source"] = {"source_name": filename, "source_sha256": sha256(data),
                               "source_model_number": model_number, "source_model_id": model.serial_num}
    return [record]


def record_source(rows, filename, *, member=None):
    """Keep the original archive and path in provenance, independent of file identity."""
    for row in rows:
        source = row.setdefault("import_source", {})
        source["source_name"] = filename
        if member:
            source["archive_member"] = member
    return rows


def review_uploads(uploads, *, include_ligands, protein, choose_model, issues):
    """Review independent files and ZIP members without committing a partial batch."""
    records = []
    for index, (filename, content) in enumerate(uploads):
        archive = filename.lower().endswith(".zip")
        sources = imports.archive_sources(content, issues=issues, filename=filename) if archive else [(filename, content, None)]
        try:
            for member, (name, data, history) in enumerate(sources):
                label = f"{filename} / {name}" if archive else filename
                try:
                    failures = []
                    parsed = structure_records(data, name, include_ligands=include_ligands, history=history,
                        choose_model=lambda _, digest, serials: choose_model((index, member), label, digest, serials),
                        issues=failures)
                    if protein and any(not any(c["type"] == "protein" for c in row["components"]) for row in parsed):
                        raise ValueError("No protein chain. For other molecule types, open Datasets → Import → Upload files.")
                    issues.extend({**problem, "Source": label} for problem in failures)
                    records.extend(record_source(parsed, filename, member=name if archive else None))
                except (ValueError, RuntimeError, OSError, EOFError) as exc:
                    imports._reject(issues, label, "File", exc)
        except (ValueError, OSError, EOFError) as exc:
            imports._reject(issues, filename, "Archive", exc)
    return records
