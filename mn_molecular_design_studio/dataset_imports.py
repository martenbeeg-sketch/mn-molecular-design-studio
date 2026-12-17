"""Read reusable inputs without changing the model defaults used by historical result readers."""
from __future__ import annotations

import gzip
import io
from pathlib import Path

from mn_molecular_design_studio import molecule_imports as imports
from mn_molecular_design_studio.molecular_preparation import cropped_record
from mn_molecular_design_studio.preparation_history import COORDINATE_SUFFIXES, sha256


def structure_records(data, filename, *, include_ligands=True, model_number=None, choose_model=None, history=None):
    """Model numbers are one-based file positions. Keep unmodified coordinates byte-for-byte."""
    name = Path(filename).name
    if name.lower().endswith(".gz"):
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as handle:
            data = handle.read(imports.MAX_BYTES + 1)
        name = name[:-3]
    if len(data) > imports.MAX_BYTES:
        raise ValueError("The structure exceeds 100 MB.")
    if Path(name).suffix.lower() not in COORDINATE_SUFFIXES:
        if Path(name).suffix.lower() not in {".mol", ".mol2", ".sdf"}:
            raise ValueError("Choose a PDB, mmCIF, SDF, MOL or MOL2 structure.")
        return imports.parse_structure(data, name)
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
    if not 1 <= model_number <= len(models):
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
                                  select_components=subset)
        record = {**selected, "name": record["name"]}
    return [record]
