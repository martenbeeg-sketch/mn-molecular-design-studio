"""Verified correspondence between a prepared MD receptor and author residue IDs.

The streaming worker also stages this file, so it uses only the standard library.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path


_VARIANTS = {
    "ASH": "ASP", "GLH": "GLU", "LYN": "LYS", "CYM": "CYS", "CYX": "CYS",
    "HID": "HIS", "HIE": "HIS", "HIP": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS",
}
_LEGACY_LABEL = re.compile(r"([A-Z0-9]+?)(-?\d+)[A-Za-z]? · chain (\S+)")
_PROVENANCE_FIELDS = ("source_label", "source_run_id", "artifact", "source_coordinate_sha256", "target_reference_sha256")
_ROW_FIELDS = (
    "structure_index", "structure_chain", "structure_residue_number",
    "structure_insertion_code", "structure_residue_name", "native_chain",
    "native_residue_number", "native_insertion_code", "native_residue_name",
)


def protein_residue_name(name):
    name = str(name or "").upper()
    return _VARIANTS.get(name, name)


def validate_residue_mapping(mapping):
    """Require complete, unique author IDs in the recorded protein order."""
    if not isinstance(mapping, dict):
        raise ValueError("The saved MD residue map is missing its residue rows.")
    for field in ("source_coordinate_sha256", "target_reference_sha256"):
        if field in mapping and (not isinstance(mapping[field], str) or not re.fullmatch(r"[a-f0-9]{64}", mapping[field])):
            raise ValueError(f"The MD residue map has an invalid {field}.")
    rows = mapping.get("residues")
    if rows is None and isinstance(mapping.get("rows"), list):
        if any(not isinstance(row, list) or len(row) != len(_ROW_FIELDS) for row in mapping["rows"]):
            raise ValueError("The saved MD residue map has a malformed compact row.")
        rows = [dict(zip(_ROW_FIELDS, row, strict=True)) for row in mapping["rows"]]
    if not isinstance(rows, list):
        raise ValueError("The saved MD residue map is missing its residue rows.")
    if not rows:
        raise ValueError("The saved MD residue map is empty.")
    indices = []
    author_ids = set()
    for row in rows:
        if not isinstance(row, dict) or any(
            type(row.get(key)) is not int for key in
            ("structure_index", "structure_residue_number", "native_residue_number")
        ):
            raise ValueError("The saved MD residue map has an incomplete residue ID.")
        if any(not isinstance(row[key], str) for key in
               ("structure_chain", "structure_insertion_code", "structure_residue_name",
                "native_chain", "native_insertion_code", "native_residue_name")
               if row.get(key) is not None):
            raise ValueError("The saved MD residue map contains a malformed chain or residue label.")
        if not (row.get("structure_residue_name") and row.get("native_residue_name")):
            raise ValueError("The saved MD residue map is missing a residue name.")
        indices.append(row["structure_index"])
        author_ids.add((row.get("native_chain") or "_", row["native_residue_number"],
                        row.get("native_insertion_code") or ""))
    if indices != list(range(1, len(rows) + 1)) or len(author_ids) != len(rows):
        raise ValueError("The saved MD residue map has ambiguous residue order or author IDs.")
    return {
        **{key: mapping[key] for key in ("schema_version", *_PROVENANCE_FIELDS) if key in mapping},
        "residues": [{key: row[key] for key in _ROW_FIELDS if key in row} for row in rows],
    }


def compact_residue_mapping(mapping):
    """Store just the ordered residue fields in replicated SQL provenance."""
    verified = validate_residue_mapping(mapping)
    rows = verified.pop("residues")
    return {**verified, "rows": [[row.get(key) for key in _ROW_FIELDS] for row in rows]}


def _read_segment_json(base, relative):
    path = base / relative
    if not path.exists():
        return None, None, None
    path = path.resolve(strict=True)
    if not path.is_relative_to(base) or not path.is_file():
        raise ValueError("The MD residue map must stay inside its producing segment.")
    data = path.read_bytes()
    return path, data, json.loads(data)


def source_residue_mapping(root: Path, artifact: Path):
    """Find the exact segment map or its linked prepared-target map."""
    parts = artifact.relative_to(root).parts
    base = root.joinpath(*parts[:3]) if parts[:2] == ("artifacts", "legacy") and len(parts) >= 4 else root

    def snapshot(path, data, mapping):
        mapping = validate_residue_mapping(mapping)
        mapping["artifact"] = {
            "relative_path": path.relative_to(root).as_posix(),
            "sha256": hashlib.sha256(data).hexdigest(),
        }
        return mapping

    for relative in ("source_residue_mapping.json", "artifacts/residue_mapping.json",
                     "artifacts/md/source_residue_mapping.json", "artifacts/input/source_residue_mapping.json"):
        path, data, mapping = _read_segment_json(base, relative)
        if path:
            return snapshot(path, data, mapping)
    path, data, parameters = _read_segment_json(base, "input.json")
    if isinstance(parameters, dict) and parameters.get("residue_mapping"):
        return snapshot(path, data, parameters["residue_mapping"])
    if base != root:
        _, _, metadata = _read_segment_json(base, "metadata.json")
        target_id = str(metadata.get("target_run_id") or "") if isinstance(metadata, dict) else ""
        if re.fullmatch(r"[a-zA-Z0-9_-]{1,100}", target_id) and target_id != base.name:
            target = base.parent / target_id
            for relative in ("artifacts/residue_mapping.json", "source_residue_mapping.json"):
                path, data, mapping = _read_segment_json(target, relative)
                if path:
                    return snapshot(path, data, mapping)
    return None


def numbering_metadata(scheme, mapping=None, **extra):
    mapping = mapping or {}
    return {
        "scheme": scheme,
        **{key: mapping[key] for key in _PROVENANCE_FIELDS if key in mapping},
        **extra,
    }


def author_label(row, *, legacy=False):
    chain = row.get("native_chain") or "_"
    number = f"{row['native_residue_number']}{row.get('native_insertion_code') or ''}"
    name = row["native_residue_name"]
    return f"{name}{number} · chain {chain}" if legacy else f"{chain}:{number}:{name}"


def legacy_author_report(report, mapping):
    """Project a legacy report onto author IDs only with a verified full axis."""
    numbering = report.get("residue_numbering") or {}
    scheme = numbering.get("scheme")
    if scheme not in {None, "trajectory_internal", "source_author"} or not mapping:
        return report
    if scheme == "source_author" and (
        not numbering.get("source_run_id") or numbering["source_run_id"] != mapping.get("source_run_id")
    ):
        return report
    rows = validate_residue_mapping(mapping)["residues"]
    rmsf = report.get("rmsf") or {}
    axes = [rmsf["residues"]] if rmsf.get("residues") else [
        series.get("protein_rmsf_residues") for series in report.get("replica_series") or []
        if series.get("protein_rmsf_residues")
    ]
    if not axes or any(axis != axes[0] for axis in axes[1:]):
        return report
    axis = axes[0]
    if len(axis) != len(rows) or len(set(axis)) != len(rows):
        return report
    labels = {}
    for label, row in zip(axis, rows, strict=True):
        match = _LEGACY_LABEL.fullmatch(str(label))
        name = protein_residue_name(match[1]) if match else ""
        names = {protein_residue_name(row[key]) for key in ("structure_residue_name", "native_residue_name")}
        if match is None or name not in names:
            return report
        if scheme != "source_author" and int(match[2]) != row["structure_index"]:
            return report
        labels[label] = author_label(row, legacy=True)
    if all(label == author for label, author in labels.items()):
        return report

    def relabel(value):
        if isinstance(value, dict):
            return {labels.get(key, key): relabel(item) for key, item in value.items()}
        if isinstance(value, list):
            return [relabel(item) for item in value]
        return labels.get(value, value) if isinstance(value, str) else value

    result = relabel(report)
    result["residue_numbering"] = numbering_metadata("source_author", mapping, saved_scheme=scheme or "unrecorded")
    return result


def common_report_mapping(report, mappings):
    """Use a single map only when the report's recorded replicas agree."""
    run_ids = [str(row.get("run_id") or "") for row in report.get("replicas") or []
               if row.get("status") in {"completed", "success"}]
    if not run_ids or any(not mappings.get(run_id) for run_id in run_ids):
        return None
    resolved = [validate_residue_mapping(mappings[run_id]) for run_id in run_ids]
    first, *others = resolved
    identity = ("source_label", "source_run_id", "residues")
    if any(any(mapping.get(key) != first.get(key) for key in identity) for mapping in others):
        return None
    return first
