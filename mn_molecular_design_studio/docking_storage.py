"""Retain the selected docking model without modifying the source artifact."""
import hashlib
from pathlib import Path
import re


def _model_index(row):
    criterion = str(row.get("pose_selection_criterion") or "").lower()
    field = {"cnn_score": "cnn_ranked_pose_index", "empirical": "empirical_ranked_pose_index",
             "empirical_score": "empirical_ranked_pose_index"}.get(criterion)
    values = [str(row[k]).strip() for k in ("pose_index", field)
              if k and row.get(k) is not None and str(row[k]).strip()]
    if not values:
        # A library-wide rank does not identify a MODEL in a compound file.
        values = [str(row.get("pose_rank") or 1).strip()]
    if any(not re.fullmatch(r"[1-9][0-9]*", v) for v in values) or len(set(values)) != 1:
        raise ValueError("Invalid or conflicting docking model selection.")
    return int(values[0])


def _models(raw, suffix):
    if suffix == ".sdf":
        records = {}
        start = 0
        for match in re.finditer(rb"(?m)^\$\$\$\$[ \t]*\r?(?:\n|$)", raw):
            records[len(records) + 1] = raw[start:match.end()]
            start = match.end()
        if records and raw[start:].strip():
            raise ValueError("Incomplete docking record in SDF.")
        return b"", records

    prefix, start, models = b"", None, {}
    for match in re.finditer(rb"(?m)^[ \t]*(MODEL|ENDMDL)\b[^\n]*(?:\n|$)", raw):
        if match[1] == b"MODEL":
            fields = match[0].split()
            if start is not None or len(fields) != 2 or not fields[1].isdigit():
                raise ValueError("Invalid docking MODEL header.")
            index = int(fields[1])
            if index < 1 or index in models:
                raise ValueError("Ambiguous docking MODEL number.")
            start = match.start()
            if not models:
                prefix = raw[:start]
        elif start is None:
            if not models and not raw[match.end():].strip():
                # Some single-pose exporters append only the closing record.
                return b"", {}
            raise ValueError("Unexpected ENDMDL in docking file.")
        else:
            models[index] = raw[start:match.end()]
            start = None
    if start is not None:
        raise ValueError("Incomplete docking MODEL.")
    return prefix, models


def selected_file(item, row):
    """Return file metadata and a source receipt. Single-pose files keep their identity."""
    path = Path(item.get("path") or item["name"])
    suffix = path.suffix.lower()
    if suffix not in {".pdbqt", ".pdb", ".sdf"}:
        return item, {}
    raw = item["content"] if "content" in item else path.read_bytes()
    source = hashlib.sha256(raw).hexdigest()
    for key in ("validated_content_sha256", "portable_sha256"):
        if item.get(key) and source != item[key]:
            raise ValueError("The source docking file changed after validation.")
    prefix, models = _models(raw, suffix)
    if len(models) <= 1:
        return item, {}
    index = _model_index(row)
    if index not in models:
        raise ValueError(f"Selected docking model {index} is missing from the source file.")
    content = prefix + models[index]
    digest = hashlib.sha256(content).hexdigest()
    receipt = dict(source_pose_sha256=source, source_model_count=len(models), selected_model=index)
    result = dict(item, name=path.name, content=content, validated_content_sha256=digest, **receipt)
    result.pop("path", None)
    if "portable_sha256" in result:
        result["portable_sha256"] = digest
    return result, receipt
