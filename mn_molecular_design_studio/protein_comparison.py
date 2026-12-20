"""Compare exact, authorized saved ProteinScope models without changing browser selections."""
from __future__ import annotations

from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re

from .binderscope_view import _structure, _viewer_library
from .browser_selection import coordinate_role, model_options
from .data_browser import load_saved_record
from .data_browser_analyses import linked_analysis_columns
from .data_browser_table import ROW_FIELDS, column_label
from .database_browser_labels import tool_label
from .protein_scope import HIGHLIGHTS, analysis_summaries, split_refold_scores

LIMIT = 4
MAX_PREVIEW_BYTES = 50_000_000
ASSETS = Path(__file__).parent / "components" / "protein_comparison"


def model_label(result):
    parts = [tool_label(result.get("tool")), coordinate_role(result)]
    for key, name in (("replicate", "Replicate"), ("model", "Model")):
        value = result.get(key)
        if value not in (None, ""):
            parts.append(f"{name} {value:g}" if isinstance(value, float) else f"{name} {value}")
    return " · ".join(filter(None, parts)) or "Saved structure"


def choices(entries, selection):
    """Offer the filtered results plus checked rows, in check order, with versions kept distinct."""
    by_id = {entry["id"]: entry for entry in entries}
    checked = selection["selected"]
    preferred = checked or [selection.get("focused")]
    requested = set(preferred)
    models, defaults, skipped = {}, [], 0
    for entry_id in dict.fromkeys([*preferred, *by_id]):
        entry = by_id.get(entry_id)
        if not entry:
            continue
        options = model_options(entry)
        if not options:
            if entry_id in requested:
                skipped += 1
            continue
        selected = selection["versions"].get(entry_id)
        current = selected if selected in options else next(iter(options))
        keys = {}
        for sid, result in options.items():
            token = hashlib.sha256(json.dumps([entry_id, sid, result.get("evaluation_id"),
                result.get("observation_id"), result.get("model_digests", {}).get(sid)]).encode()).hexdigest()[:24]
            keys[sid] = token
            models[token] = {**entry, "result": result, "structure_id": sid}
        if entry_id in requested:
            defaults.append(keys[current])
            if len(preferred) == 1 and len(options) > 1:
                defaults.append(next(key for sid, key in keys.items() if sid != current))
    return models, defaults, skipped


def choice_labels(models):
    labels = {key: entry.get("display_name", entry["label"]) + " · " + model_label(entry["result"]) for key, entry in models.items()}
    duplicates = Counter(labels.values())
    for key, text in labels.items():
        if duplicates[text] > 1:
            labels[key] = " · ".join(filter(None, (text, models[key]["result"].get("run_id"), key[:8])))
    return labels


def _numbers(metrics):
    return {key: value for key, value in metrics.items()
            if key not in ROW_FIELDS and type(value) in (float, int) and math.isfinite(value)}


def measurement_rows(columns):
    """Keep distinct source keys and original scales. Missing values remain blank."""
    values = []
    for native, analysis in columns:
        row = {("Native", key): value for key, value in _numbers(native).items()}
        for name, status, metrics in analysis_summaries(analysis):
            row[name, "Status"] = status
            row.update({(name, key): value for key, value in _numbers(metrics).items()})
        values.append(row)
    keys = set().union(*(row.keys() for row in values))
    priority = {field: i for i, (field, _) in enumerate(HIGHLIGHTS)}
    highlights = dict(HIGHLIGHTS)
    labels = {(source, key): highlights.get(key, column_label("Result · " + key)) for source, key in keys}
    duplicates = Counter((source, label) for (source, _), label in labels.items())

    def order(item):
        source, key = item
        # Show headline scores and linked reports before the long tail of tool output.
        group = (0 if key in priority else 2) if source == "Native" else 1
        return group, source, key != "Status", priority.get(key, len(priority)), key

    rows = []
    for source, key in sorted(keys, key=order):
        label = labels[source, key]
        if duplicates[source, label] > 1:
            label = f"{label} ({key})"
        rows.append({"source": source, "field": key, "label": label,
                     "values": [row.get((source, key)) for row in values]})
    return rows


def display_coordinates(content, *, chain_names=None):
    """Reuse the local PDB/mmCIF reader. Never silently pick one model from an ensemble."""
    try:
        structure = _structure(content.decode("utf-8"))
        if not structure[0].count_atom_sites():
            raise ValueError("No atoms in model.")
        original = [chain.name for chain in structure[0]]
        structure.shorten_chain_names()
        if chain_names is not None:
            chain_names.update((chain.name, label) for chain, label in zip(structure[0], original))
        return structure.make_minimal_pdb()
    except (RuntimeError, ValueError, UnicodeError) as exc:
        raise ValueError("This file needs a single readable PDB or mmCIF model.") from exc


def _model_data(database, user, entry):
    result, sid = entry["result"], entry["structure_id"]
    record = load_saved_record(database, user, result)
    if not record or sid not in result["structure_ids"] or not any(s["id"] == sid for s in record["structures"]):
        raise PermissionError("A model changed or is no longer accessible. Reopen the comparison.")
    model = {"name": entry.get("display_name", entry["label"]), "description": model_label(result), "run": result.get("run_id") or "",
             "id": sid, "pdb": ""}
    try:
        path = database.structure_file(user, sid)
        if path.stat().st_size > MAX_PREVIEW_BYTES:
            model["error"] = "Too large for the 3D preview."
        else:
            content = path.read_bytes()
            expected = result.get("model_digests", {}).get(sid)
            if expected and hashlib.sha256(content).hexdigest() != expected:
                raise PermissionError("The saved coordinates have changed. Reopen the comparison.")
            model["chain_names"] = {}
            model["pdb"] = display_coordinates(content, chain_names=model["chain_names"])
    except PermissionError:
        raise
    except (OSError, ValueError):
        model["error"] = "3D unavailable. Check the saved structure in ProteinScope."

    evaluation = record.get("selected_evaluation") or {}
    direct = evaluation.get("representation_id")
    attached = direct == sid if direct else result["structure_ids"] == [sid]
    metrics = record["observations"][0]["metrics"] if attached and record["observations"] else {}
    native, _ = split_refold_scores(metrics, coordinate_role(result))
    return model, native


def comparison_data(database, user, index, entries):
    if not 2 <= len(entries) <= LIMIT or len({entry["structure_id"] for entry in entries}) != len(entries):
        raise ValueError("Choose two to four different saved structures.")
    models, scores = [], []
    remaining = MAX_PREVIEW_BYTES
    for entry in entries:
        model, native = _model_data(database, user, entry)
        # All panels share one inline document and Streamlit message budget.
        if len(model["pdb"]) > remaining:
            model.update(pdb="", error="3D preview limit reached. Compare fewer or smaller structures.")
        remaining -= len(model["pdb"])
        models.append(model)
        scores.append(native)
    analyses = linked_analysis_columns(database, index, entries)
    return {"models": models, "rows": measurement_rows(zip(scores, analyses))}


def comparison_document(data):
    template = "alignment" if "reference" in data else "index"
    script = "alignment.js" if "reference" in data else "compare.js"
    encoded = json.dumps(data, ensure_ascii=True, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")
    parts = {"DATA": encoded, "LIBRARY": _viewer_library().replace("</script", "<\\/script"),
             "STYLE": (ASSETS / "compare.css").read_text(), "SCRIPT": (ASSETS / script).read_text()}
    if "reference" in data:
        parts["STYLE"] += (ASSETS / "alignment.css").read_text()
    return re.sub(r"__STUDIO_(DATA|LIBRARY|STYLE|SCRIPT)__", lambda m: parts[m[1]], (ASSETS / (template + ".html")).read_text())
