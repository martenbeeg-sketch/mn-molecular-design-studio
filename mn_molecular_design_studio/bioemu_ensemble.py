"""Collect the declared BioEmu system summaries and one portable topology per system."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

from . import molecule_imports
from .md_artifacts import safe_relative_parts
from .molecular_database import _id

ROOT = Path("artifacts/bioemu2")
SUMMARY = ROOT / "studio_summary.json"
MODES = {"propagate": "Propagation", "sample-equilibrium": "Equilibrium sampling",
         "predict-structure": "Structure prediction"}


def saved_system(context):
    """Only recognize explicit system metadata, never a run or dataset name."""
    from .bioemu2_results import BIOEMU2_JOB_TOOLS

    info = context.get("bioemu_ensemble")
    if (str(context.get("tool")) not in BIOEMU2_JOB_TOOLS or not isinstance(info, dict)
            or str(info.get("mode")) not in MODES
            or any(type(info.get(k)) is not int or info[k] < 1 for k in ("system", "systems", "samples"))
            or info["system"] > info["systems"] or not isinstance(info.get("folder"), str)
            or not isinstance(info.get("summary_sha256"), str)):
        return None
    lag = info.get("lag_ns")
    if lag is not None and (type(lag) not in (int, float) or not math.isfinite(lag) or lag <= 0):
        return None
    return info


def _read(run, relative, limit):
    path = run / relative
    if path.resolve() != path or not path.is_file() or path.stat().st_size > limit:
        raise ValueError("Missing, oversized or non-local BioEmu summary or topology.")
    with path.open("rb") as stream:
        content = stream.read(limit + 1)
    if len(content) > limit:
        raise ValueError("BioEmu artifact exceeds the import limit.")
    return content


def system_records(run, metrics):
    """Use only the declared system directories. Never enumerate or sample trajectory frames."""
    run = Path(run).resolve()
    data = _read(run, SUMMARY, 4 * 1024 * 1024)
    summary = json.loads(data)
    if not isinstance(summary, dict) or not isinstance(metrics, dict):
        raise ValueError("Invalid BioEmu summary.")
    records = summary.get("records")
    if not isinstance(records, list) or not records or len(records) != metrics.get("systems"):
        raise ValueError("BioEmu system count is missing or inconsistent.")
    mode = metrics.get("mode")
    count = metrics.get("samples_per_system")
    if (not isinstance(mode, str) or mode not in MODES or summary.get("mode", mode) != mode
            or type(count) is not int or count < 1 or summary.get("num_samples_per_system", count) != count
            or metrics.get("total_sampled_structures", len(records) * count) != len(records) * count):
        raise ValueError("BioEmu sampling metadata is missing or inconsistent.")
    lag = metrics.get("lag_time_ns") if mode == "propagate" else None
    if lag is not None and (type(lag) not in (int, float) or not math.isfinite(lag) or lag <= 0):
        raise ValueError("Invalid propagation lag.")
    seen = set()
    systems = []
    remaining = molecule_imports.MAX_BYTES
    for i, record in enumerate(records, 1):
        output = record.get("output", record.get("output_dir")) if isinstance(record, dict) else None
        if not isinstance(output, str):
            raise ValueError("BioEmu record lacks a system output directory.")
        folder = Path(*safe_relative_parts(output.removeprefix("/work/")))
        if folder.parent != ROOT or folder in seen:
            raise ValueError("Invalid or repeated BioEmu system directory.")
        seen.add(folder)
        content = _read(run, folder / "topology.cif", remaining)
        remaining -= len(content)
        parsed, = molecule_imports.parse_structure(content, "topology.cif", require_model_selection=True)
        info = {"system": i, "systems": len(records), "mode": mode, "samples": count, "lag_ns": lag,
                "summary_sha256": hashlib.sha256(data).hexdigest(), "folder": folder.name}
        parsed["name"] = f"BioEmu · {run.name} · System {i}"
        parsed["files"][0].update(label="BioEmu topology", bioemu_ensemble=info)
        systems.append(parsed)
    return systems


def collect(database, user, project, run, metrics, origin, source_key):
    from .molecular_database_ingest import _canonical_fingerprint, _ensure_group

    if user["id"] == "legacy-unassigned":
        return 0
    systems = system_records(run, metrics)
    group = _id("bioemu-", source_key)
    origin = {**origin, "collection_kind": "generated"}
    _ensure_group(database, user, group, "BioEmu · " + run.name, project, "tool_output", origin, "generated")
    with database.connection() as conn:
        saved = conn.execute("SELECT origin FROM molecule_groups WHERE id=?", (group,)).fetchone()
    removed = set(json.loads(saved[0]).get("removed_molecule_ids") or [])
    retained = [s for s in systems if "mol-" + _canonical_fingerprint(s)[:32] not in removed]
    if not retained:
        return 0
    return database.import_records(user, retained, group_id=group, project_id=project, import_method="tool_output",
                                   origin=origin)["imported_count"]
