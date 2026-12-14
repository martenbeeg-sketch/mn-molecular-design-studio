"""Select one scored structure per input of a prediction step."""

from copy import deepcopy
from pathlib import Path

from mn_molecular_design_studio.cofolding_results import number, rank_metric


def select_best(rows):
    """Keep the original candidate ID, coordinates and confidence artifacts."""
    groups = {}
    for row in rows:
        raw = row.get("raw_metadata") or {}
        source = raw.get("source_candidate")
        parents = row.get("parents") or []
        source_id = (source.get("candidate_id") if isinstance(source, dict) else None)
        source_id = source_id or (parents[0] if len(parents) == 1 else "")
        task_id = raw.get("batch_item_id")
        # A task ID can repeat in distinct worker jobs or for distinct parents.
        producer = raw.get("input_provenance") or raw.get("legacy_run_id") or ""
        key = (row.get("source_tool"), producer, source_id, task_id) if source_id or task_id else (row["candidate_id"],)
        groups.setdefault(key, []).append(row)

    selected = []
    summary = {"input_models": len(rows), "selected_models": 0, "unranked_inputs": 0, "missing_structure_inputs": 0}
    for models in groups.values():
        available = [row for row in models
                     if (path := row.get("complex_pdb") or row.get("binder_pdb")) and Path(path).is_file()]
        if not available:
            summary["missing_structure_inputs"] += 1
            continue
        metric = rank_metric(available)
        if len(available) > 1 and not metric:
            summary["unranked_inputs"] += 1
            continue

        def rank(row):
            value = number((row.get("metrics") or {}).get(metric))
            score = value if metric == "native_rank" else -(value or 0)
            return value is None, score or 0, row["candidate_id"]

        winner = deepcopy(min(available, key=rank))
        value = number((winner.get("metrics") or {}).get(metric))
        winner.setdefault("raw_metadata", {})["refold_selection"] = {
            "model_count": len(models), "metric": metric or None, "value": value,
        }
        selected.append(winner)
    summary["selected_models"] = len(selected)
    return selected, summary
