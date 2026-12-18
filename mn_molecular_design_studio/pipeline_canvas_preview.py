"""Bounded card summaries of the draft. Never read remote results or run a tool."""
from functools import lru_cache
from math import prod
from pathlib import Path

from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_molecule_inputs import (
    STRUCTURE_SEQUENCE, sequence_collection, structure_collection, target_sequence_source,
)


def _quantity(count, noun):
    return f"{count:,} {noun}{'' if count == 1 else 's'}"


def _short(text, limit=26):
    return text if len(text) <= limit else text[:limit - 1] + "…"


@lru_cache(maxsize=32)
def _compound_summary(path, modified, size):
    # The caller checks account access even on cache hits. Keep only the display metadata.
    from mn_molecular_design_studio.ligand_compounds import load_compound_set

    saved = load_compound_set(path)
    return len(saved["compounds"]), _short(saved.get("name") or path.name)


def _input_summary(kind, params, read_path, names):
    if kind == "sequence_set_input":
        records = sequence_collection(params["sequences"])
        first = records[0]
        return len(records), "sequence", _short(first["name"]), _short(first["protein_sequences"])
    if kind == "structure_set_input":
        paths = structure_collection(params["structure_paths"], require_files=False)
        return len(paths), "structure", _short(names.get(str(paths[0]), Path(paths[0]).name)), ""
    if kind == "target" and params.get("target_input") == "idr" and params.get("target_sequence"):
        return 1, "sequence", "", _short(params["target_sequence"])
    if kind in {"target", "active_target"} and params.get("target_pdb"):
        name = params.get("target_name") or names.get(str(params["target_pdb"]), Path(params["target_pdb"]).name)
        chains = params.get("target_chains")
        return 1, "structure", _short(name) + (f" · Chains {chains}" if chains else ""), ""
    if kind == "compound_set_input" and params.get("compound_set_file"):
        path = read_path(params["compound_set_file"], ("json",))
        if path:
            stat = path.stat()
            if stat.st_size <= 16_000_000:
                count, name = _compound_summary(path, stat.st_mtime_ns, stat.st_size)
                return count, "compound", name, ""
    if kind == "ligand_sdf_input" and params.get("ligand_sdf"):
        return 1, "file", _short(names.get(str(params["ligand_sdf"]), Path(params["ligand_sdf"]).name)), ""
    if selected := params.get("selected_candidate_ids"):
        return len(selected), "candidate", "", ""
    if poses := params.get("selected_docking_poses"):
        return len(poses), "pose", "", ""
    return None


def _settings(kind, params):
    if kind == "filter":
        if params.get("metric"):
            rule = f"{params['metric']} {params['operator']} {params['threshold']}"
            if params["operator"] == "between":
                rule += f" and {params['threshold_max']}"
            yield rule
        if params.get("passing_only"):
            yield "Passing only"
        if params.get("limit"):
            yield f"Limit · {params['limit']:,}"
    if kind in {"filter", "shared_filter"} and (rules := params.get("rules")):
        first = rules[0]
        if isinstance(first, dict) and {"field", "operator", "value"} <= first.keys():
            field = str(first["field"]).split(".")[-1]
            yield f"{field} {first['operator']} {_short(str(first['value']))}"
            if len(rules) > 1:
                yield f"+{len(rules) - 1} more"
        else:
            yield _quantity(len(rules), "rule")
    if kind == "active_seed":
        yield f"Sample size · {params['sample_size']:,}"
    if kind == "active_binder_rule":
        yield f"Top {params['binder_percent_start']:g}% → {params['binder_percent_target']:g}%"
    if kind == "active_train":
        yield f"Epochs · {params['epochs']:,}"
    if kind == "active_decision":
        yield f"Top {params['top_n']:,}"
        yield f"Round limit · {params['max_iterations']:,}"
    values = {**params, **(params.get("workflow_parameters") or {})}
    for key in ("task", "task_type", "pipeline_task", "engine", "model_type", "modality"):
        if isinstance(values.get(key), str) and values[key]:
            yield _short(values[key].replace("_", " "))
            break
    if isinstance(values.get("num_designs"), int):
        yield f"Designs requested · {values['num_designs']:,}"
    for field in ("sequences", "num_sequences"):
        if isinstance(values.get(field), int):
            yield f"Sequences per input · {values[field]:,}"
            break
    if isinstance(values.get("samples"), int):
        yield f"Samples per input · {values['samples']:,}"
    if isinstance(values.get("seed_count"), int) and values["seed_count"] > 1:
        yield f"Seeds · {values['seed_count']:,}"


def canvas_facts(review, *, read_path, names=None):
    facts, _ = preview_facts(review, read_path=read_path, names=names)
    return facts


def preview_facts(review, *, read_path, names=None):
    """Share the canvas counts and the underlying plan with Run setup."""
    from mn_molecular_design_studio.candidate_pipeline import execution_plan

    if not review.plan:
        return {}, {}
    graph = review.plan["graph"]
    nodes = {node["id"]: node["data"] for node in graph["nodes"]}
    outputs, counts, facts = {}, {}, {}
    for node_id in review.plan["order"]:
        data, step = nodes[node_id], review.steps[node_id]
        kind, params = data["kind"], data["params"]
        if step["status"] in {"Disabled", "Reusing results"}:
            continue
        card = facts[node_id] = {"settings": list(_settings(kind, params))[:3], "counts": []}
        sources = {key: [source["id"] for source in port["sources"] if source["enabled"] and not source["feedback"]]
                   for key, port in step["inputs"].items()}
        wired = {key: ids for key, ids in sources.items() if ids}
        try:
            summary = _input_summary(kind, params, read_path, names or {})
        except (OSError, ValueError, TypeError, KeyError, IndexError):
            summary = None
        if summary:
            count, unit, name, sequence = summary
            card.update(name=name, sequence=sequence)
            card["selection"] = _quantity(count, unit)
            card["counts"].append(card["selection"])
            outputs[node_id] = (count, unit)
            continue
        if kind in {"filter", "shared_filter"} and wired:
            card["name"] = _short(nodes[next(iter(wired.values()))[0]]["label"])
        if step["issues"]:
            continue
        if kind == "cofold_input":
            source = target_sequence_source(params, wired)
            if not source or any(port["sources"] and key not in wired for key, port in step["inputs"].items()):
                continue
            if source == STRUCTURE_SEQUENCE:
                card["name"] = "Sequence from structure"
            elif "sequences" not in wired and source and not params.get("sequence_file"):
                card["sequence"] = _short(params.get("target_protein_sequences", ""))
            if (("sequences" not in wired and params.get("sequence_file"))
                    or ("compounds" not in wired and params.get("compound_set_file"))):
                continue
            records = [outputs.get(item) for ids in wired.values() for item in ids]
            if not all(records):
                continue
            count = prod(record[0] for record in records)
            unit = "sequence–compound pair" if "compounds" in wired else "prediction input"
            outputs[node_id] = (count, unit)
            card["selection"] = _quantity(count, unit)
            card["counts"].append(card["selection"])
            continue
        # A structure used as a template is context, not another batch item.
        primary = [outputs.get(input_id) for port, ids in wired.items()
                   if port != "target" or len(wired) == 1 for input_id in ids]
        if len(primary) == 1 and primary[0]:
            count, unit = primary[0]
            counts[node_id] = count
            card["counts"].append(_quantity(count, unit) + " in")
        elif len(primary) > 1 and kind == "results":
            card["counts"].append(_quantity(len(primary), "source"))
    if not review.ready:
        return facts, {}
    try:
        forecast = execution_plan(graph, counts)
    except (ValueError, KeyError, TypeError, OSError, RuntimeError):
        # Some forecasts require saved files on the owning workstation.
        return facts, {}
    for row in forecast:
        key = row["node"]
        if key not in facts or not NODE_CATALOG[nodes[key]["kind"]]["workflow"]:
            continue
        detail = facts[key]["counts"]
        if row.get("prediction_outputs") and key in counts:
            detail.append(_quantity(row["prediction_outputs"], "prediction") + " requested")
        if row.get("expected_jobs") and (key in counts or row.get("requested_generator_attempts")):
            detail.append(_quantity(row["expected_jobs"], "planned job"))
    return facts, {row["node"]: row for row in forecast}
