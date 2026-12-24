"""Read-only, per-step work estimates for the pipeline review."""
from __future__ import annotations

from dataclasses import dataclass

from mn_molecular_design_studio import candidate_execution
from mn_molecular_design_studio.batching import batch_plan
from mn_molecular_design_studio.pipeline_blocks import block_action
from mn_molecular_design_studio.pipeline_canvas_preview import preview_facts
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_run_preview import Selection, run_input_preview, step_labels


@dataclass(frozen=True)
class ReviewRow:
    node_id: str
    data: dict
    step: dict
    selection: Selection | None
    connections: list
    settings: tuple
    resources: str
    main: bool
    inputs: str
    batch: str
    work: str
    note: str = ""
    compute: str = ""
    partition: str = ""


def quantity(n, noun, plural=None):
    return f"{n:,} {noun if n == 1 else plural or noun + 's'}"


def _sources(step, handle=None):
    return [s["id"] for key, route in step["inputs"].items() if handle is None or key == handle
            for s in route["sources"] if s["enabled"] and not s["feedback"]]


def connected_sources(rows, labels):
    """List each selected source once. Follow molecular assembly to the receiving tools."""
    from .pipeline_molecule_inputs import STRUCTURE_SEQUENCE, target_sequence_source

    consumers = {}
    for row in rows:
        if row.step["status"] in {"Disabled", "Reusing results"}:
            continue
        for parent in set(_sources(row.step)):
            consumers.setdefault(parent, []).append(row)
    for row in rows:
        kind = row.data["kind"]
        if (row.step["issues"] or row.step["status"] in {"Disabled", "Reusing results"}
                or block_action(kind)[1] != "source" or _sources(row.step)):
            continue
        detail = row.inputs
        if row.selection and row.selection.unavailable:
            detail = "Preview unavailable"
        elif kind not in {"active_library", "active_seed", "cofold_input"} and row.selection:
            detail = row.selection.summary
            if kind in {"sequence_set_input", "structure_set_input"} and row.selection.labels:
                names = row.selection.labels
                detail += " · " + ", ".join(names[:2])
                if len(names) > 2:
                    detail += f" +{len(names) - 2:,} more"
        recipients = []
        for child in consumers.get(row.node_id, ()):
            if child.data["kind"] == "cofold_input" and consumers.get(child.node_id):
                wired = {key for key in child.step["inputs"] if _sources(child.step, key)}
                derived = (row.node_id in _sources(child.step, "target") and
                           target_sequence_source(child.data["params"], wired) == STRUCTURE_SEQUENCE)
                recipients.extend(labels[tool.node_id] + (" (sequence from structure)" if derived else "")
                                  for tool in consumers[child.node_id])
            else:
                recipients.append(labels[child.node_id])
        yield row.node_id, detail, list(dict.fromkeys(recipients))


def _partition(plan):
    """Explain a known split without guessing the output size of upstream steps."""
    size = plan.get("items_per_batch")
    total = plan.get("total_items") or plan.get("attempts_per_input") or plan.get("candidates")
    if not size or not total or not plan.get("expected_jobs"):
        return ""
    split = batch_plan(total, size)
    count = split["batch_count"]
    if count != plan["expected_jobs"] or count < 2:
        return ""
    last = split["last_batch_items"]
    if size == last:
        return f"{count:,} batches of {size:,}"
    return f"{quantity(count - 1, 'batch', 'batches')} of {size:,} and a final batch of {last:,}"


def overview(rows):
    """Count terminal work branches, excluding feedback and the final Results merge."""
    active = {r.node_id for r in rows if r.step["status"] != "Disabled"}
    terminals = {r.node_id for r in rows if r.main and r.node_id in active}
    ancestors = set()
    for row in reversed(rows):
        if row.node_id in terminals or row.node_id in ancestors:
            ancestors.update(_sources(row.step))
    pieces = [quantity(len(rows), "step")]
    if branches := len(terminals - ancestors):
        pieces.append(quantity(branches, "branch", "branches"))
    shared = [r for r in rows if r.node_id in active and r.data["kind"] in {"target", "structure_set_input", "active_target"}
              and sum(r.node_id in _sources(child.step) for child in rows if child.node_id in active) > 1]
    if shared:
        pieces.append(quantity(len(shared), "shared structure input"))
    return " · ".join(pieces)


def _batch(step, data, settings, inherited):
    if step["editor"] and settings["mode"] == "sharded":
        suffix = " inherited" if inherited else ""
        return f"{settings['batch_size']:,}{suffix}"
    if step["native"]:
        _, value = step["native"][0]
        if value is not None:
            return f"{value:,}" if data["kind"] == "active_docking" else f"{value:,} · tool"
    return "Native" if NODE_CATALOG[data["kind"]]["workflow"] else "—"


def _work(node_id, data, step, selection, facts, forecast, nodes, policy, inherited, labels):
    kind, params = data["kind"], data["params"]
    sources = _sources(step)
    source = quantity(len(sources), "source") if sources else "—"
    if 1 <= len(sources) <= 2:
        source = " + ".join(labels[key] for key in sources)
    if step["status"] in {"Disabled", "Reusing results"}:
        return "—", "—", "Disabled" if step["status"] == "Disabled" else "Reuse saved run", ""
    batch = _batch(step, data, policy, inherited)
    if step["issues"]:
        return source if sources else "Check input", batch, step["status"], ""
    if selection and selection.unavailable:
        return source, batch, "Preview unavailable", ""
    card = facts.get(node_id, {})
    if kind == "active_docking":
        initial = forecast.get(node_id, {})
        if count := initial.get("total_items"):
            jobs = initial["expected_jobs"]
            return (quantity(count, "compound"), batch, quantity(jobs, "batch", "batches") + " · round 1",
                    "First round at the requested sample size. Later rounds depend on selection and stopping rules.")
    if kind in {"results", "active_results"}:
        return quantity(len(sources), "source"), "—", "Collect results", ""
    if block_action(kind)[1] == "source":
        inputs = card.get("selection") or card.get("name") or (selection.summary if selection else "Saved input")
        if kind == "active_library":
            inputs = "Prepared library"
        if kind == "active_seed":
            inputs = quantity(params["sample_size"], "centroid")
        return inputs, "—", "Assemble inputs" if kind == "cofold_input" else "Load input", ""
    plan = forecast.get(node_id, {})
    jobs = plan.get("expected_jobs")
    if selection and selection.expected_samples is not None:
        return (selection.summary.partition(" · ")[0], batch,
                quantity(selection.expected_samples, "sample") + " requested",
                quantity(jobs, "planned job") if jobs else "")
    inputs = source
    if card.get("counts") and card["counts"][0].endswith(" in"):
        inputs = card["counts"][0].removesuffix(" in")
    if _preserve_sequences(data):
        return inputs, "—", "Keep sequences", "This step passes the sequences through without a new job."
    if jobs:
        work = quantity(jobs, "batch", "batches") if plan.get("items_per_batch") else quantity(jobs, "job")
        if plan.get("prediction_outputs"):
            return inputs, batch, quantity(plan["prediction_outputs"], "prediction"), quantity(jobs, "planned job")
        return inputs, batch, work, ""
    # Only a direct assessment -> evaluation can use this estimate. A filter,
    # merge or a different producer could change cardinality arbitrarily.
    if len(sources) == 1 and step["editor"] and policy["mode"] == "sharded":
        parent = sources[0]
        count = forecast.get(parent, {}).get("candidates")
        if (count and nodes[parent]["kind"] in candidate_execution.COMPOUND_ASSESSMENT_KINDS
                and NODE_CATALOG[kind]["category"] == "Analysis"):
            estimate = batch_plan(count, policy["batch_size"])["batch_count"]
            return (source, batch, "≈ " + quantity(estimate, "batch", "batches"),
                    f"Estimate assumes one eligible candidate per compound from {labels[parent]}. "
                    "The actual batch count depends on the results.")
    if kind in {"active_train", "active_predict"}:
        return inputs, batch, "Per round", ""
    if block_action(kind)[1] == "control":
        return inputs, batch, "Apply rules", ""
    return inputs, batch, "After upstream steps" if sources else "At run time", ""


def _preserve_sequences(data):
    params = data["params"]
    return params.get("sequence_stage") == "soluble_optimization" and not params.get("optimization_enabled")


def resource_summary(data, step, policy):
    return _resource_labels(data, step, policy)[1]


def _resource_labels(data, step, policy):
    """Describe the request per job. Availability and actual placement are decided later."""
    from mn_molecular_design_studio.engine.workflow_engine.core.gpu import workflow_gpu_count
    from mn_molecular_design_studio.native_execution import prediction_engine
    from mn_molecular_design_studio.pipeline_tile_workflows import TILES
    from mn_molecular_design_studio.quality_tools import WORKFLOWS as quality_workflows, uses_parallel_cpu

    kind, params = data["kind"], data["params"]
    if not data.get("enabled", True) or data.get("retained_run_dir") or _preserve_sequences(data):
        return "—", "No new job"
    if kind == "active_docking":
        gpu = params.get("engine") in {"UniDock Pro", "GNINA", "AutoDock-GPU"}
        return ("GPU workers", "GPU docking workers") if gpu else ("CPU workers", "CPU docking workers")
    workflow = NODE_CATALOG[kind]["workflow"]
    if not workflow:
        return "—", ""
    params = params.get("workflow_parameters") or params
    tile = TILES.get(kind)
    sharded = step["editor"] and policy["mode"] == "sharded"
    default_cores = policy["cpu_cores"] if uses_parallel_cpu(workflow) else 4
    cores = policy["cpu_cores"] if sharded else params.get("cpu_cores") or default_cores
    device = policy.get("gpu_device", "auto")
    if tile and not sharded and params.get("gpu_device") not in {None, "all"}:
        device = params["gpu_device"]
    cpu = (workflow in {"ligand.md.analysis", "design.kejia_idr", "design.peptide_trap"}
           or workflow.startswith("analysis.") and not quality_workflows.get(workflow, {}).get("gpu")
           or workflow == "ligand.docking.redock_assess" and params.get("engine") == "rosetta_ligand"
           or (tile and tile.cpu) or params.get("use_gpu") is False or device in {"cpu", "none"})
    parts = [quantity(cores, "CPU core")]
    short = quantity(cores, "core")
    if not cpu:
        engine = prediction_engine(kind)
        try:
            count = workflow_gpu_count(workflow, {**params, "engine": engine} if engine else params)
        except (ValueError, KeyError):
            return "Check settings", "GPU requirements depend on the tool settings."
        if device and str(device) not in {"auto", "any", "all"}:
            parts.append(f"GPU selection · {device}")
            short += f" · GPU {device}"
        else:
            parts.append(quantity(count, "GPU") + " assigned automatically")
            short += " · " + quantity(count, "GPU")
        if policy["min_vram_gb"]:
            parts.append(f"{policy['min_vram_gb']:g} GiB minimum free VRAM")
    else:
        parts.append("CPU only")
        short += " · CPU only"
    if sharded and policy.get("ram_gb"):
        parts.append(f"{policy['ram_gb']:g} GiB RAM")
    return short, " · ".join(parts)


def setting_values(data):
    """Include compact scalar controls only. Never dump files, free text or nested payloads."""
    from mn_molecular_design_studio.pipeline_tile_workflows import TILES, parameter_descriptors

    kind, params = data["kind"], data["params"]
    if kind in TILES:
        fields = parameter_descriptors(TILES[kind].workflow)
        params = params.get("workflow_parameters") or {}
    else:
        fields = NODE_CATALOG[kind]["fields"]
    for field in fields:
        key = field["name"]
        value = params.get(key, field.get("default"))
        if isinstance(value, bool):
            text = "Yes" if value else "No"
        elif isinstance(value, (int, float)):
            text = f"{value:,}"
        elif isinstance(value, str) and value and (field.get("options") or field["type"].startswith("one of ")):
            text = value.replace("_", " ")
        else:
            continue
        yield {"Setting": field.get("label") or key.replace("_", " ").capitalize(), "Value": text}


def reuse_plan(rows, graph, *, reuse, owner_id, project_id, search_jobs):
    from mn_molecular_design_studio.pipeline_input_previews import reuse_candidates

    active = {r.node_id: r for r in rows if r.main and r.data.get("enabled", True)}
    retained = {key for key, r in active.items() if r.data.get("retained_run_dir")}
    labels = {key: "Use saved results" for key in retained}
    planned = {key for key, row in active.items() if key not in retained and not _preserve_sequences(row.data)}
    eligible = {key for key in planned if active[key].data["kind"] != "active_docking"}
    matches = reuse_candidates(graph, eligible, owner_id, project_id, search_jobs) if reuse and eligible else {}
    for key in planned:
        if key in (matches or {}):
            code = matches[key]
            labels[key] = "Possible reuse" + (f" · Run {code}" if code else "")
        elif key in eligible and matches is None:
            labels[key] = "Check for reuse at start"
        else:
            labels[key] = "Plan as new" if reuse else "Compute fresh"
    summary = []
    if retained:
        summary.append(f"{len(retained)} using saved results")
    if matches:
        summary.append(f"{len(matches)} possible to reuse")
    if matches is None:
        summary.append(f"{len(eligible)} checked at start")
    fresh = len(planned) - (len(matches) if matches is not None else len(eligible))
    if fresh:
        summary.append(f"{fresh} planned as new" if reuse else f"{fresh} to compute fresh")
    return labels, " · ".join(summary)


def execution_rows(review, *, read_path, names):
    if not review.plan:
        return []
    graph = review.plan["graph"]
    nodes = {node["id"]: node["data"] for node in graph["nodes"]}
    labels = step_labels(graph)
    facts, forecast = preview_facts(review, read_path=read_path, names=names)

    def checked_path(value, formats):
        path = read_path(value, formats)
        if path is None:
            raise ValueError("File is unavailable to this account on this workstation.")
        return path

    rows = []
    for node_id, data, selection, connections, _ in run_input_preview(
            review.plan, read_path=checked_path, expand_predictions=True, steps=review.steps, names=names):
        step = review.steps[node_id]
        kind = data["kind"]
        main = bool(NODE_CATALOG[kind]["workflow"] or kind == "active_docking")
        policy = candidate_execution.node_policy(graph, {"kind": kind} if step["editor"] == "pipeline" else data)
        inherited = candidate_execution.evaluation_batch_source(graph, data)
        if kind == "active_docking" and step["status"] not in {"Disabled", "Reusing results"} and not step["issues"]:
            seeds = _sources(step, "seed")
            count = nodes[seeds[0]]["params"].get("sample_size") if len(seeds) == 1 else None
            size = data["params"].get("worker_batch_size")
            if count and size:
                split = batch_plan(count, size)
                forecast[node_id] = dict(split, expected_jobs=split["batch_count"])
        values = _work(node_id, data, step, selection, facts, forecast, nodes, policy, inherited, labels)
        compute, resources = _resource_labels(data, step, policy)
        rows.append(ReviewRow(node_id, data, step, selection, connections,
                              tuple(facts.get(node_id, {}).get("settings", ())),
                              resources, main, *values, compute=compute,
                              partition=_partition(forecast.get(node_id, {}))))
    return rows
