"""Compact, read-only views over the submitted graph and recorded job receipts."""
from collections import Counter

from mn_molecular_design_studio.pipeline_display import recorded_predictions, step_labels
from mn_molecular_design_studio.pipeline_run_results import project_steps

DONE = {"completed", "succeeded", "cached"}
ISSUES = {"failed", "blocked", "cancelled", "canceled", "interrupted", "partial", "lost", "aborted", "error"}
ACTIVE = {"running", "preparing", "collecting", "starting", "submitting", "retrying", "reconciling"}
QUIET = {"skipped", "not_reached", "disabled", "stopped"}


def _quantity(count, name):
    return f"{count:,} {name}{'' if count == 1 else 's'}"


def status_label(value):
    return {"cached": "Reused", "not_reached": "Not reached"}.get(value, value.replace("_", " ").capitalize())


def _output_count(step):
    if step["ensemble_count"]:
        return _quantity(step["ensemble_count"], "ensemble")
    if step["candidate_count"] is not None:
        return _quantity(step["candidate_count"], "output")
    return ""


def _recorded_reason(state):
    reason = (state.get("skip_reason") or state.get("reason") or state.get("stop_reason")
              or state.get("detail") or state.get("wait_reason"))
    if not reason:
        return ""
    return {"screening_library_exhausted": "No compounds remained in the library.",
            "maximum_iterations": "The run reached its round limit.",
            "stable_top_scores": "The run stopped because the top scores stabilized."}.get(str(reason), str(reason))


def _work(state, step, sources):
    """Use actual counted units. Never divide candidate outputs by an input count."""
    progress = state.get("candidate_progress") or {}
    total, completed = progress.get("total_units"), progress.get("completed_units")
    unit = "inputs"
    if not total and state.get("batches"):
        batches = state["batches"]
        if all(isinstance(batch.get("unit_count"), int) for batch in batches):
            total = sum(batch["unit_count"] for batch in batches)
            completed = sum(batch.get("completed_units") or 0 for batch in batches)
    if state.get("compound_count"):
        total, completed, unit = state["compound_count"], state.get("scored_count"), "scored"
    if total and isinstance(completed, int):
        return f"{completed:,} / {total:,} {unit}", max(0, min(1, completed / total))
    output = state.get("output") or {}
    for field, noun in (("structure_paths", "structure"), ("sequence_set", "sequence")):
        if isinstance(output.get(field), list):
            return _quantity(len(output[field]), noun), None
    if state.get("selection_count") is not None:
        return _quantity(state["selection_count"], "selection"), None
    if output.get("screening_run"):
        return "Screening results", None
    if step.get("output_summary") and not step["candidate_count"] and step["status"] in DONE:
        return step["output_summary"], None
    if output.get("target") and not output.get("candidates_jsonl") and not step["candidate_count"]:
        return "Saved target", None
    if output.get("tile_artifact"):
        return "Saved input", None
    if output.get("molecule_task"):
        return "Molecular inputs", None
    if step["status"] in QUIET:
        return _recorded_reason(state) or "View reason", None
    tasks, noun = recorded_predictions(state, sources)
    structures = [v.get("structure_paths") for v in sources if v.get("structure_paths")]
    counts = []
    if tasks:
        counts.append(_quantity(len(tasks), noun))
    elif len(structures) == 1:
        counts.append(_quantity(len(structures[0]), "structure"))
    if value := _output_count(step):
        counts.append(value)
    return " · ".join(counts) or state.get("wait_reason") or state.get("detail") or "", None


def step_reason(graph, execution, step):
    state = (execution.get("nodes") or {}).get(step["id"]) or {}
    if reason := _recorded_reason(state):
        return reason
    status = step["status"]
    if status == "cached":
        return "Reused matching outputs from an earlier run."
    if status in {"not_reached", "interrupted"}:
        return ("The run ended before this step started." if status == "not_reached"
                else "The run ended before this step finished.")
    if status not in {"skipped", "blocked", "disabled"}:
        return ""
    nodes = {item["id"]: item.get("data") or {} for item in graph.get("nodes") or []}
    if not nodes.get(step["id"], {}).get("enabled", True) or status == "disabled":
        return "This step was disabled in the submitted pipeline."
    if nodes.get(step["id"], {}).get("params", {}).get("sequence_stage") == "soluble_optimization" and not (
            nodes[step["id"]]["params"].get("optimization_enabled")):
        return "Optimization was disabled. The input sequences were kept."
    labels = step_labels(graph)
    if status == "blocked":
        failed = [labels.get(e["source"], e["source"]) for e in graph.get("edges") or []
                  if e.get("target") == step["id"] and not e.get("loop_back")
                  and ((execution.get("nodes") or {}).get(e["source"]) or {}).get("status") == "failed"]
        if failed:
            return "This step is blocked because " + ", ".join(dict.fromkeys(failed)) + " failed."
    for edge in graph.get("edges") or []:
        if edge.get("loop_back") or edge.get("target") != step["id"]:
            continue
        key = edge["source"]
        source = (execution.get("nodes") or {}).get(key) or {}
        label = labels.get(key, key)
        if source.get("status") in ISSUES | QUIET:
            return f"Upstream step {label} was {status_label(source['status']).lower()}."
        output = source.get("output") or {}
        port = (output.get("port_outputs") or {}).get(edge.get("sourceHandle", "out"), output)
        if port.get("candidate_count") == 0 and (port.get("candidates_jsonl") or port.get("candidate_set_manifest")):
            return f"{label} supplied no eligible candidates on this connection."
    return "No further reason was recorded for this step."


def monitor_graph(reference, parent, graph, execution, linked=()):
    """Send only short labels, progress and topology to the read-only canvas."""
    steps = project_steps(reference, parent, graph, execution, linked)["steps"]
    states = execution.get("nodes") or {}
    ids = {step["id"] for step in steps}
    edges = [dict(source=e["source"], target=e["target"], loop_back=bool(e.get("loop_back")))
             for e in graph.get("edges") or [] if e.get("source") in ids and e.get("target") in ids]
    cards = []
    for step in steps:
        key = step["id"]
        state = states.get(key) or {}
        status = step["status"]
        tone = ("issue" if status in ISSUES or any(s in ISSUES and n for s, n in step["worker_batch_statuses"].items())
                else "done" if status in DONE else "active" if status in ACTIVE else "quiet")
        sources = [(states.get(e["source"]) or {}).get("output") or {}
                   for e in edges if e["target"] == key and not e["loop_back"]]
        text, fraction = _work(state, step, sources)
        cards.append(dict(id=key, label=step["label"], status=status_label(status), tone=tone,
                          detail=str(text)[:130], fraction=fraction))
    counts = Counter(card["status"] for card in cards)
    return {"cards": cards, "edges": edges, "summary": " · ".join(
        f"{count:,} {status.lower()}" for status, count in counts.items())}
