"""Compact, read-only views over the submitted graph and recorded job receipts."""
from collections import Counter
import math

from mn_molecular_design_studio.logical_runs import TERMINAL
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


_CAMPAIGN_OUTCOMES = {
    "target_reached": ("Goal reached", "green"),
    "shared_target_reached": ("Shared goal reached", "green"),
    "runtime_exhausted": ("Time limit reached", "orange"),
    "budget_exhausted": ("Attempt limit reached", "orange"),
    "compute_exhausted": ("Compute limit reached", "orange"),
    "cancelled": ("Cancelled", "gray"),
    "canceled": ("Cancelled", "gray"),
    "interrupted": ("Interrupted", "orange"),
    "failed": ("Failed", "red"),
}


def _count(*values):
    return next((v for v in values if type(v) is int and v >= 0), None)


def _valid_seconds(value):
    return type(value) in (int, float) and 0 <= value < math.inf


def _duration(value):
    if not _valid_seconds(value):
        return None
    hours, seconds = divmod(int(value), 3600)
    minutes, seconds = divmod(seconds, 60)
    if hours:
        return f"{hours}h {minutes:02}m"
    return f"{minutes}m {seconds:02}s" if minutes else f"{seconds}s"


def campaign_diagnostics(report):
    """Keep the per-engine counters separate from the shared goal."""
    parts = []
    for label, key in (("Native passes", "generated_native_pass"), ("Native rejections", "generated_native_rejected"),
                       ("Unique native rejections", "native_rejected_unique"),
                       ("Native filter unavailable", "generated_native_filter_unavailable"),
                       ("Concurrent job limit", "max_concurrent_generation_jobs")):
        value = _count(report.get(key))
        if value is not None:
            parts.append(f"{label} {value:,}")
    seconds = report.get("compute_seconds")
    parts.append(f"GPU compute {seconds:,.1f}s" if _valid_seconds(seconds) else "GPU compute unavailable")
    return " · ".join(parts)


def _campaign_goal(report, stop, validated_count):
    if report.get("objective_type") == "time":
        return "Timed campaign", None
    generated = report.get("objective_type") == "generated"
    heading = "Generated" if generated else ("Passing results" if stop else "Unique passes")
    count = _count(report.get("objective_count"),
                   report.get("generated_designs" if generated else "unique_accepted"))
    if validated_count is not None:
        count = validated_count
        heading = "Passed validation"
    target = _count(report.get("objective_target"), report.get("generated_target" if generated else "accepted_target"),
                    stop.get("passing_design_target"))
    if count is not None and target:
        return f"{heading} {count:,} / {target:,}", min(count, target) / target
    if count is not None:
        return f"{heading} {count:,} · Goal not recorded", None
    if target:
        return f"{heading} · Goal {target:,} · Count not recorded", None
    return "Campaign totals unavailable", None


def _campaign_limits(report, counters, stop, final):
    from mn_molecular_design_studio.campaign_objectives import timestamp

    limits = []
    used = _count(report.get("attempts_authorized"), report.get("designs_authorized"), counters.get("designs_authorized"))
    maximum = _count(report.get("max_attempts"), stop.get("max_design_attempts"))
    if used is not None:
        limits.append(f"Attempts authorized {used:,}" + (f" / {maximum:,}" if maximum else ""))
    elif maximum:
        limits.append(f"Attempt limit {maximum:,}")
    if elapsed := _duration(report.get("elapsed_seconds")):
        limits.append(f"Elapsed {elapsed}")
    if duration := _duration(report.get("max_runtime_seconds")):
        limits.append(f"Time limit {duration}")
    elif hours := stop.get("max_runtime_hours"):
        if type(hours) in (int, float) and 0 < hours < math.inf:
            limits.append(f"Time limit {hours:g}h")
    deadline = report.get("deadline_at") or stop.get("deadline_at")
    if isinstance(deadline, str):
        try:
            limits.append(f"Deadline {timestamp(deadline):%d %b %Y, %H:%M UTC}")
        except (ValueError, OverflowError):
            pass
    if not final and (remaining := _duration(report.get("remaining_seconds"))):
        limits.append(f"{remaining} remaining")
    return limits


def campaign_progress(execution, run_status):
    """Project only recorded totals. A run can finish without meeting its campaign goal."""
    report = execution.get("shared_campaign")
    stop = {}
    if not isinstance(report, dict) or not report:
        # Older runs store their final report on the stop step. Ignore copies
        # passed through downstream outputs, which would count it more than once.
        stop = next((state["campaign_stop"] for state in (execution.get("nodes") or {}).values()
                     if isinstance(state, dict) and isinstance(state.get("campaign_stop"), dict)
                     and state["campaign_stop"].get("campaign_summary")), {})
        report = stop.get("campaign_summary")
        if not isinstance(report, dict) or not report:
            return None

    counters = report.get("counters")
    counters = counters if isinstance(counters, dict) else {}
    clock = report.get("objective_type") == "time"
    generated = report.get("objective_type") == "generated"
    reason = report.get("termination_reason") or report.get("status")
    outcome = _CAMPAIGN_OUTCOMES.get(reason) if isinstance(reason, str) else None
    final = run_status in TERMINAL or bool(outcome) or str(report.get("status")) in TERMINAL
    if outcome:
        badge, color = outcome
    elif final:
        badge, color = "Last report", "gray"
    else:
        badge, color = ("Paused", "gray") if run_status == "paused" else ("In progress", "blue")

    # Evaluation decisions, distinct results and active jobs have different
    # denominators. Never infer pending or rejected counts by subtraction.
    validated_count = None
    if stop:
        if (not generated and not clock and stop.get("unique_accepted") is False
                and report.get("acceptance_level") == "validated"
                and _count(report.get("objective_count"), report.get("unique_accepted")) is None):
            validated_count = _count(report.get("validated_accepted_candidates"), counters.get("validated_accepted_candidates"))
        fields = [("Generated", "generated_candidates"), ("Passed validation", "validated_accepted_candidates"),
                  ("Rejected", "rejected_candidates"), ("Awaiting validation", "pending_validation_candidates")]
    elif generated:
        fields = [("Evaluated", "scientifically_evaluated_designs"), ("Passed", "scientifically_passing_designs"),
                  ("Rejected", "scientifically_rejected_designs"), ("Unresolved", "scientifically_unresolved_designs")]
    else:
        fields = [("Generated", "generated_designs")] if clock else []
        fields += [("Unique rejected", "unique_rejected"), ("Validation failed", "unique_validation_failed"),
                   ("Duplicates", "duplicate_candidates")]
    if not final:
        fields.append(("Active jobs", "scheduler_jobs_active") if generated else ("Active attempts", "attempts_active"))
        fields.append(("Active validations", "validations_active"))
    details = []
    for label, key in fields:
        if key == "validated_accepted_candidates" and validated_count is not None:
            continue
        value = _count(report.get(key), counters.get(key))
        if value is not None:
            details.append(f"{label} {value:,}")

    heading, fraction = _campaign_goal(report, stop, validated_count)
    limits = _campaign_limits(report, counters, stop, final)
    return dict(heading=heading, fraction=fraction, badge=badge, color=color, details=details, limits=limits,
                linked=bool(stop.get("from_linked_job")))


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
