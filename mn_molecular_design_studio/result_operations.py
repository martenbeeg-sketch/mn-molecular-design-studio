"""Result presentation for saved pipeline steps, without opening their artifacts."""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from .result_profiles import WORKFLOW_PROFILES
from .result_summary import summarize


@dataclass(frozen=True)
class Operation:
    label: str
    outputs: tuple[str, ...]
    workflow: str = ""


def _inline(label, outputs):
    return Operation(label, tuple(outputs.split()))


# Steps that run inside the controller have no independent workflow ID.
# Keep these explicit so additions to the canvas cannot silently lose coverage.
INLINE = {
    "cofold_input": _inline("Molecular inputs", "sequences structures compounds"),
    "target": _inline("Target structure", "structures"),
    "binder_context": _inline("Interface constraints", "structures report"),
    "molecule_source": _inline("Database selection", "candidates structures sequences compounds"),
    "run_source": _inline("Run inputs", "candidates"),
    "design_source": _inline("Successful designs", "candidates structures sequences"),
    "generation_source": _inline("Generated designs", "candidates structures sequences"),
    "project_design_source": _inline("Project designs", "candidates structures sequences"),
    "backbone_source": _inline("Project backbones", "candidates structures"),
    "md_source": _inline("MD inputs", "study trajectories"),
    "compound_set_input": _inline("Compound set", "compounds"),
    "sequence_set_input": _inline("Sequence set", "sequences"),
    "structure_set_input": _inline("Structure set", "structures"),
    "ligand_sdf_input": _inline("Ligand input", "compounds structures"),
    "filter": _inline("Filter decisions", "candidates report"),
    "shared_filter": _inline("Shared filter decisions", "candidates report"),
    "results": _inline("Collected results", "candidates report trajectories scores"),
    "refold_select": _inline("Model selection", "candidates structures scores"),
    "complex_analysis": _inline("Complex analysis", "candidates structures scores report"),
    "docked_pose_source": _inline("Docking inputs", "candidates poses scores"),
    "docked_pose_rank": _inline("Ranked poses", "candidates poses scores"),
    "candidate_merge": _inline("Merged candidates", "candidates"),
    "candidate_analyzer": _inline("Candidate measurements", "candidates scores report"),
    "candidate_rank": _inline("Ranked candidates", "candidates scores"),
    "campaign_stop": _inline("Stopping decision", "report"),
    "tanimoto_diversity": _inline("Diverse compounds", "candidates poses scores"),
    "interaction_reference": _inline("Reference interaction profile", "report"),
    "interaction_similarity": _inline("Reference interaction comparison", "candidates poses scores"),
    "compound_set_export": _inline("Selected compounds", "compounds"),
    "ligand_pose_collection": _inline("Pose evidence", "candidates poses scores report"),
    "ligand_pose_consensus": _inline("Pose comparison", "candidates poses scores report"),
    "active_library": _inline("Screening library", "compounds manifest"),
    "active_target": _inline("Screening receptor", "structures"),
    "active_seed": _inline("Initial selection", "compounds"),
    "active_docking": _inline("Screening scores", "compounds scores poses"),
    "active_accumulate": _inline("Cumulative scores", "compounds scores"),
    "active_binder_rule": _inline("Compound labels", "compounds report"),
    "active_train": _inline("Training round", "report"),
    "active_predict": _inline("Library predictions", "scores"),
    "active_select": _inline("Next selection", "compounds"),
    "active_decision": _inline("Round decision", "report"),
    "active_results": _inline("Screening results", "compounds scores poses report"),
}


@lru_cache(maxsize=256)
def for_operation(kind: str) -> Operation | None:
    if not kind:
        return None
    if kind in INLINE:
        return INLINE[kind]
    from .pipeline_graph import NODE_CATALOG

    spec = NODE_CATALOG.get(kind, {})
    # SAbR is an inline implementation of the corresponding tool.
    workflow = spec.get("workflow")
    if not workflow and len(spec.get("workflow_aliases", ())) == 1:
        workflow = spec["workflow_aliases"][0]
    profile = WORKFLOW_PROFILES.get(workflow)
    if profile:
        return Operation(profile.label, profile.outputs, workflow)
    return None


def _mapping(value):
    return value if isinstance(value, dict) else {}


def _total(count, noun, plural=None):
    if type(count) is int and count >= 0:
        return f"{count:,} {noun if count == 1 else plural or noun + 's'}"
    return ""


_SCREEN_COUNTS = {
    "active_seed": (("selection_count", "selection"),),
    "active_docking": (("scored_count", "scored"), ("failed_count", "failed")),
    "active_accumulate": (("unique_compound_count", "unique compound"),),
    "active_predict": (("prediction_count", "prediction"),),
    "active_select": (("predicted_count", "predicted"), ("random_count", "random")),
    "active_results": (("unique_compound_count", "compound"), ("round_count", "round")),
}


def output_summary(kind, state, candidate_count, trajectory_count):
    """Describe only recorded step evidence. A controller zero can be a placeholder."""
    output = _mapping(state.get("output"))
    if trajectory_count:
        return _total(trajectory_count, "trajectory", "trajectories")
    if kind in _SCREEN_COUNTS:
        parts = [_total(state.get(field), noun, noun if noun in {"scored", "failed", "random", "predicted"} else None)
                 for field, noun in _SCREEN_COUNTS[kind]]
        if any(parts):
            return " · ".join(filter(None, parts))
    if kind.startswith("active_") and type(state.get("round_number")) is int:
        return f"Round {state['round_number']:,}"
    selection = _mapping(output.get("refold_selection"))
    if selection:
        selected = _total(selection.get("selected_models"), "selected model")
        if selected:
            return selected
    if kind in {"filter", "shared_filter"} and output.get("port_outputs"):
        parts = [_total(output.get("candidate_count", candidate_count), "passed", "passed")]
        for port, label in (("fail", "failed"), ("unresolved", "unresolved")):
            branch = _mapping(_mapping(output["port_outputs"]).get(port))
            parts.append(_total(branch.get("candidate_count"), label, label))
        if any(parts):
            return " · ".join(filter(None, parts))
    for field, noun in (("structure_paths", "structure"), ("sequence_set", "sequence"),
                        ("md_sources", "MD run"), ("run_sources", "source run")):
        if isinstance(output.get(field), list):
            return _total(len(output[field]), noun)
    operation = for_operation(kind)
    metrics = _mapping(_mapping(output.get("tile_run")).get("metrics"))
    if metrics and operation and operation.workflow:
        facts = summarize({"workflow": operation.workflow, "metrics": metrics}).measurements
        if facts:
            return " · ".join(f"{fact.label} {fact.display}" for fact in facts[:2])
    parts = []
    count = output.get("candidate_count", candidate_count)
    analyses = output.get("analysis_runs")
    if isinstance(analyses, list) and analyses and (not count or kind == "results"):
        parts.append(_total(len(analyses), "analysis", "analyses"))
    if count or (not parts and (output.get("candidates_jsonl") or output.get("candidate_set_manifest"))):
        parts.append(_total(count, "candidate"))
    if any(parts):
        return " · ".join(filter(None, parts))
    if output.get("tile_artifact") or output.get("molecule_task") or output.get("md_source"):
        return operation.label if operation else "Saved output"
    if kind in {"target", "binder_context", "active_target"} and output.get("target"):
        return operation.label
    return ""
