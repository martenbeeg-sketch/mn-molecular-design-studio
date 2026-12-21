"""One projection of already authorized local or remote My Results evidence.

No discovery I/O, network operations or changes to collection policy. The job
catalog is enough for a partial summary. An explicit inspection supplies the
same documents locally and through the peer's nested results envelope.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite

from .result_outputs import KINDS, recorded_kinds
from .result_profiles import Profile, for_job


# Each entry has one meaning. Never substitute a file count for a molecule,
# a model count for a task, or a successful score for an acceptance decision.
METRICS = {
    "compound_count": ("Compounds", ""), "input_rows": ("Input rows", ""),
    "scored_count": ("Scored", ""), "failed_count": ("Failed", ""),
    "assessed_count": ("Assessed", ""), "completed_analysis_count": ("Analyses completed", ""),
    "best_score_kcal_mol": ("Best score", "kcal/mol"),
    "scored_pose_count": ("Scored poses", ""), "best_estimated_dg_reu": ("Best estimated ΔG", "REU"),
    "minimized_count": ("Minimized", ""), "unminimized_count": ("Unminimized", ""),
    "generated_count": ("Generated", ""), "production_ns": ("Production", "ns"),
    "timestep_fs": ("Time step", "fs"), "selected_frame_count": ("Selected frames", ""),
    "trajectory_atom_count": ("Atoms", ""), "systems": ("Systems", ""),
    "total_sampled_structures": ("Sampled structures", ""), "samples_per_system": ("Samples per system", ""),
    "successful_tools": ("Methods completed", ""), "tool_count": ("Methods", ""),
    "artifact_count": ("Output files", ""), "requested_designs": ("Requested designs", ""),
    "input_design_count": ("Input designs", ""), "completed_task_count": ("Tasks completed", ""),
    "task_count": ("Tasks", ""), "failed_task_count": ("Failed tasks", ""),
    "sample_count": ("Samples", ""), "missing_count": ("Missing", ""),
    "error_count": ("Errors", ""), "cluster_count": ("Clusters", ""),
    "accepted_count": ("Accepted", ""), "rejected_count": ("Rejected", ""),
    "node_count": ("Steps", ""), "failed_steps": ("Failed steps", ""),
    "md_analysis_count": ("MD analyses", ""), "surface_analysis_count": ("Surface analyses", ""),
    "unique_docked_compounds": ("Docked compounds", ""), "round_count": ("Rounds", ""),
    "requested_compound_count": ("Requested compounds", ""), "generated_compound_count": ("Generated compounds", ""),
    "centroid_count": ("Centroids", ""), "input_compound_count": ("Input compounds", ""),
    "sequence_count": ("Sequences", ""), "molecule_count": ("Molecules", ""),
    "invalid_count": ("Invalid", ""), "native_pass_count": ("Native passes", ""),
    "completed_count": ("Completed", ""), "unresolved_count": ("Unresolved", ""),
    "not_evaluated_count": ("Not evaluated", ""), "round_number": ("Round", ""),
    "training_compounds": ("Training compounds", ""), "requested_compounds": ("Requested compounds", ""),
    "verified_new_scores_and_poses": ("New scores and poses verified", ""), "failed_compounds": ("Failed compounds", ""),
    "accepted_candidate_count": ("Accepted designs imported", ""),
    "residue_count": ("Residues", ""), "source_fragment_count": ("Source fragments", ""),
    "split_chain_count": ("Resulting chains", ""), "source_break_count": ("Chain breaks", ""),
    "source_run_count": ("Source runs", ""), "rows_scored": ("Rows scored", ""),
    "completed_engine_count": ("Engines completed", ""), "failed_engine_count": ("Engines failed", ""),
    "refined_candidate_count": ("Refined candidates", ""), "engine_count": ("Engines", ""),
    "step_count": ("Steps", ""), "completed_steps": ("Completed steps", ""),
}


def _mapping(value):
    return value if isinstance(value, dict) else {}


def _count(value):
    if type(value) is int and value >= 0:
        return value
    if isinstance(value, float) and value.is_integer() and value >= 0:
        return int(value)
    return None


@dataclass(frozen=True)
class Measurement:
    field: str
    label: str
    value: int | float
    unit: str = ""

    @property
    def display(self):
        number = f"{self.value:,}" if isinstance(self.value, int) else f"{self.value:,.6g}"
        return f"{number} {self.unit}".rstrip()


@dataclass(frozen=True)
class Summary:
    profile: Profile
    measurements: tuple[Measurement, ...]
    outputs: frozenset[str]
    candidate_count: int | None
    availability: str
    deferred: bool
    trajectory_count: int

    def supports(self, kind: str, action: str) -> bool:
        """Check evidence and availability. The action's own reader still verifies access."""
        if self.availability not in {"online", "local"} or kind not in self.outputs or kind not in KINDS:
            return False
        if kind == "candidates" and not self.candidate_count:
            return False
        return action in KINDS[kind].actions

    @property
    def can_page(self):
        return self.supports("candidates", "page")


def _facts(profile, metrics, count, foldseek, trajectories):
    if foldseek:
        clustered = sum(isinstance(r, dict) and r.get("cluster") is not None for r in foldseek["rows"])
        yield Measurement("clustered", "Designs clustered", clustered)
    elif count is not None and (count or profile.key != "pipeline"):
        yield Measurement("candidate_count", "Result records" if profile.key == "pipeline" else "Candidates", count)
    if trajectories:
        yield Measurement("trajectory_count", "Trajectories", trajectories)
    for field in profile.measurements:
        label, unit = METRICS[field]
        value = metrics.get(field)
        if unit:
            if type(value) not in (int, float) or (isinstance(value, float) and not isfinite(value)):
                continue
            if value < 0 and unit in {"ns", "fs"}:
                continue
        else:
            value = _count(value)
            if value is None:
                continue
        yield Measurement(field, label, value, unit)


def summarize(job, details=None):
    """Read the same scientific facts from a catalog row or an inspection.

    Supplied details must be from the requested job. Legacy peers may only
    return a subset of identity fields. Authorization stays with the reader.
    """
    inspected = details is not None
    details = _mapping(details)
    saved = _mapping(details.get("results"))
    source = _mapping(details.get("job")) or _mapping(saved.get("job"))
    for origin in (source, _mapping(saved.get("job"))):
        for key in ("run_id", "task_group", "node_id", "owner_id", "project_id"):
            if job.get(key) and origin.get(key) and job[key] != origin[key]:
                raise ValueError("The inspected result belongs to a different job. Refresh My Results.")
    result = _mapping(details.get("result")) or _mapping(saved.get("result"))
    metadata = _mapping(details.get("metadata"))
    metrics = _mapping(result.get("metrics")) or _mapping(job.get("metrics"))
    outputs = _mapping(result.get("outputs"))
    profile = for_job({**source, **job, "metrics": metrics}, metadata)
    if profile.key == "generic":
        profile = for_job(job, _mapping(details.get("input")))
    recorded = recorded_kinds(outputs)
    if profile.key == "validation":
        # A saved decision report is authoritative only for its own validation job.
        decisions = _mapping(metrics.get("validation_acceptance"))
        if decisions:
            recorded.add("report")
            totals = {key + "_count": decisions.get(key)
                      for key in ("accepted", "rejected", "unresolved", "not_evaluated")}
            metrics = {**totals, "candidate_count": decisions.get("candidate_count"), **metrics}
    if profile.key == "preparation" and isinstance(outputs.get("artifacts"), list):
        metrics = {"artifact_count": len(outputs["artifacts"]), **metrics}
    if job.get("has_docking_results") or saved.get("screening_results"):
        recorded.add("scores")
    tiles = outputs.get("tile_runs")
    trajectories = sum(len(t["trajectory_paths"]) for t in tiles if isinstance(t, dict)
                       and isinstance(t.get("trajectory_paths"), list)) if isinstance(tiles, list) else 0
    if trajectories:
        recorded.add("trajectories")

    # inspect_resolved_job supplies 0 even for runs without a candidate file.
    # An explicitly empty candidate collection is different from no collection.
    compact = _mapping(job.get("candidate_summary"))
    count = _count(details.get("candidate_count", saved.get("candidate_count"))) if inspected else None
    if count is None:
        candidates = details.get("candidates", saved.get("candidates"))
        count = len(candidates) if isinstance(candidates, list) else _count(compact.get("candidate_count"))
    missing = job.get("has_candidate_collection") is False or source.get("has_candidate_collection") is False
    declared = not missing and (job.get("has_candidate_collection") or "candidates" in recorded)
    if count == 0 and not declared and (missing or _count(metrics.get("candidate_count"))):
        # A summary can survive the original collection. Retain the reported
        # number without enabling remote paging for an absent file.
        count = None
    elif count == 0 and not (declared or "candidate_count" in metrics or "candidates" in profile.outputs):
        count = None
    if missing:
        recorded.discard("candidates")
    elif declared or count:
        recorded.add("candidates")
    # A reported count alone cannot open a missing or restricted collection.
    if count is None and (declared or "candidates" in profile.outputs):
        count = _count(metrics.get("candidate_count"))
    foldseek = _mapping(details.get("foldseek_summary"))
    if not isinstance(foldseek.get("rows"), list):
        foldseek = {}
    if foldseek:
        recorded.add("clusters")
    facts = tuple(_facts(profile, metrics, count, foldseek, trajectories))
    return Summary(profile, facts, frozenset(recorded), count, str(job.get("availability") or "local"),
                   bool(details.get("candidate_details_deferred")), trajectories)
