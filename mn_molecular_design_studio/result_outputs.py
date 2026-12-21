"""Shared vocabulary for My Results readers and the workflow inventory.

Formats and actions describe supported presentations. They do not prove that
an artifact exists or authorize access, collection, or a follow-up job.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class OutputKind:
    formats: tuple[str, ...]
    actions: tuple[str, ...]
    # Producer keys in result.outputs. A path is never used to infer its kind.
    fields: tuple[str, ...]


def _kind(formats, actions, fields=""):
    return OutputKind(tuple(formats.split()), tuple(actions.split()), tuple(fields.split()))


KINDS = {
    "candidates": _kind("JSONL JSON", "page filter compare collect", "candidates"),
    "compounds": _kind("JSON CSV SDF Parquet", "inspect filter collect",
                       "generated_compound_set generated_compounds selected_compounds failed_compounds failed_compounds.parquet"),
    "sequences": _kind("FASTA CSV JSONL", "inspect compare export", "sequences_csv sequences_fasta"),
    "structures": _kind("PDB mmCIF SDF", "view_3d compare export",
                        "structures structure_output generated_coordinates representative_frame selected_ligand"),
    "poses": _kind("PDB PDBQT mmCIF", "view_3d inspect_contacts analyze_pose", "pose_directory retained_poses"),
    "scores": _kind("CSV TSV Parquet JSONL", "inspect filter compare export",
                    "scores docking_scores docking_scores.parquet design_table designs_table measurements "
                    "acceptance_measurements affinity_metrics harmonized_candidates_csv"),
    "confidence": _kind("JSON NPZ", "plot inspect", "pae confidence"),
    "clusters": _kind("CSV TSV JSON", "inspect filter", "clusters"),
    "study": _kind("JSON ZIP", "inspect", "prepared_amber_system prepared_system"),
    "trajectories": _kind("XTC DCD", "inspect analyze_trajectory", "trajectory_set ensemble_root"),
    "series": _kind("CSV", "plot export", "timeseries rmsf"),
    "contacts": _kind("CSV JSON", "plot inspect_contacts", "ligand_interactions residue_contacts ligand_atom_pairs"),
    "report": _kind("JSON CSV", "inspect export",
                    "run_summary analysis_summary summary assessment acceptance_report validation_report "
                    "md_analyses surface_analyses generation_report native_run_summary trajectory_analysis workflow_summary "
                    "pyrosetta_backfill_sources design_campaign_collection_sources"),
    "manifest": _kind("JSON", "inspect", "feature_manifest centroid_manifest batch_manifest centroid_seed_selection target"),
    "steps": _kind("JSON", "inspect open_step", "pipeline_nodes pipeline child_runs completed_jobs"),
    "files": _kind("native", "inspect export", "artifacts"),
}


def recorded_kinds(outputs):
    """Check a bounded set of keys without reading any files, rows or structures."""
    return {name for name, kind in KINDS.items() if any(outputs.get(field) for field in kind.fields)}
