"""Presentation contracts for My Results. A profile describes possibilities, never grants access.

The registry is deliberately explicit. Adding a workflow requires choosing its
result contract, even when a sibling workflow already has one.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from functools import lru_cache

from .result_outputs import KINDS


@dataclass(frozen=True)
class Profile:
    key: str
    label: str
    outputs: tuple[str, ...]
    measurements: tuple[str, ...]
    viewers: tuple[str, ...]


def _profile(key, label, outputs, measurements="", viewers=""):
    return Profile(key, label, tuple(outputs.split()), tuple(measurements.split()),
                   tuple(viewers.split()))


# Output kinds refer to scientific objects. A single job can produce several.
# Viewer names point at reusable components, some of which need local artifacts.
PROFILES = {p.key: p for p in (
    _profile("library", "Compound library", "compounds manifest",
             "compound_count input_compound_count centroid_count input_rows rejected_count"),
    _profile("preparation", "Structure preparation", "structures study report", "artifact_count",
             "dataset_preparation_ui.render_prepared_outputs"),
    _profile("target", "Target preparation", "structures sequences report", "artifact_count"),
    _profile("docking", "Docking", "compounds poses scores manifest report",
             "compound_count scored_count scored_pose_count failed_count best_score_kcal_mol best_estimated_dg_reu",
             "run_app._render_docking_pose_preview cluster.ui._render_remote_docking_preview "
             "selected_pose_interactions_ui.render_docking_interactions"),
    _profile("redocking", "Pose assessment", "compounds poses candidates scores contacts report",
             "assessed_count completed_analysis_count minimized_count unminimized_count",
             "quality_ui.render_ligand_pose_results"),
    _profile("affinity", "Affinity prediction", "compounds structures scores report", "compound_count scored_count failed_count"),
    _profile("generation", "Molecule generation", "compounds structures scores report",
             "requested_compound_count generated_compound_count compound_count generated_count"),
    _profile("md", "Molecular dynamics", "study trajectories structures report", "production_ns timestep_fs",
             "md_results_ui.render_md_results md_remote_ui.render_remote_md_results"),
    _profile("md_analysis", "Trajectory analysis", "report series structures contacts", "selected_frame_count trajectory_atom_count",
             "md_results_ui.render_md_results md_remote_ui.render_remote_md_results md_results_ui.render_classified_interactions"),
    _profile("energy", "Energy analysis", "report series scores", "selected_frame_count",
             "md_results_ui.render_md_results md_remote_ui.render_remote_md_results"),
    _profile("ensemble", "Conformational ensemble", "trajectories structures report", "systems total_sampled_structures samples_per_system"),
    _profile("surface", "Surface analysis", "structures scores report", "successful_tools tool_count artifact_count",
             "surface_ui.render_results surface_ui.render_surface_analysis_results"),
    _profile("design", "Protein design", "candidates structures sequences scores", "requested_designs input_design_count",
             "binder_results_ui.render_binder_outcomes"),
    _profile("sequence", "Sequence design", "candidates sequences scores", "sequence_count artifact_count"),
    _profile("prediction", "Structure prediction", "candidates structures scores confidence manifest report",
             "completed_task_count task_count failed_task_count sample_count",
             "cofolding_results_ui.render_confidence_plots run_app._render_cofolding_prediction_results "
             "cluster.ui._render_remote_prediction_results selected_pose_interactions_ui.render_cofolding_interactions"),
    _profile("assessment", "Design assessment", "candidates scores report",
             "scored_count completed_count failed_count missing_count error_count",
             "binder_results_ui.render_binder_outcomes"),
    _profile("sequence_qc", "Sequence analysis", "sequences candidates scores report", "scored_count invalid_count error_count"),
    _profile("interface", "Interface analysis", "candidates scores contacts report", "scored_count missing_count error_count",
             "quality_ui.render_contact_maps"),
    _profile("clusters", "Clustering", "clusters candidates report", "cluster_count scored_count invalid_count error_count"),
    _profile("contacts", "Pose interactions", "poses contacts candidates scores report", "scored_count failed_count",
             "quality_ui.render_ligand_pose_results"),
    _profile("pose_qc", "Pose quality", "poses candidates scores report", "scored_count failed_count",
             "quality_ui.render_ligand_pose_results"),
    _profile("import", "Imported results", "candidates compounds scores structures sequences", "molecule_count"),
    _profile("accepted_import", "Accepted design import", "candidates structures sequences scores",
             "accepted_candidate_count"),
    _profile("fragments", "Target fragments", "structures manifest files",
             "residue_count source_fragment_count split_chain_count source_break_count"),
    _profile("backfill", "Benchmark scoring", "scores report", "source_run_count rows_scored"),
    _profile("design_campaign", "Design campaign", "steps candidates structures sequences scores report",
             "completed_engine_count failed_engine_count refined_candidate_count"),
    _profile("design_collection", "Design campaign collection", "candidates structures sequences scores report",
             "source_run_count engine_count"),
    _profile("campaign", "Campaign", "steps report", "step_count completed_steps"),
    _profile("benchmark", "Benchmark", "scores report", "task_count failed_task_count"),
    _profile("validation", "Validation", "candidates scores report",
             "accepted_count rejected_count unresolved_count not_evaluated_count native_pass_count"),
    _profile("pipeline", "Pipeline", "steps candidates report trajectories", "node_count failed_steps md_analysis_count surface_analysis_count",
             "pipeline_run_results_ui.render_pipeline_steps"),
    _profile("screen", "Screening", "steps compounds scores poses report",
             "unique_docked_compounds round_count round_number training_compounds requested_compounds "
             "verified_new_scores_and_poses failed_compounds",
             "screening_results_ui.render_summary"),
    _profile("generic", "Saved output", "files"),
)}


# These IDs are independent of current tile visibility and engine availability.
_MEMBERS = {
    "library": "library.prepare library.centroids",
    "preparation": "ligand.complex.prepare ligand.md.prepare_amber",
    "target": "target.prepare target.crop target.mask target.refolding_candidates",
    "docking": (
        "library.seed_dock ligand.docking.vina ligand.docking.autodock_gpu ligand.docking.gnina "
        "ligand.docking.unidock_pro ligand.docking.rosetta_ligand"
    ),
    "redocking": "ligand.docking.unidock_pro_assessment ligand.docking.redock_assess analysis.docked_pose_assess",
    "affinity": "ligand.affinity.nesso",
    "generation": (
        "ligand.generation.lddm ligand.generation.pocketxmol ligand.generation.omtra ligand.generation.flowr_root "
        "ligand.generation.conditar ligand.generation.paopt ligand.generation.drugrpg ligand.generation.pfm "
        "ligand.generation.pocketflow ligand.generation.pgmg"
    ),
    "md": "ligand.md.gromacs ligand.md.openmm ligand.md.openmm_omm_cuda",
    "md_analysis": "ligand.md.analysis",
    "energy": "ligand.md.opengbsa",
    "ensemble": "simulation.bioemu2 simulation.bioemu2_cuda",
    "surface": "detection.scannet detection.pesto detection.surf2spot detection.masif_seed detection.surface_analysis",
    "design": (
        "design.rfdiffusion_classic design.rfdiffusion_beta_pairing design.kejia_idr design.peptide_trap "
        "design.bindcraft design.freebindcraft design.bindcraft2 design.bindcraft2_generator design.turbocraft2 "
        "design.rfdiffusion3 design.rfd4_proteina design.rfd4_proteina_cuda design.rfd4_proteina_engine_cuda "
        "design.rfantibody design.rfantibody_mimosa design.rfpeptides design.rfdiffusion3_foundry design.boltzgen "
        "design.boltzgen_mimosa design.boltzgen_generator design.pxdesign design.genie3 design.esmfold2_binder "
        "design.esmfold2_screening design.protpardelle_1c design.proteina_complexa design.proteina_complexa_generate "
        "design.pxdesign_generate design.rfdiffusion_generate design.genie3_generate design.protpardelle_generate"
    ),
    "sequence": (
        "sequence.mpnn sequence.abmpnn sequence.esm_if1 sequence.caliby sequence.boltzgen_inverse "
        "sequence.ligandmpnn sequence.foundry_mpnn sequence.pipeline"
    ),
    "prediction": (
        "refolding.rfd4_proteina refolding.rfd4_proteina_cuda refolding.monomer refolding.esmfold2_monomer "
        "refolding.esmfold2_cofolding refolding.af3_jax_cofolding refolding.optimized_prediction "
        "refolding.esmfold_monomer refolding.boltz2_monomer refolding.complex refolding.esmfold2_complex "
        "refolding.af2_initial_guess refolding.af2_initial_guess_input refolding.af2_design_validation "
        "refolding.boltz2_complex refolding.openfold3 refolding.rf3 refolding.protenix refolding.protenix_cli "
        "refolding.boltzgen_fold"
    ),
    "assessment": (
        "analysis.sabr analysis.rosetta analysis.reference_placement analysis.reference_environment "
        "analysis.tag_fusion_suitability analysis.tag_fusion_context structure.tmol"
    ),
    "sequence_qc": (
        "analysis.sequence_liability analysis.sequence_qc analysis.proteinsol analysis.pep_patch "
        "analysis.esm1v_score analysis.esmif_score"
    ),
    "interface": "analysis.ipsae analysis.binder_interface_chemistry analysis.binderscope analysis.biotite_interface",
    "clusters": "analysis.sequence_clustering analysis.interface_clustering analysis.foldseek",
    "contacts": "analysis.native_ligand_interactions analysis.plip analysis.pandamap",
    "pose_qc": "analysis.rosetta_fastrelax analysis.posebusters analysis.pharmit_pose_match analysis.ligand_pose_assessment",
    "import": "import.bindcraft import.table",
    "benchmark": (
        "benchmark.dataset benchmark.refold_candidates benchmark.precomputed_metrics benchmark.esmfold2 "
        "benchmark.refolding_capacity benchmark.design_capacity benchmark.practical_capacity "
        "benchmark.collection benchmark.matrix_workspace"
    ),
    "validation": "analysis.validation_acceptance campaign.validation_sequence target.refolding_evaluation",
}


def _register():
    registered = {}
    for family, members in _MEMBERS.items():
        for workflow in members.split():
            if workflow in registered:
                raise ValueError(f"Duplicate result profile for {workflow}")
            registered[workflow] = PROFILES[family]
    return registered


WORKFLOW_PROFILES = _register()


def _specialists():
    viewers = {}
    for module, workflows in (
        ("rfd4_proteina_ui", "design.rfd4_proteina design.rfd4_proteina_cuda design.rfd4_proteina_engine_cuda "
         "refolding.rfd4_proteina refolding.rfd4_proteina_cuda"),
        ("rfantibody_ui", "design.rfantibody design.rfantibody_mimosa"),
        ("rfpeptides_ui", "design.rfpeptides"),
        ("rfdiffusion3_ui", "design.rfdiffusion3 design.rfdiffusion3_foundry"),
        ("peptide_trap_ui", "design.peptide_trap"),
        ("kejia_idr_ui", "design.kejia_idr"),
        ("rfdiffusion_beta_pairing_ui", "design.rfdiffusion_beta_pairing"),
        ("complexa_ui", "design.proteina_complexa design.proteina_complexa_generate"),
        ("generator_ui", "design.pxdesign_generate design.rfdiffusion_generate design.genie3_generate design.protpardelle_generate"),
        ("tmol_ui", "structure.tmol"),
    ):
        for workflow in workflows.split():
            viewers[workflow] = module + ".render_results"
    return {**viewers, "analysis.binderscope": "binderscope_ui.render_job_result",
            "analysis.validation_acceptance": "result_details_ui.render_acceptance",
            "simulation.bioemu2": "bioemu2_results.trajectory_preview_artifacts",
            "simulation.bioemu2_cuda": "bioemu2_results.trajectory_preview_artifacts",
            "analysis.foldseek": "foldseek_results_ui.render_clustering_results"}


SPECIALISTS = _specialists()


@lru_cache(maxsize=1)
def _by_tool():
    from .engine.workflow_engine.services.workflow_automation import WORKFLOWS
    index = {}
    for key, spec in WORKFLOWS.items():
        # A tool may serve several workflows. Only infer a family if unambiguous.
        for group in (spec.task_group, ""):
            index.setdefault((group, spec.tool), set()).add(WORKFLOW_PROFILES.get(key, PROFILES["generic"]))
    return {key: next(iter(values)) for key, values in index.items() if len(values) == 1}


# Jobs created by Studio outside the registered workflow launcher. These have
# their own output schemas even when they refer to registered child jobs.
DIRECT_PRODUCERS = {
    ("candidate-import", "accepted_design_import"): "accepted_import",
    ("target-prep", "target_fragment_splitter"): "fragments",
    ("benchmark", "benchmark_pyrosetta_backfill"): "backfill",
    ("design-campaign", "design_campaign"): "design_campaign",
    ("design-campaign", "design_campaign_collection_merge"): "design_collection",
    ("campaign", "campaign"): "campaign",
    ("analysis", "ranking"): "assessment",
    ("refolding-validation", "esmfold2_initial_guess_validation"): "prediction",
    ("refolding-validation", "protenix_v2"): "prediction",
    ("simulation", "bioemu2_sampling"): "ensemble",
    ("simulation", "bioemu2_cuda_sampling"): "ensemble",
    ("detection", "surf2spot"): "surface",
    ("prediction", "preview_prediction_source"): "prediction",
    ("campaign", "active_learning_model"): "screen",
    ("campaign", "unidock_pro"): "screen",
    ("design", "bindcraft2_campaign"): "design",
    ("analysis", "candidate_cohort"): "validation",
    ("ligand-preparation", "ligand_preparation_benchmark"): "benchmark",
    ("md-analysis", "legacy_md_analysis"): "md_analysis",
    ("refolding", "Nesso-1"): "affinity",
    ("refolding", "AlphaFold 3"): "prediction",
    ("refolding", "Boltz-2"): "prediction",
    ("molecule-selections", "database_selection"): "import",
}
_HISTORICAL_GROUPS = {
    "interaction-analysis": "contacts", "ligand-mmgbsa": "energy",
    "pose-validation": "pose_qc", "docking": "docking", "rescoring": "affinity",
}


def for_job(job, metadata=None):
    """Match saved IDs first, then historical producer tags. Never parse a user title."""
    metadata = metadata or {}
    for source in (metadata, job):
        workflow = source.get("workflow_id") or source.get("workflow")
        if workflow == "studio.validation_acceptance":
            workflow = "analysis.validation_acceptance"
        if isinstance(workflow, str) and workflow in WORKFLOW_PROFILES:
            return WORKFLOW_PROFILES[workflow]
    group = str(job.get("task_group") or metadata.get("task_group") or "")
    tool = str(job.get("tool") or metadata.get("tool") or "")
    if tool in WORKFLOW_PROFILES:
        return WORKFLOW_PROFILES[tool]
    if tool == "visual_pipeline":
        if metadata.get("active_learning") or "unique_docked_compounds" in (job.get("metrics") or {}):
            return PROFILES["screen"]
        return PROFILES["pipeline"]
    if group == "refolding-validation" and tool.startswith("optimized_prediction_"):
        return PROFILES["prediction"]
    family = DIRECT_PRODUCERS.get((group, tool), _HISTORICAL_GROUPS.get(group, "generic"))
    if family == "generic" and (group, tool) not in _by_tool():
        # Some old records store a display spelling instead of the producer ID.
        producer = (tool or str(job.get("job_type") or "")).casefold().replace("-", "_").replace(" ", "_")
        if producer in {"vina", "autodock_gpu", "gnina", "unidock_pro", "rosetta_ligand", "rosettaligand"}:
            family = "docking"
    return _by_tool().get((group, tool), PROFILES[family])


def inventory():
    """Audit the installed registry without launching tools or reading result files."""
    from .engine.workflow_engine.services.workflow_automation import WORKFLOWS
    from .output_vocabulary import measure_capabilities
    from .result_views import REVIEWS, view_keys

    for workflow, spec in sorted(WORKFLOWS.items()):
        profile = WORKFLOW_PROFILES[workflow]
        specialist = SPECIALISTS.get(workflow)
        yield dict(workflow=workflow, task_group=spec.task_group, tool=spec.tool,
                   job_type=spec.job_type, family=profile.key, outputs=profile.outputs,
                   output_types={name: asdict(KINDS[name]) for name in profile.outputs},
                   views=view_keys(profile.key, workflow), review=REVIEWS[profile.key][1],
                   run_metrics=profile.measurements, candidate_metrics=measure_capabilities(spec.tool),
                   viewers=profile.viewers + ((specialist,) if specialist else ()))


if __name__ == "__main__":
    import json

    print(json.dumps(list(inventory()), indent=2, ensure_ascii=False))
