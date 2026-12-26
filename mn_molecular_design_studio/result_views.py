"""Reusable My Results views and the evidence each review depends on.

This is a presentation inventory, never dynamic imports or authorization.
Choices describe what to inspect when the matching data is available. The
existing local and peer readers still decide which controls can be shown.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class View:
    kind: str
    component: str
    requires: str


VIEWS = {
    "summary": View("summary", "result_details_ui.render_summary", "Authorized job record"),
    "details": View("table", "result_details_ui.render_result_details", "Saved fields"),
    "table": View("table", "run_app._render_tool_output_table", "Supported local result table"),
    "candidates": View("table", "candidate_table_ui.render_candidate_table", "Readable candidate collection"),
    "sequences": View("sequence", "run_app._colored_amino_acid_sequence", "Amino acid sequence column"),
    "structure": View("3D", "engine.workflow_engine.app.components.molstar_viewer.molstar_custom_component",
                      "Readable PDB or mmCIF model"),
    "trajectory": View("trajectory", "bioemu2_results.trajectory_preview_artifacts", "XTC and matching topology.cif"),
    "confidence": View("plot", "cofolding_results_ui.render_confidence_plots", "Saved model confidence arrays"),
    "pae": View("plot", "cofolding_results_ui.render_openfold3_pae", "OpenFold3 model and matching PAE"),
    "interface": View("plot", "quality_ui.render_contact_maps", "Residue contact output"),
    "pose": View("3D", "docking_results.pose_visualizations", "Saved pose and receptor or a docked complex"),
    "pose_review": View("evaluation", "selected_pose_interactions_ui.render_docking_interactions",
                        "Saved pose with matching source compound"),
    "md_plots": View("plot", "md_trajectory_plots.render_trajectory_plots", "Recorded trajectory analysis series"),
    "md_frames": View("3D", "md_results_ui._render_trajectory_frame_view", "Saved frame with topology"),
    "md_contacts": View("plot", "md_results_ui.render_classified_interactions", "Classified interaction report"),
    "energy": View("plot", "md_results_ui.render_opengbsa_interaction_view", "OpenGBSA interaction report"),
    "validation": View("evaluation", "result_details_ui.render_acceptance", "Saved acceptance report"),
    "compare": View("evaluation", "molecular_database_results_ui.render_run_comparison",
                    "Compatible records in an accessible project"),
    "analysis": View("evaluation", "results_followup_ui.render_followup", "Eligible exact selection and project"),
    "screening": View("plot", "screening_results_ui.render_saturation", "Recorded round history"),
    "shortlist": View("table", "pipeline_run_results_ui.render_docked_pose_shortlist", "Saved ranked pose table"),
    "steps": View("table", "pipeline_run_results_ui.render_pipeline_steps", "Saved controller ledger"),
    "step": View("report", "pipeline_run_results_ui.render_step_details", "Selected recorded step"),
    "branches": View("report", "pipeline_run_results_ui._decision_reports", "Private reporting rules and steps"),
    "saved_inputs": View("table", "pipeline_run_results_ui._render_saved_inputs", "Verified local compound snapshot"),
    "preview": View("table", "pipeline_run_results_ui._render_candidate_preview", "Saved step candidates"),
}


# The review question is independent of the components a particular job can
# render. Keep missing, rejected and unmeasured records distinguishable.
REVIEWS = {
    "library": ("table", "Compare input, retained and rejected rows. Centroids count representatives of the library."),
    "preparation": ("structure", "Check which system or structure was saved and which changes the report confirms."),
    "target": ("structure sequences", "Compare chain names, residue ranges and the recorded target sequence."),
    "docking": ("table pose pose_review analysis compare",
                "Match each score to its compound, pose and scoring method. Keep REU and kcal/mol separate."),
    "redocking": ("table candidates pose compare", "Review assessments by source pose and retain the engine and replicate."),
    "affinity": ("table structure compare", "Check the reported score, unit and model for each compound."),
    "generation": ("table compare", "Compare the requested and generated counts. Check compound IDs against the saved coordinate files."),
    "md": ("structure analysis", "Check the replicate, recorded duration and available trajectory files."),
    "md_analysis": ("table md_plots md_frames md_contacts",
                    "Check the frame range and time units before comparing measurements across replicates."),
    "energy": ("table energy", "Check the recorded method, frame range and units for each energy term."),
    "ensemble": ("structure trajectory", "Review samples per system. Each trajectory needs its own matching topology."),
    "surface": ("table structure", "Match each per-residue measurement to its chain, residue number and method."),
    "design": ("table candidates sequences structure compare",
               "Compare designs by candidate ID. Keep the sequence, model and recorded checks for each design together."),
    "sequence": ("table candidates sequences", "Compare sequences for the same source structure and check their chain assignments."),
    "prediction": ("table candidates structure confidence pae compare",
                   "Keep each model paired with its own confidence data. One prediction task can produce several models."),
    "assessment": ("table candidates compare", "Compare measurements for the same candidate and check which values are missing."),
    "sequence_qc": ("table candidates sequences", "Match each flagged position to its source sequence and the check that reported it."),
    "interface": ("table candidates structure interface", "Check the chain pair and residue numbering for the reported contacts."),
    "clusters": ("table candidates sequences", "Check cluster membership, representatives and unassigned records for this run."),
    "contacts": ("table candidates pose", "Check the pose, residue and interaction method for each contact."),
    "pose_qc": ("table candidates pose", "Check individual pose tests and distinguish failed checks from unavailable measurements."),
    "import": ("table candidates sequences structure", "Check imported IDs, measurement names and links to the source records."),
    "accepted_import": ("candidates sequences structure", "Trace the imported candidates to the saved acceptance decisions."),
    "fragments": ("structure", "Compare source fragments with the recorded chain breaks and resulting chains."),
    "backfill": ("table", "Check which source runs contributed rows and which scores were added."),
    "design_campaign": ("table candidates sequences structure compare", "Check completed and failed engines before comparing candidate counts."),
    "design_collection": ("table candidates sequences structure compare", "Keep each candidate linked to its source run and engine."),
    "campaign": ("", "Compare completed steps with the planned total and check the recorded child jobs."),
    "benchmark": ("table", "Compare methods on the same inputs. Check counts of missing or failed tasks."),
    "validation": ("candidates table validation", "Review each decision with its recorded criteria. Unresolved and unevaluated cases remain separate."),
    "pipeline": ("steps branches shortlist", "Check each step’s output and the batches that contributed to it."),
    "screen": ("table screening", "Keep training rows, newly scored compounds and cumulative unique compounds separate."),
    "generic": ("", "Check the saved fields and original files for the units and identifiers used by this job."),
}


def view_keys(family, workflow=""):
    keys = REVIEWS[family][0].split()
    if "pae" in keys and workflow != "refolding.openfold3":
        keys.remove("pae")
    if "validation" in keys and workflow != "analysis.validation_acceptance":
        keys.remove("validation")
    return ("summary", "details", *keys)


INLINE_REVIEWS = {
    "cofold_input": "Check the recorded molecular components for each task.",
    "target": "Check the saved structure and chain assignments.",
    "binder_context": "Check which branch used the recorded constraints.",
    "molecule_source": "Check which database records entered the run.",
    "run_source": "Check source run and batch identities.",
    "design_source": "Trace successful candidates to their source run.",
    "generation_source": "Check generation IDs and source structures.",
    "project_design_source": "Check the project selection and original candidate IDs.",
    "backbone_source": "Check the source backbone for each record.",
    "md_source": "Match each saved trajectory with its source run and replica.",
    "compound_set_input": "Check the compound IDs in the saved input snapshot.",
    "sequence_set_input": "Review sequence names and the recorded set size.",
    "structure_set_input": "Review structure names and the recorded set size.",
    "ligand_sdf_input": "Check the recorded ligand input reference.",
    "filter": "Check the passed, failed and unresolved branches separately.",
    "shared_filter": "Compare the recorded criteria with each branch count.",
    "results": "Check the collected outputs and any missing branches.",
    "refold_select": "Compare selected and input models, including any unranked inputs.",
    "complex_analysis": "Check the source model and method for each measurement.",
    "docked_pose_source": "Match the pose to its source compound and receptor.",
    "docked_pose_rank": "Review ranks by compound and check for missing measurements.",
    "candidate_merge": "Check candidate identities and source branches after merging.",
    "candidate_analyzer": "Review which measurements were recorded for each candidate.",
    "candidate_rank": "Check the ranking field, its direction and missing scores.",
    "campaign_stop": "Review the recorded stop reason.",
    "tanimoto_diversity": "Check chemical cluster representatives and compounds needing review.",
    "interaction_reference": "Review the measured ligand contacts and the saved reference pose.",
    "interaction_similarity": "Compare contact coverage, interaction similarity and recovered hydrogen bonds.",
    "compound_set_export": "Trace the exported compounds to the selected poses.",
    "ligand_pose_collection": "Check source compound and pose IDs in each collection.",
    "ligand_pose_consensus": "Compare the methods represented for each compound.",
    "active_library": "Check the recorded library and its source manifest.",
    "active_target": "Verify which receptor was used for screening.",
    "active_seed": "Check the initial selection count.",
    "active_docking": "Compare scored and failed compounds for the current round.",
    "active_accumulate": "Check the cumulative count of unique compounds.",
    "active_binder_rule": "Check the labeling criteria recorded for this round.",
    "active_train": "Distinguish the training sample from the full library.",
    "active_predict": "Check the number of predictions in this round.",
    "active_select": "Review predicted and random selections separately.",
    "active_decision": "Check the stopping condition and recorded reason.",
    "active_results": "Check unique compounds and completed rounds.",
}


def operation_review(kind, operation):
    if operation.workflow:
        from .result_profiles import WORKFLOW_PROFILES

        return REVIEWS[WORKFLOW_PROFILES[operation.workflow].key][1]
    return INLINE_REVIEWS[kind]


def operation_views(kind, operation):
    """Controller evidence stays separate from a linked child tool's views."""
    keys = ["step"]
    if "candidates" in operation.outputs:
        keys.append("preview")
    if kind == "compound_set_input":
        keys.append("saved_inputs")
    if kind == "docked_pose_rank":
        keys.append("shortlist")
    return keys
