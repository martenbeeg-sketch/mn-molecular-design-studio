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
