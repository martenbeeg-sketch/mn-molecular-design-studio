"""Run the pipeline interaction regressions against a disposable Studio workspace."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
CANVAS = ROOT / "mn_molecular_design_studio/components/pipeline_editor/frontend"
CHECKS = [
    "test_pipeline_templates.py",
    "test_pipeline_template_library.py",
    "test_pipeline_template_sync.py",
    "test_pipeline_recipes.py",
    "test_pipeline_template_journey.py",
    "test_pipeline_monitor.py",
    "test_pipeline_graph_student_workflow.py",
    "test_pipeline_node_parity.py",
    "test_pipeline_saved_inputs.py",
    "test_compound_dataset_picker.py",
    "test_pipeline_experience.py",
    "test_pipeline_readiness.py",
    "test_pipeline_input_previews.py",
    "test_pipeline_execution_review.py",
    "test_pipeline_graph.py::test_run_setup_previews_wired_inputs_without_submitting",
    "test_pipeline_graph.py::test_run_setup_edits_scheduler_batches_independently_for_connected_steps",
    "test_pipeline_graph.py::test_versions_remain_immutable_while_draft_and_positions_change",
    "test_pipeline_graph.py::test_canvas_restores_saved_version_in_place",
    "test_pipeline_recovery.py",
    "test_run_investigation.py::test_branch_preview_uses_recorded_sources_and_filters_csv_with_the_table",
    "test_tool_presets_ui.py::test_personal_menu_starts_compact_and_tracks_linked_nodes_for_one_student",
]


def main():
    with tempfile.TemporaryDirectory(prefix="studio-pipeline-check-") as folder:
        root = Path(folder)
        env = dict(os.environ, MN_MOLECULAR_DESIGN_STUDIO_HOME=folder,
                   MN_MOLECULAR_DESIGN_STUDIO_APP_HOME=folder,
                   MN_MOLECULAR_DESIGN_STUDIO_RESULTS_PARENT=str(root / "results"),
                   MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR=str(root / "runs"),
                   MDS_CLUSTER_HOME=str(root / "cluster"))
        env.pop("MDS_DATA_BROWSER_DATABASE_ROOT", None)
        subprocess.run([sys.executable, "-m", "pytest", "-q", "--tb=short",
                        *("tests/" + check for check in CHECKS)], cwd=ROOT, env=env, check=True)
        subprocess.run(["npm", "test"], cwd=CANVAS, env=env, check=True)


if __name__ == "__main__":
    main()
