"""An undeclared workflow must fail coverage even if it shares a producer tool."""
import ast
import json
from pathlib import Path

from mn_molecular_design_studio import result_profiles as profiles
from mn_molecular_design_studio.result_outputs import KINDS
from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import WORKFLOWS


def test_every_registered_workflow_declares_a_profile_and_legacy_match():
    assert set(profiles.WORKFLOW_PROFILES) == set(WORKFLOWS)
    assert profiles.SPECIALISTS.keys() <= WORKFLOWS.keys()
    for workflow, spec in WORKFLOWS.items():
        profile = profiles.WORKFLOW_PROFILES[workflow]
        assert profile.key != "generic" and profile.outputs and profile.label
        assert profiles.for_job({}, {"workflow": workflow}) == profile
        assert profiles.for_job({"task_group": spec.task_group, "tool": spec.tool}) == profile


def test_inventory_and_reusable_views_are_resolvable():
    inventory = {row["workflow"]: row for row in profiles.inventory()}
    assert inventory.keys() == WORKFLOWS.keys()
    assert "binderscope_ui.render_job_result" in inventory["analysis.binderscope"]["viewers"]
    assert "poses" in inventory["ligand.docking.gnina"]["outputs"]
    assert "trajectories" in inventory["simulation.bioemu2"]["outputs"]
    assert "confidence" in inventory["refolding.optimized_prediction"]["outputs"]
    assert "view_3d" in inventory["ligand.docking.gnina"]["output_types"]["poses"]["actions"]
    assert "XTC" in inventory["simulation.bioemu2"]["output_types"]["trajectories"]["formats"]
    assert "confidence" not in inventory["sequence.mpnn"]["output_types"]
    assert len(json.loads(json.dumps(inventory))) == len(WORKFLOWS)
    viewers = {v for profile in profiles.PROFILES.values() for v in profile.viewers}
    for path in viewers | set(profiles.SPECIALISTS.values()):
        module, function = path.rsplit(".", 1)
        source = Path(profiles.__file__).parent / (module.replace(".", "/") + ".py")
        tree = ast.parse(source.read_text())
        assert function in {n.name for n in tree.body if isinstance(n, ast.FunctionDef)}, path


def test_output_types_cover_all_families_and_have_unique_evidence_keys():
    assert {kind for p in profiles.PROFILES.values() for kind in p.outputs} == set(KINDS)
    assert all(kind.actions and kind.formats for kind in KINDS.values())
    keys = [field for kind in KINDS.values() for field in kind.fields]
    assert len(keys) == len(set(keys))


def test_historical_and_ambiguous_jobs_do_not_depend_on_titles():
    job = {"tool": "rfd4_proteina", "campaign_name": "A docking run"}
    assert profiles.for_job(job).key == "generic"
    assert profiles.for_job(dict(job, task_group="design")).key == "design"
    assert profiles.for_job(dict(job, task_group="refolding")).key == "prediction"
    assert profiles.for_job({"tool": "optimized_prediction_boltz2", "task_group": "refolding-validation"}).key == "prediction"
    assert profiles.for_job({"tool": "gnina", "task_group": "docking"}).key == "docking"
    assert profiles.for_job({"tool": "RosettaLigand"}).key == "docking"
    assert profiles.for_job({"tool": "gnina", "task_group": "rescoring"}).key == "affinity"
    assert profiles.for_job({"tool": "unidock_pro_assessment"}).key == "redocking"
    assert profiles.for_job({"tool": "legacy_mmgbsa", "task_group": "ligand-mmgbsa"}).key == "energy"
    assert profiles.for_job({"tool": "visual_pipeline"}).key == "pipeline"
    assert profiles.for_job({"tool": "visual_pipeline"}, {"active_learning": True}).key == "screen"
    assert profiles.for_job({"tool": "unknown", "campaign_name": "BindCraft2"}).key == "generic"
