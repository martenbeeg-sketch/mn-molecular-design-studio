"""Cross-check the producer, tile, node and viewer registries independently."""
import ast
import json
from pathlib import Path

import pytest

from mn_molecular_design_studio import (
    bioemu2_results, generator_input, quality_tools, result_coverage, result_profiles,
    tool_connections, tool_levels,
)
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG


def test_full_catalog_including_engine_modes_aliases_and_reporting_nodes():
    data = result_coverage.report()
    assert json.loads(json.dumps(data))["counts"] == data["counts"]
    assert set(data["operations"]) == NODE_CATALOG.keys()
    assert {k for k, item in data["operations"].items() if item["addable"]} == tool_connections.canvas_catalog([]).keys()
    assert set(tool_levels.DECISION_LABELS) <= data["decisions"].keys()
    assert {m["tile"] for m in data["tiles"]} == {t["id"] for t in tool_connections._tiles()}
    for mode in data["tiles"]:
        assert mode["views"] and mode["review"] and mode["outputs"]
        if mode["engine"]:
            assert mode["producer"] == "optimized_prediction_" + mode["engine"]
    assert all(row["review"] and row["step_views"] for row in data["operations"].values())
    assert data["operations"]["sabr"]["workflow"] == "analysis.sabr"
    assert "saved_inputs" in data["operations"]["compound_set_input"]["step_views"]
    assert data["operations"]["active_train"]["workflow"] is None
    assert result_profiles.for_job({"workflow": "studio.validation_acceptance"}).key == "validation"
    for tool in bioemu2_results.BIOEMU2_JOB_TOOLS:
        assert result_profiles.for_job({"tool": tool, "task_group": "simulation"}).key == "ensemble"
    for tool in generator_input.TOOLS.values():
        assert result_profiles.for_job({"tool": tool, "task_group": "design"}).key == "design"
    for tool in quality_tools.WORKFLOWS:
        assert result_profiles.WORKFLOW_PROFILES[tool].key != "generic"


def test_new_unmapped_tool_is_rejected(monkeypatch):
    monkeypatch.setattr(tool_connections, "_tiles", lambda: [
        {"id": "test", "modes": [{"workflow": "not.registered"}]}])
    with pytest.raises(ValueError, match="unregistered mode"):
        result_coverage.report()


# These launchers obtain their producer from workflow specs, engine variants
# or a caller. New factories must be reviewed even if there is no literal ID.
_DYNAMIC = {
    "workflow_queue": {"enqueue_workflow_call"},
    "input_batch": {"run_input_batch"},
    "analysis": {"_analysis_job", "run_analysis_contract"},
    "optimized_prediction": {"run_optimized_prediction"},
    "benchmark": {"_enqueue_benchmark_worker_job", "run_de_novo_binder_scoring_dataset"},
    "design": {"run_bindcraft", "run_boltzgen", "run_proteina_complexa"},
    "bindcraft2": {"_prepare_bindcraft2_run"},
    "refolding": {"run_complex_refolding_contract", "run_esmfold2_complex_validation",
                  "run_monomer_refolding_contract", "run_protenix_cli_complex_refolding"},
    "inverse_folding": {"_run"},
    "generators": {"_run"},
    "ligand_tools": {"_run_docking", "_run_ligand_generation", "_run_ligand_generator", "run_ligand_openmm_md"},
    "rfd4_proteina": {"run_rfd4_proteina_design"},
    "rfdiffusion_beta_pairing": {"run_rfdiffusion_beta_pairing"},
    "sequence_design": {"enqueue_sequence_design_pipeline"},
    "rfd4_proteina_cuda": {"_run"},
}


def _literal(node, constants):
    if isinstance(node, ast.Name):
        return constants.get(node.id)
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    return None


def test_job_creation_sites_cannot_add_an_unreviewed_producer():
    # Parse source only. Importing these modules would initialize tools and the UI.
    problems = []
    package = Path(result_profiles.__file__).parent
    for path in package.rglob("*.py"):
        source = path.read_text(encoding="utf-8")
        if "create_job" not in source:
            continue
        tree = ast.parse(source)
        constants = {"CAMPAIGN_GROUP": "campaign", "DESIGN_GROUP": "design",
                     "REFOLDING_GROUP": "refolding-validation", "DESIGN_CAMPAIGN_GROUP": "design-campaign",
                     "BINDCRAFT2_TOOL": "bindcraft2"}
        for assignment in tree.body:
            if isinstance(assignment, ast.Assign) and isinstance(assignment.targets[0], ast.Name):
                constants[assignment.targets[0].id] = _literal(assignment.value, constants)
        functions = [n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))]
        for call in ast.walk(tree):
            if not isinstance(call, ast.Call) or getattr(call.func, "id", getattr(call.func, "attr", "")) != "create_job":
                continue
            fields = dict(zip(("task_group", "job_type", "tool"), call.args))
            fields.update((kw.arg, kw.value) for kw in call.keywords)
            job = {key: _literal(fields.get(key), constants) for key in ("task_group", "tool")}
            location = f"{path.relative_to(package)}:{call.lineno}"
            if all(job.values()):
                if result_profiles.for_job(job).key == "generic":
                    problems.append((location, job))
            else:
                owner = next((f.name for f in reversed(functions) if f.lineno <= call.lineno <= f.end_lineno), None)
                if owner not in _DYNAMIC.get(path.stem, set()):
                    problems.append((location, owner))
    assert not problems, f"Review result producers and declare their output profiles: {problems}"
