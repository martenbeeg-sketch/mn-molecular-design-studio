"""Initial settings shared by tool forms and newly created canvas steps.

Only include overrides of the workflow schema. Do not merge these into saved
requests, which may deliberately use the underlying engine's own defaults.
"""
from __future__ import annotations


def initial_settings(workflow: str) -> dict:
    if workflow.startswith("ligand.generation."):
        from mn_molecular_design_studio import ligand_generation_settings as generation

        engine = workflow.removeprefix("ligand.generation.")
        if engine in generation.CONTROLS and generation.nested(engine):
            return {"engine_settings": generation.defaults(engine)}
    if workflow == "design.boltzgen_mimosa":
        return {"task": "nanobody", "mimosa_condition": "sequence_fixed", "sampling_steps": 500}
    if workflow == "design.rfantibody_mimosa":
        return {"task": "nanobody", "framework": "h-NbBCII10", "mimosa_condition": "sequence_fixed",
                "mimosa_enabled": True}
    if workflow == "design.boltzgen":
        # The schema-backed node covers the ligand and redesign modes only.
        return {"task": "small_molecule", "num_designs": 10}
    if workflow == "design.rfdiffusion3":
        return {"task": "ligand_binder"}
    if workflow == "simulation.bioemu2":
        return {"batch_size": 8}
    if workflow == "ligand.docking.gnina":
        return {"compound_workers": 1}
    return {}


SHARED_SCHEMA_NODE_KINDS = frozenset({
    "biotite_interface", "sequence_qc", "sequence_clustering", "interface_clustering", "foldseek", "pep_patch",
    "ligand_pose_assessment", "rosetta_fastrelax", "openfold3_legacy", "protenix", "protenix_cli", "boltzgen_fold_batch",
})


def registered_parameter(workflow, parameter):
    """Apply the registered field labels and limits to both schema-driven forms."""
    from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG

    for kind in SHARED_SCHEMA_NODE_KINDS:
        spec = NODE_CATALOG[kind]
        if spec["workflow"] != workflow:
            continue
        for field in spec["fields"]:
            if field["name"] == parameter["name"]:
                return {**parameter, **{k: field[k] for k in ("label", "help", "min", "max") if k in field}}
    return parameter
