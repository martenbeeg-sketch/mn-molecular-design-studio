"""Resolve only the reviewed subset for the next action in My Results."""
from collections import Counter
from pathlib import Path

from . import result_registration as registration
from .quality_tools import WORKFLOWS


def current(source, revision, user):
    plan = registration.review(source, user)
    if plan.revision != revision:
        raise ValueError("The selection or its source changed. Reopen it from My Results.")
    return plan


def _poses(plan):
    from .engine.workflow_engine.workflows.quality_ligands import docking_pose_options
    from .results_followup_ui import selected_docking_option

    root = plan.source.run_dir.resolve()
    options = docking_pose_options(root)
    ids = []
    for entry in plan.entries:
        compound, index = entry.identity
        path = Path(entry.record["files"][0]["path"]).relative_to(root)
        row = selected_docking_option(options, {"compound_id": compound, "row_index": index,
                                                "pose_path": path.as_posix()})
        if (row["smiles"] != entry.record["components"][0]["smiles"]
                or Path(row["receptor_path"]).resolve() != plan.receptor):
            raise ValueError("The stored chemistry or receptor no longer matches the pose.")
        ids.append(row["pose_id"])
    if not all(ids) or len(set(ids)) != len(ids):
        raise ValueError("Each selected pose needs a unique saved identity.")
    return ids


def analysis(plan, visible):
    """Use native job references and identities. Never send an empty filter or infer a subset."""
    root = plan.source.run_dir
    if not plan.entries or not plan.project:
        raise ValueError("Choose results from a completed project job for analysis.")
    params = {"source_job": f"{root.parent.name}/{root.name}"}
    if plan.source.kind == "pose":
        params["candidate_ids"] = _poses(plan)
        allowed = ("native_ligand_interactions", "plip", "pandamap", "posebusters", "ligand_pose_assessment")
    elif plan.source.kind in ("candidate", "prediction"):
        rows = registration.read_candidates(root)
        counts = Counter(row.get("candidate_id") for row in rows)
        ids = [e.identity[0] for e in plan.entries]
        if any(counts[key] != 1 or key.strip() != key for key in ids):
            raise ValueError("Multiple models share a candidate ID. Use the individual structure files as inputs.")
        params["candidate_ids"] = ids
        original = {row["candidate_id"]: row for row in rows if row.get("candidate_id")}
        selected = [original[key] for key in ids]
        allowed = []
        if all(r.get("binder_sequence") for r in selected):
            allowed.extend(["sequence_qc", "proteinsol"])
        if all((r.get("complex_pdb") or r.get("binder_pdb")) and
               (r.get("complex_pdb") or r.get("binder_pdb")) ==
               (e.candidate.get("complex_pdb") or e.candidate.get("binder_pdb"))
               for r, e in zip(selected, plan.entries)):
            allowed.append("pep_patch")
            if all(r.get("complex_pdb") and r.get("binder_chains") and r.get("target_chains") for r in selected):
                allowed.append("biotite_interface")
    else:
        raise ValueError("Ranked compounds can be reused as inputs. Pose analysis requires a saved docking run.")
    methods = {}
    for name in allowed:
        workflow = "analysis." + name
        if workflow in visible:
            methods[workflow] = WORKFLOWS[workflow]["name"]
    if not methods:
        raise ValueError("No analysis in your tool menu accepts all of these records.")
    return params, methods


def parameters(plan, params, schema):
    """Match the native contract. Sequence checks identify records by candidate alone."""
    keys = {item["name"] for item in schema["parameters"]}
    if "candidate_ids" not in keys or not params.get("candidate_ids"):
        raise ValueError("This method cannot run on just the selected records.")
    if plan.source.kind == "pose":
        return params
    models = {e.identity[0]: e.context["model_id"] for e in plan.entries if e.context.get("model_id")}
    if models and "selected_model_ids" in keys:
        if len(models) != len(plan.entries):
            raise ValueError("Select models with consistent saved model identifiers.")
        return {**params, "selected_model_ids": models}
    if models and len(plan.entries) == 1 and "selected_model_id" in keys:
        return {**params, "selected_model_id": next(iter(models.values()))}
    return params
