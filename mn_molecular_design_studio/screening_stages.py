"""Resume a completed screening stage using managed job and node IDs only."""
from __future__ import annotations

import json
from itertools import islice
from pathlib import Path
import re

SCORES = "Docking scores"
POSES = "Selected poses"
MEASUREMENTS = "Saved measurements"
EVIDENCE = "Saved engine poses"
SHORTLIST = "Saved shortlist"
MODES = [SCORES, POSES, MEASUREMENTS, EVIDENCE, SHORTLIST]


def _artifact(root, relative):
    path = (root / relative).resolve()
    if not path.is_relative_to(root) or not path.is_file():
        raise ValueError("This pipeline output is unavailable on this workstation.")
    return path


def stages(reference, user, project_id, mode):
    """Offer materialized stages, without reading large result tables while browsing."""
    from .molecular_database_results import _authorized_run
    from .runtime import runs_root

    if not re.fullmatch(r"campaign/[a-zA-Z0-9_-]+", reference):
        raise ValueError("Choose a completed screening pipeline.")
    root, group, run_id, _, project = _authorized_run(Path(runs_root()) / reference, user)
    if not project_id or project != project_id or f"{group}/{run_id}" != reference:
        raise PermissionError("Choose a pipeline from this project.")
    meta = json.loads(_artifact(root, "metadata.json").read_text())
    if meta.get("status") not in {"completed", "succeeded"} or meta.get("success") is False:
        raise ValueError("Select a completed pipeline.")
    snapshot = json.loads(_artifact(root, "graph_snapshot.json").read_text())
    nodes = {n["id"]: n["data"] for n in snapshot["nodes"]}
    if not any(n["kind"] in {"docked_pose_source", "tile_pose_redocking", "tile_hybrid_pose_assessment",
                              "docked_pose_assess", "ligand_pose_consensus"} for n in nodes.values()):
        return {}
    options = {}
    for key, data in nodes.items():
        if not re.fullmatch(r"[a-zA-Z0-9_-]{1,100}", key):
            continue
        kind = data["kind"]
        parents = [nodes[e["source"]] for e in snapshot["edges"] if e["target"] == key]
        if mode == POSES:
            compatible = kind == "docked_pose_source" and data["params"].get("pose_input", SCORES) == SCORES
        elif mode == EVIDENCE:
            compatible = kind == "ligand_pose_collection" or (
                kind == "results" and parents and all(
                    p["kind"] == "tile_pose_redocking" and p["params"]["workflow_parameters"].get("export_pose_geometry")
                    for p in parents))
        elif mode == SHORTLIST:
            # The filter's normalized output holds only selected rows. Its
            # downstream Results may include rejected and unresolved rows.
            compatible = kind in {"filter", "tanimoto_diversity"}
        elif mode == MEASUREMENTS:
            compatible = kind in {"ligand_pose_consensus", "interaction_similarity", "docked_pose_assess"} or (kind == "results" and any(
                p["kind"] in {"docked_pose_assess", "docked_pose_rank", "tile_pose_redocking",
                              "tile_hybrid_pose_assessment", "ligand_pose_consensus", "compound_set_export",
                              "docked_pose_source", "filter", "tanimoto_diversity", "interaction_similarity"} for p in parents))
        else:
            raise ValueError("Choose a supported saved screening output.")
        if not compatible:
            continue
        try:
            path = _artifact(root, f"artifacts/pipeline_nodes/{key}/artifacts/normalized_candidates/candidates.jsonl")
        except ValueError:
            continue
        if path.stat().st_size:
            options[key] = (data["label"], path)
    return options


def resolve_stage(params, user, project_id):
    options = stages(params["source_job"], user, project_id, params["pose_input"])
    if params["source_step"] not in options:
        raise ValueError("Choose an available output from the completed screening pipeline.")
    return options[params["source_step"]][1]


def measurement_sample(params, user, project_id):
    """A bounded preview for threshold menus, never the input to selection."""
    path = resolve_stage(params, user, project_id)
    with path.open() as stream:
        return [json.loads(line) for line in islice(stream, 500) if line.strip()]


def restore_stage(params, user, project_id):
    from .docked_pose_shortlist import normalize_contact_rules
    from .engine.workflow_engine.core.candidates import read_candidates

    path = resolve_stage(params, user, project_id)
    rows = list(read_candidates(path))
    mode = params["pose_input"]
    if not rows or any(not row["raw_metadata"].get("compound_id") for row in rows):
        raise ValueError("The chosen output needs compound IDs on every row.")
    target = {}
    if mode == SHORTLIST:
        for row in rows:
            metadata = row["raw_metadata"]
            selection = metadata.get("selection") or {}
            if (selection.get("selected") is not True or selection.get("status") != "pass"
                    or selection.get("routed_to", "out") != "out"):
                raise ValueError("The saved step contains a row without a confirmed passing decision.")
            if not metadata.get("ligand_smiles"):
                raise ValueError("Every shortlisted compound needs recorded ligand chemistry.")
    if mode == POSES:
        rules = normalize_contact_rules(params["target_contacts"])
        receptors = {row.get("target_pdb") for row in rows}
        if len(receptors) != 1 or not all(receptors):
            raise ValueError("Select poses from one prepared receptor.")
        target = {"target_pdb": receptors.pop()}
        for row in rows:
            row["raw_metadata"]["pose_shortlist_contact_rules"] = rules
    elif mode == EVIDENCE:
        frames = {row["raw_metadata"]["pose_reference_sha256"] for row in rows
                  if row["raw_metadata"].get("pose_geometry") and row["raw_metadata"].get("pose_reference_sha256")}
        if len(frames) != 1:
            raise ValueError("Select saved engine poses in one verified receptor frame.")
    trace = {"source": params["source_job"], "step": params["source_step"], "selected": len(rows)}
    for row in rows:
        row["raw_metadata"]["screening_input"] = trace
    return rows, target, [trace]
