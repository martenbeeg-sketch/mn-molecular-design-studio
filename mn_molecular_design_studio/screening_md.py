"""Hand a single selected, verified redocking pose to the existing MD tiles."""
from __future__ import annotations

from pathlib import Path
import re

from .cache_provenance import file_digest


def pose_preparation(graph, key):
    """Only a filter wired to Complex Preparation supplies a bound ligand."""
    kinds = {n["id"]: n["data"]["kind"] for n in graph["nodes"]}
    return kinds.get(key) == "tile_complex_prepare" and any(
        edge["target"] == key and kinds.get(edge["source"]) == "filter" for edge in graph["edges"])


def validate_selection(nodes, incoming, key):
    if len(incoming[key]) != 1:
        raise ValueError("Connect exactly one filter to select the MD starting pose.")
    edge, = incoming[key]
    source = edge["source"]
    settings = nodes[source]["data"]["params"]
    if edge.get("sourceHandle", "out") != "out" or settings.get("limit") != 1:
        raise ValueError("Connect the passing filter output and set its selection limit to one MD pose.")
    if not settings.get("ranking_metric") and len(settings.get("manual_ids", [])) != 1:
        raise ValueError("Choose a ranking measurement or a single compound ID in the filter before MD.")
    # Restrict the handoff to reference poses from the comparison, even if a
    # graph was rewired after the template was created.
    seen = set()
    while source not in seen and len(incoming[source]) == 1:
        seen.add(source)
        parent = incoming[source][0]
        source = parent["source"]
        if parent.get("sourceHandle", "out") != "out":
            break
        if nodes[source]["data"]["kind"] == "ligand_pose_consensus":
            return
        if nodes[source]["data"]["kind"] != "filter":
            break
    raise ValueError("Select one passing reference pose from a connected target comparison.")


def _paths(uri, parent, state, user, project, upstream, persist):
    from .cluster import bundles, candidate_batches, config
    from .runtime import runs_root

    match = re.fullmatch(r"cluster://([\w-]+)/(ligand-docking)/([\w-]+)/(artifacts/assessment/artifacts/"
                         r"steps/rosetta_fastrelax/artifacts/analysis/item_\d+/refined_complex\.pdb)", uri)
    if not match:
        raise ValueError("The chosen reference pose has no verified redocking structure.")
    worker, group, run_id, relative = match.groups()
    ligand = str(Path(relative).with_name("refined_ligand.sdf"))
    jobs = [job for step in upstream for job in (step, *step.get("batches", []))]
    if worker == config.identity():
        root = (Path(runs_root()) / group / run_id).resolve()
        if not any(j.get("job_run_dir") and Path(j["job_run_dir"]).resolve() == root for j in jobs):
            # A reused collection can predate the current graph execution.
            from .molecular_database_results import _authorized_run
            if _authorized_run(root, user)[4] != project:
                raise PermissionError("The redocking run belongs to another project.")
        files = [bundles.resolve_artifact(config.artifact_uri(worker, group, run_id, path))
                 for path in (relative, ligand)]
        if any(not path.is_relative_to(root) or not path.is_file() for path in files):
            raise ValueError("The selected complex or its bound ligand is unavailable on the producing workstation.")
        return files

    store = candidate_batches.Store()
    reference = f"{group}/{run_id}"
    with store.connect() as db:
        match = db.execute("SELECT id FROM jobs WHERE node_id=? AND local_ref=?", (worker, reference)).fetchone()
    if not match or store.job(match["id"], user).get("project_id") != project:
        raise PermissionError("The selected remote pose is unavailable to this project.")
    directory = Path(parent) / "artifacts" / "md_inputs" / worker / run_id
    receipt = state.setdefault("pose_transfers", {}).setdefault(uri, {})
    files = [candidate_batches._artifact(receipt, match["id"], path, user, directory,
                                        persist_transfers=lambda _: persist()) for path in (relative, ligand)]
    return files if all(files) else None


def select_pose(rows, parent, state, user, project, upstream, persist):
    """Retrieve just the winning pair. A pending transfer is polled on the next graph tick."""
    if len(rows) != 1:
        raise ValueError("MD needs exactly one passing compound. Review the ranking and filter limit.")
    raw = rows[0]["raw_metadata"]
    selection = raw.get("selection") or {}
    if selection.get("selected") is not True or selection.get("status") != "pass" or selection.get("routed_to") != "out":
        raise ValueError("The chosen pose has no confirmed passing decision.")
    digests = raw.get("pose_file_digests") or {}
    if not all(digests.get(name) for name in ("complex", "ligand")):
        raise ValueError("This pose has no verified complex and ligand file pair. Re-run the redocking step before MD.")
    uri = raw.get("worker_structure") or ""
    paths = _paths(uri, parent, state, user, project, upstream, persist)
    if paths is None:
        return None
    pdb, sdf = paths
    if file_digest(pdb) != digests["complex"] or file_digest(sdf) != digests["ligand"]:
        raise ValueError("The selected MD structure or ligand has changed since redocking.")
    key = _verified_residue(pdb, sdf)
    return dict(compound_id=raw["compound_id"], engine=raw.get("representative_engine"), worker_structure=uri,
                source_pdb=str(pdb), ligand_sdf=str(sdf), ligand_key=key, digests=digests)


def _verified_residue(pdb, sdf):
    from .engine.workflow_engine.workflows.ligand_tools import bound_ligand_choices, validate_bound_ligand_sdf

    ligands = [item for item in bound_ligand_choices(pdb) if item["resname"] == "LIG"]
    if len(ligands) != 1:
        raise ValueError("The selected complex must contain one identifiable refined ligand.")
    validate_bound_ligand_sdf(sdf, ligands[0])
    return ligands[0]["key"]


def ligand_inputs(artifact):
    pose = artifact["md_pose"]
    sdf = Path(pose["ligand_sdf"])
    if file_digest(sdf) != pose["digests"]["ligand"]:
        raise ValueError("The bound ligand changed after selection.")
    if _verified_residue(Path(artifact["path"]), sdf) != pose["ligand_key"]:
        raise ValueError("The selected ligand residue changed during preparation.")
    return {"ligand_sdf": str(sdf), "ligand_key": pose["ligand_key"]}
