"""Publish completed surface predictions on a verified Dataset representation."""

import json
from pathlib import Path

from mn_molecular_design_studio import auth, datasets
from mn_molecular_design_studio.cluster import config
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
from mn_molecular_design_studio.evaluations import file_digest
from mn_molecular_design_studio.molecular_database import MolecularDatabase

NAMESPACE = "dataset.surface_prediction"
SURFACE_TOOLS = {
    "pesto": "PeSTo", "scannet": "ScanNet", "masif_seed": "MaSIF-seed",
    "surf2spot": "Surf2Spot", "surface_analysis": "Protein Surface Analysis",
}


def attach(parent, sources, *, owner_id, project_id, database=None):
    user = next((entry for entry in auth.list_users()
                 if entry["id"] == owner_id and not entry.get("disabled")), None)
    if user is None and auth.is_development_mode() and auth.development_user()["id"] == owner_id:
        user = auth.development_user()
    if user is None:
        raise PermissionError("The pipeline owner no longer has an active Studio account.")
    auth.require_project_access(user, project_id)
    database = database if database is not None else MolecularDatabase()
    pending = {}
    for source in sources:
        analysis = source.get("analysis_run") or {}
        if not analysis.get("success"):
            continue
        root = resolve_stored_path(analysis["run_dir"], must_exist=True)
        if root is None or root.parent.name != "detection":
            continue
        tool = read_json(root / "metadata.json").get("tool")
        if tool not in SURFACE_TOOLS:
            continue
        stored = read_json(root / "input.json")
        if read_json(root / "result.json").get("success") is not True:
            raise ValueError("The surface prediction did not publish a successful result.")
        target = source.get("target") or {}
        structure_id = target.get("target_source_structure_id")
        molecule_id = target.get("target_source_molecule_id")
        if not structure_id or not molecule_id:
            raise ValueError("Select the source structure from Datasets before attaching surface predictions.")
        with database.connection() as connection:
            row = connection.execute(
                "SELECT group_id FROM molecule_structures WHERE id=? AND molecule_id=?",
                (structure_id, molecule_id),
            ).fetchone()
        if row is None:
            raise ValueError("The selected Dataset representation is no longer available.")
        group_id = row["group_id"]
        if not datasets.is_dataset(database.group(group_id, user, write=True)):
            raise ValueError("The selected representation must belong to a writable input Dataset.")
        digest = file_digest(database.structure_file(user, structure_id))
        target_path = resolve_stored_path((stored.get("inputs") or {}).get("target_pdb"), run_dir=root, must_exist=True)
        if not digest or target_path is None or digest != file_digest(target_path):
            raise ValueError("The analysis used different coordinates. Save the analyzed structure in Datasets and select it as the target.")
        settings = stored.get("params") or {}
        mode = settings.get("interface") or settings.get("pesto_interface") or settings.get("mode") or ""
        context = {
            "representation_id": structure_id, "source_structure_digest": digest,
            "structure_digest": digest, "tool": tool, "mode": mode,
            "target_chains": target.get("target_chains", []), "project_id": project_id,
            "stage": "surface_prediction", "task_group": root.parent.name,
            "parent_run_id": parent.name, "parent_task_group": parent.parent.name,
            "workstation": config.identity(), "is_representative": False,
        }
        source_key = json.dumps([NAMESPACE, group_id, structure_id, root.name, parent.name])
        pending[source_key] = group_id, molecule_id, root.name, context
    if not pending:
        raise ValueError("Connect a successful surface prediction to these Results to attach it to the target.")
    return [
        {"id": database.add_observation(group_id, molecule_id, NAMESPACE, run_id, {},
                                        context=context, source_key=source_key),
         "run_id": run_id, **context}
        for source_key, (group_id, molecule_id, run_id, context) in pending.items()
    ]


def links_for_structure(database, user, group_id, structure_id):
    if not datasets.is_dataset(database.group(group_id, user)):
        raise ValueError("Surface predictions are linked to input Dataset structures.")
    with database.connection() as connection:
        rows = connection.execute(
            "SELECT o.id,o.run_id,o.context FROM molecule_structures s "
            "JOIN molecule_observations o ON o.group_id=s.group_id AND o.molecule_id=s.molecule_id "
            "WHERE s.group_id=? AND s.id=? AND o.namespace=? "
            "AND json_extract(o.context,'$.representation_id')=s.id ORDER BY o.created_at DESC,o.id",
            (group_id, structure_id, NAMESPACE),
        ).fetchall()
    projects = set(auth.accessible_project_ids(user)) if rows and user.get("role") != "admin" else None
    links = []
    for row in rows:
        context = json.loads(row["context"])
        if projects is None or context["project_id"] in projects:
            links.append({"id": row["id"], "run_id": row["run_id"], **context})
    return links


def dataset_counts(database, user, group_ids):
    """Count attached predictions by exact representation for the Dataset browser."""
    if not group_ids:
        return {}
    allowed = database._authorize_group_ids_for_query(user, group_ids)
    projects = None if user.get("role") == "admin" else set(auth.accessible_project_ids(user))
    with database.connection() as connection:
        rows = connection.execute(
            "SELECT s.group_id,s.molecule_id,s.id,json_extract(o.context,'$.project_id') AS project_id "
            "FROM molecule_structures s JOIN molecule_observations o "
            "ON o.molecule_id=s.molecule_id AND o.group_id=s.group_id "
            "AND json_extract(o.context,'$.representation_id')=s.id "
            "WHERE s.group_id IN (SELECT value FROM json_each(?)) AND o.namespace=? "
            "ORDER BY o.created_at DESC,o.id",
            (json.dumps(list(allowed)), NAMESPACE),
        ).fetchall()
    counts = {}
    for row in rows:
        if projects is None or row["project_id"] in projects:
            representations = counts.setdefault(row["group_id"], {}).setdefault(row["molecule_id"], {})
            representations[row["id"]] = representations.get(row["id"], 0) + 1
    return counts


def pipeline_reference(link):
    local = f"{link['parent_task_group']}/{link['parent_run_id']}"
    if link["workstation"] == config.identity():
        return local
    return "cluster:" + config.job_id(link["workstation"], local)
