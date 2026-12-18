"""One access decision for reusable datasets, independent of project references."""
from __future__ import annotations

import json


def _origin(group):
    origin = group["origin"] if "origin" in group.keys() else {}
    return json.loads(origin) if isinstance(origin, str) else origin or {}


def audience(group):
    """Legacy project ownership stays fixed. Missing or invalid grants are private."""
    if group["project_id"]:
        return "project", (group["project_id"],)
    return _independent_audience(_origin(group))


def _independent_audience(origin):
    registration = origin.get("dataset_registration")
    if (origin.get("type") == "user" and isinstance(registration, dict)
            and registration.get("version") == 1 and registration.get("role") == "inputs"):
        grant = registration.get("sharing")
        if isinstance(grant, dict) and grant.get("version") == 1:
            projects = grant.get("projects")
            if grant.get("visibility") == "lab" and projects == []:
                return "lab", ()
            if (grant.get("visibility") == "project" and isinstance(projects, list)
                    and 0 < len(projects) <= 100 and all(isinstance(p, str) and p for p in projects)):
                return "project", tuple(projects)
    return "personal", ()


def can_read(group, user, projects=None):
    if not user.get("id") or user.get("disabled") or _origin(group).get("project_deleted"):
        return False
    if user.get("role") == "admin":
        return True
    if not group["project_id"] and group["owner_id"] == user["id"]:
        return True
    visibility, granted = audience(group)
    if visibility == "project":
        if projects is None:
            from mn_molecular_design_studio.auth import accessible_project_ids
            projects = set(accessible_project_ids(user))
        return not projects.isdisjoint(granted)
    return visibility == "lab"


def is_reader(group, user):
    """A non-owner reading an independent dataset through an explicit grant."""
    return not group["project_id"] and user.get("role") != "admin" and group["owner_id"] != user["id"]


def describe(group, user, projects=None):
    """Project the viewer's permissions without disclosing unrelated project IDs."""
    visibility, granted = audience(group)
    reader = is_reader(group, user)
    if reader:
        from mn_molecular_design_studio.auth import accessible_project_ids
        from mn_molecular_design_studio.datasets import project_references

        if projects is None:
            projects = set(accessible_project_ids(user))
        granted = tuple(p for p in granted if p in projects)
        registration = group["origin"]["dataset_registration"]
        group["origin"] = {**group["origin"], "dataset_registration": {
            **registration, "project_ids": [p for p in project_references(group) if p in projects],
            "sharing": {**registration["sharing"], "projects": list(granted)},
        }}
    can_edit = user.get("role") == "admin" or group["owner_id"] == user["id"]
    group.update(visibility=visibility, shared_projects=list(granted), shared_reader=reader,
                 read_only=bool(group["origin"].get("_replica_node") or group["origin"].get("preparation_release"))
                 or not can_edit)
    return group


def available_inputs(connection, user, group_ids, project_id):
    """Recheck only the requested memberships without loading a second catalogue."""
    from mn_molecular_design_studio.auth import accessible_project_ids
    from mn_molecular_design_studio.datasets import in_scope

    projects = None if user.get("role") == "admin" else set(accessible_project_ids(user))
    rows = connection.execute(
        "SELECT id,owner_id,project_id,origin FROM molecule_groups WHERE id IN (SELECT value FROM json_each(?))",
        (json.dumps(list(group_ids)),))
    allowed = []
    for row in rows:
        group = {**row, "origin": json.loads(row["origin"])}
        if not can_read(group, user, projects):
            continue
        if project_id is None or in_scope(describe(group, user, projects), user, project_id):
            allowed.append(row["id"])
    return allowed


def shareable(group):
    """Only independent, user-curated datasets can opt in to sharing."""
    from mn_molecular_design_studio.datasets import is_dataset
    return (not group["project_id"] and not group["origin"].get("preparation_release")
            and group["import_method"] == "user_uploads"
            and group["origin"].get("type") == "user" and is_dataset(group))


def without_deleted_projects(connection, origin):
    """Late peer updates cannot restore grants for a permanently deleted project."""
    visibility, projects = _independent_audience(origin)
    if visibility != "project" or not connection.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name='project_lifecycle_locks'"
    ).fetchone():
        return origin
    deleted = {row[0] for row in connection.execute(
        "SELECT project_id FROM project_lifecycle_locks WHERE state='deleted' "
        "AND project_id IN (SELECT value FROM json_each(?))", (json.dumps(projects),))}
    return _remove_grants(origin, projects, deleted)


def _remove_grants(origin, projects, deleted):
    if not projects or deleted.isdisjoint(projects):
        return origin
    kept = [p for p in projects if p not in deleted]
    registration = origin["dataset_registration"]
    # The origin participates in the revision. Keep links and other grants intact.
    sharing = {**registration["sharing"], "visibility": "project" if kept else "personal", "projects": kept}
    return {**origin, "dataset_registration": {**registration, "sharing": sharing}}


def revoke_deleted_project(connection, project_id):
    """Run inside the project deletion transaction, including mirrored datasets."""
    from mn_molecular_design_studio.molecular_database import _json, _now

    rows = connection.execute(
        "SELECT id,origin FROM molecule_groups WHERE project_id='' "
        "AND json_extract(origin,'$.dataset_registration.sharing.visibility')='project'").fetchall()
    for gid, raw in rows:
        origin = json.loads(raw)
        _, projects = _independent_audience(origin)
        updated = _remove_grants(origin, projects, {project_id})
        if updated != origin:
            connection.execute("UPDATE molecule_groups SET origin=?,updated_at=? WHERE id=?", (_json(updated), _now(), gid))


def save_sharing(database, user, group_id, visibility, project_ids, *, expected_revision):
    """Change only the grant, guarded by the same revision as organisational links."""
    import uuid
    from mn_molecular_design_studio import datasets
    from mn_molecular_design_studio.molecular_database import MolecularDatabase, _json, _now

    writer = MolecularDatabase(database.root)
    group = writer.group(group_id, user, write=True)
    if not shareable(group):
        raise ValueError("Only independent user datasets can change sharing.")
    if visibility not in ("personal", "project", "lab"):
        raise ValueError("Choose Personal, Project or Lab.")
    if visibility == "lab" and user.get("role") != "admin":
        raise PermissionError("Only an administrator can share with the whole lab.")
    if bool(project_ids) != (visibility == "project"):
        raise ValueError("Select one or more projects only for Project sharing.")
    selected = datasets.validate_projects(user, project_ids) if project_ids else []
    with writer.connection() as connection:
        connection.execute("BEGIN IMMEDIATE")
        current = writer._group(connection, group_id, user, write=True)
        if datasets.source_revision(current) != expected_revision:
            raise datasets.DatasetConflictError("Access or project links changed. Reopen sharing to review the latest settings.")
        if selected and connection.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='project_lifecycle_locks'"
        ).fetchone() and connection.execute(
            "SELECT 1 FROM project_lifecycle_locks WHERE project_id IN (SELECT value FROM json_each(?)) "
            "AND state IN ('locked','deleted')", (_json(selected),)
        ).fetchone():
            raise PermissionError("A selected project is locked or deleted.")
        registration = {**datasets.registration(current), "version": 1, "role": "inputs",
                        "revision": uuid.uuid4().hex,
                        "sharing": {"version": 1, "visibility": visibility, "projects": selected,
                                    "updated_by": user["id"], "updated_at": _now()}}
        origin = {**current["origin"], "dataset_registration": registration}
        connection.execute("UPDATE molecule_groups SET origin=?,updated_at=? WHERE id=?", (_json(origin), _now(), group_id))
    return writer.group(group_id, user)
