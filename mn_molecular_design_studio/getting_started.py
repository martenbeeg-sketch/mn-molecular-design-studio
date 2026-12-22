"""First-use preferences and optional exercises on existing projects."""
from __future__ import annotations

from hashlib import sha256
import json

from . import project_lifecycle, workspace
from .cluster import config
from .cluster.replication import locked


def _preference(user):
    key = sha256(user["id"].encode()).hexdigest()
    return config.home() / "workspace-preferences" / (key + ".json")


def hidden(user):
    try:
        return json.loads(_preference(user).read_text()) == {"hide_welcome": True}
    except (OSError, ValueError):
        return False


def set_hidden(user, value):
    path = _preference(user)
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    config.atomic_json(path, {"hide_welcome": bool(value)})


def can_teach(user):
    return (user.get("role") == "admin" and not user.get("disabled")
            and not user.get("mcp_session") and not config.is_worker())


def teaching_groups(groups, project_id):
    """Project references alone never make a dataset suitable for an exercise."""
    return {group["id"]: group for group in groups if group["molecule_count"] and (
        group.get("visibility") == "lab" or project_id in group.get("shared_projects", []))}


def exercise(project):
    value = project.get("starting_exercise")
    if isinstance(value, dict) and value.get("title") and project_lifecycle.project_writable(project):
        return value
    return None


def publish(user, project_id, title, instructions, dataset_id, *, previous, database):
    """Publish a starting point, never a copy of the data or an access grant."""
    from . import datasets

    if not can_teach(user):
        raise PermissionError("Only an administrator can publish an exercise.")
    replacement = None
    if title is not None:
        title = " ".join(title.split())
        instructions = instructions.strip()
        if not title or len(title) > 90 or len(instructions) > 750:
            raise ValueError("Enter a title of up to 90 characters and instructions of up to 750 characters.")
        if dataset_id and dataset_id not in teaching_groups(datasets.catalog(database, user), project_id):
            raise ValueError("Choose a dataset shared with this project or the lab.")
        replacement = {"title": title, "instructions": instructions, "dataset_id": dataset_id}
    with locked():
        project = next((p for p in workspace.load_organization()["projects"] if p["id"] == project_id), None)
        if not project or not project_lifecycle.project_writable(project):
            raise ValueError("This project is no longer available for editing.")
        if exercise(project) != previous:
            raise ValueError("The exercise changed in another session. Refresh Projects before editing.")
        project_lifecycle.change_project(user, project_id, {"starting_exercise": replacement})
