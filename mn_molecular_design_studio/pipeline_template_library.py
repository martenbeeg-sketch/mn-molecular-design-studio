"""Reusable personal and project recipes alongside the instructor's lab gallery."""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import re

from . import pipeline_graph as graphs
from .auth import require_project_access
from .pipeline_template_sync import Gallery
from .workspace import validate_project_id


def _digest(*parts):
    return hashlib.sha256(json.dumps(parts).encode()).hexdigest()


def _root(user, scope, project_id):
    """Derive the audience from the authenticated account, never a caller-supplied owner."""
    if not user.get("id") or user.get("disabled"):
        raise PermissionError("Sign in to use templates.")
    if scope == "project":
        if not project_id or not isinstance(project_id, str):
            raise ValueError("Choose a project to share a template.")
        require_project_access(user, project_id)
        validate_project_id(project_id)
        audience = project_id
    elif scope == "personal" and project_id is None:
        audience = str(user["id"])
    else:
        raise ValueError("Choose Personal or a current project.")
    return graphs.app_home() / "pipelines" / "template-library" / scope / _digest(audience)


def _path(root, template_id):
    if not isinstance(template_id, str) or not re.fullmatch(r"[a-f0-9]{32}", template_id):
        raise ValueError("Invalid template ID.")
    return root / (template_id + ".json")


def _read(gallery, path):
    try:
        record = gallery.read(path)
    except FileNotFoundError:
        raise LookupError("Template no longer available.") from None
    if not isinstance(record, dict) or record.get("id") != path.stem or not record.get("owner_id"):
        raise ValueError("Invalid saved template.")
    return record


def _public(record, user):
    return {"id": record["id"], "name": record["name"], "revision": record["revision"],
            "saved_at": record["saved_at"], "steps": len(record["graph"]["nodes"]),
            "mine": record["owner_id"] == str(user["id"])}


def entries(user, scope, project_id=None, *, include_graph=False):
    items, errors = [], []
    gallery = Gallery(_root(user, scope, project_id))
    for identifier in gallery.ids():
        try:
            record = _read(gallery, _path(gallery.root, identifier))
            item = _public(record, user)
            if include_graph:
                item["graph"] = graphs.template_draft(record["graph"])
            items.append(item)
        except (OSError, ValueError, TypeError, LookupError):
            errors.append(identifier)
    return sorted(items, key=lambda row: row["saved_at"], reverse=True), errors


def use(user, scope, template_id, project_id=None):
    path = _path(_root(user, scope, project_id), template_id)
    return graphs.template_draft(_read(Gallery(path.parent), path)["graph"])


def preview(graph):
    """Preview exactly the settings and labels recipients will see, without source metadata."""
    draft = graphs.template_draft(graph)
    draft["name"] = "New template"
    draft["viewport"] = {k: draft["viewport"][k] for k in ("x", "y", "zoom")}
    if "task_configuration" in draft:
        # Method settings already live on the nodes. Exclude the free-form task request.
        info = draft["task_configuration"]
        draft["task_configuration"] = {k: info[k] for k in ("task_id", "version", "mode", "binder_format") if k in info}
    if "shared_campaign" in draft:
        campaign = draft["shared_campaign"]
        draft["shared_campaign"] = graphs._template_settings(campaign)
        # A target_node is an internal graph reference, not a target file.
        if campaign.get("target_node") in {node["id"] for node in draft["nodes"]}:
            draft["shared_campaign"]["target_node"] = campaign["target_node"]
    for node in draft["nodes"]:
        data = node["data"]
        data["label"] = graphs.NODE_CATALOG[data["kind"]]["label"]
        data.pop("description", None)
    for index, group in enumerate(draft.get("layout_groups", []), 1):
        group["name"] = f"Group {index}"
    return draft


def save(user, *, scope, name, graph, project_id=None):
    if not isinstance(name, str) or not 1 <= len(name.strip()) <= 160:
        raise ValueError("Enter a template name of 1 to 160 characters.")
    name = name.strip()
    if scope == "lab":
        if not graphs.can_edit_shared_templates(user):
            raise PermissionError("Only the research instructor can publish lab templates.")
        if project_id is not None:
            raise ValueError("Lab templates have no project.")
    else:
        root = _root(user, scope, project_id)
    owner = str(user["id"])
    key = _digest(scope, project_id, owner, name.casefold())[:32]
    draft = preview(graph)
    draft.update(id=key, name=name)
    if scope == "lab":
        return graphs._template_summary(graphs.save_shared_pipeline_template(draft, name=name))

    gallery = Gallery(root)
    with gallery.edit():
        existing = gallery.ids()
        if gallery.replica:
            # Keep two different recipes saved under the same name while offline.
            # Retry a known publication by its original ID, including pre-sync files.
            key = _digest(key, graphs._template_revision(draft))[:32]
            if key not in existing:
                for identifier in existing:
                    try:
                        prior = _read(gallery, _path(root, identifier))
                    except (OSError, ValueError, TypeError, LookupError):
                        continue
                    if prior["owner_id"] == owner and prior["name"].casefold() == name.casefold():
                        key = identifier
                        break
            draft["id"] = key
        path = _path(root, key)
        if key in existing:
            current = _read(gallery, path)
            if current["owner_id"] == owner and current["graph"] == draft:
                return _public(current, user)
            raise graphs.PipelineDraftConflictError("You already have a template with this name. Choose another name.")
        saved_at = datetime.now(timezone.utc).isoformat()
        record = dict(id=key, name=name, owner_id=owner, graph=draft, saved_at=saved_at,
                      revision=_digest(saved_at, graphs._template_revision(draft)))
        gallery.write(path, record)
        return _public(record, user)


def remove(user, *, scope, template_id, expected_revision, project_id=None):
    """Withdraw one publication. Independent drafts and the source pipeline stay intact."""
    if scope == "lab":
        if project_id is not None or not graphs.can_edit_shared_templates(user):
            raise PermissionError("Only the research instructor can remove lab templates.")
        root = graphs._shared_template_root()
    else:
        root = _root(user, scope, project_id)
    path = _path(root, template_id)  # Built-in Studio keys cannot be removed.
    gallery = Gallery(root)
    with gallery.edit():
        if scope == "lab":
            current = graphs.get_shared_pipeline_template(template_id, gallery=gallery)
        else:
            current = _read(gallery, path)
            if current["owner_id"] != str(user["id"]):
                raise PermissionError("Only the author can remove this template.")
        if current["revision"] != expected_revision:
            raise graphs.PipelineDraftConflictError("The template changed. Refresh the gallery and try again.")
        gallery.write(path, None)
    return {"removed": template_id}
