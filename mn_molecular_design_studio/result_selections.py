"""Private bookmarks at the job origin. Keep hashes, never snapshots of the records."""
from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path

from . import result_peer as peer, result_registration as reg
from .cluster import config
from .result_evaluation_store import digest
from .runtime import app_home


def _folder(user, origin):
    return app_home() / "result-selections" / digest([user["id"], origin])


def remember(user, origin, query):
    """Called only after revalidating the selection and its revision at the origin."""
    folder = _folder(user, origin)
    folder.mkdir(parents=True, mode=0o700, exist_ok=True)
    value = {"name": query.save_as, "created": datetime.now(timezone.utc).isoformat(),
             "query": query.model_dump(exclude={"save_as"}, exclude_none=True)}
    config.atomic_json(folder / (query.revision + ".json"), value)
    return {"saved": query.revision}


def _read(path):
    item = json.loads(path.read_text())
    selection = peer.Query.model_validate(item["query"])
    if (selection.revision != path.stem or selection.save_as or selection.inputs
            or not selection.selections or not isinstance(item["name"], str)):
        raise ValueError("Invalid saved selection.")
    datetime.fromisoformat(item["created"])
    return item, selection


def lookup(user, origin, query):
    folder = _folder(user, origin)
    if query.revision:
        path = folder / (query.revision + ".json")
        if query.forget:
            path.unlink(missing_ok=True)
            return {"forgotten": query.revision}
        item, _ = _read(path)
        return {"selection": item["query"]}
    items = []
    for path in folder.glob("*.json"):
        try:
            item, selection = _read(path)
        except (ValueError, KeyError, TypeError, FileNotFoundError):
            continue
        items.append({"id": selection.revision, "name": item["name"], "created": item["created"],
                      "kind": selection.kind, "count": len(selection.selections)})
    return {"items": sorted(items, key=lambda x: x["created"], reverse=True)}


def _local(run_dir, user):
    root, owner, project = reg._authorize(reg.Source(Path(run_dir), "saved", []), user)
    node = config.identity()
    jid = config.catalog_job_id(node, f"{root.parent.name}/{root.name}", reg.ingest._read(root / "metadata.json"),
                                reg.ingest._read(root / "molecular_design_studio.json"))
    return root, {"node": node, "job": jid, "owner": owner, "project": project}


def save(plan, user, name, token):
    from .result_continuation import current

    source = plan.source
    selected = peer.selection_query(source)
    if not isinstance(name, str) or not name.strip():
        raise ValueError("Name your selection.")
    if source.peer:
        revision = plan.revision
    else:
        _, origin = _local(source.run_dir, user)
        current(source, plan.revision, user)
        revision = peer.selection_revision(origin, plan, selected)
    query = peer.Query(**selected.model_dump(exclude={"revision", "save_as"}), revision=revision, save_as=name)
    result = (_request(source.peer, user, token, query) if source.peer else remember(user, origin, query))
    if result.get("saved") != revision:
        raise ValueError("The selection could not be saved. Refresh the results.")


def _request(job, user, token, query):
    peer._check_actor(job, user)
    return peer._request(job, query, token)


def access(run_dir, job, user, token, *, revision=None, forget=False):
    """List, reopen or forget only this account's selections for the exact authorized job."""
    query = peer.Query(kind="saved", revision=revision, forget=forget)
    if job:
        result = _request(job, user, token, query)
    else:
        root, origin = _local(run_dir, user)
        result = lookup(user, origin, query)
    if not revision:
        return result["items"]
    if forget:
        if result.get("forgotten") != revision:
            raise ValueError("Could not remove the selection.")
        return
    selected = peer.Query.model_validate(result["selection"])
    if selected.revision != revision or selected.inputs or selected.save_as or not selected.selections:
        raise ValueError("Reopen the original result to verify these records.")
    if job:
        return peer.review(reg.Source(None, selected.kind, [], job, selected), user, token, revision)
    rows = peer._rows(root, selected, user)
    plan = reg.review(reg.Source(root, selected.kind, rows), user)
    if peer.selection_revision(origin, plan, selected) != revision:
        raise ValueError("The selected records changed. Review them again before continuing.")
    return plan
