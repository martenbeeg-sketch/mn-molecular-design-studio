"""Read the links for an authorized calculation without loading its artifacts or the browser index."""
from dataclasses import dataclass, field
import json
import socket

from . import database_browser, dataset_access, datasets
from .molecular_database_visibility import is_unreviewed_screening_shortlist


def job_key(node, task, run_id, owner, project):
    return database_browser._reference_key((node, task, run_id, owner, project or ""))


def plan_key(database, plan):
    if peer := plan.source.peer:
        task, run_id = peer.reference.split("/")
        return job_key(peer.node, task, run_id, peer.owner, peer.project)
    root = plan.source.run_dir
    return job_key(database_browser.library_node(database), root.parent.name, root.name, plan.owner, plan.project)


@dataclass
class Links:
    collections: dict = field(default_factory=dict)
    inputs: dict = field(default_factory=dict)
    indexed: bool = False
    evaluated: bool = False
    analysis: bool = False


def _evidence(connection, task, run_id, local):
    # Group origins alone are ambiguous for automatic collections shared by many runs.
    # Reduce even very large runs to unique source identities in SQLite.
    yield from connection.execute("""
        SELECT DISTINCT group_id,
            coalesce(json_extract(context,'$._replica_node'),json_extract(context,'$.source_node'),
                     json_extract(context,'$.source_node_id')) AS node,
            coalesce(json_extract(context,'$.workstation'),json_extract(context,'$.source_workstation')) AS host,
            json_extract(context,'$.result_analysis') IS NOT NULL OR namespace LIKE 'md.%' AS analysis
        FROM molecule_observations WHERE run_id=? AND json_extract(context,'$.task_group')=?
        AND json_extract(context,'$.input_role') IS NULL
    """, (run_id, task))
    # Older explicitly collected records may have no observation or registration receipt.
    yield from connection.execute("""
        SELECT DISTINCT group_id,
            coalesce(json_extract(provenance,'$._replica_node'),json_extract(provenance,'$.source_node')) AS node,
            coalesce(json_extract(provenance,'$.workstation'),json_extract(provenance,'$.source_workstation')) AS host,
            0 AS analysis
        FROM molecule_sources WHERE json_extract(provenance,'$.saved_selection')=1
        AND json_extract(provenance,'$.run_id')=? AND json_extract(provenance,'$.task_group')=?
    """, (run_id, task))
    if local:
        prefix = f"{socket.gethostname()}/{task}/{run_id}"
        yield from connection.execute("""
            SELECT DISTINCT group_id, NULL AS node, ? AS host, 0 AS analysis
            FROM molecule_sources WHERE source_key>=? AND source_key<?
            AND json_extract(provenance,'$.input_role') IS NULL
            AND json_extract(provenance,'$.candidate_id') IS NOT NULL
        """, (socket.gethostname(), prefix + ":", prefix + ";"))


def _on_node(row, replica, node, local):
    recorded = row["node"] or replica
    if recorded:
        return recorded == node
    return node == local and row["host"] in ("", None, socket.gethostname())


def inspect(database, user, task, run_id, owner, project="", *, node=None):
    """Match saved work only on its actual workstation and within the current viewer's grants."""
    from .auth import accessible_project_ids

    found = Links()
    if not owner or not user.get("id") or user.get("disabled") or not database.path.is_file():
        return found
    projects = None if user.get("role") == "admin" else set(accessible_project_ids(user))
    local = database_browser.library_node(database)
    node = node or local
    key = job_key(node, task, run_id, owner, project)
    source_keys = set()
    derived = {}
    with database.connection() as conn:
        evidence = {}
        for row in _evidence(conn, task, run_id, node == local):
            evidence.setdefault(row["group_id"], []).append(row)
        rows = conn.execute("""
            SELECT g.* FROM molecule_groups g WHERE
              (g.id IN (SELECT value FROM json_each(?))
               OR json_extract(g.origin,'$.dataset_registration.source_kind')='results'
               OR (json_extract(g.origin,'$.run_id')=? AND json_extract(g.origin,'$.task_group')=?))
              AND EXISTS(SELECT 1 FROM molecule_members m WHERE m.group_id=g.id)
            ORDER BY g.updated_at DESC,g.id
        """, (json.dumps(list(evidence)), run_id, task))
        for row in rows:
            group = dict(row)
            origin = group["origin"] = json.loads(row["origin"])
            gid = group["id"]
            if not dataset_access.can_read(group, user, projects) or database._is_smoke_test_group(group):
                continue
            # MD measurements can live on the original input membership. Check both roles.
            if datasets.is_input_dataset(group):
                if group["owner_id"] == user["id"] or dataset_access.audience(group)[0] != "personal":
                    derived[gid] = (group["name"], datasets.registration(group))
            if (group["project_id"] or "") != (project or ""):
                continue
            replica = origin.get("_replica_node")
            receipt = origin.get("result_registration") or {}
            direct = (receipt and origin.get("owner_id") == owner and origin.get("task_group") == task
                      and origin.get("run_id") == run_id and (origin.get("project_id") or "") == (project or "")
                      and (replica == node if replica else
                           node == local and origin.get("source_workstation") == socket.gethostname()))
            matches = [r for r in evidence.get(gid, ()) if _on_node(r, replica, node, local)]
            if receipt and not direct:
                # A linked post-analysis can originate elsewhere. A different workstation's
                # receipt for the primary calculation must never be treated as local.
                matches = [r for r in matches if r["analysis"]]
            if not direct and not (matches and (origin.get("owner_id") or group["owner_id"]) == owner):
                continue
            kind = database._collection_kind(group)
            if kind not in {"curated", "generated", "reference"} or is_unreviewed_screening_shortlist(group):
                found.indexed = True
                continue
            found.collections[gid] = (group["name"], receipt if direct else {})
            found.evaluated |= bool(direct and receipt.get("evaluation"))
            found.analysis |= bool((direct and receipt.get("analyses")) or any(r["analysis"] for r in matches))
            source_key = job_key(node, task, run_id, group["owner_id"], project)
            source_keys.add(datasets.result_source_key(source_key, origin.get("_replica_group") or gid))
    for gid, (name, registration) in derived.items():
        if registration.get("source_job") == key or source_keys.intersection(registration.get("result_sources", [])):
            found.inputs[gid] = name
    return found


def source_reference(database, user, key, token):
    """Resolve the opaque dataset link on demand against jobs visible to this account."""
    from . import auth, job_catalog
    from .cluster import config

    if not key or not user.get("id") or user.get("disabled"):
        return
    local = database_browser.library_node(database)
    scope = dict(access_owner_id=user["id"], accessible_project_ids=auth.accessible_project_ids(user),
                 access_admin=user.get("role") == "admin")
    offset = 0
    while True:
        page = job_catalog.search_jobs(**scope, limit=500, offset=offset)
        for row in page["items"]:
            task, run_id = row["task_group"], row["run_id"]
            if job_key(local, task, run_id, row.get("owner_id"), row.get("project_id")) == key:
                return f"{task}/{run_id}"
        offset += len(page["items"])
        if not page["items"] or offset >= page["total"]:
            break
    if config.is_peer() and token:
        from .cluster.ui import catalog

        page, stale = catalog(user, token)
        if not stale:
            for row in page["items"]:
                if (row.get("node_id") != local and row.get("cluster_job_id")
                        and job_key(row["node_id"], row.get("task_group"), row.get("run_id"),
                                    row.get("owner_id"), row.get("project_id")) == key):
                    return "cluster:" + row["cluster_job_id"]
