"""Metadata-only project inventory and non-destructive cleanup plans."""

from collections import Counter
from datetime import datetime, timezone

from mn_molecular_design_studio.cluster import result_history
from mn_molecular_design_studio.logical_runs import apply_operation_links, group_runs


TERMINAL_STATUSES = frozenset({"completed", "succeeded", "failed", "cancelled", "canceled"})


def load_project_jobs(local_search, *, remote_catalog=None, local_node_id="", local_node_name=""):
    page = local_search(limit=1000, include_hidden=True)
    local = list(page["items"])
    incomplete = False
    while len(local) < page["total"]:
        more = local_search(limit=1000, offset=len(local), include_hidden=True)
        if more["total"] != page["total"] or not more["items"]:
            incomplete = True
            break
        local.extend(more["items"])
    if len(local) != page["total"] or len({execution_identity(row) for row in local}) != len(local):
        incomplete = True

    remote, offline = remote_catalog() if remote_catalog else ({"items": [], "total": 0}, False)
    merged = {execution_identity(row): dict(row) for row in remote["items"]}
    conflict = len(merged) != len(remote["items"])
    if offline:
        for record in merged.values():
            record["availability"] = "cached"
    pending = {row["cluster_job_id"]: key for key, row in merged.items()
               if row.get("cluster_job_id") and not row.get("run_id")}
    for original in local:
        row = dict(original, node_id=local_node_id, node_name=local_node_name)
        identity = execution_identity(row)
        # A cached submission can predate assignment of its local run ID.
        key = pending.get(row.get("cluster_job_id"), identity)
        cached = merged.pop(key, {})
        if cached and (any(str(row.get(k) or "") != str(cached.get(k) or "") for k in ("project_id", "owner_id"))
                       or (cached.get("node_id") and cached["node_id"] != local_node_id)
                       or (row.get("cluster_job_id") and cached.get("cluster_job_id")
                           and row["cluster_job_id"] != cached["cluster_job_id"])):
            # Never attach another scope's metadata or action IDs to a local job.
            conflict = True
            cached = {}
        # Match My Results when a run reappears locally after a missing-files report.
        combined = cached | row
        if not row.get("cluster_job_id") and cached.get("cluster_job_id"):
            combined["cluster_job_id"] = cached["cluster_job_id"]
        combined["availability"] = row.get("availability") or "online"
        combined["data_state"] = row.get("data_state") or "present"
        if combined["data_state"] == "present":
            combined.pop("migration_target", None)
            combined.pop("history_label", None)
        merged[identity] = combined
    remote_incomplete = offline or len(remote["items"]) != remote["total"]
    return {
        "jobs": apply_operation_links(merged.values()),
        "stale": incomplete or remote_incomplete or conflict,
        "local_node_name": local_node_name, "cluster_enabled": remote_catalog is not None,
        "local_incomplete": incomplete, "remote_incomplete": remote_incomplete, "conflict": conflict,
        "synchronized_at": remote.get("synchronized_at"),
        "cache_write_failed": bool(remote.get("cache_write_failed")),
    }


def execution_identity(row):
    return (str(row.get("node_id") or ""), str(row.get("task_group") or ""),
            str(row.get("run_id") or row.get("cluster_job_id") or ""))


def _activity(project, rows, all_runs):
    """Match the current Results view without narrowing the cleanup inventory."""
    history = Counter()
    current = []
    for row in rows:
        kind = "Hidden" if row.get("hidden") else result_history.category(row)
        if kind != "Current":
            history[kind] += 1
        elif not row.get("capacity_parent") and (row.get("run_id") or row.get("cluster_job_id")):
            current.append(row)
    runs = all_runs if len(current) == len(rows) else group_runs(current)
    return {
        "logical_runs": runs, "jobs": current, "history": history,
        "updated_at": max([str(project.get("created_at") or ""), str(project.get("updated_at") or ""),
                           *[str(row.get("updated_at") or row.get("completed_at") or row.get("created_at") or "")
                             for row in current]]),
    }


def collection_inventory(project_ids, collections):
    """Count owned collections separately from datasets linked only by reference."""
    index = {pid: {"collections": [], "protected": []} for pid in project_ids}
    for record in collections:
        pid = str(record.get("project_id") or "")
        if pid in index:
            group = dict(record)
            index[pid]["collections"].append(group)
            if (group.get("origin") or {}).get("type") != "job":
                index[pid]["protected"].append(group)
    return index


def project_inventory(projects, jobs, collections):
    inventory = {}
    projects = {str(project["id"]): project for project in projects}
    executions = {pid: {} for pid in projects}
    for row in jobs:
        pid = str(row.get("project_id") or "")
        if pid in executions:
            executions[pid][execution_identity(row)] = dict(row)
    groups = collection_inventory(projects, collections)
    for project_id, project in projects.items():
        rows = list(executions[project_id].values())
        finished = [row for row in rows if str(row.get("status") or "").casefold() in TERMINAL_STATUSES]
        runs = group_runs([dict(row, hidden=False) for row in rows])
        inventory[project_id] = {
            "project": dict(project), "jobs": rows, **groups[project_id],
            "activity": _activity(project, rows, runs),
            "runs": len(runs), "logical_runs": runs, "finished": finished,
            "blocked": [row for row in rows if str(row.get("status") or "").casefold() not in TERMINAL_STATUSES],
            "updated_at": max([str(project.get("created_at") or ""), str(project.get("updated_at") or ""),
                               *[str(row.get("updated_at") or row.get("completed_at") or row.get("created_at") or "") for row in rows]]),
        }
    return inventory


def cleanup_plan(item, *, catalog_stale=True):
    def reference(row):
        return {key: row.get(key) for key in (
            "cluster_job_id", "node_id", "node_name", "task_group", "run_id",
            "project_id", "owner_id", "status", "campaign_name", "hidden",
        )}

    return {
        "schema": "studio-project-cleanup-review-v1", "destructive": False,
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "catalog_complete": not catalog_stale,
        "project": {key: item["project"].get(key) for key in ("id", "name")},
        "finished_executions_to_review": [reference(row) for row in item["finished"]],
        "blocked_executions": [reference(row) for row in item["blocked"]],
        "protected_collections": [{key: row.get(key) for key in ("id", "name", "molecule_count")}
                                  for row in item["protected"]],
        "policy": {
            "automatic_selection_or_deletion": False,
            "preserve_imports_and_explicit_saved_selections": True,
            "preserve_project_metadata": True,
            "revalidate_permissions_and_finished_state_at_purge": True,
            "backup_required_before_purge": True,
            "folder_deletion_alone_does_not_remove_sql_or_peer_records": True,
        },
    }
