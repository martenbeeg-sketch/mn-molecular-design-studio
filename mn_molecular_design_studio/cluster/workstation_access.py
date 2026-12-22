"""Admission to Studio computers, independent of result and project permissions.

Only an administrator or a pull from a configured, authenticated peer writes
this document. Atomic replacement gives queue readers a consistent snapshot.
"""
from __future__ import annotations

import fcntl
import json
import logging
from contextlib import contextmanager
from pathlib import Path

from . import config

log = logging.getLogger(__name__)
DENIED = "This computer is paused or unavailable to your account. Ask an administrator to check Workstation access."


class Conflict(ValueError):
    pass


def _path() -> Path:
    return config.home() / "workstation-access.json"


@contextmanager
def _edit():
    with _path().with_suffix(".lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def _strings(items):
    return (isinstance(items, list) and all(isinstance(s, str) and 0 < len(s) <= 128 for s in items)
            and len(set(items)) == len(items))


def validate(value):
    if (not isinstance(value, dict) or set(value) != {"version", "author", "groups", "rules"}
            or type(value["version"]) is not int or not 1 <= value["version"] < 2**62
            or not isinstance(value["author"], str) or not value["author"]
            or not isinstance(value["groups"], dict) or not isinstance(value["rules"], dict)
            or len(value["groups"]) > 128 or len(value["rules"]) > 1024
            or len(json.dumps(value)) > 512_000):
        raise ValueError("Invalid workstation access document.")
    groups = value["groups"]
    for name, members in groups.items():
        if (not isinstance(name, str) or not 1 <= len(name) <= 60 or name != name.strip()
                or not name.isprintable() or not _strings(members)):
            raise ValueError("Use a unique group name of up to 60 characters and valid account IDs.")
    if len({s.casefold() for s in groups}) != len(groups):
        raise ValueError("Group names must be unique.")
    for node, rule in value["rules"].items():
        if (not isinstance(node, str) or not node or not isinstance(rule, dict)
                or set(rule) - {"enabled", "groups", "paused_gpu_ids", "excluded_users"}
                or "groups" not in rule or type(rule.get("enabled")) is not bool):
            raise ValueError("Choose whether each workstation may accept jobs.")
        if not _strings(rule.get("excluded_users", [])):
            raise ValueError("Choose each excluded Studio account only once.")
        paused = rule.get("paused_gpu_ids", [])
        if (not isinstance(paused, list) or len(paused) > 128
                or any(type(slot) is not int or not 0 <= slot < 65536 for slot in paused)
                or len(set(paused)) != len(paused)):
            raise ValueError("Select each paused GPU by its reported device index.")
        selected = rule["groups"]
        if selected is not None and (not _strings(selected) or not set(selected) <= groups.keys()):
            raise ValueError("A workstation refers to an unknown group.")
        if selected == [] and rule["enabled"]:
            raise ValueError("Select at least one group, allow everyone, or pause this computer.")
    return value


def read():
    try:
        return validate(json.loads(_path().read_text(encoding="utf-8")))
    except FileNotFoundError:
        # Preserve the existing pool until the first administrator save.
        return {"version": 0, "author": "", "groups": {}, "rules": {}}
    except (OSError, ValueError, TypeError) as exc:
        # Never silently revert a damaged policy to an unrestricted pool.
        raise PermissionError("Workstation access settings are unreadable. New compute is blocked.") from exc


def revision(policy):
    return f"{policy['version']}@{policy['author']}"


def rule_for(policy, node_id):
    return policy["rules"].get(node_id, {"enabled": not policy["version"], "groups": None})


def gpu_inventory(node):
    resources = node.get("snapshot", {}).get("resources") or {}
    devices = resources.get("gpus") or resources.get("free_gpus") or []
    return {int(g["gpu_id"]): str(g.get("name") or g.get("model") or "")
            for g in devices if isinstance(g, dict) and str(g.get("gpu_id", "")).isascii()
            and str(g.get("gpu_id", "")).isdecimal()}


def paused_ids(policy, node_id):
    return set(rule_for(policy, node_id).get("paused_gpu_ids", []))


def local_limits():
    """None suspends claims, an empty tuple leaves all devices available."""
    settings = config.load()
    if not settings["accept_jobs"]:
        return None
    if settings["mode"] == "disabled":
        return ()
    rule = rule_for(read(), config.identity())
    if not rule["enabled"]:
        return None
    return tuple(sorted(rule.get("paused_gpu_ids", [])))


def paused_for_request(policy, node, needs):
    paused = paused_ids(policy, node["id"])
    if not paused:
        return False
    if needs.get("all_gpus"):
        return True
    requested = {int(g) for g in needs.get("gpu_ids", [])}
    available = set(gpu_inventory(node)) - paused
    if requested:
        available &= requested
    return len(available) < int(needs.get("gpu_count", len(requested)))


def mask_devices(policy, node):
    """Filter a copy, preserving the agent's original inventory and reservations."""
    paused = paused_ids(policy, node["id"])
    if not paused:
        return node
    snapshot = node["snapshot"]
    resources = snapshot.get("resources") or {}
    free = [g for g in resources.get("free_gpus", []) if int(g["gpu_id"]) not in paused]
    return dict(node, snapshot=dict(snapshot, resources=dict(resources, free_gpus=free)))


def permits(policy, node_id, owner_id):
    rule = rule_for(policy, node_id)
    if owner_id in rule.get("excluded_users", ()):
        return False
    return rule["enabled"] and (rule["groups"] is None or any(
        owner_id in policy["groups"][group] for group in rule["groups"]
    ))


def synced(policy, node):
    return (not policy["version"] or node["id"] == config.identity()
            or node["snapshot"].get("access_revision") == revision(policy))


def require_local(owner_id):
    settings = config.load()
    if not settings["accept_jobs"]:
        raise PermissionError(DENIED)
    if settings["mode"] != "disabled" and not permits(read(), config.identity(), owner_id):
        raise PermissionError(DENIED)


def activity(node):
    # Load and admission are independent: a paused workstation can still be busy.
    if node.get("availability") != "online":
        return "Unknown"
    snapshot = node.get("snapshot") or {}
    resources = snapshot.get("resources")
    if not isinstance(resources, dict):
        resources = {}
    if snapshot.get("scheduler_online") is False:
        return "Scheduler offline"
    devices, free = resources.get("gpus"), resources.get("free_gpus")
    detected = len(devices) if isinstance(devices, list) else 0
    allocated = max(0, detected - len(free)) if isinstance(free, list) else None
    cpu = resources.get("cpu_free")
    gpu_load = isinstance(devices, list) and any(
        isinstance(g, dict) and isinstance(g.get("utilization_percent"), (int, float))
        and g["utilization_percent"] >= 10 for g in devices
    )
    load, threads = resources.get("host_load_1m"), resources.get("host_threads")
    host_busy = (isinstance(load, (int, float)) and isinstance(threads, int)
                 and threads > 0 and load >= 0.8 * threads)
    total = resources.get("cpu_total")
    reduced_cpu = isinstance(total, (int, float)) and isinstance(cpu, (int, float)) and cpu < total
    if (node.get("active_jobs") or node.get("reserved") or allocated or cpu == 0 or reduced_cpu
            or resources.get("reservations") or gpu_load or host_busy):
        return "Busy"
    if (not isinstance(cpu, (int, float)) or (detected and allocated is None)
            or snapshot.get("scheduler_online") is not True):
        return "Unknown"
    return "Idle"


def describe(nodes, users):
    policy = read()
    return {
        "revision": revision(policy), "groups": policy["groups"],
        "accounts": [{"id": u["id"], "username": u["username"], "disabled": bool(u.get("disabled"))}
                     for u in users],
        "computers": [{"id": n["id"], "name": n["name"], "synced": synced(policy, n),
                       "disabled": bool(n.get("disabled")),
                       "devices": [{"id": slot, "name": label} for slot, label in sorted(gpu_inventory(n).items())],
                       **rule_for(policy, n["id"])} for n in nodes],
    }


def save(payload, nodes, users, actor_id):
    if set(payload) != {"revision", "groups", "rules"}:
        raise ValueError("Send the saved revision, groups and workstation rules.")
    with _edit():
        previous = read()
        if payload["revision"] != revision(previous):
            raise Conflict("Another administrator changed workstation access. Reload before saving.")
        policy = validate({"version": previous["version"] + 1, "author": config.identity(),
                           "groups": payload["groups"], "rules": payload["rules"]})
        if policy["rules"].keys() != {n["id"] for n in nodes}:
            raise Conflict("The enrolled computers changed. Reload before saving.")
        accounts = {u["id"] for u in users if not u.get("disabled")}
        for node in nodes:
            key = node["id"]
            old_exclusions = rule_for(previous, key).get("excluded_users", [])
            rule = policy["rules"][key]
            if old_exclusions and "excluded_users" not in rule:
                raise Conflict("Reload access before changing individual computer restrictions.")
            if not set(rule.get("excluded_users", [])) <= accounts | set(old_exclusions):
                raise ValueError("Only active Studio accounts can receive a new computer restriction.")
            if rule.get("excluded_users") == []:
                # Avoid keeping an empty extension on workstations without individual restrictions.
                rule.pop("excluded_users")
            # Keep withdrawn devices paused through temporary inventory loss.
            previous_pauses = paused_ids(previous, key)
            if previous_pauses and "paused_gpu_ids" not in policy["rules"][key]:
                raise Conflict("Reload workstation access before changing GPU permissions.")
            if not paused_ids(policy, key) <= set(gpu_inventory(node)) | previous_pauses:
                raise Conflict("The GPU inventory changed. Reload workstation access.")
        for name, members in policy["groups"].items():
            if not set(members) <= accounts | set(previous["groups"].get(name, [])):
                raise ValueError("Only active Studio accounts can be added to a group.")
        config.atomic_json(_path(), policy)
        log.info("Administrator %s saved workstation access %s", actor_id, revision(policy))
    return revision(policy)


def sync_response(snapshot):
    """Reply only to upgraded agents. Group membership never goes into /nodes."""
    if "access_revision" not in snapshot:
        return {}
    policy = read()
    if policy["version"] and revision(policy) != snapshot["access_revision"]:
        return {"workstation_access": policy}
    return {}


def receive(response):
    """Pull over the existing trusted link. Newer edits win, with stable tie breaking."""
    if "workstation_access" not in response:
        return False
    incoming = validate(response["workstation_access"])
    settings = config.load()
    if settings["mode"] == "peer":
        trusted = {config.identity(), *(peer["id"] for peer in settings.get("peers", []))}
        if incoming["author"] not in trusted or response.get("node_id") not in trusted:
            raise PermissionError("Unknown workstation access authority.")
    elif settings["mode"] != "worker" or response.get("server_node_id") != incoming["author"]:
        raise PermissionError("Unexpected workstation access authority.")
    with _edit():
        previous = read()
        if (incoming["version"], incoming["author"]) <= (previous["version"], previous["author"]):
            return False
        config.atomic_json(_path(), incoming)
        log.info("Received workstation access revision %s", revision(incoming))
        return True


def _worker_specs(value):
    """Check direct worker lists as well as the scheduler's parent computer."""
    if isinstance(value, dict):
        for key, child in value.items():
            if key == "worker_nodes":
                if not isinstance(child, list):
                    raise ValueError("Invalid worker list.")
                for worker in child:
                    if not isinstance(worker, dict) or not isinstance(worker.get("node_id"), str):
                        raise ValueError("Invalid worker identity.")
                    yield worker
            elif isinstance(child, (list, dict)):
                yield from _worker_specs(child)
    elif isinstance(value, list):
        for item in value:
            yield from _worker_specs(item)


def require_workers(payload, owner_id):
    workers = list(_worker_specs(payload))
    if not workers:
        return
    requested = {worker["node_id"] for worker in workers}
    if config.enabled():
        policy = read()
        for worker in workers:
            paused = paused_ids(policy, worker["node_id"])
            devices = worker.get("gpu_devices") or [worker.get("gpu_device")]
            if paused and any(str(g) in {"all", "auto", *map(str, paused)} for g in devices):
                raise PermissionError("A saved GPU is paused. Refresh this step before submitting.")
    local = config.identity()
    if local in requested:
        require_local(owner_id)
        requested.remove(local)
    if requested:
        from .store import Store
        if not config.enabled():
            raise PermissionError(DENIED)
        allowed = {n["id"] for n in Store().workstation_reports(owner_id)
                   if usable(n)}
        if not requested <= allowed:
            raise PermissionError("A saved worker is offline or restricted. Refresh this step before submitting.")


def usable(node):
    """Direct workers must be enrolled, reachable, allowed and accepting jobs."""
    snapshot = node.get("snapshot") or {}
    return (not node.get("disabled") and node.get("availability") == "online"
            and node.get("permitted") and node.get("access_current")
            and snapshot.get("accept_jobs") and snapshot.get("scheduler_online"))


def automatic_settings(settings):
    """Retire saved per-computer pins without modifying the saved definition."""
    settings.pop("workstation_pool", None)
    settings.pop("workstation_batches", None)
    settings["placement"] = "auto" if config.enabled() else "local"


def automatic_graph(graph):
    from copy import deepcopy
    graph = deepcopy(graph)
    if not isinstance(graph, dict):
        return graph
    if isinstance(graph.get("candidate_execution"), dict):
        automatic_settings(graph["candidate_execution"])
    shared = graph.get("shared_campaign")
    if isinstance(shared, dict) and "workstation_selection" in shared:
        shared["workstation_selection"] = "auto"
    if not isinstance(graph.get("nodes"), list):
        return graph
    for node in graph["nodes"]:
        data = node.get("data") if isinstance(node, dict) else None
        if not isinstance(data, dict):
            continue
        if isinstance(data.get("execution"), dict):
            automatic_settings(data["execution"])
        params = data.get("params")
        if isinstance(params, dict) and "workstation_selection" in params:
            params["workstation_selection"] = "auto"
    return graph


def require_automatic(placement, user):
    if user.get("role") != "admin" and placement not in ("auto", None):
        raise PermissionError("Studio assigns the workstation automatically. Remove the manual placement.")
