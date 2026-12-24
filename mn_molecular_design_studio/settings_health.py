"""On-demand Settings checks. No catalog indexing, queue scans or account details in reports."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import hashlib
import json
import os
from http.client import HTTPException, HTTPConnection, HTTPSConnection
from urllib.parse import urlsplit
import sqlite3
import time

from . import release
from .cluster import config, tool_presets, transport, workstation_access
from .job_catalog import catalog_path
from .runtime import app_home, runs_root
from .service_address import service_address


def _count(path, statement):
    if not path.is_file():
        return None
    try:
        with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True, timeout=.25)) as db:
            return db.execute(statement).fetchone()[0]
    except (OSError, sqlite3.Error):
        return None


def _accounts(path):
    from . import workshop_identity
    if workshop_identity.enabled():
        path = path.with_name(workshop_identity.DATABASE)
    if not path.is_file():
        return {}
    try:
        with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True, timeout=.25)) as db:
            db.execute("BEGIN")
            people = db.execute("SELECT id, username, display_name, role, disabled, must_change_password "
                                "FROM users ORDER BY id").fetchall()
            grants = db.execute("SELECT project_id, user_id FROM project_memberships ORDER BY 1, 2").fetchall()
        digest = hashlib.sha256(json.dumps([people, grants]).encode()).hexdigest()
        return {"active": sum(not row[4] for row in people), "accounts": digest}
    except (OSError, sqlite3.Error):
        return {}


def _workers():
    from .engine.workflow_engine.core.central_scheduler import APP_ID, _client

    try:
        workers = _client(timeout=1).status()["workers"]
        if isinstance(workers, list):
            return [w for w in workers if isinstance(w, dict) and w.get("online") and w.get("app_id") == APP_ID]
    except (ImportError, OSError, RuntimeError, ValueError, KeyError, TypeError):
        pass
    return None


def worker_report(workers):
    """Compare local registrations here. Paths and worker IDs never leave this host."""
    if workers is None:
        return {"workers": None, "worker_paths": "No scheduler report"}
    expected = {"app_home": str(app_home()), "results_root": str(runs_root())}
    unknown = different = 0
    for worker in workers:
        labels = worker.get("labels")
        if not isinstance(labels, dict):
            unknown += 1
        elif any(isinstance(labels.get(k), str) and labels[k] and os.path.normpath(labels[k]) != path
                 for k, path in expected.items()):
            different += 1
        elif not all(isinstance(labels.get(k), str) and labels[k] for k in expected):
            unknown += 1
    state = ("No online workers" if not workers else "Paths differ" if different else
             "Incomplete labels" if unknown else "Match")
    return {"workers": len(workers), "worker_paths": state, "worker_mismatch": different, "worker_unknown": unknown}


def agent_state(current):
    if current["mode"] == "disabled":
        return "Standalone"
    try:
        report = json.loads((config.home() / "agent-status.json").read_text())
        if report["node_id"] != (config.home() / "node-id").read_text().strip():
            return "Wrong workstation"
        age = time.time() - report["last_heartbeat"]
        if age < -5:
            return "Check clock"
        return "Recent" if report.get("online") and age < 45 else "Stale"
    except (OSError, KeyError, TypeError, ValueError, OverflowError):
        return "No report"


def local_report():
    from .settings_storage import volume_report
    current = config.load()
    database = app_home() / "database"
    shared = current["mode"] in ("peer", "coordinator")
    try:
        access = workstation_access.revision(workstation_access.read())
    except PermissionError:
        access = None
    return {
        **release.release_info(), **_accounts(database / "user_access.sqlite3"),
        **worker_report(_workers()), "agent": agent_state(current), "access": access, "presets": tool_presets.advertised_revision(),
        "sharing": current["share_molecular_database"],
        "volumes": volume_report(app_home(), runs_root()),
        "jobs": _count(config.home() / "coordinator.sqlite3" if shared else catalog_path(),
                       "SELECT count(*) FROM jobs"),
        "structures": _count(database / "molecular_library.sqlite3", "SELECT count(*) FROM molecule_structures"),
        "collections": _count(database / "molecular_library.sqlite3", "SELECT count(*) FROM molecule_groups"),
        "conflicts": _count(config.home() / "replication.sqlite3", "SELECT count(*) FROM conflicts")
                     if current["mode"] == "peer" else None,
    }


def _peer(peer):
    try:
        data = transport.node_request("/peer/settings-health", base_url=peer["url"], timeout=2)
        if isinstance(data, dict) and data.get("node_id") == peer["id"] and data.get("code_revision"):
            return data
    except (OSError, RuntimeError, ValueError, KeyError, TypeError):
        pass
    return {}


def api_report(url):
    """Probe one explicit origin with no session, redirects or unbounded response."""
    try:
        parts = urlsplit(service_address(url))
        client = HTTPSConnection if parts.scheme == "https" else HTTPConnection
        with closing(client(parts.hostname, parts.port, timeout=2)) as connection:
            connection.request("GET", "/api/v1/health")
            response = connection.getresponse()
            if response.status != 200:
                return {}
            raw = response.read(32769)
            if len(raw) > 32768:
                return {}
            data = json.loads(raw)
        if (isinstance(data, dict) and data.get("app") == "mn-molecular-design-studio"
                and data.get("status") == "ok" and data.get("api_version") == "v1"):
            return data
    except (OSError, HTTPException, RuntimeError, ValueError, TypeError):
        pass
    return {}


def snapshot(current, api_url):
    invalid_peers = False
    try:
        peers = config.validated(current)["peers"] if current["mode"] == "peer" else []
    except (ValueError, KeyError, TypeError):
        # Do not try peer addresses from a malformed configuration.
        peers = []
        invalid_peers = True
    # One slow host must not hold up the checks for all other hosts.
    with ThreadPoolExecutor(max_workers=8) as pool:
        api = pool.submit(api_report, api_url)
        reports = pool.map(_peer, peers)
        rows = [dict(local_report(), name=config.display_name(current["name"]))]
        rows.extend(dict(data, name=config.display_name(peer.get("name") or peer["id"]))
                    for peer, data in zip(peers, reports))
        if invalid_peers:
            rows.append({"name": "Check peer configuration"})
        return rows, api.result()


def capacity(row):
    """Keep only recognised mount labels and numeric reports, including from older peers."""
    volumes = row.get("volumes")
    if not isinstance(volumes, list):
        return []
    out = []
    for volume in volumes:
        if not isinstance(volume, dict) or not isinstance(volume.get("locations"), list):
            continue
        names = [name for name in ("System", "Studio", "Results") if name in volume["locations"]]
        free = volume.get("free")
        if names and type(free) is int and free >= 0:
            out.append((names, free, volume.get("low") is True))
    return out


def summarize(rows, api, *, peer_mode):
    """Report partial coverage explicitly. Never add up replicated catalog rows."""
    local = rows[0]
    total = len(rows)
    online = sum(bool(r.get("code_revision")) for r in rows[1:]) + int(bool(api))
    checked = [r for r in rows if r.get("code_revision")]

    def matches(key):
        return bool(local.get(key)) and all(r.get(key) == local[key] for r in checked)

    def number(key, unit):
        value = local.get(key)
        return f"{value:,} {unit}" if type(value) is int else f"{unit.capitalize()} unavailable"

    api_match = api and all(api.get(k) == local[k] for k in ("studio_revision", "code_revision"))
    path_issues = any(r.get("worker_paths") in ("Paths differ", "Incomplete labels") for r in checked)
    versions = matches("code_revision") and all(r.get("studio_revision") == local["studio_revision"] for r in checked)
    accounts = matches("accounts") and matches("access")
    presets = matches("presets") and local.get("presets") != "unavailable"
    workers = [r.get("workers") for r in rows if type(r.get("workers")) is int]
    storage = [r for r in checked if not peer_mode or r.get("sharing")]
    counts = all(type(local.get(k)) is int for k in ("jobs", "structures"))
    complete = len(checked) == total
    storage_hint = number("structures", "structures")
    storage_issue = False
    if not complete:
        storage_hint += " · Incomplete reports"
        storage_issue = True
    elif len(storage) < len(checked):
        storage_hint += " · Sharing off"
        storage_issue = True
    elif peer_mode and any(r.get("conflicts") for r in checked):
        storage_hint += " · Sync conflicts"
        storage_issue = True
    elif any(r.get(k) != local.get(k) for r in storage for k in ("jobs", "structures", "collections")):
        storage_hint += " · Counts differ"
        storage_issue = True
    else:
        storage_hint += " · Local copy" if peer_mode else " · This computer"
    if any(low for row in checked for _, _, low in capacity(row)):
        storage_hint += " · Low space"
        storage_issue = True
    elif any("volumes" in row and {k for names, _, _ in capacity(row) for k in names}
             != {"System", "Studio", "Results"} for row in checked):
        storage_hint += " · Check storage"
        storage_issue = True
    agent_issue = any(r.get("agent") not in (None, "Recent", "Standalone") for r in checked)
    missing = total - len(checked)
    return {
        "Workstations": (f"{online} of {total} online",
                         "Peer report missing" if missing else
                         "Local API unavailable" if not api else "Check agent heartbeat" if agent_issue else
                         "Computer status and access rules", online < total or agent_issue),
        "People & permissions": (number("active", "active accounts"),
                                 "Check accounts and access rules" if not accounts else
                                 "Access comparison incomplete" if not complete else
                                 "Accounts and access match" if total > 1 else "Projects, menus and compute access",
                                 not accounts or not complete),
        "Tools & presets": ("Menus and nodes", "Check tool preset versions" if not presets else
                            "Preset comparison incomplete" if not complete else
                            "Shared presets match" if total > 1 else "Presets, categories and catalog",
                            not presets or not complete),
        "Calculation defaults": (f"{sum(workers)} Studio workers" if workers else "Scheduler unavailable",
                                 "Check scheduler connections" if len(workers) < total else
                                 "A computer has no workers" if 0 in workers else "Workers online · CPU defaults",
                                 len(workers) < total or 0 in workers),
        "Storage & synchronisation": (number("jobs", "shared records" if peer_mode else "catalog records"),
                                     storage_hint, not counts or storage_issue),
        "Advanced": ("API unavailable" if not api else "Versions differ" if not versions or not api_match
                     else "Checks incomplete" if not complete else "Worker paths" if path_issues else "Versions match",
                     "Check worker locations" if path_issues else "Studio, API and diagnostics",
                     not api_match or not versions or not complete or path_issues),
    }
