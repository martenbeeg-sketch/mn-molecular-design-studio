"""On-demand Settings checks. No catalog indexing, queue scans or account details in reports."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import hashlib
import json
import sqlite3

from . import release
from .cluster import config, tool_presets, transport, workstation_access
from .job_catalog import catalog_path
from .runtime import app_home


def _count(path, statement):
    if not path.is_file():
        return None
    try:
        with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True, timeout=.25)) as db:
            return db.execute(statement).fetchone()[0]
    except (OSError, sqlite3.Error):
        return None


def _accounts(path):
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
            return sum(1 for w in workers if isinstance(w, dict) and w.get("online") and w.get("app_id") == APP_ID)
    except (ImportError, OSError, RuntimeError, ValueError, KeyError, TypeError):
        pass
    return None


def local_report():
    current = config.load()
    database = app_home() / "database"
    shared = current["mode"] in ("peer", "coordinator")
    try:
        access = workstation_access.revision(workstation_access.read())
    except PermissionError:
        access = None
    return {
        **release.release_info(), **_accounts(database / "user_access.sqlite3"),
        "workers": _workers(), "access": access, "presets": tool_presets.advertised_revision(),
        "sharing": current["share_molecular_database"],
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
    try:
        data = transport.request("/api/v1/health", base_url=url, timeout=1)
        if isinstance(data, dict) and data.get("app") == "mn-molecular-design-studio" and data.get("status") == "ok":
            return data
    except (OSError, RuntimeError, ValueError, KeyError, TypeError):
        pass
    return {}


def snapshot(current, api_url):
    peers = current["peers"] if current["mode"] == "peer" else []
    # One slow host must not hold up the checks for all other hosts.
    with ThreadPoolExecutor(max_workers=8) as pool:
        api = pool.submit(api_report, api_url)
        reports = pool.map(_peer, peers)
        rows = [dict(local_report(), name=config.display_name(current["name"]))]
        rows.extend(dict(data, name=config.display_name(peer.get("name") or peer["id"]))
                    for peer, data in zip(peers, reports))
        return rows, api.result()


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
    missing = total - len(checked)
    return {
        "Workstations": (f"{online} of {total} online",
                         "Peer report missing" if missing else
                         "Local API unavailable" if not api else "Computer status and access rules", online < total),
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
                     else "Checks incomplete" if not complete else "Versions match",
                     "Studio, API and diagnostics", not api_match or not versions or not complete),
    }
