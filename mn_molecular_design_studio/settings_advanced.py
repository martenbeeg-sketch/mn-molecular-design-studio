"""Configuration checks and a deliberately small, shareable support report."""

import json
from pathlib import Path
import re

from . import calculation_defaults, release, settings_health, settings_storage
from .cluster import config
from .service_address import service_address


def build_status(local, report):
    if not report or report.keys() <= {"name"}:
        return "Unavailable"
    if not report.get("code_revision") or "studio_revision" not in report:
        return "Unverified"
    return "Match" if all(report[k] == local[k] for k in ("studio_revision", "code_revision")) else "Differs"


def version(report):
    revision = report.get("studio_revision") or report.get("code_revision")
    return revision[:12] if isinstance(revision, str) and re.fullmatch("[0-9a-f]{12,64}", revision) else "Unknown"


def comparison(reports, api):
    local = reports[0]
    for index, row in enumerate(reports):
        count = row.get("workers")
        state = row.get("worker_paths")
        if state not in ("Match", "Paths differ", "Incomplete labels", "No scheduler report", "No online workers"):
            state = "Unverified"
        agent = row.get("agent")
        if agent not in ("Recent", "Standalone", "Stale", "Wrong workstation", "Check clock"):
            agent = "No report"
        yield {"Computer": row["name"], "Build": version(row if index else api), "Agent": agent,
               "Version": build_status(local, row if index else api),
               "Workers": count if type(count) is int and count >= 0 else None,
               "Worker folders": state}


def checks(home, current, api_url):
    """Report invalid defaults even when the normal runtime has safe fallbacks."""
    checks = {}
    for path, label in ((home / "settings.json", "Studio settings"), (config.home() / "config.json", "Connection settings")):
        try:
            raw = json.loads(path.read_text(encoding="utf-8"))
            if not isinstance(raw, dict):
                raise ValueError()
            if label == "Studio settings":
                calculation_defaults.load(home)
                if "api_base_url" in raw:
                    service_address(raw["api_base_url"])
                days = raw.get("catalog_highlight_days", 30)
                if type(days) is not int or not 1 <= days <= 365:
                    raise ValueError()
                if any(k in raw and (not isinstance(raw[k], str) or not Path(raw[k]).expanduser().is_absolute())
                       for k in settings_storage.FOLDERS):
                    raise ValueError()
            else:
                config.validated(current)
            checks[label] = "Valid"
        except FileNotFoundError:
            checks[label] = "Built-in defaults"
        except (OSError, RuntimeError, TypeError, ValueError, OverflowError):
            checks[label] = "Review file"
    try:
        service_address(api_url)
        checks["Effective API address"] = "Valid"
    except ValueError:
        checks["Effective API address"] = "Invalid"
    if current["mode"] in ("worker", "peer"):
        checks["Workstation enrollment"] = "Configured" if current.get("node_token") else "Missing credential"
    if current["mode"] == "peer" and not current["peers"]:
        checks["Peer list"] = "No peers configured"
    return checks


def support_report(rows, api, checks, workshop):
    """Allowlist summary fields. Never include machine names, URLs, paths or access data."""
    return {
        "entry": "Workshop" if workshop else "Studio",
        "api_build": version(api), "configuration": checks,
        "workstations": [
            {"Computer": "This computer" if i == 0 else f"Peer {i}",
             **{k: row[k] for k in ("Build", "Agent", "Version", "Workers", "Worker folders")}}
            for i, row in enumerate(rows)
        ],
    }


def save_address(home, saved, requested):
    """Recheck the proposed origin at save time and preserve unrelated local settings."""
    address = service_address(requested)
    if build_status(release.release_info(), settings_health.api_report(address)) != "Match":
        raise ValueError("The workflow API did not confirm the same Studio build. Test the address again.")
    settings_storage.update_settings(home, {"api_base_url": address}, saved={"api_base_url": saved})
