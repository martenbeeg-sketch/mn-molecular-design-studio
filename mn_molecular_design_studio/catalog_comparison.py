"""Read-only comparison of visible catalog entries across installed Studio UIs."""
from __future__ import annotations

from collections import Counter
import hashlib
import json
import re
import socket
from datetime import datetime
from pathlib import Path

from mn_molecular_design_studio.cluster import config

REPORT = "catalog-comparison.json"
_KINDS = ("Tile", "Node")


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def snapshot():
    """Expose display names and stable fingerprints, never configuration or job data."""
    from mn_molecular_design_studio.tool_connections import _tiles, editor_tool_catalog

    nodes = {key: row for key, row in editor_tool_catalog().items() if not row.get("hidden")}
    catalog = {"Node": {_digest(key): [row["label"], ""] for key, row in nodes.items()}, "Tile": {}}
    for row in _tiles():
        links = sorted(set(row["pipeline_operations"]) & nodes.keys())
        catalog["Tile"][_digest(row["id"])] = [row["title"], _digest(links)]
    return catalog


def read_report(path: Path):
    with path.open(encoding="utf-8") as handle:
        raw = handle.read(2_000_001)
    if len(raw) > 2_000_000:
        raise ValueError("Oversized catalog comparison")
    data = json.loads(raw)
    if not isinstance(data, dict) or data.get("schema") != 1:
        raise ValueError("Invalid catalog comparison")
    stations = data.get("stations")
    if (not isinstance(stations, dict) or not 1 <= len(stations) <= 64
            or not isinstance(data.get("reference"), str) or data["reference"] not in stations
            or not isinstance(data.get("captured"), str)
            or datetime.fromisoformat(data["captured"]).tzinfo is None):
        raise ValueError("Invalid catalog reference")
    for name, catalog in stations.items():
        if (not re.fullmatch(r"[a-z0-9][a-z0-9_.-]{0,62}", name)
                or not isinstance(catalog, dict) or catalog.keys() != set(_KINDS)):
            raise ValueError("Invalid catalog workstation")
        for kind, entries in catalog.items():
            if not isinstance(entries, dict):
                raise ValueError("Invalid catalog collection")
            for key, item in entries.items():
                if (not re.fullmatch("[0-9a-f]{64}", key) or not isinstance(item, list) or len(item) != 2
                        or not isinstance(item[0], str) or not 1 <= len(item[0]) <= 256 or not item[0].isprintable()
                        or not isinstance(item[1], str)
                        or not re.fullmatch("[0-9a-f]{64}" if kind == "Tile" else "", item[1])):
                    raise ValueError("Invalid catalog item")
    return data


def comparison(report, local, current):
    """Match by identity, not display name or count. Other PCs use the dated inventory."""
    reference = report["reference"]
    stations = {**report["stations"], local: current}
    names = [reference, *sorted(stations.keys() - {reference})]
    summary, details = [], []
    for name in names:
        catalog = stations[name]
        summary.append({"Workstation": name, "Inventory": "Live" if name == local else "Snapshot",
                        "Tiles": len(catalog["Tile"]), "Nodes": len(catalog["Node"]),
                        "Differences": 0})
    for kind in _KINDS:
        base = stations[reference][kind]
        keys = set().union(*(catalog[kind].keys() for catalog in stations.values()))
        titles = {key: next(stations[name][kind][key][0] for name in names if key in stations[name][kind])
                  for key in keys}
        counts = Counter(titles.values())
        for key, title in titles.items():
            expected = base.get(key)
            label = title if counts[title] == 1 else f"{title} · {key[:6]}"
            row = {"Type": kind, "Name": label}
            for name, total in zip(names, summary):
                actual = stations[name][kind].get(key)
                if actual == expected:
                    state = "Registered" if actual else "Absent"
                elif actual is None:
                    state = "Missing"
                elif expected is None:
                    state = "Extra"
                elif actual[0] != title:
                    state = "Renamed"
                else:
                    state = "Links differ"
                row[name] = state
                total["Differences"] += int(actual != expected)
            details.append(row)
    details.sort(key=lambda row: (row["Type"] != "Tile", row["Name"].casefold()))
    return summary, details


def render(actor):
    """Admin-only diagnostic. The snapshot is never used to populate executable menus."""
    if not actor or actor.get("role") != "admin" or actor.get("disabled") or actor.get("mcp_session"):
        return
    import streamlit as st

    panel = st.expander("Compare workstation catalogs", key="catalog-comparison", on_change="rerun")
    if not panel.open:
        return
    with panel:
        try:
            report = read_report(config.home() / REPORT)
        except FileNotFoundError:
            st.info("This installation has no shared catalog snapshot.")
            return
        except (OSError, ValueError, RecursionError):
            st.warning("Studio could not read the catalog snapshot. Live tools are unaffected.")
            return
        local = socket.gethostname().split(".")[0].lower()
        reference = report["reference"]
        try:
            current = snapshot()
        except (ValueError, KeyError, TypeError, ImportError, OSError):
            st.warning("The live catalog could not be read. The comparison is unavailable.")
            return
        summary, rows = comparison(report, local, current)
        when = datetime.fromisoformat(report["captured"]).strftime("%d %b %Y, %H:%M %Z")
        st.caption(f"Compared with {reference}. This PC is live. Other inventories were captured on {when}. "
                   "Registration shows catalog visibility only. It does not verify execution.")
        if current != report["stations"].get(local):
            st.warning("This PC has changed since the snapshot. Its live inventory is shown below.")
        st.dataframe(summary, width="stretch", hide_index=True)
        changed = st.checkbox("Differences only", value=True, key="catalog-differences-only")
        if changed:
            rows = [r for r in rows if any(r[s["Workstation"]] != r[reference] for s in summary)]
        if rows:
            st.caption("Entries are matched by stable ID. A suffix distinguishes repeated names. "
                       "Links differ means a tile has a different set of registered nodes.")
            st.dataframe(rows, width="stretch", hide_index=True, height=min(460, 42 + 35 * len(rows)))
        else:
            st.success("All registered tiles, nodes and tile links match.")
