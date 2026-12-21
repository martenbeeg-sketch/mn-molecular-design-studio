"""Presentation-only defaults, cumulative filtering and local display preferences."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict

from mn_molecular_design_studio import tool_links
from mn_molecular_design_studio.cluster import config, tool_presets as presets

LEVELS = presets.LEVELS
BASIC, INTERMEDIATE, ADVANCED = LEVELS
DECISION_LABELS = {"report": "Report", "if": "If / Else", "while": "While"}


# Keep the original three identifiers on disk and on the peer protocol. An old
# Intermediate preference opens Compact, while its extra tools are in Full.
VIEWS = (BASIC, ADVANCED)


def view_name(level):
    return "Compact" if level == BASIC else "Full"


def starting_view(level):
    return ADVANCED if level == ADVANCED else BASIC


def pipeline_level(preset):
    """The unrestricted canvas has no preset. Views affect presentation only."""
    return starting_view((preset or {}).get("level", ADVANCED))


def _form_size(tile):
    # Use public form metadata only. This is a clutter heuristic, never a
    # judgment about scientific suitability, resource cost or run readiness.
    forms = [row["parameters"] for row in tile["workflow_rows"]]
    return (len(forms), max(len(fields) for fields in forms),
            max(sum(bool(field.get("required")) for field in fields) for fields in forms),
            tile["key"])


def default_levels(entry, tiles, nodes):
    """Keep the first view short, deferring duplicate implementations of a form."""
    ordered = sorted(entry["tiles"], key=lambda k: _form_size(tiles[k]))
    primary, variants, seen = [], [], set()
    for key in ordered:
        family = tuple(sorted(tiles[key]["workflow_ids"]))
        (variants if family in seen else primary).append(key)
        seen.add(family)
    # Interleave the most common catalog headings so a single short-form
    # category cannot take every Beginner slot.
    groups = defaultdict(list)
    for key in primary:
        groups[tiles[key]["tags"]["functions"][0]].append(key)
    headings = sorted(groups, key=lambda group: (-len(groups[group]), group))
    primary = [groups[group][i] for i in range(max(map(len, groups.values()), default=0))
               for group in headings if i < len(groups[group])]
    first = min(6, max(2, (len(primary) + 3) // 4))
    middle = max(first + 1, (len(primary) + 1) // 2)
    tile_levels = {}
    for i, key in enumerate(primary + variants):
        level = BASIC if i < first else INTERMEDIATE if i < middle else ADVANCED
        tile_levels[key] = level

    # Keep both preparation paths available with a compact MD form. Only
    # built-in defaults are expanded here. Explicit teacher choices win in view().
    linked = tool_links.required(tiles, tile_levels)
    compact_inputs = {source for op, level in linked.items() if level == BASIC
                      for port in nodes[op]["inputs"] for source in port["accepts"]}
    prepare = set()
    for source, op in (("prepared_complex", "tile_complex_prepare"),
                       ("prepared_amber_system", "tile_md_amber_prepare")):
        if source in compact_inputs and op in entry["nodes"]:
            prepare.add(op)
            for key in nodes[op]["tile_ids"]:
                if key in tile_levels:
                    tile_levels[key] = BASIC
    linked = tool_links.required(tiles, tile_levels)
    node_levels = {}
    for key in entry["nodes"]:
        spec = nodes[key]
        if key in {"molecule_source", "run_source", "results", "filter"}:
            level = BASIC
        elif key in linked:
            continue
        elif key in prepare or spec["category"] in {"Input", "Target inputs", "Cofolding input"}:
            level = BASIC
        elif spec["category"] in {"Collection", "Target context"}:
            level = INTERMEDIATE
        else:
            level = ADVANCED
        node_levels[key] = level
    effective, fallbacks = tool_links.merge_nodes(node_levels, linked)
    return {"tiles": tile_levels, "nodes": effective, "decisions": dict(presets.DECISIONS)}, fallbacks


def included(minimums, level):
    allowed = LEVELS[:LEVELS.index(level) + 1]
    return {key for key, minimum in minimums.items() if minimum in allowed}


def view(doc, key, level, actor, inventory):
    """Recompute membership server-side using the authenticated account."""
    if key == "all" and level == ADVANCED and actor.get("role") == "admin":
        return None
    tiles, nodes, defaults = inventory
    entries = defaults | doc["overrides"]
    names = presets.choices_for(doc, actor)
    if key not in names:
        raise ValueError("Choose a visible preset.")
    active = [k for k in names if k != "all"] if key == "all" else [key]
    # A personal menu starts at Compact and can include individual Full tools.
    # Changing the display view still changes controls, never the chosen menu.
    personal = presets.assignment_for(doc, actor).get("tools")
    tool_level = ADVANCED if personal is not None else level
    selected = {"tiles": set(), "nodes": set(), "decisions": set()}
    for k in active:
        levels = presets.minimums(entries[k])
        selected["tiles"].update(included(levels["tiles"], tool_level))
        selected["decisions"].update(included(levels["decisions"], level))
        selected["nodes"].update(included(tool_links.independent(entries[k], nodes), tool_level))
    if personal is not None:
        selected["tiles"].intersection_update(personal["tiles"])
        selected["nodes"].intersection_update(personal["nodes"])
    shown = [k for k in tiles if k in selected["tiles"]]
    # Also handle menus saved before linking and workstations with newer registries.
    for tile in shown:
        selected["nodes"].update(tiles[tile].get("node_ids", ()))
    return {
        "id": key, "name": names[key], "level": level, "tiles": shown,
        "nodes": [k for k in nodes if k in selected["nodes"]],
        "decisions": [k for k in DECISION_LABELS if k in selected["decisions"]],
        "workflows": sorted({w for k in shown for w in tiles[k]["workflow_ids"]}),
    }


def preference_key(actor, key, assignment):
    # Assignment changes reset the personal view to the instructor's new defaults.
    data = json.dumps([str(actor.get("id")), key, assignment], sort_keys=True)
    return hashlib.sha256(data.encode()).hexdigest()


def load_level(preference, default):
    try:
        path = config.home() / "tool-levels" / (preference + ".json")
        choice = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(choice, dict) and choice.get("level") in LEVELS:
            return choice["level"]
    except (OSError, ValueError, RecursionError):
        pass
    return default


def remember_level(preference, level):
    if level not in LEVELS:
        raise ValueError("Unknown experience level.")
    path = config.home() / "tool-levels" / (preference + ".json")
    path.parent.mkdir(parents=True, mode=0o700, exist_ok=True)
    config.atomic_json(path, {"level": level})
