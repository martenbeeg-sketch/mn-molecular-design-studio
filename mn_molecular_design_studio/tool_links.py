"""Display-only relationships. Registry IDs stay stable across category and level edits."""
from __future__ import annotations

from collections import Counter, defaultdict

from mn_molecular_design_studio.cluster.tool_presets import HIDDEN, LEVELS, minimums

_ORDER = (*LEVELS, HIDDEN)


def catalog(tiles, nodes, tile_modes):
    """Match registered modes only, ignoring hidden/internal operations and duplicate aliases."""
    counts = Counter(t["title"] for t in tiles.values())
    reverse = defaultdict(list)
    linked = {}
    for key, row in tiles.items():
        ids = sorted({op for mode in tile_modes(row) for op in mode["pipeline_operations"] if op in nodes})
        for op in ids:
            reverse[op].append(key)
        name = row["title"]
        if counts[name] > 1:
            name += f" ({key})"
        linked[key] = dict(row, node_ids=ids, display_title=name)
    indexed = {op: dict(spec, tile_ids=reverse[op]) for op, spec in nodes.items()}
    return linked, indexed


def groups(tiles, nodes):
    """A shared node connects its tiles for moves, never for visibility."""
    seen = set()
    for key in tiles:
        if key in seen:
            continue
        members, operations, todo = set(), set(), [key]
        while todo:
            current = todo.pop()
            if current in members:
                continue
            members.add(current)
            for op in tiles[current]["node_ids"]:
                operations.add(op)
                todo.extend(nodes[op]["tile_ids"])
        seen.update(members)
        # Prefer the base tile's heading if different variants share a node.
        ordered = sorted(members, key=lambda k: (bool(tiles[k].get("optimized_engine")), k))
        yield ordered, sorted(operations), tiles[ordered[0]]["tags"]["functions"][0]
    for op, spec in nodes.items():
        if not spec["tile_ids"]:
            yield [], [op], spec["category"]


def category_rows(tiles, nodes, overrides):
    """Return one selectable row for each group, including standalone nodes."""
    for keys, ops, default in groups(tiles, nodes):
        # Linked node IDs can differ between installed registries. A tile is the
        # shared source for both moves and restores, so no stale node label survives.
        tile_ids = [f"tile:{k}" for k in keys]
        node_ids = [f"node:{k}" for k in ops]
        anchors = tile_ids or node_ids
        override = next((overrides[k] for k in anchors if k in overrides), None)
        yield {"id": anchors[0], "anchors": anchors, "members": tile_ids + node_ids, "tiles": keys, "nodes": ops,
               "category": override or default, "default": default, "custom": override is not None}


def categories(tiles, nodes, overrides):
    return {key: group["category"] for group in category_rows(tiles, nodes, overrides)
            for key in group["members"]}


def required(tiles, selected):
    """The earliest selected tile wins when more than one tile uses the same node."""
    result = {}
    for key, level in selected.items():
        for op in tiles.get(key, {}).get("node_ids", ()):
            if op not in result or LEVELS.index(level) < LEVELS.index(result[op]):
                result[op] = level
    return result


def independent(entry, nodes):
    """Recover choices made independently of a tile. Keep older explicit choices intact."""
    chosen = dict(minimums(entry)["nodes"])
    for op, level in entry.get("node_fallbacks", {}).items():
        if op in nodes:
            if level == HIDDEN:
                chosen.pop(op, None)
            else:
                chosen[op] = level
    return chosen


def merge_nodes(manual, required_nodes):
    """Materialize effective ticks and retain the independent tick for later removal."""
    chosen, fallbacks = dict(manual), {}
    for op, level in required_nodes.items():
        previous = manual.get(op, HIDDEN)
        if _ORDER.index(level) < _ORDER.index(previous):
            chosen[op] = level
            fallbacks[op] = previous
    return chosen, fallbacks
