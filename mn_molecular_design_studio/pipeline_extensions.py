"""Edit compatible wires on an independent copy of a project draft."""
from __future__ import annotations

from copy import deepcopy
from uuid import uuid4

from mn_molecular_design_studio.pipeline_blocks import SCREEN, add_block, connect_blocks, insert_block
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, connection_compatibility, validate_graph


# These blocks consume intermediate outputs. They have no standalone input
# form and must not silently add an unrelated calculation to supply the data.
EXTENSIONS = frozenset({"refold_select", "ligand_pose_collection", "ligand_pose_consensus"})


def extension_options(graph, kind):
    """Return insertable wire IDs or a list of compatible outputs per inlet."""
    if kind not in EXTENSIONS or graph.get("template_id") == SCREEN or len(graph["nodes"]) >= 100:
        return {}
    nodes = {node["id"]: node for node in graph["nodes"] if node["data"].get("enabled", True)}
    kinds = {key: node["data"]["kind"] for key, node in nodes.items()}
    inputs = NODE_CATALOG[kind]["inputs"]
    if len(graph["edges"]) + (1 if len(inputs) == 1 else len(inputs) + 1) > 250:
        return {}
    if len(inputs) == 1:
        wires = {}
        for edge in graph["edges"]:
            source, target = edge["source"], edge["target"]
            if edge.get("loop_back") or source not in nodes or target not in nodes:
                continue
            if (connection_compatibility(kinds[source], kind, source_handle=edge.get("sourceHandle", "out"),
                                         target_handle=inputs[0]["id"])["compatible"]
                    and connection_compatibility(kind, kinds[target],
                                                 target_handle=edge.get("targetHandle", "in"))["compatible"]):
                wires[edge["id"]] = f"{nodes[source]['data']['label']} → {nodes[target]['data']['label']}"
        return {"wire": wires} if wires else {}
    if "results" not in kinds.values() or not connection_compatibility(kind, "results")["compatible"]:
        return {}
    options = {}
    for port in inputs:
        outputs = {}
        for identifier, source in kinds.items():
            for out in NODE_CATALOG[source]["outputs"]:
                if connection_compatibility(source, kind, source_handle=out["id"],
                                            target_handle=port["id"])["compatible"]:
                    outputs[(identifier, out["id"])] = f"{nodes[identifier]['data']['label']} · {out['label']}"
        if not outputs:
            return {}
        options[port["id"]] = outputs
    if len({item for choices in options.values() for item in choices}) < len(inputs):
        return {}
    return options


def extend_copy(graph, kind, choices):
    """Check selected IDs against the current graph before changing any wires."""
    options = extension_options(graph, kind)
    if not options or choices.keys() != options.keys() or any(
        item not in options[key] for key, item in choices.items()
    ):
        raise ValueError("Choose compatible connections from this pipeline.")
    if len(set(choices.values())) != len(choices):
        raise ValueError("Choose a different output for each input.")
    updated = deepcopy(graph)
    updated["id"] = uuid4().hex
    updated["name"] = f"{graph['name'][:96]} · {NODE_CATALOG[kind]['label']}"
    if "wire" in choices:
        edge = next(edge for edge in updated["edges"] if edge["id"] == choices["wire"])
        target = next(node for node in updated["nodes"] if node["id"] == edge["target"])
        updated, added = insert_block(updated, edge["id"], kind, NODE_CATALOG[kind]["inputs"][0]["id"])
    else:
        target = next(node for node in updated["nodes"] if node["data"]["kind"] == "results"
                      and node["data"].get("enabled", True))
        updated, added = add_block(updated, kind)
        for port, (source, output) in choices.items():
            updated = connect_blocks(updated, source, output, added, port)
        updated = connect_blocks(updated, added, "out", target["id"], "in")
    # Leave existing relative positions intact and make space before the destination.
    x, y = target["position"]["x"], target["position"]["y"]
    for node in updated["nodes"]:
        if node["id"] == added:
            node["position"] = {"x": x, "y": y}
        elif node["position"]["x"] >= x:
            node["position"]["x"] += 360
    return validate_graph(updated)["graph"]
