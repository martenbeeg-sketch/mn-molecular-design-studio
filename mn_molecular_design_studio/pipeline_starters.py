"""Small, connected starting points within the active tool view."""
from __future__ import annotations

from dataclasses import dataclass

from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program, connect_blocks
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.tool_connections import canvas_catalog, editor_connections


@dataclass(frozen=True)
class Starter:
    label: str
    sources: tuple[tuple[str, str], ...]
    task: str = ""


# Each source names its intended socket. Never treat a reference or optional
# template as the primary input just because it has a compatible file type.
STARTERS = {
    "structures": Starter("Saved structures", (("structure_set_input", "structures"),)),
    "sequence": Starter("Protein sequences", (("sequence_set_input", "sequences"),), "protein"),
    "partners": Starter("Two sets of protein sequences", (
        ("sequence_set_input", "sequences"), ("sequence_set_input", "partners")), "protein_protein"),
    "partner": Starter("Target structure and partner sequences", (
        ("target", "target"), ("sequence_set_input", "partners")), "protein_protein"),
    "pairs": Starter("Protein sequences and compounds", (
        ("sequence_set_input", "sequences"), ("compound_set_input", "compounds")), "protein_ligand"),
    "docking": Starter("Target structure and compounds", (
        ("target", "target"), ("compound_set_input", "compounds"))),
    "previous": Starter("Results from a previous run", (("run_source", "in"),)),
    "trajectory": Starter("Saved trajectories", (("md_source", "in"),)),
}


def _routes(starter, preset, catalog, wires):
    allowed = set(catalog).intersection(preset["nodes"])
    required = {kind for kind, _ in starter.sources} | {"results"}
    inputs = starter.sources
    if starter.task:
        required.add("cofold_input")
        if any(port not in wires.get(kind, {}).get("out", {}).get("cofold_input", {})
               for kind, port in starter.sources):
            return {}
        inputs = (("cofold_input", "in"),)
    if not required <= allowed:
        return {}
    routes = {}
    for kind in sorted(allowed, key=lambda key: (catalog[key]["label"], key)):
        spec = catalog[kind]
        if not spec.get("workflow") or spec.get("screening_stage"):
            continue
        if starter.task and starter.task not in (spec.get("molecule_tasks") or ()):
            continue
        if starter.task and spec.get("requires_target_structure") and ("target", "target") not in starter.sources:
            continue
        if starter.task == "protein_ligand" and spec.get("ligand_input_formats") and "smiles" not in spec["ligand_input_formats"]:
            continue
        if "in" not in wires.get(kind, {}).get("out", {}).get("results", {}):
            continue
        ports = []
        for source, role in inputs:
            sockets = wires.get(source, {}).get("out", {}).get(kind, {})
            if role == "structures" and role not in sockets:
                role = "in"
            if role not in sockets:
                break
            ports.append(role)
        else:
            if all(not p["required"] or p["id"] in ports for p in spec["capabilities"]["inputs"]):
                routes[kind] = ports
    return routes


def starter_choices(preset):
    catalog, wires = canvas_catalog([]), editor_connections()["wires"]
    return {key: list(routes) for key, starter in STARTERS.items()
            if (routes := _routes(starter, preset, catalog, wires))}


def start_pipeline(preset, key, kind):
    """Check current membership again at creation, including the adapter and Results."""
    starter = STARTERS[key]
    ports = _routes(starter, preset, canvas_catalog([]), editor_connections()["wires"]).get(kind)
    if not ports:
        raise ValueError("This combination is unavailable in your current tool view.")
    graph = blank_program()
    graph["name"] = f"{NODE_CATALOG[kind]['label']} · {starter.label}"
    sources = []
    for source, role in starter.sources:
        graph, node_id = add_block(graph, source)
        if role == "partners":
            graph["nodes"][-1]["data"]["label"] = "Partner sequences"
        sources.append(node_id)
    if starter.task:
        graph, assembly = add_block(graph, "cofold_input")
        graph["nodes"][-1]["data"]["params"]["task_type"] = starter.task
        for node_id, (_, role) in zip(sources, starter.sources):
            graph = connect_blocks(graph, node_id, "out", assembly, role)
        sources = [assembly]
    graph, tool = add_block(graph, kind)
    for node_id, role in zip(sources, ports):
        graph = connect_blocks(graph, node_id, "out", tool, role)
    graph, _ = add_block(graph, "results", source=tool)
    count = len(starter.sources)
    for index, node in enumerate(graph["nodes"]):
        column = index - (count - 1) / 2 if index < count else 0
        node["position"] = {"x": 224 + column * 344, "y": 40 + max(0, index - count + 1) * 224}
    return graph
