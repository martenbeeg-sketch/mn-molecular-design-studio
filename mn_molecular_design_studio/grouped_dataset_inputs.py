"""Pair saved design inputs with exact reference structures before repeating a graph."""

from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
from hashlib import sha256
from pathlib import Path
import re
import shutil


FIELD = "grouped_inputs"
COORDINATES = {"pdb", "ent", "cif", "mmcif"}
MAX_CASES = 100
MAX_RUNTIME_STEPS = 1000
MAX_RUNTIME_EDGES = 2500
AUTOMATIC_PREDICTION_BATCH_SIZE = 128


def _id(value, prefix=""):
    return isinstance(value, str) and value.startswith(prefix) and bool(re.fullmatch(r"[a-zA-Z0-9_-]{1,160}", value))


def normalize(value):
    """Validate graph data without loading or modifying the database."""
    if not value:
        return {}
    if (not isinstance(value, dict) or set(value) != {"target_dataset_id", "design_dataset_id", "groups"}
            or not all(_id(value[key]) for key in ("target_dataset_id", "design_dataset_id"))
            or not isinstance(value["groups"], list) or not 1 <= len(value["groups"]) <= MAX_CASES):
        raise ValueError("Choose target and design datasets and at least one group of matching inputs.")
    targets, designs = set(), set()
    for group in value["groups"]:
        if (not isinstance(group, dict) or set(group) != {"target_id", "structure_id", "design_ids"}
                or not _id(group["target_id"], "mol-") or not _id(group["structure_id"], "structure-")
                or not isinstance(group["design_ids"], list) or not group["design_ids"]
                or not all(_id(item, "mol-") for item in group["design_ids"])):
            raise ValueError("Each group needs a saved target structure and one or more designs.")
        if (group["target_id"] in targets or designs.intersection(group["design_ids"])
                or len(set(group["design_ids"])) != len(group["design_ids"])):
            raise ValueError("Select each target and design only once within this pipeline.")
        targets.add(group["target_id"])
        designs.update(group["design_ids"])
    return value


def graph_inputs(graph, *, runnable=False):
    sources = [node for node in graph["nodes"] if node["data"]["kind"] == "molecule_source"
               and node["data"]["params"].get(FIELD)]
    if not sources:
        return None
    targets = [node for node in graph["nodes"] if node["data"]["kind"] == "target"]
    if len(sources) != 1 or len(targets) > 1 or (runnable and not targets):
        raise ValueError("Connect one grouped Database selection and one Target Structure step to the pipeline.")
    if graph.get("shared_campaign") or any(node["data"].get("retained_run_dir") for node in graph["nodes"]):
        raise ValueError("Grouped inputs require a pipeline with fresh tool steps and a Results node.")
    if not targets:
        return (sources[0], None)
    if targets[0]["data"]["params"].get("target_input") == "idr":
        raise ValueError("Grouped Dataset inputs require a structured Target step.")
    if runnable:
        groups = len(sources[0]["data"]["params"][FIELD]["groups"])
        if groups * len(graph["nodes"]) > MAX_RUNTIME_STEPS or groups * len(graph["edges"]) > MAX_RUNTIME_EDGES:
            raise ValueError("Select fewer targets or steps for a single grouped run.")
    return sources[0], targets[0]


def has_inputs(graph):
    """Recognize grouped selections on an unvalidated API payload."""
    nodes = graph.get("nodes") if isinstance(graph, dict) else None
    for node in nodes if isinstance(nodes, list) else ():
        data = node.get("data") if isinstance(node, dict) else None
        params = data.get("params") if isinstance(data, dict) and data.get("kind") == "molecule_source" else None
        if isinstance(params, dict) and params.get(FIELD):
            return True
    return False


def _records(database, user, dataset_id, ids=None):
    from mn_molecular_design_studio.datasets import DatasetView, is_dataset
    from mn_molecular_design_studio.dataset_inventory import recorded_project_inputs

    group = _dataset_group(database, user, dataset_id)
    if not is_dataset(group) and not recorded_project_inputs({**group, "collection_kind": database._collection_kind(group)}):
        raise ValueError("Choose a reusable Dataset for the grouped inputs.")
    result = DatasetView(database, group["id"]).list_molecules(user, limit=100_000, molecule_ids=ids)
    if result["next_offset"] is not None:
        raise ValueError("Choose a smaller Dataset for the grouped inputs.")
    return {record["id"]: record for record in result["items"]}


def _dataset_group(database, user, dataset_id):
    """Resolve a saved Dataset ID against the workstation's authorized peer copy."""
    with database.connection() as connection:
        rows = connection.execute(
            "SELECT id FROM molecule_groups WHERE id=? OR "
            "(json_extract(origin,'$._replica_group')=? AND json_extract(origin,'$._replica_node') IS NOT NULL)",
            (dataset_id, dataset_id),
        ).fetchall()
    matches = {row["id"] for row in rows}
    if dataset_id in matches or not matches:
        return database.group(dataset_id, user)
    readable = []
    for replica_id in matches:
        try:
            readable.append(database.group(replica_id, user))
        except PermissionError:
            continue
    if len(readable) > 1:
        raise ValueError("Several workstations published a copy of the selected Dataset ID. Choose the intended Dataset.")
    if not readable:
        return database.group(dataset_id, user)
    return readable[0]


def load_records(database, user, selection):
    groups = selection.get("groups")
    target_ids = [group["target_id"] for group in groups] if groups else None
    design_ids = [design for group in groups for design in group["design_ids"]] if groups else None
    return (_records(database, user, selection["target_dataset_id"], target_ids),
            _records(database, user, selection["design_dataset_id"], design_ids))


def structures(record):
    return [entry for entry in record["structures"] if entry["format"].lower() in COORDINATES]


def reference_structure(record, structure_id):
    entries = structures(record)
    exact = next((entry for entry in entries if entry["id"] == structure_id), None)
    if exact:
        return exact
    replicas = [entry for entry in entries if entry["context"].get("_replica_node")
                and entry["context"].get("_replica_structure") == structure_id]
    return replicas[0] if len(replicas) == 1 else None


def _proteins(record, role=None):
    return [part for part in record["components"]
            if part["type"] == "protein" and (role is None or part.get("role") == role)]


def target_chains(record):
    return _proteins(record, "target") or _proteins(record)


def _signature(parts):
    sequences = tuple(sorted(part.get("sequence") or "" for part in parts))
    return sequences if sequences and all(sequences) else ()


def _restored_target_parts(design, reference):
    """Recognize a legacy concatenated chain through an exact, pinned reference."""
    original = _proteins(design, "target")
    parts = target_chains(reference)
    if len(original) != 1 or len(parts) < 2:
        return []
    linked = design["metadata"].get("target_molecule_id") or design["metadata"].get("target_source_molecule_id")
    benchmark = design["metadata"].get("benchmark_target_id")
    if linked != reference["id"] and (not benchmark or benchmark != reference["metadata"].get("target_id")):
        return []
    if not _signature(parts) or original[0]["sequence"] != "".join(part["sequence"] for part in parts):
        return []
    other_chains = {part["chain"] for part in design["components"] if part.get("role") != "target"}
    if other_chains & {part["chain"] for part in parts}:
        return []
    return [{**part, "role": "target"} for part in parts]


def design_matches(targets, designs):
    """Return possible pairings by exact chain sequences and recorded target identity."""
    by_sequence = defaultdict(list)
    by_concatenated_sequence = defaultdict(list)
    for target_id, record in targets.items():
        if signature := _signature(target_chains(record)):
            if structures(record):
                by_sequence[signature].append(target_id)
                if len(signature) > 1:
                    by_concatenated_sequence["".join(part["sequence"] for part in target_chains(record))].append(target_id)
    matches = {}
    for design_id, record in designs.items():
        if not _proteins(record, "binder"):
            matches[design_id] = []
            continue
        signature = _signature(_proteins(record, "target"))
        metadata = record["metadata"]
        linked = metadata.get("target_molecule_id") or metadata.get("target_source_molecule_id")
        benchmark_target = metadata.get("benchmark_target_id")
        candidates = [
            target_id for target_id in by_sequence.get(signature, [])
            if (not linked or target_id == linked) and (
                not benchmark_target or targets[target_id]["metadata"].get("target_id") == benchmark_target
            )
        ]
        if not candidates and len(signature) == 1:
            candidates = [target_id for target_id in by_concatenated_sequence.get(signature[0], [])
                          if (not linked or target_id == linked) and _restored_target_parts(record, targets[target_id])]
        matches[design_id] = candidates
    return matches


def resolve_groups(database, user, selection):
    targets, designs = load_records(database, user, selection)
    matches = design_matches(targets, designs)
    resolved = []
    for group in selection["groups"]:
        target = targets.get(group["target_id"])
        if not target:
            raise ValueError("A selected target is no longer available in its Dataset.")
        reference = reference_structure(target, group["structure_id"])
        if reference is None:
            raise ValueError(f"The selected reference coordinates for {target['name']} are no longer available.")
        invalid = [design for design in group["design_ids"] if target["id"] not in matches.get(design, [])]
        if invalid:
            raise ValueError(f"{len(invalid)} selected designs no longer match the reference for {target['name']}. Review the selection.")
        selected = [designs[design] for design in group["design_ids"]]
        for design in selected:
            _original_structure(design)
        resolved.append((target, reference, selected))
    return resolved


def _original_structure(record):
    coordinates = structures(record)
    if expected := record["metadata"].get("source_sha256"):
        coordinates = [
            item for item in coordinates if expected in {
                item["context"].get("portable_sha256"), item["context"].get("sha256"),
                item["context"].get("content_sha256"),
            }
        ]
        if not coordinates:
            raise ValueError(f"The original coordinates for {record['name']} are unavailable.")
    if len(coordinates) > 1:
        raise ValueError(f"{record['name']} has several input structures. Choose a Dataset with one original representation per design.")
    return coordinates[0] if coordinates else None


def _restore_target_coordinates(source, destination, original_chain, parts):
    from Bio.PDB import Chain, MMCIFIO
    from mn_molecular_design_studio.design_validation import protein_chains, read_structure, sequence

    structure = read_structure(source)
    model = next(structure.get_models())
    residues = protein_chains(structure).get(original_chain, [])
    if sequence(residues) != "".join(part["sequence"] for part in parts) or len(model[original_chain]) != len(residues):
        raise ValueError("The saved coordinates do not match the concatenated target sequence.")
    model.detach_child(original_chain)
    start = 0
    for part in parts:
        end = start + len(part["sequence"])
        chain = Chain.Chain(part["chain"])
        for residue in residues[start:end]:
            copied = residue.copy()
            copied.detach_parent()
            chain.add(copied)
        model.add(chain)
        start = end
    writer = MMCIFIO()
    writer.set_structure(structure)
    writer.save(str(destination))


def _stage_designs(directory, database, user, records, project_id, *, reference):
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import write_candidates
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import write_json

    rows = []
    for record in records:
        identifier = record["id"]
        path = None
        parts = _restored_target_parts(record, reference)
        original_targets = _proteins(record, "target")
        restoration = {}
        if entry := _original_structure(record):
            stored = database.structure_file(user, entry["id"])
            path = directory / "artifacts" / "structures" / (identifier + (".cif" if parts else stored.suffix))
            path.parent.mkdir(parents=True, exist_ok=True)
            if parts:
                _restore_target_coordinates(stored, path, original_targets[0]["chain"], parts)
                restoration["target_chain_restoration"] = {
                    "original_structure_id": entry["id"], "original_chain": original_targets[0]["chain"],
                    "reference_molecule_id": reference["id"], "chains": [part["chain"] for part in parts],
                }
            else:
                shutil.copyfile(stored, path)
        binders = _proteins(record, "binder")
        targets = parts or original_targets
        components = [part for part in record["components"] if part.get("role") != "target"] + parts if parts else record["components"]
        if parts:
            restoration["dataset_components"] = record["components"]
            restoration["molecule_chain_options"] = {part["chain"]: {"use_msa": False}
                                                     for part in parts if len(part["sequence"]) <= 12}
        rows.append({
            "candidate_id": identifier, "source_tool": "database_selection", "stage": "generation.backbone_sequence",
            "binder_sequence": ":".join(part["sequence"] for part in binders),
            "binder_chains": [part["chain"] for part in binders], "target_chains": [part["chain"] for part in targets],
            "complex_pdb": str(path) if path else None, "metrics": {"library_selection": True},
            "raw_metadata": {"studio_molecule_id": identifier, "name": record["name"],
                             "metadata": record["metadata"], "components": components, **restoration},
        })
    directory.mkdir(parents=True, exist_ok=True)
    write_candidates(directory, "database_selection", rows)
    write_json(directory / "molecular_design_studio.json", {"owner_id": user["id"], "project_id": project_id})
    write_json(directory / "selection_snapshot.json", {"owner_id": user["id"], "project_id": project_id,
                                                       "molecule_ids": [row["candidate_id"] for row in rows]})
    write_json(directory / "metadata.json", {"tool": "database_selection", "status": "completed"})
    write_json(directory / "input.json", {"inputs": {}, "params": {}})
    write_json(directory / "result.json", {"success": True, "metrics": {"molecule_count": len(rows)}})


def runtime_node_id(group_id, node_id):
    """Same identity for the expanded run graph and saved step inspection."""
    return f"group-{group_id}-{sha256(node_id.encode()).hexdigest()[:12]}"


def expand(graph, database, user, project_id, parent):
    """Stage input snapshots inside one run and duplicate its saved steps per target."""
    selection_node, target_node = graph_inputs(graph, runnable=True)
    selection = selection_node["data"]["params"][FIELD]
    groups = resolve_groups(database, user, selection)
    from mn_molecular_design_studio.batching import MAX_PREDICTION_ITEMS
    from mn_molecular_design_studio.candidate_execution import node_policy
    from mn_molecular_design_studio.pipeline_graph import OPTIMIZED_PREDICTION_NODE_ENGINES

    output = {key: deepcopy(value) for key, value in graph.items()
              if key not in {"nodes", "edges", "layout_groups", "template_id", "template_version"}}
    output.update(nodes=[], edges=[])
    run_groups = []
    for target, reference, designs in groups:
        group_id = sha256(f"{target['id']}:{reference['id']}".encode()).hexdigest()[:16]
        ids = {node["id"]: runtime_node_id(group_id, node["id"]) for node in graph["nodes"]}
        directory = Path(parent) / "artifacts" / "grouped_inputs" / group_id
        selected = directory / "designs"
        _stage_designs(selected, database, user, designs, project_id, reference=target)
        stored = database.structure_file(user, reference["id"])
        path = directory / ("target" + stored.suffix)
        shutil.copyfile(stored, path)
        labels = {}
        for original in graph["nodes"]:
            node = deepcopy(original)
            node["id"] = ids[original["id"]]
            data = node["data"]
            labels[node["id"]] = f"{target['name']} · {data['label']}"
            if original["id"] == selection_node["id"]:
                data["label"] = f"{len(designs):,} selected designs"
                data["params"] = {"source_run_dir": str(selected)}
            if original["id"] == target_node["id"]:
                data["label"] = target["name"][:100]
                data["params"].update(target_pdb=str(path), target_source_molecule_id=target["id"],
                    target_source_structure_id=reference["id"], target_input="structure", target_sequence="",
                    target_chains=",".join(part["chain"] for part in target_chains(target)), hotspots="", coldspots="")
            if data["kind"] in OPTIMIZED_PREDICTION_NODE_ENGINES:
                execution = node_policy(graph, data)
                if execution["mode"] == "native" and len(designs) > MAX_PREDICTION_ITEMS:
                    data["execution"] = {**execution, "mode": "sharded",
                                         "batch_size": min(AUTOMATIC_PREDICTION_BATCH_SIZE, MAX_PREDICTION_ITEMS),
                                         "failure_policy": "partial"}
                elif execution["mode"] == "sharded" and execution["batch_size"] > MAX_PREDICTION_ITEMS:
                    data["execution"] = {**execution, "batch_size": MAX_PREDICTION_ITEMS}
            output["nodes"].append(node)
        for index, edge in enumerate(graph["edges"]):
            output["edges"].append({**edge, "id": f"group-{group_id}-edge-{index}",
                "source": ids[edge["source"]], "target": ids[edge["target"]]})
        run_groups.append({"id": group_id, "name": target["name"], "target_id": target["id"],
                           "structure_id": reference["id"], "input_count": len(designs), "nodes": labels})
    return output, run_groups


def group_results(groups, states, results):
    rows = []
    for group in groups:
        statuses = Counter(states.get(node_id, {}).get("status", "pending") for node_id in group["nodes"])
        leaves = results.intersection(group["nodes"])
        rows.append({**group, "statuses": dict(statuses),
                     "outputs": sum(states.get(node_id, {}).get("candidate_count", 0) for node_id in leaves),
                     "published": sum(states.get(node_id, {}).get("benchmark_publication", {}).get("published", 0)
                                      for node_id in leaves)})
    return rows
