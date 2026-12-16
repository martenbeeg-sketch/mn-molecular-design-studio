"""Read-only summaries of the inputs selected for a pipeline run."""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_molecule_inputs import molecular_task, sequence_collection, structure_collection


@dataclass(frozen=True)
class Selection:
    summary: str
    labels: tuple[str, ...] = ()


def step_batching(graph, data, source_types):
    """Use the registered tool controls and the connected artifact types to describe batching."""
    from mn_molecular_design_studio import candidate_execution
    from mn_molecular_design_studio.pipeline_tile_workflows import TILES, parameter_descriptors

    kind, params = data["kind"], data["params"]
    batch_fields = {"batch_size", "diffusion_batch_size", "worker_batch_size", "training_batch_size", "prediction_batch_size"}
    native = [(field["label"], params.get(field["name"], field["default"])) for field in NODE_CATALOG[kind]["fields"]
              if field["name"] in batch_fields and "batch" in field["label"].lower()]
    if kind in TILES:
        settings = params["workflow_parameters"]
        for field in parameter_descriptors(TILES[kind].workflow):
            name = field["name"]
            if name in batch_fields:
                label = "Native batch size" if name == "batch_size" else name.replace("_", " ").capitalize()
                native.append((label, settings.get(name, field["default"])))
    unit = candidate_execution.batch_input_kind(kind)
    if kind.startswith("tile_docking_"):
        return native, "The docking workflow manages its batch size.", ""
    if not unit:
        detail = "The tool processes this input as a native collection." if (
            NODE_CATALOG[kind]["workflow"] and "structure_set" in source_types) else ""
        return native, detail, ""

    candidate_types = {"backbone", "sequence", "prediction", "candidates", "ligand_pose_evidence"}
    generator = candidate_execution.supports(kind, {}) and unit == "candidate"
    can_split = (generator or unit in {"compound", "trajectory"}
                 or bool(source_types & (candidate_types | {"saved result"})))
    if not can_split:
        return native, "The tool processes this input as a native collection.", ""

    settings = candidate_execution.node_policy(graph, {"kind": kind} if unit == "trajectory" else data)
    scope = "Step override" if unit != "trajectory" and data.get("execution") else "Pipeline settings"
    if settings["mode"] == "sharded":
        inputs = {"candidate": "design attempts" if generator else "candidates", "compound": "compounds",
                  "saved result": "saved results", "trajectory": "trajectories"}[unit]
        size = settings["batch_size"]
        detail = f"{size:,} {inputs} per scheduler batch · {scope}"
    else:
        detail = f"Native workflow · {scope}"
    return native, detail, "pipeline" if unit == "trajectory" else "step"


def _selection(labels, unit, *, source=""):
    labels = tuple(labels)
    count = len(labels)
    summary = f"{count:,} {unit}{'' if count == 1 else 's'}"
    return Selection(f"{summary} · {source}" if source else summary, labels)


def _file_name(value):
    return Path(value).name


def _saved_input(kind, params, read_path):
    if kind == "sequence_set_input":
        records = sequence_collection(params["sequences"])
        return {"sequence_set": records}, _selection((row["name"] for row in records), "sequence")
    if kind == "structure_set_input":
        paths = structure_collection(params["structure_paths"], require_files=False)
        return {"structure_paths": paths}, _selection(map(_file_name, paths), "structure")
    if kind == "compound_set_input":
        from mn_molecular_design_studio.ligand_compounds import load_compound_set

        path = read_path(params["compound_set_file"], ("json",))
        saved = load_compound_set(path)
        return {"tile_artifact": {"path": str(path)}}, _selection(
            (row["compound_name"] for row in saved["compounds"]), "compound", source=saved.get("name") or path.name,
        )
    if kind in {"target", "active_target"}:
        if params.get("target_input") == "idr":
            return {}, Selection("Target sequence entered in this step")
        if path := params.get("target_pdb"):
            chains = params.get("target_chains")
            detail = f" · Chains {chains}" if chains else ""
            return {"target": params}, Selection(f"{_file_name(path)}{detail}")
    if kind == "ligand_sdf_input" and params.get("ligand_sdf"):
        return {}, Selection(_file_name(params["ligand_sdf"]))
    if kind == "run_source" and params.get("run_reference"):
        # The reference also records the exact output when the Run has several.
        run, _, output = params["run_reference"].partition("~")
        detail = f" · Output {output}" if output else ""
        return {}, Selection(f"Saved Run {run}{detail}")
    if kind == "md_source":
        from mn_molecular_design_studio.md_pipeline import source_selections

        return {}, _selection(
            (f"{_file_name(item['source_run_dir'])} · {item['option_id']}" for item in source_selections(params)),
            "trajectory selection",
        )
    if kind.endswith("_source") and params.get("source_run_dir"):
        run = _file_name(params["source_run_dir"])
        if selected := params.get("selected_candidate_ids"):
            return {}, _selection(selected, "candidate", source=f"Saved Run {run}")
        return {}, Selection(f"Selected outputs from saved Run {run}")
    return {}, None


def _prediction_selection(kind, params, inputs, name, read_path):
    from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import node_request

    source = inputs["in"]
    if kind == "prediction_af3_cuda" and params.get("use_target_template") and "target" in inputs:
        from mn_molecular_design_studio.dataset_structure_input import COORDINATE_FORMATS

        if "target" not in inputs["target"]:
            return Selection("The template will resolve when its source step finishes.")
        template = inputs["target"]["target"]
        path = read_path(template["target_pdb"], COORDINATE_FORMATS)
        source = {**source, "target": {**template, "target_pdb": str(path)}}
    request = node_request(kind, params, source, name)["parameters"]
    tasks = request.get("tasks")
    if tasks:
        labels = []
        for task in tasks:
            label = task["name"]
            compound = task.get("compound_name")
            if compound and label.endswith(f"_{compound}"):
                label = f"{label.removesuffix(f'_{compound}')} + {compound}"
            elif label == "cofold_task":
                label = compound or "Configured molecules"
            labels.append(label)
        unit = "sequence–compound pair" if source["molecule_task"].get("compound_set_file") else "prediction input"
        selection = _selection(labels, unit)
        samples = request["samples"]
        return Selection(f"{selection.summary} · {samples} sample{'s' if samples != 1 else ''} per input", selection.labels)
    if batch := request.get("batch_inputs"):
        records = source["molecule_task"].get("partner_sequence_records") or []
        return Selection(f"{len(batch):,} prediction inputs", tuple(row["name"] for row in records))
    return Selection("One configured molecular input")


def run_input_preview(plan, *, read_path, expand_predictions):
    """Follow saved wires in execution order without opening previous results as future outputs."""
    from Bio.PDB.PDBExceptions import PDBConstructionException

    nodes = {node["id"]: node["data"] for node in plan["graph"]["nodes"]}
    feedback = defaultdict(list)
    for edge in plan["graph"]["edges"]:
        if edge.get("loop_back"):
            feedback[edge["target"]].append(edge)
    outputs = {}
    for node_id in plan["order"]:
        data = nodes[node_id]
        kind, params = data["kind"], data["params"]
        spec = NODE_CATALOG[kind]
        inputs, connections, source_types = {}, [], set()
        for edge in (*plan["incoming_edges"][node_id], *feedback[node_id]):
            source_id, handle = edge["source"], edge["targetHandle"]
            upstream = nodes[source_id]
            source_port = next(port for port in NODE_CATALOG[upstream["kind"]]["outputs"]
                               if port["id"] == edge["sourceHandle"])
            if upstream.get("enabled", True):
                source_types.add(source_port["type"])
                if upstream["kind"] == "run_source":
                    source_types.add("saved result")
            target_port = next(port for port in spec["inputs"] if port.get("id", "in") == handle)
            output, selection = outputs.get(source_id, {}).get(edge["sourceHandle"], ({}, None))
            inputs[handle] = output
            origin = f"{target_port['label']} ← {upstream['label']} · {source_port['label']}"
            if not upstream.get("enabled", True):
                selection = Selection("Source step is disabled.")
            connections.append((origin, selection))

        if not data.get("enabled", True):
            yield node_id, data, Selection("Disabled"), connections, source_types
            continue

        output, selection = {}, None
        try:
            if retained := data.get("retained_run_dir"):
                selection = Selection(f"Retained outputs from saved Run {_file_name(retained)}")
            elif kind == "cofold_input":
                if expand_predictions and all(inputs.values()):
                    def resolve_molecule(value):
                        from mn_molecular_design_studio.dataset_structure_input import COORDINATE_FORMATS

                        return read_path(value, (*COORDINATE_FORMATS, "json", "fa", "fasta", "faa", "fas", "txt", "seq"))

                    output = {"molecule_task": molecular_task(params, inputs, resolve_path=resolve_molecule)}
                selection = Selection("Assemble the selected molecules" if output else "Molecular inputs have yet to resolve.")
            elif inputs.get("in", {}).get("molecule_task"):
                selection = _prediction_selection(kind, params, inputs, data["label"], read_path)
            else:
                output, selection = _saved_input(kind, params, read_path)
        except (OSError, ValueError, KeyError, TypeError, RuntimeError, StopIteration, PDBConstructionException):
            selection = Selection("Input details are unavailable in this preview. Check the source or step settings.")

        if selection and len(spec["outputs"]) == 1 and (output or not connections or data.get("retained_run_dir")):
            outputs[node_id] = {spec["outputs"][0]["id"]: (output, selection)}
        if kind in {"results", "active_results"}:
            selection = Selection("Collects outputs from the connected steps.")
        elif not selection and not connections:
            selection = Selection("Uses the inputs and settings saved in this step.")
        yield node_id, data, selection, connections, source_types
