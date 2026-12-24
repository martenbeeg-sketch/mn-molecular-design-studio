"""Read-only summaries of the inputs selected for a pipeline run."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, PipelineIssue, inspect_graph, is_screening_graph
from mn_molecular_design_studio.pipeline_molecule_inputs import (
    molecular_task, sequence_collection, structure_collection, target_sequence_source,
)


@dataclass(frozen=True)
class Selection:
    summary: str
    labels: tuple[str, ...] = ()
    expected_samples: int | None = None
    unavailable: bool = False


def _screen_run_requirements(graph):
    fields = {
        "active_library": ("Screening library", ("library_id", "feature_manifest"),
                           "Choose a prepared compound library and fingerprint dataset."),
        "active_seed": ("Initial centroids", ("library_id", "centroid_manifest"),
                        "Choose a registered centroid dataset."),
        "active_target": ("Receptor", ("target_pdb",), "Choose a receptor structure and review its docking box."),
        "active_docking": ("Docking resources", ("worker_nodes",), "Open this step to refresh available computers."),
    }
    nodes = {node["data"]["kind"]: node for node in graph["nodes"]}
    for kind, (label, required, missing) in fields.items():
        node = nodes.get(kind)
        if node is None:
            yield label, None, "Restore the " + label.lower() + " step.", True
            continue
        params = node["data"]["params"]
        port = {"active_library": "features", "active_seed": "centroids"}.get(kind)
        if port and any(edge["target"] == node["id"] and edge.get("targetHandle") == port for edge in graph["edges"]):
            yield label, node["id"], "From the connected preparation step", False
            continue
        if not all(params.get(field) for field in required):
            yield label, node["id"], missing, True
            continue
        detail = str(params.get("target_name") or "") if kind == "active_target" else ""
        if kind == "active_docking":
            count = len(params["worker_nodes"])
            detail = f"{params['engine']} · {count} {'workstation' if count == 1 else 'workstations'}"
        if not detail:
            detail = Path(params[required[-1]]).name
        yield label, node["id"], detail, False


@dataclass(frozen=True)
class PipelineReview:
    plan: dict | None
    issues: list[PipelineIssue]
    steps: dict
    screening: list

    @property
    def guidance(self):
        if any(issue.invalid for issue in self.issues):
            return "Cannot run", "red"
        if self.issues and all(issue.unfinished for issue in self.issues):
            return "Choose your next step", "blue"
        return "Needs attention", "orange"

    @property
    def ready(self):
        return self.plan is not None and not self.issues


def step_labels(graph):
    """Keep repeated steps numbered as on the canvas even if the run order differs."""
    labels = {node["id"]: node["data"].get("label") or NODE_CATALOG[node["data"]["kind"]]["label"]
              for node in graph["nodes"]}
    counts = Counter(labels.values())
    seen = Counter()
    for key, label in labels.items():
        if counts[label] > 1:
            seen[label] += 1
            labels[key] = f"{label} · {seen[label]}"
    return labels


def _input_routes(graph, nodes):
    """Describe each port once, including configured fallbacks and disabled wires."""
    routes = {}
    labels = step_labels(graph)
    for node_id, data in nodes.items():
        routes[node_id] = {
            port.get("id", "in"): {
                "label": port["label"], "required": not port.get("optional"),
                "multiple": bool(port.get("multiple")), "sources": [],
            } for port in NODE_CATALOG[data["kind"]]["inputs"]
        }
    for edge in graph["edges"]:
        upstream = nodes.get(edge["source"])
        port = routes.get(edge["target"], {}).get(edge.get("targetHandle", "in"))
        if not upstream or not port:
            continue
        output = next((p for p in NODE_CATALOG[upstream["kind"]]["outputs"]
                       if p["id"] == edge.get("sourceHandle", "out")), None)
        if output:
            port["sources"].append({
                "id": edge["source"], "label": labels[edge["source"]], "output": output["label"],
                "handle": output["id"], "type": output["type"], "enabled": upstream.get("enabled", True),
                "feedback": bool(edge.get("loop_back")),
            })
    return routes


def _input_role(kind, params, handle, label, parent, wired):
    """Explain how the receiving tool uses this wire, independently of its source name."""
    from mn_molecular_design_studio.binder_pipeline import TEMPLATE_IDR_STEPS
    from mn_molecular_design_studio.pipeline_graph import RFD4_FOLDING_NODES
    from mn_molecular_design_studio.pipeline_molecule_inputs import STRUCTURE_SEQUENCE

    category = NODE_CATALOG[kind]["category"]
    if parent["kind"] == "cofold_input" and category == "Structure prediction":
        return "Molecular inputs"
    if parent["kind"] not in {"target", "binder_context", "active_target", "structure_set_input"}:
        return label
    if parent.get("params", {}).get("target_input") == "idr" or kind in TEMPLATE_IDR_STEPS:
        return "Target sequence"
    if kind == "cofold_input":
        if target_sequence_source(params, wired) == STRUCTURE_SEQUENCE:
            return "Sequence source"
        return "Structural template"
    if kind in RFD4_FOLDING_NODES:
        return "Sequence source"
    if category == "Docking" or handle == "receptor":
        return "Docking receptor"
    if category == "Structure prediction":
        return "Structural template"
    if category == "Sequence design":
        return "Structure for sequence design"
    if category.startswith("Design") or category == "Ligand generation":
        return "Design target"
    return label


def connected_input_rows(graph, node, params, facts):
    """One row per wire. Only report an output count for known input collections."""
    from mn_molecular_design_studio.binder_pipeline import TEMPLATE_IDR_STEPS

    nodes = {item["id"]: item["data"] for item in graph["nodes"]}
    kind = node["data"]["kind"]
    ports = _input_routes(graph, nodes)[node["id"]]
    wired = {key for key, port in ports.items() if any(s["enabled"] for s in port["sources"])}
    for handle, port in ports.items():
        for source in port["sources"]:
            parent = nodes[source["id"]]
            role = _input_role(kind, params, handle, port["label"], parent, wired)
            state = "Disabled" if not source["enabled"] else "Feedback" if source["feedback"] else "Connected"
            detail = [source["label"]]
            if len(NODE_CATALOG[parent["kind"]]["outputs"]) > 1:
                detail.append(source["output"])
            card = facts.get(source["id"], {})
            if source["enabled"] and not source["feedback"]:
                if kind in TEMPLATE_IDR_STEPS and parent.get("params", {}).get("target_input") != "idr":
                    state = "Needs IDR"
                if kind == "prediction_af3_cuda" and handle == "target" and not params.get("use_target_template"):
                    state = "Template off"
                if card.get("selection"):
                    if card.get("name") and card["name"] != source["label"]:
                        detail.append(card["name"])
                    detail.append(card["selection"])
            yield role, " · ".join(detail), state


def review_pipeline(graph):
    """Describe the draft using the submission checks, without fetching results or starting work."""
    from mn_molecular_design_studio import candidate_execution
    from mn_molecular_design_studio.pipeline_blocks import block_action

    plan, issues = inspect_graph(graph)
    nodes = {node["id"]: node["data"] for node in graph["nodes"]}
    screening = list(_screen_run_requirements(graph)) if is_screening_graph(graph) else []
    for _, node_id, message, missing in screening:
        if missing and node_id:
            issues = [issue for issue in issues if issue.node_id != node_id or issue.invalid or issue.action != "configure"]
            issues.append(PipelineIssue(node_id, message))
    by_node = defaultdict(list)
    for issue in issues:
        by_node[issue.node_id].append(issue)
    sources = candidate_execution.batch_source_types(graph)
    routes = _input_routes(graph, nodes)
    steps = {}
    pending = set()
    for node_id in plan["order"] if plan else nodes:
        data = nodes[node_id]
        kind = data["kind"]
        spec = NODE_CATALOG[kind]
        problems = by_node[node_id]
        parents = plan["incoming"][node_id] if plan else []
        active = [source for source in parents if nodes[source].get("enabled", True)]
        if not data.get("enabled", True):
            status = "Disabled"
        elif problems and all(item.unfinished for item in problems):
            status = "Choose next step"
        elif problems:
            status = "Invalid" if any(item.invalid for item in problems) else "Needs attention"
        elif not plan:
            status = "Unchecked"
        elif data.get("retained_run_dir"):
            status = "Reusing results"
        elif (parents and not active) or any(source in pending for source in active):
            status = "Waiting for upstream"
        else:
            status = "Ready"
        if status != "Ready" or block_action(kind)[1] != "source":
            pending.add(node_id)
        native, scheduler, editor = step_batching(graph, data, sources[node_id])
        steps[node_id] = {
            "status": status,
            "inputs": routes[node_id],
            "issues": [item.message for item in problems],
            "outputs": [port["label"] for port in spec["outputs"]],
            "native": native, "scheduler": scheduler, "editor": editor,
        }
    return PipelineReview(plan, issues, steps, screening)


def native_batch_fields(kind):
    """Yield the registered native batch controls and their storage scope."""
    from mn_molecular_design_studio.pipeline_tile_workflows import TILES, parameter_descriptors

    batch_fields = {"batch_size", "diffusion_batch_size", "worker_batch_size", "training_batch_size", "prediction_batch_size"}
    for field in NODE_CATALOG[kind]["fields"]:
        if field["name"] in batch_fields and "batch" in field["label"].lower():
            yield field, False
    if kind in TILES:
        for field in parameter_descriptors(TILES[kind].workflow):
            name = field["name"]
            if name in batch_fields:
                label = "Native batch size" if name == "batch_size" else name.replace("_", " ").capitalize()
                yield {**field, "label": label}, True


def step_batching(graph, data, source_types, *, edited_params=None):
    """Use the registered tool controls and the connected artifact types to describe batching."""
    from mn_molecular_design_studio import candidate_execution

    kind = data["kind"]
    params = data["params"] if edited_params is None else edited_params
    native = [(field["label"], (params.get("workflow_parameters", {}) if nested else params).get(field["name"], field.get("default")))
              for field, nested in native_batch_fields(kind)]
    if kind.startswith("tile_docking_"):
        return native, "The docking workflow manages its batch size.", ""
    unit = candidate_execution.scheduler_batch_unit(kind, source_types)
    if not unit:
        detail = "The tool processes this input as a native collection." if (
            NODE_CATALOG[kind]["workflow"] and source_types & {"structure_set", "molecule_task"}) else ""
        return native, detail, ""

    settings = candidate_execution.node_policy(graph, {"kind": kind} if unit == "trajectory" else data)
    scope = "Step override" if unit != "trajectory" and candidate_execution.batch_override(data) else "Pipeline settings"
    if source := candidate_execution.evaluation_batch_source(graph, data):
        scope = f"Inherited from {source['label']}"
    if settings["mode"] == "sharded":
        inputs = "trajectories" if unit == "trajectory" else unit + "s"
        size = settings["batch_size"]
        if edited_params is None:
            detail = f"{size:,} {inputs} per scheduler batch · {scope}"
        else:
            detail = (f"{scope} · {size:,} inputs per scheduler batch ({inputs}) · "
                      f"{settings['max_in_flight']} batches in flight.")
            if settings.get("one_batch_per_workstation"):
                detail += " Runs one batch at a time per workstation."
    else:
        detail = f"Native workflow · {scope}"
    return native, detail, "pipeline" if unit == "trajectory" else "step"


def batch_labels(step):
    """Use the same effective batch values on the canvas and in Run setup."""
    if step["status"] in {"Disabled", "Reusing results"}:
        return []
    labels = [f"{label} · {value:,}" for label, value in step["native"] if value is not None]
    if step["editor"] and "per scheduler batch" in step["scheduler"]:
        labels.append(step["scheduler"])
    return labels


def _selection(labels, unit, *, source=""):
    labels = tuple(labels)
    count = len(labels)
    summary = f"{count:,} {unit}{'' if count == 1 else 's'}"
    if source and source.endswith(" · " + summary):
        return Selection(source, labels)
    return Selection(f"{summary} · {source}" if source else summary, labels)


def _file_name(value):
    return Path(value).name


def _saved_input(kind, params, read_path, names):
    def display(value):
        return names.get(str(value), _file_name(value))

    if kind == "sequence_set_input":
        records = sequence_collection(params["sequences"])
        return {"sequence_set": records}, _selection((row["name"] for row in records), "sequence")
    if kind == "structure_set_input":
        paths = structure_collection(params["structure_paths"], require_files=False)
        return {"structure_paths": paths}, _selection(map(display, paths), "structure")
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
            return {"target": params}, Selection(f"{display(path)}{detail}")
    if kind == "ligand_sdf_input" and params.get("ligand_sdf"):
        return {}, Selection(display(params["ligand_sdf"]))
    if kind == "run_source" and params.get("run_reference"):
        # The reference also records the exact output when the Run has several.
        run, _, output = params["run_reference"].partition("~")
        detail = f" · Output {output}" if output else ""
        if poses := params.get("selected_docking_poses"):
            return {}, _selection((pose["pose_id"] for pose in poses), "pose", source=f"Saved Run {run}{detail}")
        return {}, Selection(f"Saved Run {run}{detail}")
    if kind == "md_source":
        from mn_molecular_design_studio.md_pipeline import source_selections

        return {}, _selection(
            (f"{_file_name(item['source_run_dir'])} · {item['option_id']}" for item in source_selections(params)),
            "trajectory selection",
        )
    if kind == "molecule_source" and params.get("source_run_dir"):
        import json
        from .selection_inputs import GROUP

        directory = Path(params["source_run_dir"])
        if directory.parent.name != GROUP:
            return {}, Selection("Saved molecule selection")
        path = read_path(str(directory / "selection_snapshot.json"), ("json",))
        if not path:
            return {}, Selection("Private input unavailable. Check your project and access.", unavailable=True)
        snapshot = json.loads(path.read_text())
        if not isinstance(snapshot, dict) or not snapshot.get("molecule_ids"):
            raise ValueError("The selection is incomplete.")
        names_by_id = {row["id"]: row["name"] for row in snapshot.get("molecules", [])}
        unit = "pose" if snapshot.get("selection_type") == "ligand_poses/v1" else "molecule"
        return {}, _selection((names_by_id.get(mid, mid) for mid in snapshot["molecule_ids"]),
                              unit, source="Private input")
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
        return Selection(f"{selection.summary} · {samples} sample{'s' if samples != 1 else ''} per input", selection.labels,
                         len(tasks) * samples)
    if batch := request.get("batch_inputs"):
        records = source["molecule_task"].get("partner_sequence_records") or []
        return Selection(f"{len(batch):,} prediction inputs", tuple(row["name"] for row in records))
    return Selection("One configured molecular input")


def run_input_preview(plan, *, read_path, expand_predictions, steps=None, names=None):
    """Follow saved wires in execution order without opening previous results as future outputs."""
    from Bio.PDB.PDBExceptions import PDBConstructionException

    nodes = {node["id"]: node["data"] for node in plan["graph"]["nodes"]}
    from mn_molecular_design_studio.candidate_execution import batch_source_types

    sources = batch_source_types(plan["graph"])
    routes = {key: step["inputs"] for key, step in steps.items()} if steps else _input_routes(plan["graph"], nodes)
    outputs = {}
    for node_id in plan["order"]:
        data = nodes[node_id]
        kind, params = data["kind"], data["params"]
        spec = NODE_CATALOG[kind]
        inputs, connections, source_types = {}, [], sources[node_id]
        for handle, route in routes[node_id].items():
            for source in route["sources"]:
                output, selection = outputs.get(source["id"], {}).get(source["handle"], ({}, None))
                if not source["enabled"]:
                    selection = Selection("Source step is disabled.")
                elif source["feedback"]:
                    selection = Selection("Used from the second round onward.")
                elif not route["multiple"]:
                    inputs[handle] = output
                origin = f"{route['label']} ← {source['label']} · {source['output']}"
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
                source = target_sequence_source(params, inputs)
                selection = Selection(f"Target sequence source · {source}" if source and output
                                      else "Molecular inputs have yet to resolve.")
            elif inputs.get("in", {}).get("molecule_task"):
                selection = _prediction_selection(kind, params, inputs, data["label"], read_path)
            else:
                output, selection = _saved_input(kind, params, read_path, names or {})
        except (OSError, ValueError, KeyError, TypeError, RuntimeError, StopIteration, PDBConstructionException):
            selection = Selection("Input details are unavailable in this preview. Check the source or step settings.",
                                  unavailable=True)

        if steps and steps[node_id]["issues"] and not connections and (not selection or selection.unavailable):
            selection = Selection(steps[node_id]["issues"][0])
        if selection and len(spec["outputs"]) == 1 and (output or not connections or data.get("retained_run_dir")):
            outputs[node_id] = {spec["outputs"][0]["id"]: (output, selection)}
        if kind in {"results", "active_results"}:
            selection = Selection("Collects outputs from the connected steps.")
        elif not selection and not connections:
            selection = Selection("Uses the inputs and settings saved in this step.")
        yield node_id, data, selection, connections, source_types
