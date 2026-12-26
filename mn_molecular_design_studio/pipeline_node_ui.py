"""Familiar tool input forms embedded in the visual pipeline workspace."""
from __future__ import annotations

import copy
import json
import re
from collections import Counter
from pathlib import Path
from uuid import uuid4

import streamlit as st

from mn_molecular_design_studio.dataset_structure_input import pipeline_dataset_picker, readable_input_path, select_dataset_files
from mn_molecular_design_studio.bioemu2_results import BIOEMU2_WORKFLOWS
from mn_molecular_design_studio.tool_levels import ADVANCED, BASIC, pipeline_level
from mn_molecular_design_studio.md_repetition import OPENMM_MD_WORKFLOWS

from mn_molecular_design_studio.pipeline_graph import (
    NODE_CATALOG, RFD4_DESIGN_NODES, RFD4_FOLDING_NODES, RFD4_ORIGINAL_DESIGN_NODES, rfd4_node_options,
)
from mn_molecular_design_studio.pipeline_graph import connected_target as _target_connection
from mn_molecular_design_studio.rfd4_proteina_input import parse_task_options
from mn_molecular_design_studio.studio_layout import render_tool_header
from mn_molecular_design_studio.tool_settings import SHARED_SCHEMA_NODE_KINDS, registered_parameter


def node_form_defaults(kind):
    """Use the same UI defaults as a new canvas step, including tile-specific presets."""
    defaults = {field["name"]: copy.deepcopy(field["default"]) for field in NODE_CATALOG[kind]["fields"]}
    if kind == "boltz2":
        defaults["prediction_config_version"] = 2
    return defaults


def compatible_node_replacements(node, graph):
    """List same-category nodes that can retain the current connections."""
    current_kind = node["data"]["kind"]
    current_spec = NODE_CATALOG[current_kind]
    current_group = current_spec.get("replacement_group", current_spec.get("category"))
    nodes = {item["id"]: item for item in graph.get("nodes", [])}
    task_input = next((item for item in nodes.values() if item["data"].get("kind") == "cofold_input"), None)
    task_type = (task_input or {}).get("data", {}).get("params", {}).get("task_type")
    ligand_input_type = (task_input or {}).get("data", {}).get("params", {}).get("ligand_input_type", "smiles")
    if not task_type:
        template_id = graph.get("template_id")
        if template_id in {"all_generators_boltz2", "vhh_design"}:
            task_type = "protein_protein"
    target_structure_available = bool(
        (task_input or {}).get("data", {}).get("params", {}).get("target_pdb")
        or any(item["data"].get("kind") == "target" and item["data"].get("params", {}).get("target_pdb") for item in nodes.values())
    )
    incoming = [nodes[edge["source"]] for edge in graph.get("edges", [])
                if edge.get("target") == node["id"] and edge.get("source") in nodes]
    outgoing = [nodes[edge["target"]] for edge in graph.get("edges", [])
                if edge.get("source") == node["id"] and edge.get("target") in nodes]

    def output_type(item):
        outputs = NODE_CATALOG[item["data"]["kind"]].get("outputs") or []
        return outputs[0].get("type") if outputs else None

    def accepts(output, input_spec):
        accepted = input_spec.get("accepts", [])
        return output == "candidates" if accepted == ["target"] else output in accepted

    choices = []
    for kind, candidate in NODE_CATALOG.items():
        candidate_group = candidate.get("replacement_group", candidate.get("category"))
        if kind == current_kind or candidate.get("hidden") or candidate_group != current_group:
            continue
        if task_type and candidate.get("molecule_tasks") and task_type not in candidate["molecule_tasks"]:
            continue
        if task_type == "protein_ligand" and candidate.get("ligand_input_formats") and ligand_input_type not in candidate["ligand_input_formats"]:
            continue
        if candidate.get("requires_target_structure") and not target_structure_available:
            continue
        inputs = candidate.get("inputs") or []
        outputs = candidate.get("outputs") or []
        if incoming:
            if not inputs or (len(incoming) > 1 and not inputs[0].get("multiple")):
                continue
            if any(not accepts(output_type(parent), inputs[0]) for parent in incoming):
                continue
        if outgoing:
            if not outputs:
                continue
            candidate_output = outputs[0].get("type")
            if any(not (NODE_CATALOG[target["data"]["kind"]].get("inputs")
                        and accepts(candidate_output, NODE_CATALOG[target["data"]["kind"]]["inputs"][0]))
                   for target in outgoing):
                continue
        choices.append(kind)
    return choices


def replacement_node_data(node, new_kind):
    """Build replacement settings, retaining only fields valid for both tools."""
    old_spec = NODE_CATALOG[node["data"]["kind"]]
    new_spec = NODE_CATALOG[new_kind]
    values = node_form_defaults(new_kind)
    old_fields = {item["name"]: item for item in old_spec["fields"]}
    new_fields = {item["name"]: item for item in new_spec["fields"]}
    old_values = node["data"].get("params", {})
    for name, value in old_values.items():
        before, after = old_fields.get(name), new_fields.get(name)
        if not before or not after or before["type"] != after["type"]:
            continue
        # A workflow's nested settings are scoped to that workflow. Identical
        # container names do not make two different parameter schemas compatible.
        if name == "workflow_parameters" and old_spec["workflow"] != new_spec["workflow"]:
            continue
        field_type = after["type"]
        if field_type == "select" and value not in after.get("options", []):
            continue
        if field_type == "number":
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                continue
            if "min" in after and value < after["min"] or "max" in after and value > after["max"]:
                continue
            if isinstance(after["default"], int) and not float(value).is_integer():
                continue
        elif field_type == "boolean" and type(value) is not bool:
            continue
        elif field_type == "text" and not isinstance(value, str):
            continue
        elif field_type == "json" and not isinstance(value, list):
            continue
        values[name] = copy.deepcopy(value)

    old_label = node["data"].get("label") or old_spec["label"]
    label = new_spec["label"] if old_label == old_spec["label"] else old_label
    return {"kind": new_kind, "label": label, "description": new_spec["description"], "params": values}


def _connected_inputs(graph, node_id):
    nodes = {n["id"]: n for n in graph["nodes"]}
    parents = [nodes[e["source"]] for e in graph["edges"] if e["target"] == node_id and e["source"] in nodes]
    seen, upstream, queue = set(), [], list(parents)
    while queue:
        node = queue.pop(0)
        if node["id"] in seen:
            continue
        seen.add(node["id"])
        if node["data"]["kind"] in {"target", "binder_context", "design_source", "generation_source", "backbone_source", "molecule_source", "project_design_source"}:
            upstream.append(node)
        queue.extend(nodes[e["source"]] for e in graph["edges"] if e["target"] == node["id"] and e["source"] in nodes)
    return parents, upstream


def _target_chains(target):
    chains = target.get("target_chains") or []
    return re.findall(r"[^,;\s]+", chains) if isinstance(chains, str) else list(chains)


def _render_design_interface(node, graph, *, key, owner_id, params=None):
    from mn_molecular_design_studio.binder_pipeline import accepts_interface_overrides, interface_fields
    from mn_molecular_design_studio.target_editor import TargetSource, _hash, _target_widget_keys, render_target_editor

    data = node["data"]
    saved = data.get("interface_overrides")
    kind = data["kind"]
    params = data["params"] if params is None else params
    target = _target_connection(graph, node["id"]) if accepts_interface_overrides(kind) else None
    if not target:
        return saved, True, False
    fields = interface_fields(kind, params)
    if target.get("target_input") == "idr":
        from mn_molecular_design_studio.binder_pipeline import uses_sequence_hotspots
        from mn_molecular_design_studio.rfd4_proteina_input import idr_binder_condition_spec

        if not uses_sequence_hotspots(kind, params):
            return saved, True, False
        hotspots = st.text_input("Hotspot residues (optional)", value=(saved or {}).get("hotspots", target.get("hotspots", "")),
                                 key=key + "-sequence", help="Use 1-based residue positions in the connected sequence.").strip()
        if target.get("target_sequence"):
            try:
                idr_binder_condition_spec(target["target_sequence"], hotspots=hotspots)
            except ValueError as exc:
                st.error(str(exc))
                return saved, False, False
        return {"hotspots": hotspots}, True, False

    # Older graphs may carry target annotations. A saved design step supplies
    # its complete selection, including empty lists, for its own branch.
    annotations = {name: "" for name in ("hotspots", "coldspots")
                   if name not in fields and (target.get(name) or (saved or {}).get(name) == "")}
    if not fields:
        return annotations or saved, True, False
    path = readable_input_path(target.get("target_pdb"))
    if path is None:
        st.caption("Load a structure in the connected Target Structure step to edit residue selections.")
        return saved, True, False

    structure = TargetSource(path=path, name=path.stem, owner_id=owner_id,
                             structure_id=target.get("target_source_structure_id", ""))
    chain_key = f"{key}-chains-" + _hash(str(path))
    st.session_state.setdefault(chain_key, _target_chains(saved or {}) or _target_chains(target))
    widgets = _target_widget_keys(key, path)
    native = params.get("workflow_parameters", params)
    redesign = params.get("task") == "redesign" and kind in {"boltzgen", "boltzgen_generator", "tile_design_boltzgen_tasks"}
    for name in fields:
        native_value = native.get(name) or (native.get("non_binding_residues") if name == "coldspots" else "")
        if name == "hotspots" and redesign:
            native_value = native.get("redesign_residues") or native_value
        legacy_value = "" if NODE_CATALOG[kind].get("hotspot_support") == "local" else target.get(name, "")
        st.session_state.setdefault(widgets[name], (saved or {}).get(name, native_value or legacy_value))
    with st.container(border=True):
        current = render_target_editor(
            structure, key_prefix=key, show_structure_tools=False, allow_trimming=False,
            viewer_height=400, rerun_scope="fragment",
            residue_selection_title="Residues to redesign" if redesign else "Hotspot residues",
            residue_selection_input_label="Chosen redesign residues" if redesign else "Chosen hotspot residues",
            show_coldspots="coldspots" in fields,
        )
    annotations.update({name: getattr(current, name) for name in fields}, target_chains=",".join(current.chains))
    return annotations, current.ready and not current.interface_conflict, True


def _render_bindcraft2_second_target(initial, *, key, owner_id, project_id, disabled):
    from mn_molecular_design_studio.dataset_picker import choose
    from mn_molecular_design_studio.target_editor import TargetSource, _hash, _target_widget_keys, render_target_editor

    if not st.checkbox("Add a second target", value=bool(initial) and not disabled, disabled=disabled,
                       key=key + "-use-second-target"):
        return {}, None
    if disabled:
        return {}, None
    prefix = key + "-second"
    files = choose("structure", "Second target", key=prefix, project_id=project_id,
                   formats=("pdb", "ent"), initial_id=initial.get("structure_id", ""))
    if files:
        file = files[0]
        source = TargetSource(file.path, Path(file.name).stem, owner_id,
                              molecule_id=file.molecule_id, structure_id=file.structure_id)
    else:
        source = TargetSource(readable_input_path(initial.get("second_target_pdb")), "Second target", owner_id,
                              molecule_id=initial.get("molecule_id", ""), structure_id=initial.get("structure_id", ""))
    if source.path is None:
        return {}, "Choose a saved structure for the second target."
    initial_path = initial.get("second_target_pdb")
    if initial_path == str(source.path) or (source.structure_id and source.structure_id == initial.get("structure_id")):
        st.session_state.setdefault(f"{prefix}-chains-{_hash(str(source.path))}", initial.get("chains", []))
        widgets = _target_widget_keys(prefix, source.path)
        for field in ("hotspots", "coldspots"):
            st.session_state.setdefault(widgets[field], initial.get(field, ""))
    target = render_target_editor(
        source, key_prefix=prefix, label="Second target", show_coldspots=True,
        allow_trimming=False, show_structure_tools=False, viewer_height=400, rerun_scope="fragment",
    )
    goal_column, strength_column = st.columns(2)
    goal = goal_column.selectbox(
        "Second target goal", ["bind", "avoid"], index=int(initial.get("goal") == "avoid"),
        format_func=lambda value: "Bind it" if value == "bind" else "Avoid it", key=prefix + "-goal",
    )
    strength = strength_column.number_input(
        "Second target strength", min_value=0.0, value=float(initial.get("strength", 1.0)),
        step=0.25, key=prefix + "-strength",
    )
    return {
        "second_target_pdb": str(target.design_path or source.path), "molecule_id": source.molecule_id,
        "structure_id": source.structure_id, "chains": target.chains, "hotspots": target.hotspots,
        "coldspots": target.coldspots, "goal": goal, "strength": strength,
    }, None if target.ready and not target.interface_conflict else "Check the second target's chains and residue selections."


def _sequence_structure_input(node, graph, initial, *, owner_id):
    """Use the connected coordinate file while keeping chain selection local."""
    from mn_molecular_design_studio.target_editor import TargetSource

    target = _target_connection(graph, node["id"])
    if target is None:
        return None, initial
    path = readable_input_path(target.get("target_pdb")) if target.get("target_input") != "idr" else None
    if path is None:
        st.caption("Choose an available structure in the connected Target Structure step.")
        return None, initial
    if not initial.get("design_chains"):
        initial = {**initial, "design_chains": ",".join(_target_chains(target))}
    return TargetSource(path, target.get("target_name") or path.stem, owner_id), initial


def _input_coordinates(path_value):
    path = readable_input_path(path_value)
    if path is not None:
        try:
            return path.read_text(encoding="utf-8", errors="replace")
        except OSError:
            st.caption("The saved structure is unavailable for preview.")
    return ""


def _render_target_preview(target, *, key, chains=None, representation="cartoon", highlights=True):
    from mn_molecular_design_studio.target_editor import render_input_structure

    if not target or target.get("target_input") == "idr":
        return
    coordinates = _input_coordinates(target.get("target_pdb"))
    if coordinates:
        render_input_structure(
            coordinates, key=key + "-molview", chains=_target_chains(target) if chains is None else chains,
            representation=representation, highlights=target.get("hotspots", "") if highlights else "",
        )
    elif target.get("target_pdb"):
        st.caption("The saved structure is unavailable for preview.")


def _select_tile_target(values, *, label, owner_id, project_id, key):
    from mn_molecular_design_studio.ligand_tools_ui import _save_target_upload

    upload = select_dataset_files(label, formats=("pdb", "ent"), project_id=project_id, key=key)
    if upload:
        try:
            values["target_pdb"] = str(_save_target_upload(owner_id, upload.name, upload.getvalue()))
        except (OSError, ValueError) as exc:
            st.error(str(exc))
            return False
    elif values.get("target_pdb"):
        st.caption(Path(values["target_pdb"]).name)
    return True


def _render_pipeline_receptor_check(value, *, owner_id, key):
    from mn_molecular_design_studio.docking_structure_check import open_complex_preparation, render_receptor_check
    from mn_molecular_design_studio.ligand_tools_ui import _save_target_upload

    path = readable_input_path(value, ("pdb", "ent"))
    if path is None:
        if value:
            st.caption("The receptor check needs a readable PDB or ENT structure.")
        return

    def repair(source_path, *, owner_id):
        source = readable_input_path(source_path, ("pdb", "ent"))
        if source is None:
            raise ValueError("The connected receptor is unavailable for repair.")
        copy_path = _save_target_upload(owner_id, source.name, source.read_bytes())
        open_complex_preparation(str(copy_path), owner_id=owner_id)

    coordinates = _input_coordinates(path)
    if coordinates:
        render_receptor_check(coordinates, path, owner_id=owner_id, key=key, repair=repair)


def _render_surface_tile_input(values, connected_target, *, connected, masif, owner_id, project_id, key):
    from mn_molecular_design_studio.surface_ui import render_masif_chain
    from mn_molecular_design_studio.target_editor import _sequence_entries_by_chain, render_input_structure

    if not connected and not _select_tile_target(
        values, label="Target structure", owner_id=owner_id, project_id=project_id, key=key + "-surface-target",
    ):
        return False

    source = connected_target if connected else values
    coordinates = _input_coordinates((source or {}).get("target_pdb"))
    chains = sorted(_sequence_entries_by_chain(coordinates))
    if not chains:
        return False
    defaults = _target_chains(connected_target) if connected_target else chains
    if masif and chains:
        default = next((chain for chain in defaults if chain in chains), chains[0])
        values["chain_id"] = render_masif_chain(chains, values.get("chain_id") or default, key=key, combined=False)
        chains = [values["chain_id"]]
    elif chains:
        chains = st.multiselect("Target chains", chains, key=key + "-surface-chains",
                                default=[chain for chain in (values.get("chain_ids") or defaults) if chain in chains])
        values["chain_ids"] = chains
        if not chains:
            return False
    if coordinates and chains:
        render_input_structure(coordinates, key=key + "-molview", chains=chains, representation="molecular-surface")
    return True


def _render_docking_receptor(coordinates, box, *, key):
    from mn_molecular_design_studio.docking_settings_ui import docking_box_structure
    from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component

    if not coordinates:
        return
    center = [box.get(f"center_{axis}") for axis in "xyz"]
    size = [box.get(f"size_{axis}", 10.0) for axis in "xyz"]
    geometry = {"center": center, "size": size} if all(value is not None for value in center) else None
    st.markdown("#### MolView")
    molstar_custom_component(
        [docking_box_structure(coordinates, geometry)], key=key + "-docking-molview", height=400,
        show_controls=False, show_structure_tools=False, minimal_viewer=True,
    )


def _render_docking_box(values, defaults, target, *, key, rosetta=False):
    from mn_molecular_design_studio.docking_settings_ui import EMPTY_BOX, render_box_coordinates
    from mn_molecular_design_studio.vina_ui import default_docking_box

    path = readable_input_path(target)
    coordinates = _input_coordinates(path)
    # Until a receptor is available the empty tile box is a preview. Saving
    # untouched zeros would prevent later wires from deriving a real center.
    provisional = not coordinates and not values.keys() & EMPTY_BOX.keys()
    initial = {**defaults, **(EMPTY_BOX if provisional else {}), **values}
    if coordinates and any(initial.get(f"center_{axis}") is None for axis in "xyz"):
        initial = {**defaults, **default_docking_box(path, coordinates), **values}
    with st.container(border=True):
        st.markdown("**Docking box**")
        box = render_box_coordinates(initial, key=key, include_size=not rosetta)
        if provisional:
            edited_center = any(box[f"center_{axis}"] != initial[f"center_{axis}"] for axis in "xyz")
            values.update({name: value for name, value in box.items()
                           if value is not None and (edited_center or value != initial[name])})
        else:
            values.update({name: value for name, value in box.items()
                           if value is not None and (name in values or value != defaults.get(name))})
        if rosetta:
            st.caption("RosettaLigand anchors the search at the displayed center. Set search padding in Docking settings.")
        _render_docking_receptor(coordinates, box, key=key)


def _step_details(node, graph, key, tool_preset):
    data = node["data"]
    label = st.text_input("Step name", value=data["label"], key=key + "-label").strip() or NODE_CATALOG[data["kind"]]["label"]
    if pipeline_level(tool_preset) == BASIC:
        return label, None, None
    replacements = compatible_node_replacements(node, graph)
    if tool_preset is not None:
        replacements = [kind for kind in replacements if kind in tool_preset["nodes"]]
    if not replacements:
        return label, None, None
    picker, button = st.columns([3, 1], vertical_alignment="bottom")
    replacement = picker.selectbox(
        "Replacement tool", [""] + replacements, key=key + "-replacement-kind",
        format_func=lambda value: NODE_CATALOG[value]["label"] if value else "Choose a tool…",
        help="Keep compatible connections and settings when switching tools.",
    ) or None
    replace = button.button("Replace step", key=key + "-replace", disabled=not replacement, width="stretch")
    return label, replacement, "replace" if replace else None


def _render_step_execution(node, graph, key, *, summary=st, values=None, level=ADVANCED):
    """Render branch controls and describe the scheduling policy applied to the step."""
    from mn_molecular_design_studio import candidate_execution
    from mn_molecular_design_studio.quality_tools import TOOLS as quality_tools

    data = node.get("data", {})
    kind = data.get("kind")
    category = NODE_CATALOG[kind]["category"]
    updates = {}
    if category in {"Design engine", "Design pipeline", "Structure prediction"} and level != BASIC:
        updates["enabled"] = st.checkbox(
            "Enable this branch", value=data.get("enabled", True), key=key + "-branch-enabled",
        )
        updates["retained_run_dir"] = st.text_input(
            "Reuse retained run from this project (optional)",
            value=data.get("retained_run_dir", ""), key=key + "-retained-run",
            help="Explicit read-only evidence reuse. Source settings and hashes remain recorded.",
        )

    from mn_molecular_design_studio.pipeline_run_preview import step_batching

    # Resolve inheritance on the actual graph object. Native fields reflect edits
    # immediately, whereas scheduler overrides are owned by Pipeline settings.
    current = next((item["data"] for item in graph.get("nodes", ()) if item["id"] == node["id"]), data)
    sources = candidate_execution.batch_source_types(graph).get(node["id"], set())
    batch_input = candidate_execution.batch_input_kind(kind)
    eligible = (
        category in {"Design engine", "Design pipeline", "Structure prediction", "Sequence design", "Analysis"}
        and not quality_tools.get(kind, {}).get("cohort")
    )
    if eligible or batch_input or NODE_CATALOG[kind]["workflow"] or kind == "active_docking":
        summary.markdown("### Execution")
        if not updates.get("enabled", data.get("enabled", True)):
            summary.caption("This branch is disabled. Switch to Full to enable it." if level == BASIC
                            else "This branch is disabled. Enable it in Advanced step settings.")
        elif updates.get("retained_run_dir", data.get("retained_run_dir")):
            summary.caption("This step reuses a saved run. Switch to Full to change it." if level == BASIC
                            else "This step reuses a saved run. Change it in Advanced step settings.")
        else:
            params = values if values is not None else data.get("params", {})
            native, detail, scope = step_batching(graph, current, sources, edited_params=params)
            for label, value in native:
                if value is not None:
                    summary.caption(f"{label} · {value:,} · Tool settings")
            if detail:
                summary.caption(detail)
                if scope == "step" and level != BASIC:
                    summary.caption("Edit scheduler batches in Pipeline settings. Compatible evaluations inherit them automatically.")
            elif batch_input and not sources:
                summary.caption("Scheduler batching depends on the connected input.")
            elif kind != "active_docking":
                summary.caption("This step runs with the pipeline. The tool manages its own batches.")

    if level != ADVANCED or (batch_input and batch_input != "trajectory") or not eligible:
        return updates, True

    scheduling, execution_ready = render_step_scheduling(node, graph, key)
    return {**updates, **scheduling}, execution_ready


def render_step_scheduling(node, graph, key, *, batching_controlled=False):
    """Edit a specific step's scheduler settings via the Pipeline settings dialog."""
    from mn_molecular_design_studio import candidate_execution
    from mn_molecular_design_studio.cluster.workstation_access import automatic_settings

    data = node["data"]
    kind = data["kind"]
    category = NODE_CATALOG[kind]["category"]
    inherited = candidate_execution.node_policy(graph, data)
    updates = {}
    execution_ready = True
    with st.expander("Execution & resources", expanded=False):
        override = batching_controlled or st.checkbox(
            "Override pipeline resource defaults", value=bool(data.get("execution")),
            key=key + "-execution-override",
            help="When off, this step inherits Pipeline settings.",
        )
        if not override:
            updates["execution"] = None
            if inherited["mode"] == "sharded" and candidate_execution.batch_input_kind(kind) not in {None, "trajectory"}:
                st.caption(f"Inherited · {inherited['batch_size']} inputs per batch · {inherited['max_in_flight']} batches in flight.")
                if inherited.get("one_batch_per_workstation"):
                    st.caption("Runs one batch at a time per workstation.")
            return updates, True

        policy = dict(inherited)
        partitionable = candidate_execution.batch_input_kind(kind) not in {None, "trajectory"}
        native_generator = bool(
            graph.get("workflow_mode")
            and category in {"Design engine", "Design pipeline"}
        )
        distribute = batching_controlled and policy["mode"] == "sharded"
        if not batching_controlled and (partitionable or native_generator):
            distribute = st.checkbox(
                "Partition this step into scheduler batches",
                value=partitionable and policy["mode"] == "sharded",
                disabled=not partitionable,
                key=key + "-execution-sharded",
                help="This splits independent inputs across scheduler jobs. It does not change the engine's own inference batch size.",
            )
        policy["mode"] = "sharded" if distribute else "native"
        if distribute:
            policy["one_batch_per_workstation"] = st.checkbox(
                "Run one batch at a time per workstation", value=policy.get("one_batch_per_workstation", False),
                key=key + "-execution-serial-batches",
                help="This step starts its next batch on a workstation once the current batch finishes there.",
            )
            if not batching_controlled:
                policy["batch_size"] = int(st.number_input(
                    "Inputs per scheduler batch", min_value=1, max_value=10000,
                    value=policy["batch_size"], key=key + "-execution-batch-size",
                ))
            policy["max_in_flight"] = int(st.number_input(
                "Batches in flight", min_value=1, max_value=32, value=policy["max_in_flight"],
                key=key + "-execution-in-flight",
                help="Includes queued and running batches. Workstations enforce their own worker and resource limits.",
            ))
            from mn_molecular_design_studio.campaign_objectives_ui import render_time_limits
            st.caption("Optional dispatch limits apply to this step from its start time. Active batches finish when a limit stops new work.")
            limits, execution_ready = render_time_limits(st, policy, key=key + "-execution-time")
            if execution_ready:
                for name in ("max_runtime_seconds", "deadline_at"):
                    policy.pop(name, None)
                policy.update(limits)
        else:
            for name in ("max_runtime_seconds", "deadline_at", "one_batch_per_workstation",
                         "workstation_pool", "workstation_batches"):
                policy.pop(name, None)

        automatic_settings(policy)
        st.caption("Studio assigns jobs automatically using your workstation access.")
        gpu_selector = st.text_input(
            "GPU selector", value=policy.get("gpu_device", ""), key=key + "-execution-gpu",
            help="Use auto, all, or device indices such as 0 or 0,1. The existing scheduler checks reservations.",
        ).strip()
        if gpu_selector:
            policy["gpu_device"] = gpu_selector
        else:
            policy.pop("gpu_device", None)

        columns = st.columns(3)
        policy["cpu_cores"] = int(columns[0].number_input(
            "CPU cores per job", min_value=1, max_value=256, value=policy["cpu_cores"], key=key + "-execution-cpu",
            help="For CPU-parallel pose assessment, this also sets the maximum number of pose workers inside each batch.",
        ))
        policy["ram_gb"] = float(columns[1].number_input(
            "RAM per job (GiB)", min_value=0., value=float(policy["ram_gb"]), key=key + "-execution-ram",
        ))
        policy["min_vram_gb"] = float(columns[2].number_input(
            "Minimum free VRAM (GiB)", min_value=0., value=float(policy["min_vram_gb"]), key=key + "-execution-vram",
        ))
        if distribute:
            policy["retries"] = int(st.number_input(
                "Retries per failed batch", min_value=0, max_value=5, value=policy["retries"], key=key + "-execution-retries",
            ))
            policy["incremental_cpu"] = st.checkbox(
                "Process completed batches while prediction continues (CPU)", value=policy["incremental_cpu"],
                key=key + "-execution-incremental",
            )
            policy["failure_policy"] = "partial" if st.checkbox(
                "Allow explicit partial candidate pools", value=policy["failure_policy"] == "partial",
                key=key + "-execution-partial",
            ) else "all"
        policy = candidate_execution.policy(policy)
        if not batching_controlled or policy != inherited:
            if batching_controlled and not candidate_execution.batch_override(data):
                policy["inherit_batch"] = True
            updates["execution"] = policy
        st.caption("Native sample counts and model microbatches stay in the engine controls. These settings apply to Studio scheduling.")
    return updates, execution_ready


def _shared_filter_effective_policy(graph, node_id, params):
    """Resolve the policy preview from current form values and graph lineage."""
    from mn_molecular_design_studio.pipeline_graph import (
        pipeline_filter_source_tools,
        resolve_pipeline_binder_format,
        resolve_pipeline_target_type,
    )
    from mn_molecular_design_studio.validation_acceptance import campaign_policy_from_node

    preview_graph = copy.deepcopy(graph)
    preview_node = next((item for item in preview_graph.get("nodes", [])
                         if item.get("id") == node_id), None)
    if preview_node:
        preview_node.setdefault("data", {})["params"] = copy.deepcopy(params)
    nodes = {item["id"]: item for item in preview_graph.get("nodes", [])}
    incoming = {}
    for edge in preview_graph.get("edges", []):
        if edge.get("source") in nodes and edge.get("target") in nodes:
            incoming.setdefault(edge["target"], []).append(edge["source"])
    target_type = resolve_pipeline_target_type(nodes, incoming, node_id)
    binder_format = resolve_pipeline_binder_format(nodes, incoming, node_id)
    source_tools = pipeline_filter_source_tools(nodes, incoming, node_id)
    preview_params = copy.deepcopy(params)
    if target_type:
        preview_params["resolved_target_type"] = target_type
    if binder_format:
        preview_params["resolved_binder_format"] = binder_format
    if not target_type or not binder_format:
        return target_type, binder_format, source_tools, None, None
    try:
        policy = campaign_policy_from_node(
            preview_params, target_type=target_type, binder_format=binder_format,
            source_tools=source_tools,
        )
    except ValueError as exc:
        return target_type, binder_format, source_tools, None, str(exc)
    return target_type, binder_format, source_tools, policy, None


def _analysis_input_profile(graph, node_id):
    """Describe the connected workflow lineage without assuming its artifacts exist."""
    nodes = {node["id"]: node for node in graph.get("nodes", [])}
    direct_ids = [edge["source"] for edge in graph.get("edges", [])
                  if edge.get("target") == node_id and edge.get("source") in nodes]
    queue = list(direct_ids)
    seen = set()
    kinds = []
    while queue:
        current = queue.pop(0)
        if current in seen:
            continue
        seen.add(current)
        item = nodes[current]
        kind = item.get("data", {}).get("kind", "")
        kinds.append(kind)
        queue.extend(edge["source"] for edge in graph.get("edges", [])
                     if edge.get("target") == current and edge.get("source") in nodes)

    categories = {NODE_CATALOG[kind]["category"] for kind in kinds if kind in NODE_CATALOG}
    design_sources = {"design_source", "generation_source", "backbone_source", "project_design_source"}
    has_saved_run = "run_source" in kinds
    design_categories = {"Design engine", "Design pipeline", "Sequence design"}
    has_design = bool(categories & design_categories or set(kinds) & design_sources)
    native_design_pipeline = "Design pipeline" in categories
    has_cofold = "Structure prediction" in categories or native_design_pipeline
    if has_saved_run:
        label = "Existing Run output · checked per candidate"
    elif ({NODE_CATALOG[nodes[source_id]["data"]["kind"]]["category"] for source_id in direct_ids}
          & design_categories
          and "Structure prediction" in {NODE_CATALOG[nodes[source_id]["data"]["kind"]]["category"] for source_id in direct_ids}):
        label = "Separate design + cofold inputs · matched by candidate identity"
    elif native_design_pipeline:
        label = "Complete native design workflow output"
    elif has_design and has_cofold:
        label = "Design → cofold path"
    elif has_design:
        label = "Design structures / sequences"
    elif has_cofold:
        label = "Cofold prediction output"
    else:
        label = "Connected candidate structures"
    return label, has_design, has_cofold, has_saved_run


def _render_connection_card(node, graph, values, facts):
    from mn_molecular_design_studio.pipeline_run_preview import connected_input_rows

    rows = list(connected_input_rows(graph, node, values, facts))
    if not rows:
        required = [port["label"] for port in NODE_CATALOG[node["data"]["kind"]]["inputs"]
                    if not port.get("optional")]
        if required:
            st.caption("Connect on the canvas · " + " · ".join(required))
        return
    with st.container(border=True):
        st.markdown("**Connected inputs**")
        for role, detail, status in rows:
            left, middle, right = st.columns([1.2, 2.8, .8], vertical_alignment="center")
            left.markdown(f"**{role}**")
            middle.markdown(re.sub(r"([\\\[\]<>*_~\x60$])", r"\\\1", detail))
            right.badge(status, color={"Connected": "green", "Feedback": "blue", "Disabled": "gray"}.get(status, "orange"))
        if node["data"]["kind"] == "ipsae":
            parents, _ = _connected_inputs(graph, node["id"])
            direct_categories = {NODE_CATALOG[p["data"]["kind"]]["category"] for p in parents}
            if "Structure prediction" in direct_categories and direct_categories & {"Design engine", "Design pipeline", "Sequence design"}:
                st.caption("Separate design and cofold outputs are paired by exact candidate or parent ID. Unmatched or ambiguous predictions still receive independent structure analysis, with design comparisons marked unavailable.")


def _render_field(field, values, key):
    name = field["name"]
    if name == "workstation_selection":
        # Placement belongs to the scheduler. Editing other fields must not change it.
        return values.get(name, field["default"])
    value = values.get(name, field["default"])
    label = field["label"]
    label = {"timesteps":"Diffusion timesteps", "seed":"Random seed (0 = random)"}.get(name, label)
    kwargs = {"key": key+"-"+name, "help":field.get("help")}
    if name == "scaffold_ids" and field["type"] == "json":
        from mn_molecular_design_studio.peptide_trap_ui import render_scaffold_selection

        return render_scaffold_selection(value, key=kwargs["key"])
    if name == "template_library" and field["type"] == "select":
        from mn_molecular_design_studio.kejia_idr_ui import render_template_library

        return render_template_library(value, key=kwargs["key"], show_counts=True)
    if field["type"] in {"json", "object"}:
        text = st.text_area(label, value=json.dumps(value, indent=2), **kwargs)
        try:
            parsed = json.loads(text)
            expected = list if field["type"] == "json" else dict
            if not isinstance(parsed, expected):
                raise ValueError("Expected a JSON list." if expected is list else "Expected a JSON object.")
            return parsed
        except ValueError as exc:
            st.error(str(exc))
            return text  # Graph validation rejects this value.
    if field["type"] == "boolean":
        return st.checkbox(label, value=bool(value), **kwargs)
    if field["type"] == "select":
        options = field["options"]
        labels = {"protein_mpnn":"ProteinMPNN", "ligand_mpnn":"LigandMPNN", "soluble_mpnn":"SolubleMPNN",
                  "molscrub_0_1_0":"MolScrub 0.1.0 defaults · fastest benchmark",
                  "molscrub_0_3_0_defaults":"MolScrub 0.3.0 defaults · 3 conformers, 400 FF iterations",
                  "molscrub_0_3_0_matched":"MolScrub 0.3.0 matched · 1 conformer, 200 FF iterations",
                  "classic":"Structure-based (classic)", "ligand_based":"Ligand-based", "hybrid":"Hybrid (receptor + reference ligand)",
                  "fast":"Fast", "balance":"Balanced", "detail":"Detailed",
                  "smiles":"SMILES", "ccd":"CCD component code",
                  "single_sequence":"Single sequence (no MSA)", "reference_then_colabfold":"Reference MSA; ColabFold if missing",
                  "protein_protein":"Protein / protein", "protein_ligand":"Protein / ligand",
                  "protein_dna":"Protein / DNA", "protein_rna":"Protein / RNA",
                  "protein_macrocyclic":"Protein / macrocyclic peptide",
                  "miniprotein":"Miniprotein", "scfv":"Antibody (scFv)", "vhh":"Nanobody (VHH)",
                  "trastuzumab_framework_vhvl":"Trastuzumab framework", "atezolizumab_framework_vhvl":"Atezolizumab framework",
                  "ocankitug_framework_vhvl":"Ocankitug framework", "caplacizumab_vhh":"Caplacizumab VHH",
                  "ozoralizumab_tnf_vhh":"Ozoralizumab TNF VHH", "vobarilizumab_il6r_vhh":"Vobarilizumab IL-6R VHH",
                  "custom":"Custom masked template", "dna_rna":"DNA / RNA", "ion":"Ion", "ligand":"Ligand", "lipid":"Lipid",
                  "protein":"Protein–protein", "interface":"Interface", "epitope":"Epitope", "idp":"Disordered region",
                  "alphafold3":"Official AlphaFold3", "openfold3":"OpenFold3 P2", "openbind0":"OpenBind-0",
                  "boltz2":"Boltz-2 weights", "protenix2":"Protenix V2", "rosettafold3":"RosettaFold3",
                  "intellifold2":"IntelliFold2", "opendde":"OpenDDE"}
        if name == "task_type":
            from mn_molecular_design_studio.scientific_tasks import PREDICTION_MODES
            labels.update(PREDICTION_MODES)
        return st.selectbox(label, options, index=options.index(value) if value in options else 0,
                            format_func=lambda v: labels.get(v, str(v)), **kwargs)
    if field["type"] == "number":
        integer = isinstance(field["default"], int)
        convert = int if integer else float
        return st.number_input(label, value=convert(value), step=1 if integer else .1,
                               min_value=convert(field["min"]) if "min" in field else None,
                               max_value=convert(field["max"]) if "max" in field else None,
                               disabled=name=="cfg_scale" and not values.get("classifier_free_guidance"), **kwargs)
    if name == "condition_spec":
        from mn_molecular_design_studio.rfd4_settings_ui import render_condition_spec

        return render_condition_spec(str(value), key=kwargs["key"], help_text=kwargs["help"])
    if field.get("multiline") or name in {"target_sequence", "target_protein_sequences", "partner_protein_sequences", "dna_sequences", "rna_sequences", "ligand_smiles", "options_json", "engine_overrides_json"}:
        height = 170 if name == "options_json" else 110 if "sequence" in name else 85
        if name == "target_protein_sequences" and kwargs["key"] in st.session_state:
            return st.text_area(label, value=None, height=height, **kwargs)
        return st.text_area(label, value=str(value), height=height, **kwargs)
    return st.text_input(label, value=str(value), **kwargs)


def _render_filter_options(values, spec, graph, node_id, observed_candidates, *, key):
    from mn_molecular_design_studio.candidate_selection import selection_policy
    from mn_molecular_design_studio.measurement_status import finite_number
    from mn_molecular_design_studio.output_vocabulary import DEFINITIONS
    from mn_molecular_design_studio.pipeline_graph import filter_metric_options

    metrics = {}
    methods = {}
    for item in filter_metric_options(graph, node_id, observed_candidates):
        name = item["field"]
        if name not in metrics or item["availability"] == "declared":
            metrics[name] = item
        if item.get("method"):
            methods.setdefault(name, set()).add(item["method"])

    fields = {field["name"]: field for field in spec["fields"]}
    saved_rows = {str(index): rule if isinstance(rule, dict) else {}
                  for index, rule in enumerate(values["rules"])}
    if values["metric"]:
        primary = {"field": values["metric"], "operator": values["operator"], "value": values["threshold"],
                   "upper_value": values["threshold_max"]}
        saved_rows = {"primary": primary, **saved_rows}
    rows = st.session_state.setdefault(key + "-filter-rows", saved_rows)
    saved_names = {row["field"] for row in rows.values() if row.get("field")}
    saved_names.update(values["required_metrics"])
    if values["ranking_metric"]:
        saved_names.add(values["ranking_metric"])
    options = list(dict.fromkeys([*metrics, *sorted(saved_names)]))
    labels = {name: metrics[name].get("label") or name for name in metrics}
    label_counts = Counter(labels.values())

    def metric_label(name):
        label = labels.get(name)
        if label is None:
            return f"{name} (saved setting)"
        unit = metrics[name].get("unit")
        if label_counts[label] > 1:
            return f"{label} · {name}"
        return f"{label} · {unit}" if unit and unit != "native" else label

    def add_rule():
        name = st.session_state[key + "-add-measurement"]
        direction = metrics.get(name, {}).get("direction")
        rows[uuid4().hex] = {"field": name.strip(), "operator": "<=" if direction == "lower" else ">="}

    with st.container(border=True):
        st.markdown("**Thresholds**")
        if not metrics:
            st.caption("Connect a step to discover measurements, or enter an exact measurement field.")
        values["rule_logic"] = st.radio(
            "Match thresholds", ["all", "any"], index=int(values["rule_logic"] == "any"),
            format_func={"all": "All", "any": "Any"}.get, horizontal=True, key=key + "-rule-logic",
        )
        operators = fields["operator"]["options"]
        values["metric"] = ""
        values["rules"] = []
        for position, (row_id, initial) in enumerate(rows.items(), start=1):
            row_key = f"{key}-threshold-{row_id}"
            with st.container(border=True):
                left, right = st.columns([3, 1])
                left.markdown(f"**Criterion {position}**")
                right.button(f"Remove criterion {position}", key=row_key + "-remove", on_click=rows.pop, args=(row_id,))
                columns = st.columns([3, 1, 2, 2])
                initial_field = initial.get("field")
                name = columns[0].selectbox("Measurement", options,
                                             index=options.index(initial_field) if initial_field in options else None,
                                             format_func=metric_label, key=row_key + "-measurement")
                initial_operator = initial.get("operator")
                operator = columns[1].selectbox("Comparison", operators,
                                                 index=operators.index(initial_operator) if initial_operator in operators else 0,
                                                 key=row_key + "-operator")
                value = columns[2].number_input(
                    "Minimum" if operator == "between" else "Threshold", value=finite_number(initial.get("value")),
                    step=0.1, format="%.12g", key=row_key + "-value",
                )
                rule = {**initial, "field": name, "operator": operator, "value": value}
                if operator == "between":
                    upper = finite_number(initial.get("upper_value", initial.get("max_value")))
                    rule["upper_value"] = columns[3].number_input("Maximum", value=upper, step=0.1,
                                                                  format="%.12g", key=row_key + "-maximum")
                if name in methods:
                    st.caption(" · ".join(sorted(methods[name])))
                if row_id == "primary":
                    values.update(metric=name, operator=operator, threshold=value)
                    if operator == "between":
                        values["threshold_max"] = rule["upper_value"]
                else:
                    values["rules"].append(rule)
        left, right = st.columns([3, 1], vertical_alignment="bottom")
        to_add = left.selectbox("Available measurements", list(metrics), index=None, format_func=metric_label,
                                 accept_new_options=True, placeholder="Choose a measurement or enter its field",
                                 key=key + "-add-measurement")
        right.button("Add threshold", disabled=not (to_add or "").strip(), key=key + "-add-rule", on_click=add_rule)

    with st.container(border=True):
        st.markdown("**Ranking and shortlist**")
        previous_ranking = values["ranking_metric"] or saved_rows.get("primary", {}).get("field", "")
        columns = st.columns(2)
        fallback = metric_label(values["metric"]) if values["metric"] else ""
        ranking_options = ["", *options]
        values["ranking_metric"] = columns[0].selectbox(
            "Rank by", ranking_options, index=ranking_options.index(values["ranking_metric"]),
            format_func=lambda name: metric_label(name) if name else (f"Use saved primary measurement · {fallback}" if fallback else "No ranking"),
            key=key + "-ranking-metric",
        )
        rank_by = values["ranking_metric"] or values["metric"]
        field_name = rank_by.split("/")[-1]
        definition = DEFINITIONS.get(field_name.removeprefix("common.")) if field_name.startswith("common.") else None
        directions = {"higher": "Higher values first", "lower": "Lower values first"}
        if definition and definition.direction in directions:
            values["higher_is_better"] = definition.direction == "higher"
            columns[1].caption(directions[definition.direction] + " · measurement definition")
        elif rank_by:
            suggested = metrics.get(rank_by, {}).get("direction")
            if rank_by == previous_ranking or suggested not in directions:
                suggested = "higher" if values["higher_is_better"] else "lower"
            values["higher_is_better"] = columns[1].selectbox(
                "Ranking direction", list(directions), index=list(directions).index(suggested),
                format_func=directions.get, key=f"{key}-ranking-direction-{rank_by}",
            ) == "higher"
        values["limit"] = st.number_input(
            "Top K per comparable protocol (0 = all passing)", min_value=0, max_value=100000,
            value=int(values["limit"]), step=1, key=key + "-limit",
            help="Eligible candidates are ordered by candidate ID when no ranking measurement is selected.",
        )

    with st.expander("Advanced selection"):
        values["passing_only"] = _render_field(fields["passing_only"], values, key)
        values["required_metrics"] = st.multiselect(
            "Require these measurements to be present", options, default=values["required_metrics"],
            format_func=metric_label, key=key + "-required-metrics",
        )
        for name in ("quantile", "quantile_parent_based", "manual_ids", "diversity_field", "max_per_cluster"):
            values[name] = _render_field(fields[name], values, key)
    st.caption("Pass, Fail, and Unresolved are recorded in Results. A missing measurement can leave a decision unresolved.")
    try:
        selection_policy(values)
    except ValueError as exc:
        st.error(str(exc))
        return False
    return True


def _render_workflow_parameter(parameter, value, key):
    from mn_molecular_design_studio.workflow_settings_ui import read_workflow_input, render_workflow_input

    raw = render_workflow_input(parameter, value, key=f"{key}-{parameter['name']}")
    return read_workflow_input(parameter, raw)


def _render_registered_node_settings(spec, values, key):
    from mn_molecular_design_studio.pipeline_tile_workflows import parameter_descriptors

    parameters = {parameter["name"]: parameter for parameter in parameter_descriptors(spec["workflow"])}
    columns = st.columns(2)
    for index, field in enumerate(spec["fields"]):
        name = field["name"]
        parameter = registered_parameter(spec["workflow"], parameters[name])
        value = values[name]
        if field["type"] == "number":
            value = (int if type(field["default"]) is int else float)(value)
        with columns[index % 2]:
            values[name] = _render_workflow_parameter(parameter, value, key)


def _render_rfantibody_mimosa_source(values, *, owner_id, project_id, key):
    from mn_molecular_design_studio import rfantibody_ui
    from mn_molecular_design_studio.target_editor import _target_storage_path

    upload = rfantibody_ui.select_mimosa_source(key=key + "-motif", project_id=project_id)
    if upload:
        try:
            path = _target_storage_path(upload.getvalue(), upload.name, owner_id=owner_id)
        except (ValueError, OSError) as exc:
            st.error(str(exc))
            return False
        values["mimosa_complex"] = str(path)
    if values.get("mimosa_complex"):
        st.caption(f"Source complex · {Path(values['mimosa_complex']).name}")
    else:
        st.caption("Select the source interaction complex in Datasets.")
    positions = values.get("mimosa_source_positions") or ""
    values["mimosa_source_positions"] = st.text_input(
        "Source motif residues", value=", ".join(positions) if isinstance(positions, list) else positions,
        key=key + "-motif-residues",
    )
    return True


def _render_tile_workflow_settings(tile, settings, node, graph, key, owner_id="", *, design_mode="", project_id="",
                                   shared_parameters=(), preview_inputs=(), local_interface=(), render_input=None):
    from mn_molecular_design_studio import docking_settings_ui
    from mn_molecular_design_studio.pipeline_tile_workflows import (
        connected_parameter_names, ligand_mode_fields, parameter_descriptors,
    )

    parents = {item["id"]: item["data"] for item in graph["nodes"]}
    sources = {}
    prepared_source = None
    pose_input = False
    for edge in graph["edges"]:
        if edge["target"] == node["id"] and edge["source"] in parents:
            parent = parents[edge["source"]]
            for name in connected_parameter_names(tile, edge.get("targetHandle", "in")):
                sources[name] = parent["label"]
                if name == "complex_pdb" and parent.get("kind") == "tile_complex_prepare":
                    from .screening_md import pose_preparation
                    pose_input = tile.output == "md_trajectory" and pose_preparation(graph, edge["source"])
                    if pose_input:
                        sources.update(ligand_sdf=parent["label"], ligand_key=parent["label"])
                    prepared_source = parent.get("params", {}).get("workflow_parameters", {}).get("source_pdb") or ""
    amber_source = sources.get("prepared_amber_system_file") if tile.workflow in OPENMM_MD_WORKFLOWS else None
    if amber_source:
        with st.container(border=True):
            st.markdown("**Prepared Amber system**")
            st.caption(f"Connected step · {amber_source}")
            st.caption("OpenMM uses the AmberTools topology and inherits the complex, ligand, bound residue, and preparation settings.")

    # workflow_request uses the step name as the job name. An existing explicit
    # override must remain editable, but a second name on a fresh step is misleading.
    descriptors = [dict(parameter) for parameter in parameter_descriptors(tile.workflow)
                   if parameter["name"] not in sources and parameter["name"] not in shared_parameters
                   and parameter["name"] not in local_interface
                   and (parameter["name"] != "job_name" or "job_name" in settings or parameter["required"])]
    opengbsa = tile.workflow == "ligand.md.opengbsa"
    if opengbsa:
        source_fields = connected_parameter_names(tile, "trajectory")
        descriptors = [parameter for parameter in descriptors if parameter["name"] in source_fields]
    from mn_molecular_design_studio.quality_tools import default_cpu_workers, uses_parallel_cpu

    if uses_parallel_cpu(tile.workflow):
        for field in descriptors:
            if field["name"] == "cpu_cores" and not field["required"]:
                field["default"] = default_cpu_workers(tile.workflow)
    values = dict(settings)
    preparing_library = tile.workflow == "library.prepare"
    creating_centroids = tile.workflow == "library.centroids"
    if preparing_library:
        from mn_molecular_design_studio.library_preparation_ui import FINGERPRINT_OPTION_NAMES, render_fingerprint_options
        from mn_molecular_design_studio.runtime import app_home, reference_root

        managed = {"create_centroids", "source_files"} | FINGERPRINT_OPTION_NAMES
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in managed]
        reference = reference_root()
        if reference.is_relative_to(app_home().resolve()):
            st.caption("Library preparation requires an external reference directory configured by a Studio administrator.")
        else:
            st.caption(f"Choose a new output folder under the configured external reference directory ({reference}).")
    if creating_centroids:
        from mn_molecular_design_studio.library_centroids_ui import CLUSTERING_DEFAULTS, render_clustering_options

        descriptors = [parameter for parameter in descriptors if parameter["name"] not in CLUSTERING_DEFAULTS]
        if "feature_manifest" not in sources and render_input:
            selected = render_input().get(node["id"])
            if selected:
                values.update(selected)
                descriptors = [p for p in descriptors if p["name"] not in {"library_id", "feature_manifest"}]
    mode_fields = ligand_mode_fields(tile, design_mode)
    for parameter in descriptors:
        if parameter["name"] in mode_fields:
            parameter["required"] = True
    if tile.workflow == "analysis.binderscope":
        st.caption("Use Data browser to analyze saved designs. This step accepts native campaign folders.")
        for parameter in descriptors:
            if parameter["name"] in {"native_run_dirs", "target_pdb"}:
                parameter["required"] = True

    ready = True
    connected_target = _target_connection(graph, node["id"], handle="target")
    if tile.workflow.startswith("detection."):
        managed = {"target_pdb", "chain_id", "chain_ids"}
        ready = _render_surface_tile_input(
            values, connected_target, connected="target_pdb" in sources, masif=tile.workflow == "detection.masif_seed",
            owner_id=owner_id, project_id=project_id, key=key,
        )
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in managed]
    elif tile.workflow in docking_settings_ui.DOCKING_WORKFLOWS | {
        "ligand.docking.unidock_pro_assessment", "ligand.docking.redock_assess",
    }:
        if "target_pdb" not in sources:
            ready = _select_tile_target(values, label="Target protein structure", owner_id=owner_id,
                                        project_id=project_id, key=key + "-docking-target")
        defaults = {parameter["name"]: parameter.get("default") for parameter in descriptors}
        target_path = connected_target.get("target_pdb") if connected_target is not None else (
            values.get("target_pdb") if "target_pdb" not in sources else None
        )
        if tile.workflow in {"ligand.docking.vina", "ligand.docking.autodock_gpu"}:
            _render_pipeline_receptor_check(target_path, owner_id=owner_id, key=key + "-receptor-check")
        _render_docking_box(values, defaults, target_path, key=key, rosetta=tile.workflow.endswith(".rosetta_ligand"))
        descriptors = [parameter for parameter in descriptors
                       if parameter["name"] not in docking_settings_ui.BOX_FIELDS | {"target_pdb"}]
        if tile.workflow in {"ligand.docking.unidock_pro_assessment", "ligand.docking.redock_assess"}:
            from .connected_ligand_screen import required_contact_inputs

            if tile.workflow.endswith("redock_assess"):
                engine = next(p for p in descriptors if p["name"] == "engine")
                values["engine"] = _render_workflow_parameter(engine, values.get("engine", "unidock_pro"), key)
                descriptors = [p for p in descriptors if p["name"] != "engine"]
            if values.get("engine", "unidock_pro") == "unidock_pro":
                values["docking_mode"] = st.radio(
                    "Uni-Dock Pro scoring", ["hybrid", "classic"], horizontal=True, format_func=str.title,
                    index=int(values.get("docking_mode") == "classic"), key=key + "-docking_mode",
                    help="Classic uses the receptor for scoring. Hybrid also uses the reference ligand. "
                         "The reference stays connected for alignment or assessment in either mode.")
            else:
                values.pop("docking_mode", None)
            descriptors = [p for p in descriptors if p["name"] != "docking_mode"]
            if node["id"] in required_contact_inputs(graph):
                st.caption("The H-bond filter needs a contact residue in author numbering (chain:number:name). "
                           "Use the same site and numbering file for all engines on this receptor.")
                for field in descriptors:
                    if field["name"] in {"contact_residue", "target_numbering_file"}:
                        field["required"] = True
            if values.get("engine") == "alphafold3":
                for field in descriptors:
                    if field["name"] == "accept_alphafold3_terms":
                        field["required"] = True
    elif tile.workflow == "ligand.affinity.nesso" or tile.design_modes:
        if "target_pdb" not in sources:
            ready = _select_tile_target(values, label="Target protein structure", owner_id=owner_id,
                                        project_id=project_id, key=key + "-target")
        target = connected_target if "target_pdb" in sources else values
        if tile.workflow == "ligand.affinity.nesso":
            _render_pipeline_receptor_check((target or {}).get("target_pdb"), owner_id=owner_id, key=key + "-receptor-check")
        _render_target_preview(target, key=key, chains=[], highlights=False)
        descriptors = [parameter for parameter in descriptors if parameter["name"] != "target_pdb"]
    elif tile.workflow == "refolding.af3_jax_cofolding" and "structure_templates" in sources:
        st.caption("Selected template chains correspond, in order, to the first protein sequences entered below.")
        _render_target_preview(connected_target, key=key, highlights=False)
    if tile.workflow == "analysis.validation_acceptance":
        from mn_molecular_design_studio.design_validation_ui import render_canvas_acceptance_policy

        parameter = next((item for item in descriptors if item["name"] == "acceptance_policy"), None)
        if parameter:
            try:
                with st.expander("Policy JSON"):
                    st.caption("Load a policy to populate the measurement settings below.")
                    initial_policy = _render_workflow_parameter(parameter, values.get("acceptance_policy"), key)
            except ValueError as exc:
                st.error(str(exc))
                ready = False
            else:
                st.markdown("**Acceptance measurements**")
                policy, ready = render_canvas_acceptance_policy(initial_policy, key=key + "-acceptance")
                if policy is None:
                    values.pop("acceptance_policy", None)
                else:
                    values["acceptance_policy"] = policy
            descriptors = [item for item in descriptors if item["name"] != "acceptance_policy"]
    if tile.workflow == "ligand.complex.prepare":
        from mn_molecular_design_studio.complex_preparation_ui import render_preparation_settings
        from mn_molecular_design_studio.md_pipeline_inputs_ui import select_md_dataset_input

        with st.container(border=True):
            st.markdown("**Source structure**")
            if "source_pdb" in sources:
                from .screening_md import pose_preparation
                if pose_preparation(graph, node["id"]):
                    st.caption("The filter supplies one passing reference pose. Its bound ligand continues with the complex.")
                if connected_target is not None:
                    source = readable_input_path(connected_target.get("target_pdb"), ("pdb", "ent"))
                else:
                    prepared = next((item.output for item in preview_inputs
                                     if item.artifact_type == "prepared_complex" and item.output), {})
                    source = readable_input_path((prepared.get("tile_artifact") or {}).get("path"), ("pdb", "ent"))
            else:
                source = select_md_dataset_input(
                    values, "source_pdb", "Structure to prepare (PDB)", ("pdb", "ent"), project_id=project_id, key=key,
                    help="Select a protein–ligand complex registered in Datasets.",
                )
        try:
            pdb_data = source.read_text(encoding="utf-8", errors="replace") if source is not None else ""
        except OSError as exc:
            st.error(f"Could not read the selected PDB: {exc}")
            return values, False
        if source is not None and (connected_target is not None or "source_pdb" not in sources):
            _render_target_preview({"target_pdb": source}, key=key, representation="cartoon+ball-and-stick",
                                   highlights=False)
        return render_preparation_settings(pdb_data, values, key=key, source_connected="source_pdb" in sources)

    if tile.workflow in {"ligand.md.prepare_amber", *OPENMM_MD_WORKFLOWS, "ligand.md.gromacs"}:
        from mn_molecular_design_studio.md_pipeline_inputs_ui import (
            MOLECULAR_INPUT_FIELDS, render_amber_parameters, render_inputs,
        )

        if pose_input:
            st.info("The selected pose supplies the prepared complex, matching ligand SDF and bound residue at run time.")
            for name in ("complex_pdb", "ligand_sdf", "ligand_key"):
                values.pop(name, None)
        elif not amber_source:
            prepared_output = next((item.output for item in preview_inputs
                                    if item.artifact_type == "prepared_complex" and item.output), {})
            prepared = readable_input_path((prepared_output.get("tile_artifact") or {}).get("path"), ("pdb", "ent"))
            ready = render_inputs(values, sources, key=key, project_id=project_id,
                                  prepared_source=prepared_source, prepared_complex=prepared)
        if tile.workflow == "ligand.md.prepare_amber":
            downstream_ids = {edge["target"] for edge in graph["edges"] if edge["source"] == node["id"]
                              and edge.get("targetHandle") == "amber_system"}
            downstream_kinds = {item["data"].get("kind") for item in graph["nodes"] if item["id"] in downstream_ids}
            preferred_engine = "gromacs" if downstream_kinds == {"tile_md_gromacs"} else None
            defaults = {parameter["name"]: parameter.get("default") for parameter in descriptors}
            settings_ready = render_amber_parameters(values, defaults, key=key, preferred_engine=preferred_engine)
            return values, ready and settings_ready
        managed_fields = set(MOLECULAR_INPUT_FIELDS)
        if tile.workflow in OPENMM_MD_WORKFLOWS:
            from mn_molecular_design_studio.openmm_protocol_ui import render_openmm_protocol

            protocol, recipe = render_openmm_protocol(
                values.get("preparation_protocol"), key=f"{key}-preparation_protocol",
                owner_id=owner_id, saved_recipe=values.get("preparation_recipe"),
            )
            values["preparation_protocol"] = protocol
            if recipe is not None:
                values["preparation_recipe"] = recipe
            else:
                values.pop("preparation_recipe", None)
            managed_fields.update(("preparation_protocol", "preparation_recipe"))
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in managed_fields]
    if tile.workflow in {*OPENMM_MD_WORKFLOWS, "ligand.md.gromacs"}:
        from mn_molecular_design_studio.md_pipeline_inputs_ui import render_engine_options, render_simulation_options

        with st.expander("Simulation settings", expanded=True):
            simulation, simulation_ready = render_simulation_options(values, key=key, include_solvent=not amber_source)
            simulation.update(render_engine_options(
                values, workflow=tile.workflow, replicas=simulation["replica_count"], key=key,
                protocol=values.get("preparation_protocol"), prepared=bool(amber_source),
            ))
        values.update(simulation)
        ready = ready and simulation_ready
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in simulation]
    shared = {}
    if tile.workflow == "detection.pesto":
        from mn_molecular_design_studio.surface_ui import render_pesto_interface

        shared["interface"] = render_pesto_interface(values.get("interface", "protein"), key=key + "-surface")
    elif tile.workflow == "detection.scannet":
        from mn_molecular_design_studio.surface_ui import render_scannet_options

        mode, use_msa = render_scannet_options(
            values.get("mode", "interface"), values.get("use_msa", False), key=key + "-surface",
        )
        shared.update(mode=mode, use_msa=use_msa)
    elif tile.workflow == "analysis.binderscope":
        from mn_molecular_design_studio.binderscope_ui import render_native_settings

        with st.container(border=True):
            st.markdown("**Native campaign settings**")
            shared.update(render_native_settings(values, key=key + "-binderscope", target_connected="target_pdb" in sources,
                                                 pipeline_project=project_id))
        target = connected_target if "target_pdb" in sources else {"target_pdb": shared.get("target_pdb")}
        _render_target_preview(target, key=key, highlights=False)
    elif tile.workflow == "design.rfpeptides":
        from mn_molecular_design_studio.rfpeptides_ui import render_binder_length, render_sampling

        shared["binder_length"] = render_binder_length(
            str(values.get("binder_length", "12-18")), key=key + "-binder-length",
        ).strip() or None
        shared.update(render_sampling(values, key=key))
    if tile.workflow == "structure.tmol":
        from mn_molecular_design_studio.tmol_ui import render_pipeline_inputs

        values, ready = render_pipeline_inputs(
            settings, connected=bool(sources.keys() & {"candidates_jsonl", "structure_paths"}),
            owner_id=owner_id, key=key,
        )
        managed = {"mode", "structure_paths", "source_run_dir", "candidates_jsonl", "prepare_ligands",
                   "ligand_params_files", "repeats"}
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in managed]
    if tile.workflow in BIOEMU2_WORKFLOWS:
        from mn_molecular_design_studio.bioemu2_ui import render_pipeline_inputs, render_sampling_settings

        values, ready = render_pipeline_inputs(settings, connected=bool(sources.keys() & {"candidates_jsonl", "structure_paths"}),
                                               owner_id=owner_id, key=key, project_id=project_id)
        shared.update(render_sampling_settings(values, mode=values["mode"], cuda=tile.workflow.endswith("_cuda"),
                                               key=key + "-bioemu2"))
        managed = {"mode", "structure_paths", "protein_sequences", "source_run_dir", "candidates_jsonl", "ligand_ccd_overrides"}
        if values["mode"] != "propagate":
            managed.add("lag_time_ns")
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in managed]
    ligand_uploads = {}
    if design_mode and owner_id:
        from mn_molecular_design_studio.ligand_tools_ui import (
            _save_omtra_pharmacophore_upload, _save_pgmg_pharmacophore_upload, _save_target_upload,
        )

        ligand_uploads = {
            "pocket_pdb": ("Pocket structure", ["pdb", "ent"], _save_target_upload),
            "pharmacophore_posp": ("PGMG pharmacophore", ["posp"], _save_pgmg_pharmacophore_upload),
            "pharmacophore_json": ("Pharmit pharmacophore", ["json"], _save_omtra_pharmacophore_upload),
        }
    native_task_tile = node["data"].get("kind") in {"tile_design_rfd3_tasks", "tile_design_boltzgen_tasks"}
    if native_task_tile:
        from mn_molecular_design_studio.design_settings_ui import render_design_task
        from mn_molecular_design_studio.target_editor import _target_storage_path

        rfd3 = tile.workflow == "design.rfdiffusion3"
        saved_task = settings.get("task")
        if rfd3:
            from mn_molecular_design_studio.rfdiffusion3_input import TASKS

            choices = {task: TASKS[task] for task in ("ligand_binder", "enzyme", "nucleic_acid_binder", "cyclic_peptide_binder")}
            task = render_design_task(choices, saved_task, key=key + "-design-task")
        else:
            from mn_molecular_design_studio.boltzgen_settings_ui import render_task

            task = render_task(saved_task, allowed=("small_molecule", "redesign"), key=key + "-design-task")
        values["task"] = task
        structure = "target_structure" if rfd3 else "target_pdb"
        if structure not in sources and task != "small_molecule":
            upload = select_dataset_files("Input structure", formats=("pdb", "ent", "cif", "mmcif"),
                                          project_id=project_id, key=key + "-input-structure")
            if upload:
                try:
                    values[structure] = str(_target_storage_path(upload.getvalue(), upload.name, owner_id=owner_id,
                                                                 allow_non_protein=rfd3))
                except (ValueError, OSError) as exc:
                    st.error(str(exc))
                    ready = False
            elif values.get(structure):
                st.caption(Path(values[structure]).name)
        managed = {"task", structure}
        if rfd3:
            from mn_molecular_design_studio import rfdiffusion3_input, rfdiffusion3_settings_ui

            condition_fields = {"target_chains", "ligands", "scaffolding_mode", "fixed_atoms", "unindex", "motif_contig",
                                "hotspots", "atom_conditions"}
            path = readable_input_path((connected_target or {}).get("target_pdb") if structure in sources else values.get(structure))
            info = None
            if path:
                try:
                    info = rfdiffusion3_input.inventory(path)
                    previous = settings if not saved_task or task == saved_task else {}
                    conditions = rfdiffusion3_settings_ui.render_structure_conditions(
                        task, info, previous, key=f"{key}-{task}-{path.stem}",
                    )
                    if task == "cyclic_peptide_binder":
                        conditions.update({name: settings[name] for name in ("target_chains", "hotspots") if name in settings})
                    for field in condition_fields:
                        values.pop(field, None)
                    values.update(conditions)
                except (OSError, ValueError, KeyError) as exc:
                    st.error(str(exc))
                    ready = False
            if saved_task and task != saved_task:
                for field in ("length_min", "length_max", "is_non_loopy", "ori_token"):
                    values.pop(field, None)
            if task == "cyclic_peptide_binder":
                st.caption("The cyclic encoding applies to the generated peptide. This step saves backbones.")
                values.setdefault("length_min", 12)
                values.setdefault("length_max", 12)
                values.setdefault("is_non_loopy", False)
            if task == "nucleic_acid_binder":
                values.setdefault("ori_token", [24, 20, 10])
            managed.update(condition_fields - ({"target_chains", "hotspots"} if task == "cyclic_peptide_binder" else set()))
            managed.update(("json_config", "input_files"))
        elif task == "small_molecule":
            from mn_molecular_design_studio.dataset_picker import choose

            ligand = choose("small_molecule", "Ligand", key=key+"-ligand", project_id=project_id)
            if ligand:
                values.update(ligand_type="smiles", ligand_value=ligand[0]["smiles"])
            elif settings.get("ligand_value"):
                st.caption("Keeping the current ligand.")
            managed.update(("ligand_type", "ligand_value", "redesign_residues"))
            if not values.get("ligand_value"):
                st.caption("Choose a ligand from Datasets.")
                ready = False
        else:
            managed.update(("ligand_type", "ligand_value"))
            if "hotspots" in local_interface:
                managed.add("redesign_residues")
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in managed]
    if tile.workflow in {"design.rfantibody_mimosa", "design.boltzgen_mimosa"}:
        from mn_molecular_design_studio.target_editor import _target_storage_path

        if tile.workflow == "design.rfantibody_mimosa":
            from mn_molecular_design_studio import rfantibody_ui

            condition = rfantibody_ui.render_mimosa_condition(
                values.get("mimosa_condition", "sequence_fixed"), key=key + "-guidance", allow_unconstrained=True,
            )
        else:
            from mn_molecular_design_studio.boltzgen_settings_ui import render_mimosa_condition

            # Saved graphs from before mode registration can omit this field.
            condition = render_mimosa_condition(values.get("mimosa_condition", "unconstrained"), key=key + "-guidance")
        values["mimosa_condition"] = condition
        values["task"] = "nanobody"
        if tile.workflow == "design.rfantibody_mimosa":
            values["mimosa_enabled"] = condition != "unconstrained"
            values.setdefault("framework", "h-NbBCII10")
        managed = {"task", "mimosa_condition", "mimosa_enabled", "mimosa_complex"}
        if condition != "unconstrained" and tile.workflow == "design.boltzgen_mimosa":
            from mn_molecular_design_studio.rfantibody_ui import render_mimosa_sampling

            from mn_molecular_design_studio.boltzgen_settings_ui import render_mimosa_cutoff, render_mimosa_loop

            shared.update(render_mimosa_sampling(values, key=key + "-mimosa"))
            shared["mimosa_contact_cutoff"] = render_mimosa_cutoff(
                values.get("mimosa_contact_cutoff", 8.0), key=key + "-mimosa-cutoff")
            shared["mimosa_design_loop"] = render_mimosa_loop(
                values.get("mimosa_design_loop", "CDR3"), key=key + "-mimosa-loop")
            upload = select_dataset_files('Source interaction complex', formats=['pdb', 'ent', 'cif', 'mmcif'], key=key + '-motif')
            if upload:
                try:
                    values["mimosa_complex"] = str(_target_storage_path(upload.getvalue(), upload.name, owner_id=owner_id))
                except (ValueError, OSError) as exc:
                    st.error(str(exc))
                    ready = False
            elif values.get("mimosa_complex"):
                st.caption(f"Source complex · {Path(values['mimosa_complex']).name}")
            elif ready:
                st.caption("Choose the source interaction complex from Datasets to configure motif guidance.")
            for parameter in descriptors:
                if parameter["name"] in {"mimosa_binder_chain", "mimosa_complex_target_chain"}:
                    parameter["required"] = True
            positions = values.get("mimosa_source_positions") or ""
            values["mimosa_source_positions"] = st.text_input(
                "Source motif residues", value=", ".join(positions) if isinstance(positions, list) else positions,
                key=key + "-motif-residues")
            managed.add("mimosa_source_positions")
            ready = ready and bool(values.get("mimosa_complex"))
        elif condition == "unconstrained":
            motif_inputs = {parameter["name"] for parameter in descriptors
                            if parameter["name"].startswith("mimosa_") and parameter["name"] not in {"mimosa_enabled", "mimosa_condition"}}
            for name in motif_inputs:
                values.pop(name, None)
            managed.update(motif_inputs)
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in managed]
    if tile.workflow in {"design.rfantibody", "design.rfantibody_mimosa"}:
        from mn_molecular_design_studio import rfantibody_input, rfantibody_ui

        baseline = tile.workflow == "design.rfantibody"
        with st.container(border=True):
            st.markdown("**Design mode**")
            if baseline:
                task = rfantibody_ui.render_design_task(values.get("task") or "antibody", key=key + "-task")
                shared["task"] = task
            else:
                task = values["task"]
            framework = rfantibody_ui.render_framework(task, key=key + "-framework", initial=values.get("framework"))
            shared["framework"] = framework
            if framework == "custom":
                try:
                    framework_file = rfantibody_ui.render_custom_framework_file(
                        owner_id, key=key + "-framework-file", project_id=project_id,
                        saved_path=values.get("framework_pdb"),
                    )
                except OSError as exc:
                    st.error(f"Could not save custom framework: {exc}")
                    ready = False
                else:
                    shared["framework_pdb"] = str(framework_file) if framework_file else None
                shared.update(rfantibody_ui.render_framework_chain_ids(task, values, key=key + "-framework"))
            else:
                shared["framework_pdb"] = None
            for parameter in descriptors:
                if parameter["name"] == "framework":
                    parameter["default"] = rfantibody_input.default_framework(task)
                    break
        custom_framework_fields = {"framework_pdb", "custom_heavy_chain", "custom_light_chain"}
        unsupported = {"bias_aas", "bias_by_res_json"}
        for name in unsupported:
            values.pop(name, None)
        hidden_fields = (custom_framework_fields - shared.keys()) | unsupported
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in hidden_fields]
        regions = rfantibody_ui.render_regions(task, values.get("regions"), key=key + "-regions")
        shared["regions"] = regions
        ready = ready and bool(regions)
        shared["number_of_designs"] = rfantibody_ui.render_design_count(
            values.get("number_of_designs", 1), key=key + "-count",
        )
        with st.expander("Advanced settings"):
            generation_only = st.checkbox(
                "Generation only", value=values.get("generation_only") is True, key=key + "-generation_only",
            )
            shared["generation_only"] = generation_only
            shared.update(rfantibody_ui.render_advanced_settings(
                values, regions, key=key, pipeline=True, generation_only=generation_only,
            ))
            shared["gpu_device"] = shared["gpu_device"] or None
            lengths = shared["loop_lengths"]
            try:
                rfantibody_input.normalize_loop_lengths(task, regions, lengths)
            except ValueError as exc:
                st.error(str(exc))
                ready = False
            if not lengths:
                shared["loop_lengths"] = None
        if generation_only:
            for name in rfantibody_ui.DOWNSTREAM_SETTINGS:
                values.pop(name, None)
            descriptors = [parameter for parameter in descriptors if parameter["name"] not in rfantibody_ui.DOWNSTREAM_SETTINGS]
        if baseline or values["mimosa_enabled"]:
            with st.expander("MIMOSA settings", expanded=not baseline):
                enabled = values.get("mimosa_enabled", False)
                if baseline:
                    enabled = rfantibody_ui.render_mimosa_enabled(enabled, key=key + "-mimosa_enabled")
                    shared["mimosa_enabled"] = enabled
                    condition_key = key + "-mimosa_condition"
                    if enabled:
                        condition = values.get("mimosa_condition", "sequence_fixed")
                        shared["mimosa_condition"] = rfantibody_ui.render_mimosa_condition(
                            str(condition).strip().lower(), key=condition_key, allow_unconstrained=False,
                        )
                    elif condition_key in st.session_state:
                        choice = st.session_state[condition_key]
                        st.session_state[condition_key] = choice
                        shared["mimosa_condition"] = choice
                if enabled:
                    source_ready = _render_rfantibody_mimosa_source(values, owner_id=owner_id, project_id=project_id, key=key)
                    ready = ready and source_ready and (baseline or bool(values.get("mimosa_complex")))
                    managed = {"mimosa_complex", "mimosa_source_positions"}
                    descriptors = [parameter for parameter in descriptors if parameter["name"] not in managed]
                    if not baseline:
                        for parameter in descriptors:
                            if parameter["name"] in {"mimosa_binder_chain", "mimosa_complex_target_chain"}:
                                parameter["required"] = True
                    shared.update(rfantibody_ui.render_mimosa_sampling(values, key=key + "-mimosa"))
                else:
                    descriptors = [parameter for parameter in descriptors
                                   if not parameter["name"].startswith("mimosa_") or parameter["name"] in shared]
        if "omit_aas" in shared and not shared["omit_aas"].strip():
            shared["omit_aas"] = None
    if tile.workflow == "design.rfdiffusion3":
        from mn_molecular_design_studio import rfdiffusion3_settings_ui as settings_ui

        with st.container(border=True):
            st.markdown("**Design sampling**")
            if values.get("scaffolding_mode") != "residue":
                minimum, maximum, length_ready = settings_ui.render_length(
                    values.get("length_min", 100), values.get("length_max", 150),
                    key=key + "-" + values["task"], scaffold=values.get("task") == "enzyme",
                )
                shared.update(length_min=minimum, length_max=maximum)
                ready = ready and length_ready
            shared.update(settings_ui.render_sampling(values, key=key))
        with st.expander("Sampling settings"):
            shared.update(settings_ui.render_optional_sampling(values, key=key))
            shared["cpu_cores"] = st.number_input("CPU cores", 1, 256, values.get("cpu_cores", 4), key=key + "-cpu")
            shared["ori_token"], center_error = settings_ui.render_design_center(
                json.dumps(values["ori_token"]) if values.get("ori_token") else "", key=key + "-" + values["task"] + "-design-center",
            )
            if center_error:
                st.error(center_error)
                ready = False
        if not shared["ori_token"]:
            values.pop("ori_token", None)
            shared["ori_token"] = None
        if path and info:
            try:
                rfdiffusion3_input.prepare_request({
                    **values, **shared, "target_structure": str(path),
                    **({"target_chains": _target_chains(node["data"].get("interface_overrides") or connected_target or {})
                        or list(info["chains"])} if values["task"] == "cyclic_peptide_binder" else {}),
                })
            except (OSError, TypeError, ValueError) as exc:
                st.caption(str(exc))
                ready = False
    if tile.workflow in {"design.boltzgen", "design.boltzgen_mimosa"}:
        from mn_molecular_design_studio import boltzgen_settings_ui as settings_ui

        with st.container(border=True):
            st.markdown("**Design sampling**")
            shared["num_designs"] = settings_ui.render_design_count(
                values.get("num_designs", 1 if not native_task_tile else settings_ui.DESIGN_COUNT_DEFAULT),
                key=key + "-num_designs", maximum=settings_ui.DESIGN_COUNT_MAX,
            )
            if not native_task_tile or values["task"] == "small_molecule":
                length, length_error = settings_ui.render_protein_length(
                    values.get("binder_length", settings_ui.PROTEIN_LENGTH_DEFAULT), key=key + "-binder_length",
                )
                shared["binder_length"] = length
                if length_error:
                    st.error(length_error)
                    ready = False
            if values.get("task") == "nanobody":
                scaffold = settings_ui.render_scaffold(values.get("scaffold_name", "7eow"), key=key + "-scaffold_name")
                shared["scaffold_name"] = scaffold
                if scaffold is None:
                    st.error("Choose a bundled BoltzGen scaffold.")
                    ready = False
        with st.expander("Sampling settings"):
            shared["sampling_steps"] = settings_ui.render_sampling_steps(
                values.get("sampling_steps", 500 if tile.workflow == "design.boltzgen_mimosa" else 20),
                key=key + "-sampling_steps",
            )
            shared["diffusion_batch_size"], batch_error = settings_ui.render_diffusion_batch_size(
                values.get("diffusion_batch_size"), key=key + "-diffusion_batch_size",
            )
            if batch_error:
                st.error(batch_error)
                ready = False
            shared["omit_amino_acids"] = settings_ui.render_omit_amino_acids(
                values.get("omit_amino_acids", ""), key=key + "-omit_amino_acids",
            )
            if not native_task_tile:
                shared["filter_binding_site_adherence"] = settings_ui.render_binding_site_filter(
                    values.get("filter_binding_site_adherence", False), key=key + "-filter_binding_site_adherence",
                )
            else:
                shared["filter_binding_site_adherence"] = False
            shared["additional_filters"] = settings_ui.render_additional_filters(values.get("additional_filters", []), key=key)
            if error := settings_ui.filter_settings_error(shared):
                st.error(error)
                ready = False
            # Existing explicit budgets keep their saved value. New campaigns use the design count.
            if "budget" not in settings:
                shared["budget"] = None
    if tile.workflow == "ligand.affinity.nesso":
        from mn_molecular_design_studio.ligand_tools_ui import render_nesso_settings

        with st.expander("Nesso settings"):
            shared.update(render_nesso_settings(values, key=key))
    if tile.workflow in docking_settings_ui.DOCKING_WORKFLOWS:
        rosetta = tile.workflow == "ligand.docking.rosetta_ligand"
        cpu_workers = default_cpu_workers(tile.workflow)
        initial = {"cpu_cores": min(128, cpu_workers) if rosetta else cpu_workers, **values}
        with st.expander("Docking settings"):
            if not rosetta:
                st.markdown("**Ligand preparation**")
                shared.update(docking_settings_ui.render_scrub_settings(initial, key=key))
            st.markdown("**Search settings**")
            shared.update(docking_settings_ui.render_search_settings(
                tile.workflow, initial, key=key, max_compounds=docking_settings_ui.compound_limit_max(tile.workflow, initial),
            ))
            shared["import_to_database"] = docking_settings_ui.render_results_import(
                initial.get("import_to_database", False), key=key,
            )
    if tile.workflow.startswith("ligand.generation."):
        from mn_molecular_design_studio import ligand_generation_settings
        from mn_molecular_design_studio.ligand_tools_ui import render_ligand_generation_settings

        with st.expander("Generation settings"):
            shared.update(render_ligand_generation_settings(values, key=key))
            engine = tile.workflow.removeprefix("ligand.generation.")
            if engine in ligand_generation_settings.CONTROLS:
                shared.update(ligand_generation_settings.render(engine, values, key=key))
    for parameter in descriptors:
        name = parameter["name"]
        if name in shared:
            value = shared[name]
            if value is None:
                values.pop(name, None)
            elif name in values or parameter["required"] or value != parameter.get("default"):
                values[name] = value
    descriptors = [parameter for parameter in descriptors if parameter["name"] not in shared]
    for required in (True, False):
        fields = [parameter for parameter in descriptors if parameter["required"] == required]
        if not fields:
            continue
        container = st.container(border=True) if required else st.expander("Optional settings")
        with container:
            if required:
                st.markdown("**Required settings**")
            columns = st.columns(2)
            for index, parameter in enumerate(fields):
                name = parameter["name"]
                default = parameter.get("default")
                with columns[index % 2]:
                    try:
                        value = settings.get(name, default)
                        if name in ligand_uploads:
                            label, extensions, save = ligand_uploads[name]
                            if set(extensions) & {"pdb", "ent", "cif", "mmcif"}:
                                upload = select_dataset_files(label, formats=extensions, key=f"{key}-{name}-dataset")
                            else:
                                upload = st.file_uploader(label + (" *" if required else ""), type=extensions,
                                                          key=f"{key}-{name}-upload")
                            if upload:
                                value = str(save(owner_id, upload.name, upload.getvalue()))
                            elif value:
                                st.caption(Path(value).name)
                        elif name == "gpu_device" and parameter["type"] == "object" and isinstance(value, str):
                            value = st.text_input("GPU device", value=value, key=f"{key}-{name}")
                        elif name == "target_chains" and parameter["type"].startswith("list[str]"):
                            from mn_molecular_design_studio.workflow_settings_ui import read_workflow_input, render_workflow_input

                            raw = render_workflow_input(parameter, value, key=f"{key}-{name}", standalone=True)
                            value = read_workflow_input(parameter, raw, standalone=True)
                        else:
                            value = _render_workflow_parameter(parameter, value, key)
                    except (ValueError, OSError) as exc:
                        st.error(str(exc))
                        ready = False
                        continue
                if value is None or isinstance(value, str) and not value.strip():
                    values.pop(name, None)
                elif required or name in settings or value != default:
                    values[name] = value
    if tile.workflow in {"design.rfantibody", "design.rfantibody_mimosa"} and values.get("mimosa_enabled"):
        rfantibody_ui.render_mimosa_source_preview(values, owner_id=owner_id, key=key + "-mimosa")
    if not local_interface and tile.category in {"Design engine", "Design pipeline", "Antibody and peptide design"}:
        complex_tasks = node["data"].get("kind") in {"tile_design_rfd3_tasks", "tile_design_boltzgen_tasks"}
        target = connected_target
        if not sources.keys() & {"target_pdb", "target_structure"}:
            target = {**values, "target_pdb": values.get("target_structure") or values.get("target_pdb")}
        _render_target_preview(target, key=key, chains=[] if complex_tasks else None,
                               representation="cartoon+ball-and-stick" if complex_tasks else "cartoon")
    if preparing_library:
        paths = values.get("source_files", [])
        selection = render_input() if render_input else {}
        new_dataset = node["id"] in selection
        if not new_dataset and paths:
            st.caption("Keeping the current library source.")
        if not new_dataset and not paths:
            ready = False
        sdf_only = bool(paths) and all(Path(path).suffix.lower() == ".sdf" for path in paths)
        options, options_ready = render_fingerprint_options(settings, key=key, sdf_only=sdf_only,
                                                             dataset=new_dataset)
        values.update(options)
        ready = ready and options_ready
    if creating_centroids:
        options, options_ready = render_clustering_options(settings, key=key)
        values.update(options)
        ready = ready and options_ready
    if opengbsa:
        from mn_molecular_design_studio.md_analysis_ui import render_opengbsa_options

        analysis, analysis_ready = render_opengbsa_options(settings, key=key)
        for name, value in analysis.items():
            if value is None:
                values.pop(name, None)
            else:
                values[name] = value
        ready = ready and analysis_ready
    return values, ready


def _centroid_manifest_row_count(path):
    """Return the available centroid rows for the active-learning seed input."""
    if not path:
        return None
    try:
        manifest = json.loads(Path(str(path)).read_text(encoding="utf-8"))
        count = int(manifest.get("row_count"))
    except (OSError, ValueError, TypeError, AttributeError):
        return None
    return count if count >= 0 else None


def _available_docking_machines(gpu_engine, owner_id=None):
    """Only show live, admitted workers. Saved lists do not override permissions."""
    from mn_molecular_design_studio.cluster.workstation_access import usable
    from mn_molecular_design_studio.cluster.store import Store
    from mn_molecular_design_studio.cluster import config as cluster_config
    from mn_molecular_design_studio.cluster.config import display_name

    machines = []
    for row in Store().workstation_reports(owner_id):
        if not usable(row):
            continue
        snapshot = row.get("snapshot") or {}
        resources = snapshot.get("resources") or {}
        if not snapshot.get("accept_jobs") or not snapshot.get("scheduler_online"):
            continue
        gpu_list = resources.get("free_gpus") if "free_gpus" in resources else resources.get("gpus", [])
        paused = {str(g) for g in row.get("paused_gpu_ids", [])}
        gpu_list = [gpu for gpu in gpu_list or [] if str(gpu.get("gpu_id")) not in paused]
        if gpu_engine and not gpu_list:
            continue
        machines.append({"id": row["id"], "name": display_name(row["name"]), "gpus": gpu_list,
                         "cpu_free": int(resources.get("cpu_free") or 0),
                         "local": row["id"] == cluster_config.identity(),
                         "heartbeat_stale": row.get("availability") != "online"})
    return machines


@pipeline_dataset_picker
def render_node_form(node, graph, *, key, render_input, owner_id, project_id="", include_node_updates=False,
                     observed_candidates=(), tool_preset=None, preview_inputs=(), search_cluster_runs=None, step_facts=None):
    from mn_molecular_design_studio.pipeline_prediction_ui import prediction_form, render_prediction_form
    from mn_molecular_design_studio.pipeline_saved_inputs import structure_names
    from mn_molecular_design_studio.dataset_picker import choose, sequence_text
    from mn_molecular_design_studio.pipeline_tile_workflows import TILES

    kind = node["data"]["kind"]
    spec = NODE_CATALOG[kind]
    level = pipeline_level(tool_preset)
    molecular_input = False
    if kind == "rf3":
        parents, _ = _connected_inputs(graph, node["id"])
        molecular_input = any(parent["data"]["kind"] == "cofold_input" for parent in parents)
        if not molecular_input:
            spec = dict(spec, fields=[f for f in spec["fields"] if not f.get("molecular_input_only")])
    shared_prediction = prediction_form(kind, spec["fields"], molecular_input=molecular_input)
    prediction_defaults = {field["name"]: field["default"] for field in shared_prediction[1].values()} if shared_prediction else {}
    values = node_form_defaults(kind)
    saved_params = node["data"]["params"]
    if kind == "prediction_localfold":
        from mn_molecular_design_studio.pipeline_graph import localfold_step_parameters

        saved_params = localfold_step_parameters(saved_params)
    values.update({k: copy.deepcopy(v) for k, v in saved_params.items()
                   if k in values or k in {"selected_candidate_ids", "configuration_migration", "prediction_config_version"}})
    if (kind in RFD4_ORIGINAL_DESIGN_NODES or kind == "bindcraft2") and "distributed_campaign" in node["data"]["params"]:
        values["distributed_campaign"] = copy.deepcopy(node["data"]["params"]["distributed_campaign"])
    if kind == "boltz2":
        values["prediction_config_version"] = 2
    from mn_molecular_design_studio.tool_presets_ui import canvas_rows
    display = canvas_rows({kind: spec}, tool_preset)[kind]
    with st.container(key="pipeline-node-form"):
        title = node["data"].get("label") or spec["label"]
        tiles = [name for name in display["tile_labels"] if name != title]
        render_tool_header(title, node["data"].get("description") or spec["description"],
                           eyebrow=" · ".join([display["category"], *tiles]), step=True)
        connections = st.container()
        if tool_preset is not None and kind not in tool_preset["nodes"]:
            st.caption("This step is outside your current tool view. You can still inspect and edit it here.")
        coldspot_support = spec.get("coldspot_support")
        hotspot_support = spec.get("hotspot_support")
        if hotspot_support == "conditional":
            st.caption("Hotspots are used for the protein-binder task; ligand-design tasks use their ligand or motif constraints instead.")
        elif hotspot_support == "unsupported":
            st.caption("This step does not accept binder hotspots.")
        if coldspot_support == "mapped":
            st.caption("BoltzGen maps coldspots to chain-local non-binding residues.")
        elif coldspot_support == "unsupported":
            st.caption("Coldspots are unavailable for this step.")
        rfd4_target = _target_connection(graph, node["id"]) if kind in RFD4_DESIGN_NODES else None
        native_rfd4_form = rfd4_target is not None and rfd4_target.get("target_input") != "idr"
        connected_rfd4_folding = kind in RFD4_FOLDING_NODES and any(
            edge["target"] == node["id"] for edge in graph["edges"]
        )
        if native_rfd4_form:
            annotations, interface_ready, interface_viewer = None, True, True
        else:
            interface_params = values
            interface_key = key + "-interface"
            if kind in {"boltzgen", "boltzgen_generator", "tile_design_boltzgen_tasks"}:
                task_key = key + ("-design-task" if kind == "tile_design_boltzgen_tasks" else "-task")
                task = st.session_state.get(task_key, values.get("task") or values.get("workflow_parameters", {}).get("task"))
                interface_params = {**values, "task": task}
                if task == "redesign":
                    interface_key += "-redesign"
            if kind == "tile_design_rfd3_tasks":
                settings = values["workflow_parameters"]
                task = st.session_state.get(key + "-design-task", settings.get("task"))
                interface_params = {**values, "workflow_parameters": {**settings, "task": task}}
            if kind in {"rfdiffusion", "genie3", "pxdesign", "protpardelle"}:
                task = st.session_state.get("generator-node-" + key + "-task", values["task"])
                interface_params = {**values, "task": task}
            if kind in {"complexa", "complexa_generator"}:
                task = st.session_state.get(key + "-complexa-task", values["pipeline_task"])
                interface_params = {**values, "pipeline_task": task}
            annotations, interface_ready, interface_viewer = _render_design_interface(
                node, graph, key=interface_key, owner_id=owner_id, params=interface_params,
            )
        if preview_inputs:
            from mn_molecular_design_studio.pipeline_input_previews import render_connected_structures

            render_connected_structures(preview_inputs, graph, key=key, owner_id=owner_id,
                                        project_id=project_id, search_cluster_runs=search_cluster_runs)
        if kind in {"prediction_af3_cuda", "cofold_input"}:
            _render_target_preview(_target_connection(graph, node["id"], handle="target"), key=key, highlights=False)
        if kind in RFD4_DESIGN_NODES | RFD4_FOLDING_NODES or kind in {
            "bindcraft2", "bindcraft2_generator", "turbocraft2", "boltzgen", "boltzgen_generator",
            "rfd3", "pxdesign_pipeline", "genie3_pipeline", "protpardelle_pipeline",
        }:
            target = _target_connection(graph, node["id"]) or {}
            override = None if connected_rfd4_folding else values.get("target_structure") or values.get("target_pdb")
            if override:
                target = {**target, "target_pdb": override}
            if not interface_viewer and values.get("task") not in {"unconditional", "symmetry"}:
                _render_target_preview(target, key=key, chains=[] if values.get("task") in {
                    "antibody", "tcr", "cyclic_peptide_binder", "small_molecule_binder",
                } else None)
        if kind == "active_docking":
            receptors = {edge["source"] for edge in graph["edges"]
                         if edge["target"] == node["id"] and edge.get("targetHandle") == "receptor"}
            receptor = next((item["data"]["params"] for item in graph["nodes"] if item["id"] in receptors
                             and item["data"]["kind"] == "active_target" and item["data"].get("enabled", True)), {})
            if receptor.get("target_pdb"):
                _render_docking_receptor(_input_coordinates(receptor["target_pdb"]), receptor, key=key)
        if spec["workflow"] or shared_prediction or kind == "active_docking":
            st.markdown("### Tool settings")
        ready = True
        if native_rfd4_form:
            from mn_molecular_design_studio.rfd4_proteina_ui import render_connected_design

            allowed = next(field["options"] for field in spec["fields"] if field["name"] == "task")
            values, annotations, ready = render_connected_design(
                values, rfd4_target, node["data"].get("interface_overrides"), kind=kind, key=key + "-rfd4",
                owner_id=owner_id, project_id=project_id, allowed_tasks=allowed,
            )
        elif connected_rfd4_folding:
            from mn_molecular_design_studio.rfd4_proteina_ui import render_connected_folding

            values = render_connected_folding(values, key=key + "-rfd4", cuda=kind == "rfd4_fold_cuda")
        elif kind in TILES:
            tile = TILES[kind]
            if tile.design_modes:
                from mn_molecular_design_studio.pipeline_tile_workflows import LIGAND_DESIGN_MODES

                modes = {"": "Automatic from inputs", **{mode: LIGAND_DESIGN_MODES[mode] for mode in tile.design_modes}}
                selected = values.get("ligand_design_mode", "")
                values["ligand_design_mode"] = st.selectbox(
                    "Design mode", list(modes), index=list(modes).index(selected),
                    format_func=modes.get, key=key + "-ligand-design-mode",
                )
            values["workflow_parameters"], ready = _render_tile_workflow_settings(
                tile, values["workflow_parameters"], node, graph, key, owner_id,
                design_mode=values.get("ligand_design_mode", ""), project_id=project_id,
                shared_parameters=prediction_defaults, preview_inputs=preview_inputs, render_input=render_input,
                local_interface=({"non_binding_residues" if name == "coldspots" else name for name in annotations}
                                 if interface_viewer else ()),
            )
        elif kind == "active_results":
            st.caption("Review the retained compounds and import selected records from the Results page.")
        elif kind == "binder_context":
            values["clear_unselected"] = st.checkbox(
                "Clear inherited annotations when overrides are empty",
                value=bool(values.get("clear_unselected", False)),
                key=key + "-clear-unselected",
                help="A blank list inherits the corresponding Target list unless this option is enabled.",
            )
            node["data"]["params"]["clear_unselected"] = values["clear_unselected"]
            with st.container(border=True):
                contexts = render_input()
                ready = node["id"] in contexts
                if ready:
                    values.update(contexts[node["id"]])
        elif kind in {"active_library", "active_seed"}:
            port = "features" if kind == "active_library" else "centroids"
            inherited = any(edge["target"] == node["id"] and edge.get("targetHandle") == port
                            for edge in graph["edges"])
            with st.container(border=True):
                if inherited:
                    st.caption("Use the manifest from the connected preparation step.")
                    ready = True
                else:
                    contexts = render_input()
                    ready = node["id"] in contexts
                    if ready:
                        values.update(contexts[node["id"]])
            for field_spec in spec["fields"]:
                if field_spec["name"] in {"sample_size", "sampling_seed"}:
                    if field_spec["name"] == "sample_size":
                        centroid_count = None if inherited else _centroid_manifest_row_count(values.get("centroid_manifest"))
                        if centroid_count is not None:
                            if centroid_count < 1:
                                st.error("The selected centroid dataset contains no compounds.")
                                ready = False
                                continue
                            maximum = min(int(field_spec.get("max", centroid_count)), centroid_count)
                            current = int(values.get("sample_size") or field_spec["default"])
                            values["sample_size"] = min(max(current, int(field_spec["min"])), maximum)
                            st.caption(f"Selected centroid set: {centroid_count:,} compounds. The initial docking sample cannot exceed this count.")
                            bounded_field = {**field_spec, "max": maximum}
                            values[field_spec["name"]] = _render_field(bounded_field, values, key)
                            continue
                    values[field_spec["name"]] = _render_field(field_spec, values, key)
        elif kind == "active_target":
            with st.container(border=True):
                contexts = render_input()
                ready = node["id"] in contexts
                if ready:
                    values.update(contexts[node["id"]])
            align_field = next(field for field in spec["fields"] if field["name"] == "align_longest_axis_to_x")
            values["align_longest_axis_to_x"] = _render_field(align_field, values, key)
            for name in ("alignment_ligand_sdf", "reference_ligand_sdf"):
                field = next(field for field in spec["fields"] if field["name"] == name)
                ligand = choose("structure", field["label"], formats=("sdf",), project_id=project_id,
                                key=key+"-"+name)
                if ligand:
                    values[name] = str(ligand[0].path)
                elif values.get(name):
                    st.caption(f"Current ligand · {Path(values[name]).name}")
                elif name == "reference_ligand_sdf":
                    values[name] = values.get("alignment_ligand_sdf") or ""
            from mn_molecular_design_studio.docking_settings_ui import render_box_coordinates

            st.markdown("**Docking box**")
            values.update(render_box_coordinates(values, key=key))
            _render_docking_receptor(_input_coordinates(values.get("target_pdb")), values, key=key)
        elif kind == "active_docking":
            st.info("Intermediate compounds and scores stay in external job files. Database import is disabled for every active-learning batch on every computer. Set the optional final shortlist in Final results.")
            engine_field = next(field for field in spec["fields"] if field["name"] == "engine")
            previous_engine = values.get("engine", "UniDock Pro")
            values["engine"] = _render_field(engine_field, values, key)
            if values["engine"] != previous_engine:
                profile = ("total_score", "REU") if values["engine"] == "RosettaLigand" else ("binding_energy", "kcal/mol") if values["engine"] == "AutoDock-GPU" else ("vina_score", "kcal/mol")
                values.update(score_field=profile[0], score_units=profile[1], score_direction="Lower is better")
            gpu_engine = values["engine"] in {"UniDock Pro", "GNINA", "AutoDock-GPU"}
            st.caption("Studio uses available computers permitted for your account.")
            machines = []
            try:
                machines = _available_docking_machines(gpu_engine, owner_id)
            except (OSError, ValueError, KeyError, TypeError):
                machines = []
            current_workers = values.get("worker_nodes") if isinstance(values.get("worker_nodes"), list) else []
            worker_specs = []
            for machine in machines:
                machine_id = machine["id"]
                gpu_ids = [str(gpu.get("gpu_id", index)) for index, gpu in enumerate(machine["gpus"])]
                old = next((item for item in current_workers if isinstance(item, dict) and item.get("node_id") == machine_id), {})
                cpu_available = int(machine["cpu_free"])
                if machine["local"]:
                    # The campaign coordinator holds one scheduled CPU slot while it queues the docking shard.
                    cpu_available = max(0, cpu_available - 1)
                if cpu_available < 1:
                    continue
                selected_cpus = min(cpu_available, max(1, int(old.get("cpu_cores") or cpu_available)))
                selected_gpus = gpu_ids[:1] if gpu_engine else []
                batch_share = min(100, max(1, int(old.get("batch_share") or 1)))
                worker_specs.append({"node_id": machine_id, "gpu_devices": selected_gpus,
                                     "gpu_device": selected_gpus[0] if selected_gpus else "none",
                                     "cpu_cores": int(selected_cpus), "name": machine["name"],
                                     "local": machine["local"], "batch_share": batch_share})
            if worker_specs:
                values["worker_nodes"] = worker_specs
            else:
                # A temporary lack of resources must not hide the tool controls
                # or silently remove an existing draft's worker selection.
                if values["engine"] != previous_engine:
                    values["worker_nodes"] = []
                st.info("No compatible worker is free. You can save the draft. Check availability before running.")
            fields = [field for field in spec["fields"] if field["name"] not in {"worker_nodes", "engine"}
                      and (field["name"] not in {"search_mode", "docking_mode"} or values["engine"] == "UniDock Pro")]
            with st.container(border=True):
                st.markdown("**Docking and batch settings**")
                columns = st.columns(2)
                for index, field_spec in enumerate(fields):
                    with columns[index % 2]:
                        field_key = key + "-" + values["engine"] if field_spec["name"] in {"score_field", "score_units", "score_direction"} else key
                        values[field_spec["name"]] = _render_field(field_spec, values, field_key)
        elif kind == "molecule_source":
            from mn_molecular_design_studio.grouped_dataset_inputs_ui import render

            mode = st.radio("Selection", ["Dataset members", "Match targets and designs"],
                            index=int(bool(values["grouped_inputs"])), horizontal=True, key=key+"-dataset-mode")
            if mode == "Dataset members":
                chosen = render_input() if render_input else {}
                if node["id"] in chosen:
                    values["grouped_inputs"] = {}
                    st.caption("Save step captures the selected proteins and their saved coordinates.")
                    ready = True
                else:
                    ready = bool(values.get("source_run_dir"))
                    if ready:
                        st.caption("Keeping the saved selection.")
            else:
                st.caption("Connect a Target Structure step and this Database selection to the workflow. Each selected target uses its own structure and designs.")
                values["grouped_inputs"] = render(key, owner_id, project_id, values["grouped_inputs"])
                if values["grouped_inputs"]:
                    values["source_run_dir"] = ""
                ready = bool(values["grouped_inputs"])
        elif kind == "target" and any(step["data"]["params"].get("grouped_inputs") for step in graph["nodes"]):
            st.info("The grouped Database selection supplies the structure and chains for this step in each target branch.")
        elif kind in {"target", "compound_set_input", "ligand_sdf_input", "run_source", "design_source", "generation_source", "backbone_source", "project_design_source", "md_source"}:
            with st.container(border=True):
                contexts = render_input()
                ready = node["id"] in contexts
                if ready:
                    values.update(contexts[node["id"]])
            if kind in {"design_source","generation_source","backbone_source","project_design_source"}:
                ready = ready and bool(values.get("selected_candidate_ids"))
        elif kind == "docked_pose_rank":
            from mn_molecular_design_studio.docked_pose_shortlist import CONTACT_METHODS

            connected = {entry["data"]["kind"] for entry in graph["nodes"] for link in graph["edges"]
                         if entry["id"] == link["source"] and link["target"] == node["id"]}
            if connected == {"docked_pose_assess"}:
                st.caption("Contact rules are evaluated in the connected pose assessment step.")
            else:
                choice = values.get("contact_rule_method", "native_ligand_interactions")
                values["contact_rule_method"] = st.selectbox("Evaluate contact rules with", list(CONTACT_METHODS),
                    index=list(CONTACT_METHODS).index(choice), format_func=CONTACT_METHODS.get,
                    key=key + "-contact-filter-method",
                    help="This method applies the contact rules. Other enabled analyses still report their own evidence.")
                if values["contact_rule_method"] not in connected:
                    st.warning("Connect the chosen interaction analysis to Rank MD shortlist.")
                    ready = False
            field = next(field for field in spec["fields"] if field["name"] == "shortlist_limit")
            values["shortlist_limit"] = _render_field(field, values, key)
        elif kind == "interaction_reference":
            from .interaction_profile_ui import render

            ready = render(values, owner_id, project_id, key) and ready
        elif kind == "interaction_similarity":
            from .interaction_profile_ui import explain

            explain()
        elif kind == "docked_pose_source":
            from mn_molecular_design_studio.docked_pose_shortlist_ui import render

            query = next((entry["data"]["params"].get("pharmacophore_query", "") for entry in graph["nodes"]
                          if entry["data"]["kind"] in {"pharmit_pose_match", "docked_pose_assess"}
                          and entry["data"]["params"].get("pharmacophore_query")), "")
            worker_local = any(entry["data"]["kind"] == "docked_pose_assess" for entry in graph["nodes"]
                               if any(link["source"] == node["id"] and link["target"] == entry["id"] for link in graph["edges"]))
            screen_connected = any(link["target"] == node["id"] and link.get("targetHandle") == "screen"
                                   for link in graph["edges"])
            values = render(values, owner_id=owner_id, project_id=project_id, key=key,
                            pharmacophore_query=query, worker_local=worker_local, screen_connected=screen_connected,
                            screen_mode=next((n["data"]["params"].get("docking_mode", "") for n in graph["nodes"]
                                              if n["data"]["kind"] == "active_docking"), ""))
        elif kind in {"pharmit_pose_match", "docked_pose_assess"}:
            from mn_molecular_design_studio.engine.workflow_engine.workflows.pharmit_pose import load_reference, stage_reference

            if kind == "docked_pose_assess":
                from mn_molecular_design_studio.docked_pose_shortlist_ui import render_assessment_settings

                settings, error = render_assessment_settings(values, key=key)
                values.update(settings)
                if error:
                    st.warning(error)
                    ready = False
            st.caption("Compare enabled feature positions while keeping the ligand in its saved pose.")
            query = st.file_uploader("Pharmit query", type=["json"], key=key + "-pharmit-query",
                                     help="Use a query saved in the coordinate frame of the selected receptor.")
            try:
                if query is not None:
                    values["pharmacophore_query"] = str(stage_reference(owner_id, query.getvalue()))
                if values.get("pharmacophore_query"):
                    reference = load_reference(Path(values["pharmacophore_query"]))
                    st.caption(Path(values["pharmacophore_query"]).name)
                    reference_source = reference.get("source")
                    if (kind == "docked_pose_assess" and isinstance(reference_source, dict)
                            and {"dataset_id", "structure_id", "contact_analysis_run_id"} <= reference_source.keys()):
                        st.caption("Use a matching FastRelax control from Datasets or prepare it once with this step’s settings.")
            except (OSError, ValueError) as exc:
                st.error(str(exc))
                ready = False
        elif kind == "sequence_set_input":
            from mn_molecular_design_studio.pipeline_molecule_inputs import sequence_collection

            records = choose("protein", "Protein sequences", multiple=True, project_id=project_id,
                             key=key+"-sequences")
            if records:
                values["sequences"] = sequence_text(records)
            elif values["sequences"]:
                st.caption("Keeping the current collection. Choose saved records to replace it.")
            try:
                rows = sequence_collection(values["sequences"]) if values["sequences"].strip() else []
                ready = bool(rows)
                if rows:
                    st.caption("1 sequence record" if len(rows) == 1 else f"{len(rows)} sequence records")
                    with st.expander("Preview sequences"):
                        for row in rows[:20]:
                            st.text(row["name"])
                            st.code(row["protein_sequences"], language=None)
                        if len(rows) > 20:
                            st.caption("Showing the first 20 records.")
            except ValueError as exc:
                st.warning(str(exc))
                ready = False
        elif kind == "structure_set_input":
            selected = choose("structure", "Structures", multiple=True, project_id=project_id, key=key+"-collection")
            if selected:
                values["structure_paths"] = [str(file.path) for file in selected]
            elif values["structure_paths"]:
                st.caption("Keeping the current collection. Choose saved records to replace it.")
            paths = values["structure_paths"]
            ready = bool(paths)
            if ready:
                saved_names = structure_names(paths, project_id)
                names = [saved_names.get(str(path), Path(path).name) for path in paths]
                index = 0 if len(paths) == 1 else st.selectbox(
                    "Preview structure", range(len(paths)), format_func=lambda i: names[i],
                    key=key + "-collection-preview",
                )
                _render_target_preview({"target_pdb": paths[index]}, key=key, highlights=False)
        elif kind == "cofold_input":
            from mn_molecular_design_studio.pipeline_molecule_inputs import target_sequence_source

            values["task_type"] = _render_field(next(f for f in spec["fields"] if f["name"] == "task_type"), values, key)
            task_type = values["task_type"]
            nodes = {item["id"]: item["data"] for item in graph["nodes"] if item["data"].get("enabled", True)}
            wired = {edge["targetHandle"]: nodes[edge["source"]] for edge in graph["edges"]
                     if edge["target"] == node["id"] and edge["source"] in nodes}
            target = _target_connection(graph, node["id"], handle="target") if "target" in wired else None
            has_compound_selection = False
            if "sequences" not in wired:
                records = choose("protein", "Target sequence", key=key+"-primary", project_id=project_id)
                if records:
                    values.update(target_protein_sequences=records[0]["sequence"], sequence_file="")
                elif values.get("target_protein_sequences") or values.get("sequence_file"):
                    if st.checkbox("Clear saved target sequences", key=key+"-clear-sequences"):
                        values.update(target_protein_sequences="", sequence_file="")
                elif "target" in wired:
                    st.caption("Leave empty to use the sequence from the connected structure.")
            if "target" not in wired:
                templates = choose("structure", "Target structure template (optional)", key=key+"-template",
                                   project_id=project_id)
                if templates:
                    values["target_pdb"] = str(templates[0].path)
                elif values.get("target_pdb"):
                    st.caption(f"Template · {Path(values['target_pdb']).name}")
                if values.get("target_pdb") and st.checkbox("Clear target template", key=key+"-clear-template"):
                    values["target_pdb"] = ""
                if values.get("target_pdb"):
                    field = next(field for field in spec["fields"] if field["name"] == "target_chain_id")
                    values["target_chain_id"] = _render_field(field, values, key)
                _render_target_preview(values, key=key, highlights=False)
            if task_type in {"protein_protein", "protein_macrocyclic"} and "partners" not in wired:
                partners = choose("protein", "Partner sequence", key=key+"-partner", project_id=project_id)
                if partners:
                    values["partner_protein_sequences"] = partners[0]["sequence"]
                elif values["partner_protein_sequences"]:
                    st.caption("Keeping the current partner sequence.")
            elif task_type == "protein_ligand" and "compounds" not in wired:
                choice = render_input()
                has_compound_selection = node["id"] in choice
                if has_compound_selection and not choice[node["id"]]:
                    # The editor freezes this selection on Save step.
                    values.update(ligand_input_type="smiles", ligand_smiles="", ligand_ccd_codes="", compound_name="")
                elif not choice and (values["ligand_smiles"] or values["ligand_ccd_codes"]):
                    st.caption("Keeping the current ligand selection.")
            elif task_type in {"protein_dna", "protein_rna"}:
                kind_name = task_type.removeprefix("protein_")
                chains = choose(kind_name, kind_name.upper()+" sequences", key=key+"-"+kind_name,
                                multiple=True, project_id=project_id)
                if chains:
                    values[kind_name+"_sequences"] = ":".join(chain["sequence"] for chain in chains)
                elif values[kind_name+"_sequences"]:
                    st.caption("Keeping the current nucleotide sequences.")
            sequence_source = target_sequence_source(values, wired)
            if sequence_source:
                st.caption(f"Target sequence source · {sequence_source}")
            has_target = bool("sequences" in wired or (target or {}).get("target_pdb")
                              or values.get("target_protein_sequences", "").strip() or values.get("sequence_file"))
            has_partner = bool("partners" in wired or values.get("partner_protein_sequences", "").strip())
            ready = has_target
            if task_type in {"protein_protein", "protein_macrocyclic"}:
                ready = has_target and has_partner
                if task_type == "protein_macrocyclic":
                    values["cyclic_partner"] = True
            elif task_type == "protein_ligand":
                if "compounds" in wired or has_compound_selection:
                    ready = has_target
                elif values.get("ligand_input_type") == "ccd":
                    values["ligand_smiles"] = ""
                    ready = has_target and bool(values.get("compound_set_file") or values.get("ligand_ccd_codes", "").strip())
                else:
                    values["ligand_ccd_codes"] = ""
                    ready = has_target and bool(values.get("compound_set_file") or values.get("ligand_smiles", "").strip())
            elif task_type in {"protein_dna", "protein_rna"}:
                ready = has_target and bool(values.get(task_type.removeprefix("protein_") + "_sequences", "").strip())
            if not ready:
                st.info("Choose saved inputs or connect source steps for the selected prediction task.")
        elif kind in {"esm_if1", "caliby", "boltzgen_inverse"}:
            from mn_molecular_design_studio.inverse_folding_ui import render_inputs

            structure, initial = _sequence_structure_input(node, graph, values, owner_id=owner_id)
            with st.container(key="inverse-node"):
                updated, error = render_inputs(
                    kind, owner_id=owner_id, key_prefix=key + "-inverse", initial=initial,
                    connected=True, connected_structure=structure, project_id=project_id,
                    batch=any(item.artifact_type == "structure_set" for item in preview_inputs),
                )
            values.update({f["name"]: updated[f["name"]] for f in spec["fields"] if f["name"] in updated})
            ready = not error
            if error:
                st.caption(error)
        elif kind in {"ipsae", "rosetta_metrics"}:
            if kind == "ipsae":
                profile, has_design, has_cofold, has_saved_run = _analysis_input_profile(graph, node["id"])
                st.info(f"**Input profile:** {profile}")
                st.caption("Per-candidate evidence detection · analyzes saved structures only; no prediction is launched.")
                with st.expander("What can be measured", expanded=False):
                    st.markdown(
                        "- **Saved target–binder complex:** heavy-atom contacts, inter-chain Cα clashes, and chain Cα B-factors.\n"
                        "- **Saved pairwise PAE:** ipSAE, binder→target and target→binder i_pAE, plus i_pDAE.\n"
                        "- **Separate design and cofold complexes:** binder-only fitted RMSD (shape), target-aligned binder-pose RMSD, and interface-contact preservation. The target is aligned; the binder is not refit.\n"
                        "- **Native RFD4 refold:** its target-backbone-aligned binder RMSD remains separately attributed to RFD4.\n"
                        "- **Target hotspots:** hotspot contact measurements.\n\n"
                        "ipSAE and PAE-derived values require a saved pairwise PAE matrix. Missing files or annotations are reported as unavailable; they are never replaced with zero."
                    )
                if not has_cofold:
                    st.caption("Design-only path: structure measurements need a saved target–binder complex with binder and target chain roles. PAE scores and design-to-cofold comparisons need their corresponding saved files.")
                elif has_design:
                    st.caption("Design and cofold stages are connected. Comparisons still run only for candidates that retain both structures.")
                if has_saved_run:
                    st.caption("Run outputs can contain a mix of these per-candidate inputs; the execution inspects each candidate rather than assigning one mode to the whole Run.")
                from mn_molecular_design_studio.ipsae_settings_ui import render_analysis_cutoffs

                values.update(render_analysis_cutoffs(values, key=key))
                st.caption("For pass/reject decisions, connect Validation & Acceptance after this analysis.")
            else:
                st.caption("Adds PyRosetta interface energy, shape complementarity, buried surface area, and related metrics to each connected predicted complex.")
        elif kind == "surface_analysis":
            from mn_molecular_design_studio.surface_ui import render_masif_chain, render_pesto_interface, render_scannet_options

            connected_target = _target_connection(graph, node["id"]) or {}
            ready = _render_surface_tile_input(
                values, connected_target, connected=True, masif=False, owner_id=owner_id,
                project_id=project_id, key=key,
            )
            target_chains = values["chain_ids"]
            if not ready:
                st.warning("Connect a target structure and select at least one protein chain.")
                ready = False
            else:
                values["masif_chain_id"] = render_masif_chain(target_chains, values["masif_chain_id"], key=key)
            st.caption("PeSTo and ScanNet keep their individual prediction modes. Surf2Spot and MaSIF-seed run on the same selected target; MaSIF-seed uses the chain chosen above.")
            with st.container(border=True):
                st.markdown("**PeSTo and ScanNet modes**")
                values["pesto_interface"] = render_pesto_interface(values["pesto_interface"], key=key + "-surface")
                values["scannet_mode"], values["scannet_use_msa"] = render_scannet_options(
                    values["scannet_mode"], values["scannet_use_msa"], key=key + "-surface",
                )
        elif kind == "sabr":
            from mn_molecular_design_studio.sabr_ui import render_numbering_settings

            with st.container(border=True):
                st.markdown("**Numbering and loop settings**")
                st.caption("Pipeline annotations use IMGT numbering on the connected antibody chains.")
                values.update(render_numbering_settings(values, key=key + "-sabr"))
        elif kind in SHARED_SCHEMA_NODE_KINDS:
            with st.container(border=True):
                _render_registered_node_settings(spec, values, key)
        elif kind == "af2":
            from mn_molecular_design_studio import af2_settings_ui
            from mn_molecular_design_studio.prediction_configuration import AF2_MODES, af2_input_settings

            upstream, _ = _connected_inputs(graph, node["id"])
            direct = any(parent["data"]["kind"] == "cofold_input" for parent in upstream)
            fields = {field["name"]: field for field in spec["fields"]}
            values = af2_input_settings(values, molecular_input=direct)
            with st.container(border=True):
                st.markdown("**Prediction settings**")
                if direct:
                    values.update(af2_validation_mode="target_only", use_binder_template=False, use_interface_template=False)
                    st.caption(AF2_MODES["target_only"])
                else:
                    mode_field = {**fields["af2_validation_mode"], "options": list(AF2_MODES)}
                    values["af2_validation_mode"] = _render_field(mode_field, values, key)
                    st.caption(AF2_MODES[values["af2_validation_mode"]])
                values["multimer"] = af2_settings_ui.render_parameter_family(values["multimer"], key=key + "-multimer")
                values["model_count"] = af2_settings_ui.render_model_count(values["model_count"], key=key + "-model_count")
            with st.expander("Optional settings"):
                values.update(af2_settings_ui.render_optional_settings(
                    values, key=key + "-af2", max_recycles=max(20, values["num_recycles"]),
                    max_depth=max(4096, values["msa_max_depth"]),
                ))
                values["seed"] = _render_field(fields["seed"], values, key)
                if values["af2_validation_mode"] == "conditioned_self_consistency":
                    for name in ("use_binder_template", "use_interface_template"):
                        values[name] = _render_field(fields[name], values, key)
                else:
                    values.update(use_binder_template=False, use_interface_template=False)
        elif kind == "esm_binder":
            st.caption("Uses the selected target chain’s sequence; no MSA is required. The output contains designed sequences and ESMFold2-predicted complexes for downstream ProteinMPNN or structure-prediction steps.")
            if interface_viewer and len(_target_chains(annotations)) != 1:
                st.warning("ESMFold2 Binder Design requires exactly one target chain.")
                ready = False
            from mn_molecular_design_studio.esmfold2_binder_ui import (
                render_binder_shape, render_binder_type, render_design_count, render_sampling_options,
            )

            values["binder_type"] = render_binder_type(values["binder_type"], key=key + "-esm-binder-type")
            values["num_designs"] = render_design_count(values["num_designs"], key=key + "-esm-num-designs")
            shape, shape_error = render_binder_shape(values["binder_type"], values, key=key + "-esm")
            values.update(shape)
            if shape_error:
                st.error(shape_error)
                ready = False
            with st.expander("Optional settings", expanded=False):
                steps = values["optimization_steps"]
                legacy_steps = (min(steps, 10), max(steps, 300))
                values.update(render_sampling_options(
                    values, key=key, step_bounds=legacy_steps, step_size=10 if 10 <= steps <= 300 else 1,
                ))
                columns = st.columns(2)
                optional = [f for f in spec["fields"] if f["name"] in {"learning_rate", "compile_model", "checkpoint_lm"}]
                for index, field in enumerate(optional):
                    with columns[index % 2]:
                        values[field["name"]] = _render_field(field, values, key)
        elif kind == "filter":
            ready = _render_filter_options(values, spec, graph, node["id"], observed_candidates, key=key)
        elif kind == "md_analysis":
            from mn_molecular_design_studio.md_analysis_ui import render_md_analysis_options
            from mn_molecular_design_studio.md_pipeline import recorded_ligand_resname, resolve_source, source_selections

            parents, _ = _connected_inputs(graph, node["id"])
            source = next((parent["data"]["params"] for parent in parents if parent["data"]["kind"] == "md_source"), {})
            try:
                selections = source_selections(source)
            except ValueError:
                selections = []
            md_batch = len(selections) > 1
            previous = next((item.output for item in preview_inputs
                             if item.artifact_type == "md_trajectory" and item.output), {})
            ligand_hint = ""
            topology = None
            if md_batch:
                from mn_molecular_design_studio.batching import batch_plan
                from mn_molecular_design_studio.candidate_execution import node_policy

                policy = node_policy(graph, {"kind": "md_analysis"})
                size = policy["batch_size"] if policy["mode"] == "sharded" else len(selections)
                plan = batch_plan(len(selections), size)
                limit = policy["max_in_flight"] if policy["mode"] == "sharded" and not policy.get("one_batch_per_workstation") else 1
                st.markdown("### Execution")
                st.markdown("**Trajectory batching · Pipeline settings**")
                st.caption(f"{len(selections)} trajectories · {plan['batch_count']} scheduler jobs · "
                           f"{min(size, len(selections))} trajectories per job · "
                           f"{min(limit, plan['batch_count'])} jobs in flight · {policy['cpu_cores']} CPU cores per job.")
                st.caption("Auto ligand selection checks each topology independently. An explicit selection applies to every trajectory.")
            elif project_id and selections:
                source = selections[0]
                if source["source_run_dir"].startswith("cluster://"):
                    from mn_molecular_design_studio.md_source_ui import remote_ligand_hint

                    ligand_hint = remote_ligand_hint(source, owner_id)
                    st.caption("The source workstation checks atom selections against its topology during analysis.")
                else:
                    try:
                        _, topology, _, _, option = resolve_source(source, owner_id=owner_id, project_id=project_id)
                    except (OSError, ValueError, RuntimeError):
                        st.caption("The recorded ligand name is unavailable. The analysis will check the connected topology.")
                    else:
                        ligand_hint = recorded_ligand_resname(option.get("study"))
            elif previous:
                topology = readable_input_path((previous.get("md_source") or {}).get("topology_path"),
                                               ("pdb", "ent", "cif", "mmcif", "prmtop", "parm7", "gro", "psf"))
                ligand_hint = (previous.get("source_metadata") or {}).get("ligand_resname") or ""
            values, analysis = render_md_analysis_options(values, key=key, ligand_hint=ligand_hint, topology_path=topology,
                                                           pipeline_batch=md_batch)
            ready = analysis is not None
        elif kind == "shared_filter":
            st.caption("Accept or reject candidates using measurements from connected steps. BinderScope is a separate analysis.")
            columns = st.columns(2)
            for index, name in enumerate(("binder_format", "target_type", "policy_profile")):
                field_spec = next(field for field in spec["fields"] if field["name"] == name)
                with columns[index % 2]:
                    values[name] = _render_field(field_spec, values, key)

            # Resolve the same graph context used by pipeline compilation. The
            # editor used to show only the stored `rules` list here, although
            # the reference profile populated its real rules later at compile
            # time. Showing the compiled preview makes the visible criteria
            # match the acceptance policy that will actually run.
            from mn_molecular_design_studio.validation_acceptance import METRICS
            resolved_target, resolved_format, source_tools, effective_policy, preview_error = (
                _shared_filter_effective_policy(graph, node["id"], values)
            )
            active_profile = values.get("policy_profile", "auto")
            has_custom_rules = bool(values.get("rules"))
            reference_profile = active_profile == "bindcraft2_reference" or (
                active_profile == "auto" and not has_custom_rules
            )

            if reference_profile:
                if not resolved_target or not resolved_format:
                    st.info("The reference thresholds are selected automatically after the connected target type and binder task are known. Set those inputs or choose them above to preview the effective criteria.")
                elif preview_error:
                    st.warning(preview_error)
                if effective_policy:
                    preset = effective_policy.get("reference_preset", {})
                    st.markdown("**Effective mandatory acceptance criteria**")
                    st.caption(
                        f"{preset.get('tool', 'BindCraft2')} reference · "
                        f"{preset.get('binder_format', resolved_format).replace('_', ' ').title()} · "
                        f"{preset.get('target_type', resolved_target).replace('_', ' ').title()} target · "
                        f"source: {', '.join(source_tools) if source_tools else 'connected candidate evidence'}"
                    )
                    rows = []
                    for rule in effective_policy["mandatory_filters"]:
                        metric = METRICS.get(rule.get("metric_id"), {})
                        rows.append({
                            "Measurement": metric.get("label", rule["field"]),
                            "Pass criterion": f"{rule['operator']} {rule['value']:g}",
                            "Units": metric.get("unit", ""),
                        })
                    if rows:
                        st.dataframe(rows, hide_index=True, width="stretch")
                        st.caption("These are rejection gates. A missing or unavailable required measurement does not pass. The native design workflow’s own pass/reject result remains a separate decision.")
                    inactive = preset.get("inactive_criteria", [])
                    if inactive:
                        with st.expander("Reference criteria not applied on this path", expanded=False):
                            st.caption("These BindCraft2 reference checks are not silently treated as passing; this connected evidence source cannot provide them as compatible measurements.")
                            for reason in inactive:
                                st.markdown(f"- {reason}")
                    if not rows:
                        st.error("This profile has no compatible mandatory measurements for the current connected path.")
                    with st.expander("Optional informational measurements · no rejection gate", expanded=False):
                        scores_field = next(field for field in spec["fields"] if field["name"] == "informational_scores")
                        values["informational_scores"] = _render_field(scores_field, values, key)
                        st.caption("These measurements are recorded or used for ranking only; they do not change pass/reject status.")
                st.caption("To set different rejection thresholds, choose **Custom**. The reference profile above is resolved from the connected workflow and is not stored as an empty rules list.")
            else:
                with st.container(border=True):
                    st.markdown("**Custom mandatory rejection rules**")
                    rules_field = next(field for field in spec["fields"] if field["name"] == "rules")
                    values["rules"] = _render_field(rules_field, values, key)
                    scores_field = next(field for field in spec["fields"] if field["name"] == "informational_scores")
                    values["informational_scores"] = _render_field(scores_field, values, key)
                resolved_target, resolved_format, source_tools, effective_policy, preview_error = (
                    _shared_filter_effective_policy(graph, node["id"], values)
                )
                if values.get("rules"):
                    if effective_policy:
                        st.dataframe([{
                            "Measurement": METRICS.get(rule.get("metric_id"), {}).get("label", rule["field"]),
                            "Pass criterion": f"{rule['operator']} {rule['value']:g}",
                        } for rule in effective_policy["mandatory_filters"]], hide_index=True, width="stretch")
                        st.caption("Each required measurement must meet its threshold.")
                    elif preview_error:
                        st.warning(preview_error)
                else:
                    st.warning("Add at least one mandatory measurement and threshold before using this filter.")

            columns = st.columns(2)
            ranking_field = next(field for field in spec["fields"] if field["name"] == "ranking_metric")
            exclude_field = next(field for field in spec["fields"] if field["name"] == "exclude_native_rejected")
            with columns[0]:
                values["ranking_metric"] = _render_field(ranking_field, values, key)
            with columns[1]:
                values["exclude_native_rejected"] = _render_field(exclude_field, values, key)
        elif kind in {"abmpnn", "ligandmpnn", "foundry_mpnn"}:
            from mn_molecular_design_studio import mpnn_ui

            initial = dict(values)
            antibody = kind == "abmpnn"
            initial["num_seq_per_target"] = int(initial.pop("sequences")) * int(initial.pop("number_of_batches", 1))
            if initial.get("noise_level") not in ("", None):
                initial["noise_level"] = float(initial["noise_level"])
            elif "noise_level" in initial:
                initial["noise_level"] = None
            cdr_fields = {f"CDR{number}": f"redesign_cdr{number}" for number in range(1, 4)}
            if antibody:
                initial["cdr_regions"] = [region for region, field in cdr_fields.items() if initial.pop(field)]
            structure, initial = _sequence_structure_input(node, graph, initial, owner_id=owner_id)
            with st.container(key="mpnn-node"):
                updated, error = mpnn_ui.render_inputs(
                    owner_id=owner_id, key_prefix=key if antibody else key + "-mpnn",
                    initial=initial, connected=True, connected_structure=structure, abmpnn_only=antibody,
                )
            values["sequences"] = updated["num_seq_per_target"]
            if antibody:
                values.update({field: region in updated["cdr_regions"] for region, field in cdr_fields.items()})
            if kind == "foundry_mpnn":
                values["number_of_batches"] = 1
            for field in spec["fields"]:
                name = field["name"]
                if name not in updated:
                    continue
                value = updated[name]
                if isinstance(value, dict):
                    value = json.dumps(value) if value else ""
                if name == "noise_level":
                    value = "" if value is None else str(value)
                if name == "seed" and value is None:
                    value = 0
                values[name] = value
            ready = not error
            if error:
                st.caption(error)
        elif kind in {'pxdesign','rfdiffusion','genie3','protpardelle'}:
            from mn_molecular_design_studio.generator_ui import render_inputs
            connected = _target_connection(graph, node["id"])
            updated,_,error=render_inputs(kind,owner_id=owner_id,key_prefix='generator-node-'+key,
                                          initial=values,connected_target={**connected, **annotations}
                                          if interface_viewer else connected,include_jobs=False,
                                          show_connected_preview=not interface_viewer)
            updated['target_chains']=','.join(updated['target_chains'])
            if connected is not None:
                updated["target_pdb"] = ""
            if interface_viewer:
                updated.update(target_chains="", hotspots="")
            allowed={f['name'] for f in spec['fields']}
            values.update({k:('' if v is None else v) for k,v in updated.items() if k in allowed})
            ready=not error
            if error:st.caption(error)
        elif kind == "complexa" and _target_connection(graph, node["id"]) is None:
            from mn_molecular_design_studio import complexa_ui

            fields = {field["name"]: field for field in spec["fields"]}
            with st.container(border=True):
                st.markdown("**Design sampling**")
                values["binder_length"] = complexa_ui.render_binder_length(values["binder_length"], key=key)
                values["num_designs"] = complexa_ui.render_design_count(
                    values["num_designs"], key=key, maximum=fields["num_designs"]["max"],
                )
            with st.expander("Optional settings"):
                values.update(complexa_ui.render_sampling_options(
                    values, task="protein_binder", key=key,
                ))
        elif kind in {"complexa", "complexa_generator"}:
            from mn_molecular_design_studio.complexa_ui import render_inputs
            connected = _target_connection(graph, node["id"])
            updated,_,error=render_inputs(owner_id=owner_id,key_prefix=key+'-complexa',generation_only=kind == "complexa_generator",
                                          initial=values,connected_target={**connected, **annotations}
                                          if interface_viewer else connected,include_jobs=False,
                                          show_connected_preview=not interface_viewer)
            updated['target_chains']=','.join(updated['target_chains'])
            if interface_viewer:
                updated.update(target_pdb="", target_chains="", hotspots="")
            values.update({name: value for name, value in updated.items() if name in values})
            ready=not error
            if error:st.caption(error)
        elif kind in {"bindcraft2", "bindcraft2_generator", "turbocraft2"}:
            from mn_molecular_design_studio import bindcraft2_settings_ui as settings_ui
            from mn_molecular_design_studio.engine.workflow_engine.workflows.bindcraft2 import BC2_SCAFFOLD_EDIT_DEFAULTS
            from mn_molecular_design_studio.pipeline_graph import bindcraft2_native_overrides

            connected_target = _target_connection(graph, node["id"]) or {}
            generator_only = kind == "bindcraft2_generator"
            initial_modality = values["modality"]
            with st.container(border=True):
                st.markdown("**Design settings**")
                modality = settings_ui.render_modality(initial_modality, key=key)
                values["modality"] = modality
                saved_shape = initial_modality == modality
                length = values["binder_length"] if saved_shape else ""
                values["binder_length"], error = settings_ui.render_binder_length(modality, length, key=key)
                if error:
                    st.error(error)
                    ready = False
                if modality in BC2_SCAFFOLD_EDIT_DEFAULTS:
                    values["scaffold_edits"] = st.text_area(
                        "Scaffold edit regions", value=values["scaffold_edits"] if saved_shape else "", height=95,
                        key=f"{key}-{modality}-scaffold_edits", placeholder=BC2_SCAFFOLD_EDIT_DEFAULTS[modality],
                        help="Leave blank to use the native preset for this scaffold.",
                    )
                else:
                    values["scaffold_edits"] = ""
                count = int(values["num_designs"])
                attempts = count if generator_only else int(values["max_trajectories"])
                final_designs, max_attempts = settings_ui.render_design_goal(
                    count=count, attempts=attempts, generator_only=generator_only, key=key,
                )
                values["num_designs"] = max_attempts if generator_only else final_designs
            if not generator_only:
                values["max_trajectories"] = max_attempts
            with st.expander("Optional settings"):
                initial_objective = values["conformational_objective"]
                sequence_target = connected_target.get("target_input") == "idr"
                objective = settings_ui.render_objective(
                    initial_objective, modality, key=key,
                    second_target=bool(st.session_state.get(key + "-use-second-target", values["second_target"])),
                )
                values["conformational_objective"] = objective
                values["second_target"], second_error = _render_bindcraft2_second_target(
                    values["second_target"], key=key, owner_id=owner_id, project_id=project_id,
                    disabled=sequence_target or objective != "none",
                )
                if not generator_only:
                    values["redesign_interface"] = settings_ui.render_redesign_interface(values["redesign_interface"], key=key)
                if modality == "homo_oligomer":
                    values["binder_copies"] = settings_ui.render_binder_copies(values["binder_copies"], key=key)
                if modality == "multidomain":
                    values["number_of_domains"] = settings_ui.render_number_of_domains(values["number_of_domains"], key=key)
                (values["design_properties"], values["excluded_amino_acids"], values["amino_acid_bias"],
                 options_error) = settings_ui.render_design_options(values, modality, key=key)
                if not generator_only:
                    filters = values["quality_filters"] if saved_shape and initial_objective == objective else {}
                    values["quality_filters"] = settings_ui.render_quality_filters(filters, modality, objective, key=key)
                seed_column, worker_column, cpu_column = st.columns(3)
                with seed_column:
                    values["campaign_seed"] = settings_ui.render_seed(int(values["campaign_seed"]), key=key)
                values["workers_per_gpu"] = str(settings_ui.render_workers(worker_column, values["workers_per_gpu"], key=key))
                values["cpu_cores"] = cpu_column.number_input("CPU cores", 1, 256, values["cpu_cores"], key=key + "-cpu")
                with st.expander(f"Advanced {spec['label']} settings"):
                    values["engine_overrides_json"] = settings_ui.render_engine_overrides(
                        values["engine_overrides_json"], key=key,
                    ).strip() or "{}"
                if not interface_viewer and not sequence_target:
                    coldspots = next(field for field in spec["fields"] if field["name"] == "coldspots")
                    values["coldspots"] = _render_field(coldspots, values, key)
                try:
                    bindcraft2_native_overrides(values)
                except ValueError as exc:
                    st.error(str(exc))
                    ready = False
                if error := options_error or second_error:
                    st.error(error)
                    ready = False
        elif kind == "rfd3":
            from mn_molecular_design_studio import rfdiffusion3_settings_ui as settings_ui

            target = _target_connection(graph, node["id"]) or {}
            path = readable_input_path(target.get("target_pdb"))
            if path:
                from mn_molecular_design_studio.rfdiffusion3_input import inventory

                try:
                    conditions = settings_ui.render_structure_conditions(
                        "protein_binder", inventory(path), values, key=key + "-conditions-" + path.stem,
                    )
                except (ValueError, OSError) as exc:
                    st.error(str(exc))
                    ready = False
                else:
                    values.update(ligands=conditions.get("ligands", []), atom_conditions=conditions.get("atom_conditions", []))
            lengths = values["binder_length"].split("-", 1)
            try:
                minimum, maximum = int(lengths[0]), int(lengths[-1])
            except ValueError:
                minimum, maximum = 100, 150
            with st.container(border=True):
                st.markdown("**Design sampling**")
                minimum, maximum, length_ready = settings_ui.render_length(minimum, maximum, key=key)
                ready = ready and length_ready
                values["binder_length"] = f"{minimum}-{maximum}"
                values.update(settings_ui.render_sampling(values, key=key))
            with st.expander("Optional settings"):
                values.update(settings_ui.render_optional_sampling(values, key=key))
                values["cpu_cores"] = st.number_input("CPU cores", 1, 256, values["cpu_cores"], key=key + "-cpu")
                values["ori_token"], center_error = settings_ui.render_design_center(
                    json.dumps(values["ori_token"]) if values["ori_token"] else "", key=key + "-design-center",
                )
                if center_error:
                    st.error(center_error)
                    ready = False
        elif kind in {"boltzgen", "boltzgen_generator"}:
            from mn_molecular_design_studio import boltzgen_settings_ui as settings_ui

            fields = {field["name"]: field for field in spec["fields"]}
            generator = kind == "boltzgen_generator"
            with st.container(border=True):
                st.markdown("**Design settings**")
                task = settings_ui.render_task(values["task"], allowed=fields["task"]["options"], key=key + "-task")
                values["task"] = task
                error = None
                if task == "protein":
                    values["binder_length"], error = settings_ui.render_protein_length(
                        values["binder_length"], key=key + "-binder_length",
                        upper_limit=max([2000, *map(int, re.findall(r"\d+", values["binder_length"]))]),
                    )
                elif task == "nanobody":
                    values["scaffold_name"] = settings_ui.render_scaffold(values["scaffold_name"], key=key + "-scaffold_name")
                    if values["scaffold_name"] is None:
                        error = "Choose a bundled BoltzGen scaffold."
                elif task == "peptide":
                    values["peptide_sequence"], error = settings_ui.render_peptide_length(
                        values["peptide_sequence"], key=key + "-peptide",
                    )
                elif task == "cyclotide":
                    st.code(values["cyclotide_sequence"])
                    st.caption("BoltzGen cyclotide notation includes three disulfide constraints.")
                elif task == "yaml":
                    values.update(settings_ui.render_yaml(values, key=key))
                if task == "redesign" and not (annotations or {}).get("hotspots"):
                    error = "Select at least one residue to redesign."
                if error:
                    st.error(error)
                    ready = False
                values["num_designs"] = settings_ui.render_design_count(
                    values["num_designs"], key=key + "-num_designs", maximum=fields["num_designs"]["max"],
                )
            with st.expander("Optional settings"):
                values["sampling_steps"] = settings_ui.render_sampling_steps(
                    values["sampling_steps"], key=key + "-sampling_steps",
                )
                values["diffusion_batch_size"], error = settings_ui.render_diffusion_batch_size(
                    values["diffusion_batch_size"], key=key + "-diffusion_batch_size",
                )
                if not generator:
                    if values["budget"]:
                        values["budget"] = _render_field(fields["budget"], values, key)
                    values["omit_amino_acids"] = settings_ui.render_omit_amino_acids(
                        values["omit_amino_acids"], key=key + "-omit_amino_acids",
                    ).strip().upper()
                    values["additional_filters"] = settings_ui.render_additional_filters(
                        values["additional_filters"], key=key,
                    )
                    hotspots = (annotations or {}).get("hotspots") if interface_viewer else values.get("hotspots")
                    can_filter = task != "redesign" and bool(hotspots)
                    values["filter_binding_site_adherence"] = settings_ui.render_binding_site_filter(
                        values["filter_binding_site_adherence"], key=key + "-filter_binding_site_adherence",
                        disabled=not can_filter,
                    ) and can_filter
                    error = error or settings_ui.filter_settings_error(values)
                if error:
                    st.error(error)
                    ready = False
                if not interface_viewer and task != "redesign":
                    values["non_binding_residues"] = _render_field(fields["non_binding_residues"], values, key)
        else:
            native_fields = [field for field in spec["fields"] if field["name"] not in prediction_defaults]
            primary = [f for f in native_fields if f.get("section") == "basic"
                       or spec["category"] == "Analysis"]
            optional = [f for f in native_fields if f not in primary
                        and f["name"] not in {"attach_surface_predictions", "publish_benchmark_refolds",
                                              "publish_screening", "selected_filter_rows_only"}]
            _, upstream = _connected_inputs(graph, node["id"])
            connected_target = next((n["data"]["params"] for n in upstream if n["data"]["kind"] == "target"), {})
            if kind == "prediction_boltzgen_fold" and upstream:
                primary = [field for field in primary if field["name"] not in {"target_pdb", "target_chain_id"}]
                st.caption("BoltzGen Fold uses the target structure and chain supplied by the connected input.")
            if any(field["name"] == "use_target_template" for field in primary):
                if connected_target.get("target_input") == "idr" or connected_target.get("target_type") == "fasta_idr":
                    primary = [field for field in primary if field["name"] != "use_target_template"]
                    st.caption("The connected target is a sequence. Refolding will use sequence input.")
                elif kind == "prediction_localfold":
                    from mn_molecular_design_studio import localfold
                    from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES

                    draft = st.session_state.get(key + "-prediction-settings") or {}
                    model = draft.get("settings", {}).get("model", values["model"])
                    if (isinstance(model, str) and model in localfold.MODELS
                            and not localfold.profile_for(ENGINE_PROFILES["localfold"], model)["supports_templates"]):
                        primary = [field for field in primary if field["name"] != "use_target_template"]
                        st.caption("The selected LocalFold model uses sequence input.")
            if kind in RFD4_DESIGN_NODES:
                from mn_molecular_design_studio.rfd4_proteina_input import TASKS
                from mn_molecular_design_studio.rfd4_settings_ui import render_design_task, render_input_method, render_length_limits

                selectors = {field["name"]: field["options"] for field in primary if field["name"] in {"task", "input_mode"}}
                task_labels = {task: TASKS[task] for task in selectors["task"]}
                with st.container(border=True):
                    values["task"] = render_design_task(values["task"], task_labels, key=key + "-task")
                    if values["task"] != "cyclic_peptide_binder":
                        values["input_mode"] = render_input_method(
                            values["input_mode"], selectors["input_mode"], key=key + "-input_mode",
                        )
                        values["length_min"], values["length_max"] = render_length_limits(
                            values["length_min"], values["length_max"], keys=(key + "-length_min", key + "-length_max"),
                            binder=values["task"] in {"protein_binder", "small_molecule_binder", "dna_binder"},
                        )
                shared_fields = {"task", "input_mode", "length_min", "length_max"}
                primary = [field for field in primary if field["name"] not in shared_fields]
            if kind in RFD4_ORIGINAL_DESIGN_NODES and values["task"] == "cyclic_peptide_binder":
                optional = [field for field in optional if field["name"] not in {"target_structure", "condition_spec", "input_files"}]
                st.caption("Choose the annotated cyclic complex in the Target step. "
                           "The receptor, ring and design conditions come from that file.")
            if kind in {"peptide_trap", "kejia_idr"} and connected_target.get("target_input") == "idr":
                primary = [field for field in primary if field["name"] != "target_sequence"]
                st.caption("The sequence comes from the connected Target step.")
            if kind == "kejia_idr":
                from mn_molecular_design_studio.target_editor import _target_storage_path

                primary = [field for field in primary if field["name"] != "template_structure"]
                optional = [field for field in optional if field["name"] not in {"binder_chain", "peptide_chain"}]
            if kind in RFD4_DESIGN_NODES or kind in RFD4_FOLDING_NODES:
                from mn_molecular_design_studio import rfd4_settings_ui

                fields = {field["name"]: field for field in spec["fields"]}
                sampling_fields = {"num_designs", "nsteps", "seed", "sampling_options"}
                primary = [field for field in primary if field["name"] not in sampling_fields]
                optional = [field for field in optional if field["name"] not in sampling_fields]
                with st.container(border=True):
                    st.markdown("**Sampling**")
                    count, steps, seed = st.columns(3)
                    with count:
                        values["num_designs"] = rfd4_settings_ui.render_sample_count(
                            values["num_designs"], key=key + "-num_designs",
                            folding=kind in RFD4_FOLDING_NODES, maximum=fields["num_designs"]["max"],
                        )
                    with steps:
                        values["nsteps"] = rfd4_settings_ui.render_sampling_steps(values["nsteps"], key=key + "-nsteps")
                    with seed:
                        values["seed"] = rfd4_settings_ui.render_seed(values["seed"], key=key + "-seed")
                if kind in RFD4_FOLDING_NODES:
                    from mn_molecular_design_studio.rfd4_proteina_input import folding_sampling_overrides

                    cuda = kind == "rfd4_fold_cuda"
                    initial = values["sampling_options"]
                    with st.expander("Advanced settings"):
                        sampling = rfd4_settings_ui.render_folding_sampling(initial, key=key, cuda=cuda)
                    values["sampling_options"] = folding_sampling_overrides(sampling, cuda=cuda)
                    if not cuda:
                        optional = [field for field in optional if field["name"] not in {"batch_size", "compile_model"}]
                        with st.popover("Compute settings"):
                            values["batch_size"] = rfd4_settings_ui.render_gpu_batch_size(
                                values["batch_size"], key=key + "-batch-size", folding=True,
                            )
                            values["compile_model"] = rfd4_settings_ui.render_compile_model(
                                values["compile_model"], key=key + "-compile-model",
                            )
            if kind == "rfdiffusion_beta_pairing":
                from mn_molecular_design_studio.rfdiffusion_beta_pairing_input import prepare_request
                from mn_molecular_design_studio.rfdiffusion_beta_pairing_ui import (
                    render_backbone_sampling, render_optional_sampling,
                )

                primary = [f for f in primary if f["name"] not in {"binder_length", "binder_strand_length", "num_designs"}]
                optional = [f for f in optional if f["name"] not in {"timesteps", "systematic_sampling", "seed", "cpu_cores"}]
                if connected_target:
                    from mn_molecular_design_studio.target_editor import TargetSource, _hash, _target_widget_keys, render_target_editor

                    primary = [f for f in primary if f["name"] not in {"target_pdb", "target_chain", "target_beta_strands"}]
                    beta_path = readable_input_path(connected_target.get("target_pdb"), ("pdb", "ent"))
                    if beta_path:
                        beta_key = key + "-beta-target"
                        chain_key = f"{beta_key}-chains-" + _hash(str(beta_path))
                        st.session_state.setdefault(chain_key, [values["target_chain"]] if values["target_chain"]
                                                    else _target_chains(connected_target)[:1])
                        st.session_state.setdefault(_target_widget_keys(beta_key, beta_path)["hotspots"],
                                                    values["target_beta_strands"])
                        strands = render_target_editor(
                            TargetSource(path=beta_path, name=beta_path.stem, owner_id=owner_id),
                            key_prefix=beta_key, show_structure_tools=False, allow_trimming=False,
                            residue_selection_title="Exposed target β-strand residues",
                            residue_selection_input_label="Target β-strand residue(s)",
                            viewer_height=400, rerun_scope="fragment",
                        )
                        if len(strands.chains) == 1:
                            values.update(target_pdb="", target_chain=strands.chains[0], target_beta_strands=strands.hotspots)
                            annotations = {**(annotations or {}), "target_chains": strands.chains[0]}
                        else:
                            st.error("Choose exactly one protein chain for the β-pairing target.")
                            ready = False
                    else:
                        st.caption("Load a PDB target in the connected Target Structure step.")
                else:
                    _render_target_preview({"target_pdb": values["target_pdb"]}, key=key, highlights=False)
            if primary:
                with st.container(border=True):
                    columns = st.columns(2)
                    for index, field in enumerate(primary):
                        if kind == "tanimoto_diversity" and field["name"] == "ranking_metric":
                            from .pipeline_graph import filter_metric_options

                            choices = {"": "Keep input order"}
                            choices.update({m["field"]: m["label"] for m in filter_metric_options(graph, node["id"])
                                            if not m["field"].startswith("evidence/")})
                            current = values["ranking_metric"]
                            choices.setdefault(current, current)
                            values["ranking_metric"] = columns[index % 2].selectbox(
                                "Rank before clustering", list(choices), index=list(choices).index(current),
                                format_func=lambda value: choices.get(value, value), accept_new_options=True,
                                key=key + "-ranking_metric") or ""
                            continue
                        if kind == "ligand_pose_consensus" and field["name"] == "reference_contact":
                            from .screening_panel import PANEL

                            if values["comparison_mode"] == PANEL:
                                continue
                        with columns[index % 2]:
                            values[field["name"]] = _render_field(field, values, key)
                    if kind == "ligand_pose_consensus":
                        st.caption("Each vote needs a distinct engine, matching chemistry and a PoseBusters pass. "
                                   "Every pair of votes must be within the RMSD limit in the same receptor frame. "
                                   "A missing measurement cannot rule out a contact.")
                    if kind == "tanimoto_diversity":
                        maximum = values["members_per_cluster"] * values["cluster_limit"]
                        st.caption(f"Up to {maximum:,} representatives across all batches. A lower similarity threshold "
                                   "groups more compounds together. Other compounds remain available for review.")
            if kind == "rfdiffusion_beta_pairing":
                with st.container(border=True):
                    values.update(render_backbone_sampling(values, key=key))
                with st.expander("Optional settings"):
                    values.update(render_optional_sampling(values, key=key, include_compute=True))
                if connected_target and beta_path and ready:
                    try:
                        prepare_request({**values, "target_pdb": str(beta_path)})
                    except ValueError as exc:
                        st.error(str(exc))
                        ready = False
            if optional:
                design_options = None
                if kind in RFD4_DESIGN_NODES:
                    design_options = next(field for field in optional if field["name"] == "options_json")
                with st.expander("Advanced settings" if design_options else "Optional settings"):
                    if kind == "kejia_idr":
                        from mn_molecular_design_studio.kejia_idr_ui import render_options

                        values.update(render_options(values, key=key, library=values["template_library"]))
                    elif kind == "peptide_trap":
                        from mn_molecular_design_studio.peptide_trap_ui import render_options

                        values.update(render_options(values, key=key))
                    else:
                        columns = st.columns(2)
                        for index, field in enumerate(item for item in optional if item is not design_options):
                            with columns[index % 2]:
                                values[field["name"]] = _render_field(field, values, key)
                    if design_options:
                        with st.popover("Native model overrides"):
                            values["options_json"] = _render_field(design_options, values, key)
                        try:
                            options = rfd4_node_options(kind, values["options_json"])
                        except ValueError as exc:
                            st.error(f"Check the RFD4 task options JSON. {exc}")
                            ready = False
                        else:
                            if values["task"] != "score_structures":
                                _, options_ready = rfd4_settings_ui.render_design_run_options(
                                    options, key=key, json_key=key + "-options_json",
                                    cuda=kind not in RFD4_ORIGINAL_DESIGN_NODES,
                                )
                                ready = ready and options_ready
            if kind == "kejia_idr":
                if values["template_library"] == "upload":
                    from mn_molecular_design_studio.kejia_idr_input import template_chains

                    upload = select_dataset_files('Template structure', formats=['pdb', 'ent', 'cif', 'mmcif'], key=key + '-template')
                    try:
                        if upload:
                            values["template_structure"] = str(_target_storage_path(upload.getvalue(), upload.name, owner_id=owner_id))
                        if values["template_structure"]:
                            from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path

                            template = resolve_stored_path(values["template_structure"], must_exist=True)
                            if not template:
                                raise ValueError("Choose the template structure again.")
                            chains = template_chains(template)
                            st.caption(template.name)
                            columns = st.columns(2)
                            for index, (name, label) in enumerate((("binder_chain", "Binder chain"), ("peptide_chain", "Peptide chain"))):
                                default = chains.index(values[name]) if values[name] in chains else index
                                values[name] = columns[index].selectbox(label, chains, index=default,
                                                                         key=f"{key}-{name}-{template.name}")
                            if values["binder_chain"] == values["peptide_chain"]:
                                raise ValueError("Choose distinct binder and peptide chains.")
                            from mn_molecular_design_studio.kejia_idr_ui import _render_template_preview

                            _render_template_preview(template, values["binder_chain"], values["peptide_chain"])
                    except (ValueError, OSError) as exc:
                        st.error(str(exc))
                        ready = False
                else:
                    values["template_structure"] = ""
            if kind in RFD4_ORIGINAL_DESIGN_NODES and values["task"] in {"antibody", "tcr", "rna_design"} and values["input_mode"] == "guided":
                try:
                    options = parse_task_options(values["options_json"])
                    if values["task"] == "rna_design":
                        options["rna_secondary_structure"] = st.text_input("RNA secondary structure (dot-bracket)",
                            value=options.get("rna_secondary_structure", ""), key=key + "-secondary-structure")
                    else:
                        st.caption("Load the full framework–target complex in Target Structure. Select the target chains in this step.")
                        with st.container(border=True):
                            st.markdown("**Framework to redesign**")
                            chains = st.text_input("Framework chain IDs", value=", ".join(options.get("design_chains") or []),
                                                   key=key + "-framework-chains", placeholder="H, L")
                            options["design_chains"] = [chain.strip() for chain in chains.split(",") if chain.strip()]
                            options["cdr_residues"] = st.text_input("CDR residues", value=options.get("cdr_residues", ""),
                                                                   key=key + "-cdr-residues", placeholder="H25-35, L30-34")
                    values["options_json"] = json.dumps(options)
                except (ValueError, TypeError) as exc:
                    st.error(str(exc))
                    ready = False
            if kind == "boltz2":
                for notice in values.get("configuration_migration", []):
                    st.warning(notice)
                st.caption("Samples and recycles are the effective Boltz settings. The installed engine always writes full PAE, retained for ipSAE; confidence scores are not experimental binding probabilities.")
            if kind == "results":
                parents, _ = _connected_inputs(graph, node["id"])
                if values["attach_surface_predictions"] or any(
                    parent["data"]["kind"] == "surface_analysis" or parent["data"]["kind"].startswith("tile_detection_")
                    for parent in parents
                ):
                    values["attach_surface_predictions"] = _render_field(spec["fields"][0], values, key)
                    st.caption("Attach predictions to the exact saved PDB for each connected surface-analysis step. The reports stay in My results.")
                from mn_molecular_design_studio.benchmark_refolds import BENCHMARK_INPUTS, BENCHMARK_SELECTION_INPUTS

                parent_kinds = {parent["data"]["kind"] for parent in parents}
                filters = {parent["id"] for parent in parents if parent["data"]["kind"] == "filter"}
                if any(edge["source"] in filters and edge["target"] == node["id"] and edge.get("sourceHandle", "out") == "out"
                       for edge in graph["edges"]):
                    setting = next(field for field in spec["fields"] if field["name"] == "selected_filter_rows_only")
                    values["selected_filter_rows_only"] = _render_field(setting, values, key)
                if parent_kinds & {"tile_pose_redocking", "tile_hybrid_pose_assessment", "docked_pose_rank", "ligand_pose_consensus"}:
                    setting = next(field for field in spec["fields"] if field["name"] == "publish_screening")
                    values["publish_screening"] = _render_field(setting, values, key)
                    st.caption("Share final measurements and pose references with authorised project members. "
                               "Training rounds stay in Results. For a combined export, enable this on every Results node.")
                if values["publish_benchmark_refolds"] or parent_kinds in (set(BENCHMARK_INPUTS), set(BENCHMARK_SELECTION_INPUTS)):
                    setting = next(field for field in spec["fields"] if field["name"] == "publish_benchmark_refolds")
                    values["publish_benchmark_refolds"] = _render_field(setting, values, key)
                    st.caption("Save the selected AF3 CUDA refold per original design. The feature table includes every input and its experimental label.")
                if any(port["type"] in {"md_analysis", "md_trajectory"}
                       for parent in parents for port in NODE_CATALOG[parent["data"]["kind"]]["outputs"]):
                    st.info("Collect trajectories and analysis from the connected MD steps. Review each replica in the pipeline run’s Results.")
                else:
                    st.info("Collect candidate structures and metrics from the connected branches. Existing results remain available when you edit the pipeline.")
            if kind == "campaign_stop":
                st.info("This node uses the upstream Shared scientific filters policy to configure the existing native distributed campaign controller. The campaign stops at the first reached limit: passing-design target, maximum design attempts, runtime, or absolute deadline.")
                st.caption("Native jobs retain their engine settings, job identities, retries and recovery. Designs per native job is separate from the model's internal GPU microbatch. Rejected structures remain on their producing workstation when the RFD4 accepted-only transfer path is available.")
        if kind in {"bindcraft2", "turbocraft2"} and connected_target.get("target_input") == "idr":
            st.caption(f"{spec['label']} takes the target sequence. Residue annotations on Target are available to compatible branches.")
            values.pop("distributed_campaign", None)
        elif kind == "bindcraft2" or kind in RFD4_ORIGINAL_DESIGN_NODES and values["task"] == "protein_binder":
                shared_campaign = graph.get("shared_campaign") if isinstance(graph.get("shared_campaign"), dict) else {}
                has_stop_node = any(item.get("data", {}).get("kind") == "campaign_stop" for item in graph.get("nodes", []))
                if has_stop_node:
                    st.info("Campaign limits are configured in the connected Campaign Stop node. Keep this workflow's native stages and parameters here.")
                elif level != ADVANCED:
                    if values.get("distributed_campaign") or node["id"] in shared_campaign.get("generator_nodes", []):
                        st.caption("This step uses a saved campaign objective. Switch to Full to review or edit the objective.")
                elif shared_campaign.get("enabled") and node["id"] in shared_campaign.get("generator_nodes", []):
                    st.info("This branch uses the graph’s shared campaign objective and distributed budgets. Configure them in the Shared campaign panel. Scientific filtering is optional; passing-count goals use explicitly configured criteria.")
                else:
                    with st.expander("Campaign objective (optional)", expanded=bool(values.get("distributed_campaign"))):
                        from mn_molecular_design_studio.distributed_campaign_config_ui import render_campaign_config_editor
                        campaign, campaign_ready = render_campaign_config_editor(
                            st, "rfd4" if kind in RFD4_ORIGINAL_DESIGN_NODES else kind,
                            values.get("distributed_campaign"), key=key + "-campaign",
                            seed=int(values.get("campaign_seed", values.get("seed", 0)) or 0),
                            generation_cpu_cores=values.get("cpu_cores"),
                        )
                        if campaign is None:
                            values.pop("distributed_campaign", None)
                        else:
                            values["distributed_campaign"] = campaign
                        ready = ready and campaign_ready
        if shared_prediction:
            settings = values.get("workflow_parameters", values)
            if level == BASIC:
                st.caption("Saved options stay in effect. Switch to Full to edit all prediction settings.")
            updates, applied = render_prediction_form(shared_prediction, settings, key=key, ready=ready, basic=level == BASIC)
            settings.update({name: value for name, value in updates.items()
                             if name in settings or value != prediction_defaults[name]})
            ready = ready and bool(updates)
        with connections:
            _render_connection_card(node, graph, values, step_facts or {})
        execution = st.container()
        with st.expander("Step name" if level == BASIC else "Advanced step settings", expanded=False):
            label, replacement_kind, action = _step_details(node, graph, key, tool_preset)
            if kind == "md_analysis" and md_batch:
                node_updates, execution_ready = {}, True
            else:
                node_updates, execution_ready = _render_step_execution(node, graph, key, summary=execution, values=values, level=level)
        if annotations is not None or "interface_overrides" in node["data"]:
            node_updates["interface_overrides"] = annotations
        ready = ready and execution_ready and interface_ready
        st.caption("Save step updates this draft. Start jobs with Run on the pipeline canvas.")
        buttons = st.columns([1.3, 1, 1.3])
        if buttons[0].button("Reset to tool defaults", key=key+"-defaults", disabled=kind in {"target","binder_context","design_source","generation_source","backbone_source","project_design_source","results"}, width="stretch"):
            action = "reset"
        if buttons[1].button("Cancel", key=key+"-cancel", width="stretch"):
            action = "cancel"
        save = buttons[2].button("Save step", type="primary", key=key+"-apply", disabled=not ready, width="stretch")
        # A pre-update editor tab may still send its own one-shot Save event.
        if ready and action is None and (save or shared_prediction and applied):
            action = "apply"
    result = (values, label, action, replacement_kind)
    return (*result, node_updates) if include_node_updates else result
