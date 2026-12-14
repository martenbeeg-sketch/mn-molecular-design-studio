"""Familiar tool input forms embedded in the visual pipeline workspace."""
from __future__ import annotations

import copy
import json
from functools import lru_cache
from pathlib import Path

import streamlit as st

from mn_molecular_design_studio.bioemu2_results import BIOEMU2_WORKFLOWS

from mn_molecular_design_studio.dataset_structure_input import select_dataset_files

from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.studio_layout import render_tool_header


@lru_cache(maxsize=32)
def node_form_defaults(kind):
    """Read engine defaults from the same schema used by standalone tool pages."""
    spec = NODE_CATALOG[kind]
    result = {f["name"]: copy.deepcopy(f["default"]) for f in spec["fields"]}
    if kind == "boltz2":
        result["prediction_config_version"] = 2
    if not spec["workflow"]:
        return result
    from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import workflow_schema
    native = {p["name"]: p.get("default") for p in workflow_schema(spec["workflow"])["parameters"]}
    aliases = {"sequences": "num_seq_per_target" if kind in {"foundry_mpnn", "ligandmpnn"} else "num_mpnn_seqs",
               "num_designs": "max_trajectories" if kind == "bindcraft2_generator" else "number_of_final_designs" if kind == "bindcraft2" else "num_designs"}
    for field in spec["fields"]:
        source = aliases.get(field["name"], field["name"])
        if native.get(source) is not None:
            result[field["name"]] = copy.deepcopy(native[source])
    if kind == "rfd3":
        result["binder_length"] = f"{native['length_min']}-{native['length_max']}"
    return result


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


def _render_step_execution(node, graph, key):
    """Configure execution where the user configures the corresponding canvas step."""
    from mn_molecular_design_studio import candidate_execution
    from mn_molecular_design_studio.cluster import config as cluster_config
    from mn_molecular_design_studio.quality_tools import TOOLS as quality_tools

    data = node.get("data", {})
    kind = data.get("kind")
    category = NODE_CATALOG[kind]["category"]
    updates = {}
    if category in {"Design engine", "Design pipeline", "Structure prediction"}:
        updates["enabled"] = st.checkbox(
            "Enable this branch", value=data.get("enabled", True), key=key + "-branch-enabled",
        )
        updates["retained_run_dir"] = st.text_input(
            "Reuse retained run from this project (optional)",
            value=data.get("retained_run_dir", ""), key=key + "-retained-run",
            help="Explicit read-only evidence reuse. Source settings and hashes remain recorded.",
        )

    eligible = (
        category in {"Design engine", "Design pipeline", "Structure prediction", "Sequence design", "Analysis"}
        and not quality_tools.get(kind, {}).get("cohort")
    )
    if not eligible:
        return updates, True

    inherited = candidate_execution.node_policy(graph, data)
    execution_ready = True
    with st.expander("Execution & resources", expanded=False):
        override = st.checkbox(
            "Override pipeline resource defaults", value=bool(data.get("execution")),
            key=key + "-execution-override",
            help="When off, this step inherits Pipeline settings.",
        )
        if not override:
            updates["execution"] = None
            if inherited["mode"] == "sharded" and candidate_execution.supports(kind, {"candidates_jsonl": "preview"}):
                st.caption(f"Inherited · {inherited['batch_size']} candidates per batch · {inherited['max_in_flight']} batches in flight.")
                if inherited.get("one_batch_per_workstation"):
                    st.caption("Runs one batch at a time per workstation.")
            return updates, True

        policy = dict(inherited)
        partitionable = candidate_execution.supports(kind, {"candidates_jsonl": "preview"})
        native_generator = bool(
            graph.get("workflow_mode")
            and category in {"Design engine", "Design pipeline"}
        )
        distribute = False
        if partitionable or native_generator:
            distribute = st.checkbox(
                "Partition this step into candidate batches",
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
                left, right = st.columns(2)
                policy["batch_size"] = int(left.number_input(
                    "Candidates per scheduler batch", min_value=1, max_value=10000,
                    value=policy["batch_size"], key=key + "-execution-batch-size",
                ))
                policy["max_in_flight"] = int(right.number_input(
                    "Batches in flight", min_value=1, max_value=32,
                    value=policy["max_in_flight"], key=key + "-execution-in-flight",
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
                policy.pop("max_runtime_seconds", None)
                policy.pop("deadline_at", None)
        else:
            policy["mode"] = "native"
            policy.pop("max_runtime_seconds", None)
            policy.pop("deadline_at", None)
        if not distribute:
            policy.pop("one_batch_per_workstation", None)

        nodes = []
        try:
            if cluster_config.load()["mode"] in {"peer", "coordinator"}:
                from mn_molecular_design_studio.cluster.store import Store
                nodes = Store().nodes()
        except (OSError, ValueError, KeyError, TypeError):
            nodes = []
        destinations = {
            "local": "This workstation",
            "auto": "Automatic · eligible trusted workstations",
            **{item["id"]: cluster_config.display_name(item["name"]) + " · " + item["availability"]
               for item in nodes},
        }
        selected_placement = policy.get("placement", "local")
        policy["placement"] = st.selectbox(
            "Workstation", list(destinations), format_func=destinations.get,
            index=list(destinations).index(selected_placement) if selected_placement in destinations else 0,
            key=key + "-execution-placement",
        )
        if not distribute or policy["placement"] != "auto":
            policy.pop("workstation_pool", None)
        allocations = policy.pop("workstation_batches", {})
        from mn_molecular_design_studio.workflow_modes import capability

        if distribute and policy["placement"] == "auto" and capability(kind).get("generator_only"):
            fixed_batches = st.checkbox(
                "Set batch counts by workstation", value=bool(allocations), key=key + "-execution-fixed-batches",
                help="Each workstation gets its assigned number of batches. GPU auto selects an available GPU for each batch.",
            )
            if fixed_batches:
                selected = st.multiselect(
                    "Workstations", [item["id"] for item in nodes
                                     if not policy.get("workstation_pool") or item["id"] in policy["workstation_pool"]],
                    default=[item["id"] for item in nodes if item["id"] in allocations],
                    format_func=destinations.get, key=key + "-execution-fixed-workstations",
                )
                if selected:
                    policy["workstation_batches"] = {
                        workstation: int(st.number_input(
                            f"Batches on {destinations[workstation].split(' · ')[0]}",
                            min_value=1, max_value=10000, value=allocations.get(workstation, 1),
                            key=key + "-execution-fixed-count-" + workstation,
                        )) for workstation in selected
                    }
                    batch_count = sum(policy["workstation_batches"].values())
                    st.caption(f"{batch_count:,} batches · {batch_count * policy['batch_size']:,} designs. Match the design count above.")
                else:
                    execution_ready = False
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
        updates["execution"] = candidate_execution.policy(policy)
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


def _render_ipsae_settings(spec, values, key):
    fields = {item["name"]: item for item in spec["fields"]}
    with st.expander("Measurement cutoffs", expanded=False):
        st.markdown("**PAE based scores**")
        st.caption("Applied only to candidates with a saved pairwise PAE matrix.")
        columns = st.columns(3)
        for index, name in enumerate(("pae_cutoff", "dist_cutoff", "ipdae_contact_cutoff")):
            with columns[index]:
                values[name] = _render_field(fields[name], values, key)
        st.markdown("**Structure contacts**")
        st.caption("Applied to saved complexes; hotspot measurements also need target hotspot annotations.")
        columns = st.columns(2)
        for index, name in enumerate(("structure_contact_cutoff", "hotspot_contact_cutoff")):
            with columns[index]:
                values[name] = _render_field(fields[name], values, key)


def _render_connection_card(node, graph):
    parents, inputs = _connected_inputs(graph, node["id"])
    with st.container(border=True):
        st.markdown("**Connected inputs**")
        if not parents:
            st.caption("Connect an upstream block to provide this step’s input.")
        else:
            st.write(" → ".join(p["data"]["label"] for p in parents) + " → " + node["data"]["label"])
        if node.get("data", {}).get("kind") == "ipsae":
            direct_categories = {NODE_CATALOG[p["data"]["kind"]]["category"] for p in parents}
            if {"Structure prediction"} <= direct_categories and direct_categories & {"Design engine", "Design pipeline", "Sequence design"}:
                st.caption("Separate design and cofold outputs are paired by exact candidate or parent ID. Unmatched or ambiguous predictions still receive independent structure analysis, with design comparisons marked unavailable.")
        for source in inputs:
            params = source["data"]["params"]
            if source["data"]["kind"] == "target":
                path = params.get("target_pdb")
                a, b = st.columns(2)
                a.caption("TARGET STRUCTURE")
                a.write(Path(path).name if path else "Choose a structure in the Target block")
                b.caption("CHAINS · HOTSPOTS · COLDSPOTS")
                b.write(f"{params.get('target_chains') or '—'} · {params.get('hotspots') or 'No hotspots'} · {params.get('coldspots') or 'No coldspots'}")
            elif source["data"]["kind"] == "binder_context":
                empty_state = "No annotation" if params.get("clear_unselected") else "Inherited"
                context_name = source["data"].get("label", "Interface Constraints").upper()
                st.caption(context_name + " · " + f"{('Hotspots: ' + params['hotspots']) if params.get('hotspots') else 'Hotspots ' + empty_state} · {('Coldspots: ' + params['coldspots']) if params.get('coldspots') else 'Coldspots ' + empty_state}")
            else:
                st.caption(source['data']['label']+" · " + str(len(params.get("selected_candidate_ids") or [])) + " selected")
        if inputs:
            st.caption("Structures, sequences, and hotspot selections follow the connections. Click their input block to edit them.")


def _render_field(field, values, key):
    name = field["name"]
    value = values.get(name, field["default"])
    label = field["label"]
    label = {"timesteps":"Diffusion timesteps", "seed":"Random seed (0 = random)"}.get(name, label)
    kwargs = {"key": key+"-"+name, "help":field.get("help")}
    if name == "scaffold_ids" and field["type"] == "json":
        from mn_molecular_design_studio.peptide_trap_input import SCAFFOLDS
        return st.multiselect(label, list(SCAFFOLDS), default=list(value or []),
                              format_func=lambda item: SCAFFOLDS[item]["label"], **kwargs)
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
    if field.get("multiline") or name in {"target_sequence", "target_protein_sequences", "partner_protein_sequences", "dna_sequences", "rna_sequences", "ligand_smiles", "options_json", "engine_overrides_json", "condition_spec"}:
        height = 170 if name == "options_json" else 220 if name == "condition_spec" else 110 if "sequence" in name else 85
        if name == "target_protein_sequences" and kwargs["key"] in st.session_state:
            return st.text_area(label, value=None, height=height, **kwargs)
        return st.text_area(label, value=str(value), height=height, **kwargs)
    return st.text_input(label, value=str(value), **kwargs)


def _render_workflow_parameter(parameter, value, key):
    from mn_molecular_design_studio.workflow_json_schema import type_schema

    name = parameter["name"]
    label = parameter.get("label", name.replace("_", " ").capitalize()) + (" *" if parameter["required"] else "")
    schema = type_schema(parameter["type"])
    variants = [item for item in schema.get("anyOf", [schema]) if item.get("type") != "null"]
    schema = variants[0] if len(variants) == 1 else {}
    kwargs = {"key": key + "-" + name, "help": parameter.get("help", f"Workflow field: {name} ({parameter['type']})")}
    if options := schema.get("enum"):
        return st.selectbox(label, options, index=options.index(value) if value in options else None,
                            format_func=str, **kwargs)
    kind = schema.get("type")
    if kind == "boolean":
        return st.checkbox(label, value=value if type(value) is bool else False, **kwargs)
    if kind == "integer":
        return st.number_input(label, value=value if type(value) is int else None, step=1, **kwargs)
    if kind == "number":
        initial = float(value) if type(value) in {int, float} else None
        return st.number_input(label, value=initial, step=0.1, **kwargs)
    if kind == "string":
        widget = st.text_area if name.endswith(("_text", "_json", "_sequences")) else st.text_input
        return widget(label, value="" if value is None else str(value), **kwargs)
    initial = "" if value is None else json.dumps(value, indent=2)
    text = st.text_area(label, value=initial, placeholder="JSON value", **kwargs)
    if not text.strip():
        return None
    parsed = json.loads(text)
    expected = {"array": list, "object": dict}.get(kind)
    if expected is not None and not isinstance(parsed, expected):
        raise ValueError(f"Enter a JSON {kind} for {label.rstrip(' *')}.")
    return parsed


def _render_tile_workflow_settings(tile, settings, node, graph, key, owner_id="", *, design_mode="", project_id=""):
    from mn_molecular_design_studio.pipeline_tile_workflows import (
        connected_parameter_names, ligand_mode_fields, parameter_descriptors,
    )

    parents = {item["id"]: item["data"] for item in graph["nodes"]}
    sources = {}
    prepared_source = None
    for edge in graph["edges"]:
        if edge["target"] == node["id"] and edge["source"] in parents:
            parent = parents[edge["source"]]
            for name in connected_parameter_names(tile, edge.get("targetHandle", "in")):
                sources[name] = parent["label"]
                if name == "complex_pdb" and parent.get("kind") == "tile_complex_prepare":
                    prepared_source = parent.get("params", {}).get("workflow_parameters", {}).get("source_pdb") or ""
    amber_source = sources.get("prepared_amber_system_file") if tile.workflow == "ligand.md.openmm" else None
    if amber_source:
        with st.container(border=True):
            st.markdown("**Prepared Amber system**")
            st.caption(f"Connected step · {amber_source}")
            st.caption("OpenMM uses the AmberTools topology and inherits the complex, ligand, bound residue, and preparation settings.")
    elif sources:
        with st.container(border=True):
            st.markdown("**Supplied by connections**")
            for name, label in sorted(sources.items()):
                input_label = {"complex_pdb": "Prepared complex (PDB)", "ligand_sdf": "Matching ligand (SDF)"}
                st.caption(f"{input_label.get(name, name.replace('_', ' ').capitalize())} · {label}")

    descriptors = [dict(parameter) for parameter in parameter_descriptors(tile.workflow)
                   if parameter["name"] not in sources]
    from mn_molecular_design_studio.quality_tools import default_cpu_workers, uses_parallel_cpu

    if uses_parallel_cpu(tile.workflow):
        for field in descriptors:
            if field["name"] == "cpu_cores" and not field["required"]:
                field["default"] = default_cpu_workers(tile.workflow)
    preparing_library = tile.workflow == "library.prepare"
    if preparing_library:
        from mn_molecular_design_studio.runtime import app_home, reference_root

        descriptors = [parameter for parameter in descriptors if parameter["name"] != "create_centroids"]
        reference = reference_root()
        if reference.is_relative_to(app_home().resolve()):
            st.caption("Library preparation requires an external reference directory configured by a Studio administrator.")
        else:
            st.caption(f"Choose a new output folder under the configured external reference directory ({reference}).")
    mode_fields = ligand_mode_fields(tile, design_mode)
    for parameter in descriptors:
        if parameter["name"] in mode_fields:
            parameter["required"] = True
    if tile.workflow == "analysis.binderscope":
        st.caption("Use Data browser to analyze saved designs. This step accepts native campaign folders.")
        for parameter in descriptors:
            if parameter["name"] in {"native_run_dirs", "target_pdb"}:
                parameter["required"] = True

    values = dict(settings)
    ready = True
    if tile.workflow == "ligand.complex.prepare":
        from mn_molecular_design_studio.complex_preparation_ui import render_preparation_settings
        from mn_molecular_design_studio.md_pipeline_inputs_ui import select_md_dataset_input

        with st.container(border=True):
            st.markdown("**Source structure**")
            source = select_md_dataset_input(
                values, "source_pdb", "Structure to prepare (PDB)", ("pdb", "ent"), project_id=project_id, key=key,
                help="Select a protein–ligand complex registered in Datasets.",
            )
        try:
            pdb_data = source.read_text(encoding="utf-8", errors="replace") if source is not None else ""
        except OSError as exc:
            st.error(f"Could not read the selected PDB: {exc}")
            return values, False
        return render_preparation_settings(pdb_data, values, key=key)

    if tile.workflow in {"ligand.md.prepare_amber", "ligand.md.openmm", "ligand.md.gromacs"}:
        from mn_molecular_design_studio.md_pipeline_inputs_ui import (
            MOLECULAR_INPUT_FIELDS, render_amber_parameters, render_inputs,
        )

        if not amber_source:
            ready = render_inputs(values, sources, key=key, project_id=project_id, prepared_source=prepared_source)
        if tile.workflow == "ligand.md.prepare_amber":
            downstream_ids = {edge["target"] for edge in graph["edges"] if edge["source"] == node["id"]
                              and edge.get("targetHandle") == "amber_system"}
            downstream_kinds = {item["data"].get("kind") for item in graph["nodes"] if item["id"] in downstream_ids}
            preferred_engine = "gromacs" if downstream_kinds == {"tile_md_gromacs"} else None
            defaults = {parameter["name"]: parameter.get("default") for parameter in descriptors}
            settings_ready = render_amber_parameters(values, defaults, key=key, preferred_engine=preferred_engine)
            return values, ready and settings_ready
        managed_fields = set(MOLECULAR_INPUT_FIELDS)
        if tile.workflow == "ligand.md.openmm":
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
    if tile.workflow in {"ligand.md.openmm", "ligand.md.gromacs"}:
        duration, replicas = st.columns(2)
        production = next(parameter for parameter in descriptors if parameter["name"] == "production_ns")
        with duration:
            values["production_ns"] = _render_workflow_parameter(
                {**production, "label": "Production duration (ns)",
                 "help": "Time simulated in each replica after equilibration."},
                values.get("production_ns", production["default"]), key)
        values["replica_count"] = replicas.number_input("Replicas", min_value=1, max_value=16,
            value=int(settings.get("replica_count", 1)), step=1, key=f"{key}-replicas",
            help="Replicas share one prepared system and one Results entry. Connected MD Analysis runs on each trajectory.")
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in {"production_ns", "replica_count"}]
        if values["replica_count"] > 1:
            for parameter in descriptors:
                if parameter["name"] == "gpu_device":
                    parameter["default"] = "auto"
            if tile.workflow == "ligand.md.openmm" and not amber_source:
                st.caption("Choose AmberTools MM/GBSA backend, GAFF2 ligand parameters and an Amber protein force field for replicas.")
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
        from mn_molecular_design_studio.bioemu2_ui import render_pipeline_inputs

        values, ready = render_pipeline_inputs(settings, connected="candidates_jsonl" in sources,
                                               owner_id=owner_id, key=key)
        managed = {"mode", "structure_paths", "protein_sequences", "source_run_dir", "candidates_jsonl"}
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
    if node["data"].get("kind") in {"tile_design_rfd3_tasks", "tile_design_boltzgen_tasks"}:
        from mn_molecular_design_studio.target_editor import _target_storage_path

        rfd3 = tile.workflow == "design.rfdiffusion3"
        choices = ({"ligand_binder": "Ligand binder", "enzyme": "Enzyme scaffold", "nucleic_acid_binder": "DNA or RNA binder",
                    "cyclic_peptide_binder": "Cyclic peptide backbone"}
                   if rfd3 else {"small_molecule": "Small-molecule binder", "redesign": "Protein redesign"})
        task = values.get("task")
        values["task"] = st.selectbox("Design task", list(choices), index=list(choices).index(task) if task in choices else 0,
                                      format_func=choices.get, key=key + "-design-task")
        structure = "target_structure" if rfd3 else "target_pdb"
        if structure not in sources:
            upload = select_dataset_files('Input structure', formats=['pdb', 'ent', 'cif', 'mmcif'], key=key + '-input-structure')
            if upload:
                try:
                    values[structure] = str(_target_storage_path(upload.getvalue(), upload.name, owner_id=owner_id,
                                                                 allow_non_protein=rfd3))
                except (ValueError, OSError) as exc:
                    st.error(str(exc))
                    ready = False
            elif values.get(structure):
                st.caption(Path(values[structure]).name)
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in {"task", structure}]
        if values["task"] == "cyclic_peptide_binder":
            st.caption("The cyclic encoding applies to the generated peptide. This step saves backbones.")
            values.setdefault("length_min", 12)
            values.setdefault("length_max", 12)
            values.setdefault("is_non_loopy", False)
            for parameter in descriptors:
                if parameter["name"] in {"length_min", "length_max", "num_designs"}:
                    parameter["required"] = True
    if tile.workflow in {"design.rfantibody_mimosa", "design.boltzgen_mimosa"}:
        from mn_molecular_design_studio.target_editor import _target_storage_path

        choices = {"sequence_fixed": "Sequence-fixed", "geometry_only": "Geometry-only", "unconstrained": "Unconstrained"}
        fallback = "sequence_fixed" if tile.workflow == "design.rfantibody_mimosa" else "unconstrained"
        condition = values.get("mimosa_condition", fallback)
        condition = st.selectbox("Motif guidance", list(choices), index=list(choices).index(condition) if condition in choices else 0,
                                 format_func=choices.get, key=key + "-guidance")
        values["mimosa_condition"] = condition
        values["task"] = "nanobody"
        if tile.workflow == "design.rfantibody_mimosa":
            values["mimosa_enabled"] = condition != "unconstrained"
            values.setdefault("framework", "h-NbBCII10")
        managed = {"task", "mimosa_condition", "mimosa_enabled", "mimosa_complex"}
        if condition != "unconstrained":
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
                st.caption("Upload the source interaction complex to configure motif guidance.")
            for parameter in descriptors:
                if parameter["name"] in {"mimosa_binder_chain", "mimosa_complex_target_chain"}:
                    parameter["required"] = True
            positions = values.get("mimosa_source_positions") or ""
            values["mimosa_source_positions"] = st.text_input(
                "Source motif residues", value=", ".join(positions) if isinstance(positions, list) else positions,
                placeholder="H34, H35", key=key + "-motif-residues")
            managed.add("mimosa_source_positions")
            ready = ready and bool(values.get("mimosa_complex"))
        else:
            motif_inputs = {parameter["name"] for parameter in descriptors
                            if parameter["name"].startswith("mimosa_") and parameter["name"] not in {"mimosa_enabled", "mimosa_condition"}}
            for name in motif_inputs:
                values.pop(name, None)
            managed.update(motif_inputs)
        descriptors = [parameter for parameter in descriptors if parameter["name"] not in managed]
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
                        elif preparing_library and name == "source_files":
                            paths = st.text_area(
                                "Source files *", value="\n".join(value or []), key=f"{key}-{name}",
                                help="Enter one accessible CSV or SDF path per line.",
                            )
                            value = [line.strip() for line in paths.splitlines() if line.strip()]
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


def _available_docking_machines(gpu_engine):
    """Show enabled registered machines with a recent usable resource snapshot.

    A stale peer heartbeat is not proof that a remote computer is down. The
    active-learning controller rechecks its scheduler and free GPUs over SSH
    when the node is applied, before it can be run.
    """
    from mn_molecular_design_studio.cluster.store import Store
    from mn_molecular_design_studio.cluster import config as cluster_config
    from mn_molecular_design_studio.cluster.config import display_name

    machines = []
    for row in Store().nodes():
        if row.get("disabled"):
            continue
        snapshot = row.get("snapshot") or {}
        resources = snapshot.get("resources") or {}
        if not snapshot.get("accept_jobs") or not snapshot.get("scheduler_online"):
            continue
        gpu_list = resources.get("free_gpus") if "free_gpus" in resources else resources.get("gpus", [])
        gpu_list = gpu_list or []
        if gpu_engine and not gpu_list:
            continue
        machines.append({"id": row["id"], "name": display_name(row["name"]), "gpus": gpu_list,
                         "cpu_free": int(resources.get("cpu_free") or 0),
                         "local": row["id"] == cluster_config.identity(),
                         "heartbeat_stale": row.get("availability") != "online"})
    return machines


def render_node_form(node, graph, *, key, render_input, owner_id, project_id="", include_node_updates=False, observed_candidates=()):
    from mn_molecular_design_studio.pipeline_tile_workflows import TILES

    kind = node["data"]["kind"]
    spec = NODE_CATALOG[kind]
    values = {f["name"]:copy.deepcopy(node["data"]["params"].get(f["name"],f["default"])) for f in spec["fields"]}
    values.update({k:copy.deepcopy(v) for k,v in node["data"]["params"].items() if k in {"selected_candidate_ids", "configuration_migration", "prediction_config_version"}})
    if kind in {"bindcraft2", "rfd4"} and "distributed_campaign" in node["data"]["params"]:
        values["distributed_campaign"] = copy.deepcopy(node["data"]["params"]["distributed_campaign"])
    if kind == "boltz2":
        values["prediction_config_version"] = 2
    with st.container(key="pipeline-node-form"):
        render_tool_header(node["data"].get("label") or spec["label"],
                           node["data"].get("description") or spec["description"],
                           eyebrow=spec["category"], step=True)
        replacements = compatible_node_replacements(node, graph)
        replacement_kind = None
        if replacements:
            with st.expander("Replace this step", expanded=False):
                st.caption("Choose another tool in this category. The node stays in place, compatible connections are kept, and shared settings carry over when valid.")
                replacement_kind = st.selectbox(
                    "Replacement tool",
                    [""] + replacements,
                    format_func=lambda value: "Choose a tool…" if not value else NODE_CATALOG[value]["label"],
                    key=key + "-replacement-kind",
                ) or None
                if st.button("Replace step", key=key + "-replace", disabled=not replacement_kind,
                             help="Replace this node while retaining compatible connections."):
                    action = "replace"
                else:
                    action = None
        else:
            action = None
        coldspot_support = spec.get("coldspot_support")
        hotspot_support = spec.get("hotspot_support")
        if hotspot_support == "native":
            st.caption("Connected Target or Interface Constraints hotspots are passed to this engine’s hotspot input.")
        elif hotspot_support == "conditional":
            st.caption("Hotspots are used for the protein-binder task; ligand-design tasks use their ligand or motif constraints instead.")
        elif hotspot_support == "unsupported":
            st.caption("This step does not accept binder hotspots. Connected interface annotations are ignored here.")
        if coldspot_support == "native":
            st.caption("Connected Target or Interface Constraints coldspots are passed to this engine’s native coldspot constraint.")
        elif coldspot_support == "mapped":
            st.caption("Connected Target or Interface Constraints coldspots are passed as BoltzGen non-binding residues and mapped to its chain-local numbering.")
        elif coldspot_support == "unsupported":
            st.caption("This engine does not accept coldspots. Connected Target or Interface Constraints coldspots are ignored for this step.")
        label = st.text_input("Step name", value=node["data"]["label"], key=key+"-label").strip() or spec["label"]
        ready = True
        if kind in TILES:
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
            )
        elif kind == "active_results":
            _render_connection_card(node, graph)
            st.caption("Review the retained compounds and import selected records from the Results page.")
        elif kind == "binder_context":
            _render_connection_card(node, graph)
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
            alignment_field = next(field for field in spec["fields"] if field["name"] == "alignment_ligand_sdf")
            values["alignment_ligand_sdf"] = _render_field(alignment_field, values, key)
            reference_field = next(field for field in spec["fields"] if field["name"] == "reference_ligand_sdf")
            if not values.get("reference_ligand_sdf"):
                values["reference_ligand_sdf"] = values.get("alignment_ligand_sdf") or ""
            values["reference_ligand_sdf"] = _render_field(reference_field, values, key)
            st.markdown("**Docking box**")
            columns = st.columns(3)
            for index, name in enumerate(("center_x", "center_y", "center_z", "size_x", "size_y", "size_z")):
                field_spec = next(field for field in spec["fields"] if field["name"] == name)
                with columns[index % 3]:
                    values[name] = _render_field(field_spec, values, key)
        elif kind == "active_docking":
            st.info("Intermediate compounds and scores stay in external job files. Database import is disabled for every active-learning batch on every computer. Set the optional final shortlist in Final results.")
            _render_connection_card(node, graph)
            engine_field = next(field for field in spec["fields"] if field["name"] == "engine")
            previous_engine = values.get("engine", "UniDock Pro")
            values["engine"] = _render_field(engine_field, values, key)
            if values["engine"] != previous_engine:
                profile = ("total_score", "REU") if values["engine"] == "RosettaLigand" else ("binding_energy", "kcal/mol") if values["engine"] == "AutoDock-GPU" else ("vina_score", "kcal/mol")
                values.update(score_field=profile[0], score_units=profile[1], score_direction="Lower is better")
            gpu_engine = values["engine"] in {"UniDock Pro", "GNINA", "AutoDock-GPU"}
            st.caption("Each selected GPU processes one batch at a time through its Studio scheduler. The computer's CPU budget is shared between its GPUs. Idle GPUs can take pending batches. Failed compounds are recorded once without rescue attempts; the organizer collects scores and retained poses before round cleanup.")
            machines = []
            try:
                machines = _available_docking_machines(gpu_engine)
            except (OSError, ValueError, KeyError, TypeError):
                machines = []
            if not machines:
                st.warning("No registered Studio computer with compatible resources is available for this docking engine.")
                ready = False
            else:
                labels = {machine["id"]: f"{machine['name']} · {str(len(machine['gpus'])) + ' GPU(s)' if gpu_engine else 'CPU'}"
                          + (" · stale heartbeat; rechecked on Apply" if machine["heartbeat_stale"] else "")
                          for machine in machines}
                available_ids = list(labels)
                current_workers = values.get("worker_nodes") if isinstance(values.get("worker_nodes"), list) else []
                current_ids = [str(item.get("node_id")) for item in current_workers if isinstance(item, dict)]
                default_ids = [item for item in current_ids if item in available_ids] or available_ids
                chosen_ids = st.multiselect("Docking computers", available_ids,
                    default=default_ids, format_func=lambda value: labels[value], key=key + "-docking-machines-" + values["engine"])
                worker_specs = []
                no_cpu_slots = False
                for machine_id in chosen_ids:
                    machine = next(item for item in machines if item["id"] == machine_id)
                    gpu_ids = [str(gpu.get("gpu_id", index)) for index, gpu in enumerate(machine["gpus"])]
                    old = next((item for item in current_workers if isinstance(item, dict) and item.get("node_id") == machine_id), {})
                    cpu_available = int(machine["cpu_free"])
                    if machine["local"]:
                        # The campaign coordinator holds one scheduled CPU slot while it queues the docking shard.
                        cpu_available = max(0, cpu_available - 1)
                    if cpu_available < 1:
                        no_cpu_slots = True
                        continue
                    cpu_default = min(cpu_available, max(1, int(old.get("cpu_cores") or cpu_available)))
                    selected_cpus = st.number_input(
                        f"Total CPU worker slots · {machine['name']}", min_value=1, max_value=cpu_available,
                        value=cpu_default, step=1, key=key + "-docking-cpus-" + machine_id,
                    )
                    selected_gpus = []
                    if gpu_engine:
                        gpu_values = [str(value) for value in (old.get("gpu_devices") or [old.get("gpu_device") or gpu_ids[0]])]
                        selected_gpus = st.multiselect(f"GPUs · {machine['name']}", gpu_ids,
                            default=[value for value in gpu_values if value in gpu_ids],
                            key=key + "-docking-gpus-" + machine_id,
                            format_func=lambda value: f"GPU {value}")
                        if not selected_gpus or len(selected_gpus) > int(selected_cpus):
                            ready = False
                            st.warning("Select at least one GPU and allocate at least one CPU slot per GPU.")
                    batch_share = int(st.number_input(
                        f"Batch share per GPU · {machine['name']}", min_value=1, max_value=100,
                        value=min(100, max(1, int(old.get("batch_share") or 1))), step=1,
                        key=key + "-docking-share-" + machine_id,
                        help="Relative initial share per GPU. Faster GPUs can take batches still pending on other workers, so the final allocation adjusts during the round.",
                    ))
                    worker_specs.append({"node_id": machine_id, "gpu_devices": selected_gpus,
                                         "gpu_device": selected_gpus[0] if selected_gpus else "none",
                                         "cpu_cores": int(selected_cpus), "name": machine["name"],
                                         "local": machine["local"], "batch_share": batch_share})
                values["worker_nodes"] = worker_specs
                fields = [field for field in spec["fields"] if field["name"] not in {"worker_nodes", "engine"}
                          and (field["name"] not in {"search_mode", "docking_mode"} or values["engine"] == "UniDock Pro")]
                with st.container(border=True):
                    st.markdown("**Docking and batch settings**")
                    columns = st.columns(2)
                    for index, field_spec in enumerate(fields):
                        with columns[index % 2]:
                            field_key = key + "-" + values["engine"] if field_spec["name"] in {"score_field", "score_units", "score_direction"} else key
                            values[field_spec["name"]] = _render_field(field_spec, values, field_key)
                if no_cpu_slots:
                    st.warning("A selected computer has no free CPU slots for a docking worker. Free some slots or choose another computer.")
                    ready = False
                if not worker_specs:
                    st.info("Select at least one computer with free CPU slots. The organizer must be included.")
                    ready = False
        elif kind == "molecule_source":
            from mn_molecular_design_studio.grouped_dataset_inputs_ui import render

            mode = st.radio("Input mode", ["Saved selection", "Group designs by target"],
                            index=1 if values["grouped_inputs"] else 0, horizontal=True, key=key + "-input-mode")
            if mode == "Group designs by target":
                st.caption("Connect a Target Structure step and this Database selection to the workflow. Each selected target uses its own structure and designs.")
                values["grouped_inputs"] = render(key, owner_id, project_id, values["grouped_inputs"])
                if values["grouped_inputs"]:
                    values["source_run_dir"] = ""
                ready = bool(values["grouped_inputs"])
            else:
                values["grouped_inputs"] = {}
                field = next(field for field in spec["fields"] if field["name"] == "source_run_dir")
                values["source_run_dir"] = _render_field(field, values, key)
                st.caption("Make a saved selection from Data Browser with Use in pipeline.")
                ready = bool(values["source_run_dir"])
        elif kind == "target" and any(step["data"]["params"].get("grouped_inputs") for step in graph["nodes"]):
            st.info("The grouped Database selection supplies the structure and chains for this step in each target branch.")
        elif kind in {"target", "ligand_sdf_input", "run_source", "design_source", "generation_source", "backbone_source", "project_design_source", "md_source"}:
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
                            pharmacophore_query=query, worker_local=worker_local, screen_connected=screen_connected)
        elif kind in {"pharmit_pose_match", "docked_pose_assess"}:
            from mn_molecular_design_studio.engine.workflow_engine.workflows.pharmit_pose import load_reference, stage_reference

            if kind == "docked_pose_assess":
                for field in spec["fields"]:
                    if field["name"] != "pharmacophore_query":
                        values[field["name"]] = _render_field(field, values, key)
                if values.get("contact_rule_method") in {"plip", "pandamap"} and not values.get(f"run_{values['contact_rule_method']}"):
                    st.warning("Enable the interaction method selected for contact filtering.")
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
        elif kind == "cofold_input":
            from mn_molecular_design_studio.target_editor import render_saved_target_sequence

            values["task_type"] = _render_field(next(f for f in spec["fields"] if f["name"] == "task_type"), values, key)
            task_type = values["task_type"]
            st.caption("Provide sequence inputs for this task. A target PDB path is optional for most models and required by AlphaFold2 Initial Guess and BoltzGen Fold.")
            render_saved_target_sequence(owner_id=owner_id, project_id=project_id, key=key,
                                         destination_key=key + "-target_protein_sequences")
            visible = {"target_protein_sequences", "target_pdb", "target_chain_id", "sequence_file"}
            if task_type in {"protein_protein", "protein_macrocyclic"}:
                visible.add("partner_protein_sequences")
            elif task_type == "protein_ligand":
                visible.update({"ligand_input_type", "ligand_ccd_codes", "ligand_smiles", "compound_name", "compound_set_file"})
            elif task_type == "protein_dna":
                visible.add("dna_sequences")
            elif task_type == "protein_rna":
                visible.add("rna_sequences")
            for field in spec["fields"]:
                if field["name"] in visible and field["name"] != "task_type":
                    values[field["name"]] = _render_field(field, values, key)
            target = bool(values.get("target_protein_sequences", "").strip() or values.get("sequence_file"))
            partner = bool(values.get("partner_protein_sequences", "").strip())
            if task_type == "protein":
                ready = target
            elif task_type == "protein_protein":
                ready = target and partner
            elif task_type == "protein_ligand":
                if values.get("ligand_input_type") == "ccd":
                    values["ligand_smiles"] = ""
                    ready = target and bool(values.get("compound_set_file") or values.get("ligand_ccd_codes", "").strip())
                else:
                    values["ligand_ccd_codes"] = ""
                    ready = target and bool(values.get("compound_set_file") or values.get("ligand_smiles", "").strip())
            elif task_type == "protein_dna":
                ready = target and bool(values.get("dna_sequences", "").strip())
            elif task_type == "protein_rna":
                ready = target and bool(values.get("rna_sequences", "").strip())
            elif task_type == "protein_macrocyclic":
                ready = target and partner
                values["cyclic_partner"] = True
            if not ready:
                st.info("Enter the sequence or molecule inputs required for the selected prediction task.")
        elif kind in {"esm_if1", "caliby", "boltzgen_inverse"}:
            from mn_molecular_design_studio.inverse_folding_ui import render_inputs
            _render_connection_card(node, graph)
            with st.container(key="inverse-node"):
                updated, error = render_inputs(kind, owner_id=owner_id, key_prefix=key + "-inverse", initial=values, connected=True)
            values.update({f["name"]: updated[f["name"]] for f in spec["fields"] if f["name"] in updated})
            ready = not error
            if error:
                st.caption(error)
        elif kind in {"ipsae", "rosetta_metrics"}:
            _render_connection_card(node, graph)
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
                _render_ipsae_settings(spec, values, key)
                st.caption("For pass/reject decisions, connect Validation & Acceptance after this analysis.")
            else:
                st.caption("Adds PyRosetta interface energy, shape complementarity, buried surface area, and related metrics to each connected predicted complex.")
        elif kind == "surface_analysis":
            _render_connection_card(node, graph)
            st.caption("Structure and selected chains only. Surface inspection ignores binder hotspots and coldspots; those annotations remain available to connected design branches.")
            _, upstream = _connected_inputs(graph, node["id"])
            target_node = next((source for source in upstream if source["data"]["kind"] == "target"), None)
            target_chains = target_node["data"]["params"].get("target_chains", "") if target_node else ""
            target_chains = [chain for chain in target_chains.replace(";", ",").replace(" ", ",").split(",") if chain] if isinstance(target_chains, str) else list(target_chains or [])
            if not target_chains:
                st.warning("Connect a Target block and select at least one protein chain.")
                ready = False
            else:
                if values.get("masif_chain_id") not in target_chains:
                    values["masif_chain_id"] = target_chains[0]
                values["masif_chain_id"] = st.selectbox(
                    "MaSIF-seed target chain",
                    target_chains,
                    index=target_chains.index(values["masif_chain_id"]),
                    key=key + "-masif-chain",
                )
            st.caption("PeSTo and ScanNet keep their individual prediction modes. Surf2Spot and MaSIF-seed run on the same selected target; MaSIF-seed uses the chain chosen above.")
            with st.container(border=True):
                st.markdown("**PeSTo and ScanNet modes**")
                columns = st.columns(2)
                for index, field in enumerate(f for f in spec["fields"] if f["name"] != "masif_chain_id"):
                    with columns[index % 2]:
                        values[field["name"]] = _render_field(field, values, key)
        elif kind == "esm_binder":
            _render_connection_card(node, graph)
            st.caption("Uses the selected target chain’s sequence; no MSA is required. The output contains designed sequences and ESMFold2-predicted complexes for downstream ProteinMPNN or structure-prediction steps.")
            _, upstream = _connected_inputs(graph, node["id"])
            target_node = next((source for source in upstream if source["data"]["kind"] == "target"), None)
            if target_node:
                target_chains = target_node["data"]["params"].get("target_chains", "")
                target_chains = [chain for chain in target_chains.replace(";", ",").replace(" ", ",").split(",") if chain] if isinstance(target_chains, str) else list(target_chains or [])
                if len(target_chains) != 1:
                    st.warning("ESMFold2 Binder Design requires exactly one selected target chain. Select one chain in the connected Target block.")
                    ready = False
            from mn_molecular_design_studio.esmfold2_binder_ui import FRAMEWORKS, VHH_FRAMEWORK_OPTIONS, _template_from_text
            modalities = {"Miniprotein": "miniprotein", "Antibody (scFv)": "scfv", "Nanobody (VHH)": "vhh"}
            selected_modality = st.pills("Binder type", list(modalities), selection_mode="single",
                default=next((label for label, value in modalities.items() if value == values.get("binder_type")), "Miniprotein"),
                key=key + "-esm-binder-type") or "Miniprotein"
            values["binder_type"] = modalities[selected_modality]
            values["num_designs"] = st.number_input("Number of designs", min_value=1, max_value=128,
                value=int(values.get("num_designs", 1)), step=1, key=key + "-esm-num-designs")
            if values["binder_type"] == "miniprotein":
                values["binder_length"] = st.number_input("Binder length", min_value=40, max_value=200,
                    value=int(values.get("binder_length", 80)), step=1, key=key + "-esm-binder-length")
            elif values["binder_type"] == "scfv":
                choices = {**FRAMEWORKS}
                current = values.get("binder_framework")
                default_label = next((label for label, framework in choices.items() if framework == current), next(iter(choices)))
                framework_label = st.selectbox("Antibody framework", list(choices), index=list(choices).index(default_label), key=key + "-esm-scfv-framework")
                values["binder_framework"] = choices[framework_label]
            else:
                choices = {**VHH_FRAMEWORK_OPTIONS, "Custom masked template": "custom"}
                current = values.get("binder_framework")
                default_label = next((label for label, framework in choices.items() if framework == current), next(iter(choices)))
                framework_label = st.selectbox("VHH framework", list(choices), index=list(choices).index(default_label), key=key + "-esm-vhh-framework")
                values["binder_framework"] = choices[framework_label]
                if values["binder_framework"] == "custom":
                    values["binder_template"] = st.text_area("VHH framework template", value=str(values.get("binder_template") or ""),
                        height=110, placeholder="Paste a VHH sequence and replace its three CDRs with #…", key=key + "-esm-vhh-template",
                        help="Mark exactly three CDR runs with # characters; keep framework residues as amino-acid letters.")
                    try:
                        values["binder_template"] = _template_from_text(values["binder_template"])
                    except ValueError as exc:
                        st.error(str(exc))
                        ready = False
            with st.expander("Optional settings", expanded=False):
                columns = st.columns(2)
                optional = [f for f in spec["fields"] if f["name"] in {"optimization_steps", "seed", "learning_rate", "compile_model", "checkpoint_lm"}]
                for index, field in enumerate(optional):
                    with columns[index % 2]:
                        values[field["name"]] = _render_field(field, values, key)
        elif kind == "filter":
            _render_connection_card(node, graph)
            from mn_molecular_design_studio.pipeline_graph import filter_metric_options

            # Use the registered producer contracts to drive this form.  The
            # executor still validates measurements against the actual incoming
            # CandidateSet, so a declared-but-missing value remains unresolved.
            discovered = filter_metric_options(graph, node["id"], observed_candidates)
            metric_labels = {str(item["field"]): str(item.get("label") or item["field"])
                             for item in discovered if item.get("field")}
            saved_fields = [str(value) for value in (values.get("required_metrics") or []) if value]
            for value in (values.get("metric"), values.get("ranking_metric")):
                if value:
                    saved_fields.append(str(value))
            for rule in values.get("rules") or []:
                if isinstance(rule, dict) and rule.get("field"):
                    saved_fields.append(str(rule["field"]))
            for field_name in dict.fromkeys(saved_fields):
                # Keep previously saved workflow settings editable even when
                # the current graph no longer declares that source.
                metric_labels.setdefault(field_name, f"{field_name} (saved setting)")
            metric_fields = list(metric_labels)

            if discovered:
                observed_count = sum(int(item.get("observed_candidates") or 0) for item in discovered if item.get("availability") == "observed")
                st.caption("Criteria are discovered from connected operation declarations and observed candidate data. Values are checked again against the incoming CandidateSet when the workflow runs.")
                if observed_count:
                    st.caption(f"Observed measurement values are available from {observed_count} upstream candidate records in the latest matching run.")
            else:
                st.info("No filterable measurements are declared by the connected upstream operations. No metric criteria have been invented; this node can still route candidates using native-pass status, manual IDs, or ranking data already present at execution time.")

            values["passing_only"] = st.checkbox(
                "Require an explicit native filter pass",
                value=bool(values.get("passing_only", False)), key=key + "-passing-only",
                help="This checks the upstream engine’s recorded native decision. It remains separate from this Studio Filter decision.",
            )

            with st.container(border=True):
                st.markdown("**Measurement criterion (optional)**")
                if metric_fields:
                    current_metric = str(values.get("metric") or "")
                    metric_options = [""] + metric_fields
                    metric_value = current_metric if current_metric in metric_options else ""
                    values["metric"] = st.selectbox(
                        "Measurement", metric_options,
                        index=metric_options.index(metric_value),
                        format_func=lambda value: "No threshold" if not value else metric_labels.get(value, value),
                        key=key + "-metric",
                    )
                else:
                    values["metric"] = ""
                    st.caption("Connect an operation that declares metrics to configure a measurement threshold here.")

                if values.get("metric"):
                    columns = st.columns(3)
                    operator_field = next(field for field in spec["fields"] if field["name"] == "operator")
                    operators = list(operator_field.get("options") or [">=", "<=", ">", "<"])
                    current_operator = values.get("operator", ">=")
                    if current_operator not in operators:
                        current_operator = ">="
                    with columns[0]:
                        values["operator"] = st.selectbox("Comparison", operators,
                            index=operators.index(current_operator), key=key + "-operator")
                    with columns[1]:
                        values["threshold"] = st.number_input(
                            "Threshold" if values["operator"] != "between" else "Minimum",
                            value=float(values.get("threshold") or 0.0), key=key + "-threshold",
                        )
                    if values["operator"] == "between":
                        with columns[2]:
                            values["threshold_max"] = st.number_input(
                                "Maximum", value=float(values.get("threshold_max") or 1.0),
                                key=key + "-threshold-max",
                            )
                        if float(values["threshold_max"]) < float(values["threshold"]):
                            st.error("The maximum must be greater than or equal to the minimum.")
                            ready = False
                else:
                    values["operator"] = values.get("operator") or ">="

                rules_field = next(field for field in spec["fields"] if field["name"] == "rules")
                with st.expander("Additional criteria", expanded=bool(values.get("rules"))):
                    values["rule_logic"] = st.selectbox(
                        "Combine criteria", ["all", "any"],
                        index=0 if values.get("rule_logic", "all") != "any" else 1,
                        format_func=lambda value: "All criteria must pass" if value == "all" else "Any criterion may pass",
                        key=key + "-rule-logic",
                    )
                    values["rules"] = _render_field(rules_field, values, key)
                    values["required_metrics"] = st.multiselect(
                        "Require these measurements to be present",
                        metric_fields,
                        default=[field for field in values.get("required_metrics", []) if field in metric_fields],
                        format_func=lambda value: metric_labels.get(value, value),
                        key=key + "-required-metrics",
                        help="A missing or invalid required measurement is unresolved, not a scientific threshold failure.",
                    )

            with st.container(border=True):
                st.markdown("**Optional ranking and shortlist**")
                ranking_options = [""] + metric_fields
                current_ranking = str(values.get("ranking_metric") or "")
                if current_ranking not in ranking_options:
                    current_ranking = ""
                ranking_definition = next((item for item in discovered if item.get("field") == current_ranking), {})
                declared_direction = ranking_definition.get("direction") if ranking_definition.get("direction") in {"higher", "lower"} else ""
                current_direction = str(values.get("direction") or ("higher" if values.get("higher_is_better", True) else "lower"))
                if declared_direction:
                    current_direction = declared_direction
                columns = st.columns(2)
                with columns[0]:
                    values["ranking_metric"] = st.selectbox(
                        "Rank by", ranking_options,
                        index=ranking_options.index(current_ranking),
                        format_func=lambda value: "No ranking" if not value else metric_labels.get(value, value),
                        key=key + "-ranking-metric",
                    )
                with columns[1]:
                    values["direction"] = st.selectbox(
                        "Ranking direction", [declared_direction] if declared_direction else ["higher", "lower"],
                        index=0 if declared_direction or current_direction == "higher" else 1,
                        format_func=lambda value: "Higher values first" if value == "higher" else "Lower values first",
                        key=key + "-ranking-direction",
                    )
                columns = st.columns(2)
                with columns[0]:
                    values["limit"] = int(st.number_input(
                        "Maximum selected (0 = all passing)", min_value=0,
                        value=max(0, int(values.get("limit") or 0)), key=key + "-limit",
                    ))
                with columns[1]:
                    values["quantile"] = st.number_input(
                        "Top fraction (0 = disabled)", min_value=0.0, max_value=1.0,
                        value=min(1.0, max(0.0, float(values.get("quantile") or 0.0))),
                        step=0.05, key=key + "-quantile",
                    )
                if float(values.get("quantile") or 0) > 0:
                    values["quantile_parent_based"] = st.checkbox(
                        "Apply separately within each parent backbone",
                        value=bool(values.get("quantile_parent_based", False)),
                        key=key + "-quantile-parent-based",
                    )
                values["manual_ids"] = _render_field(
                    next(field for field in spec["fields"] if field["name"] == "manual_ids"), values, key)
                values["diversity_field"] = _render_field(
                    next(field for field in spec["fields"] if field["name"] == "diversity_field"), values, key)
                values["max_per_cluster"] = _render_field(
                    next(field for field in spec["fields"] if field["name"] == "max_per_cluster"), values, key)
            st.caption("Pass, fail, and unresolved decisions remain recorded for Results. Missing measurements are not treated as passing; native acceptance and manual selection remain separate decisions.")
        elif kind == "shared_filter":
            _render_connection_card(node, graph)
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
                        st.dataframe(rows, hide_index=True, use_container_width=True)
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
                        } for rule in effective_policy["mandatory_filters"]], hide_index=True, use_container_width=True)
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
        elif kind in {"ligandmpnn", "foundry_mpnn"}:
            from mn_molecular_design_studio.mpnn_ui import render_inputs
            _render_connection_card(node, graph)
            initial = dict(values)
            initial["num_seq_per_target"] = int(initial.pop("sequences")) * int(initial.pop("number_of_batches", 1))
            initial["noise_level"] = float(initial["noise_level"]) if initial.get("noise_level") not in ("", None) else None
            with st.container(key="mpnn-node"):
                updated, error = render_inputs(owner_id=owner_id, key_prefix=key + "-mpnn", initial=initial, connected=True)
            values["sequences"] = updated["num_seq_per_target"]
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
            parents,upstream=_connected_inputs(graph,node['id'])
            connected=next((n['data']['params'] for n in upstream if n['data']['kind']=='target'),None)
            if parents:_render_connection_card(node,graph)
            updated,_,error=render_inputs(kind,owner_id=owner_id,key_prefix='generator-node-'+key,
                                          initial=values,connected_target=connected,include_jobs=False)
            updated['target_chains']=','.join(updated['target_chains'])
            allowed={f['name'] for f in spec['fields']}
            values.update({k:('' if v is None else v) for k,v in updated.items() if k in allowed})
            ready=not error
            if error:st.caption(error)
        elif kind=='complexa_generator':
            from mn_molecular_design_studio.complexa_ui import render_inputs
            parents,upstream=_connected_inputs(graph,node['id'])
            connected=next((n['data']['params'] for n in upstream if n['data']['kind']=='target'),None)
            if parents:_render_connection_card(node,graph)
            # This is the same structure, task and sampling form as the tile.
            updated,_,error=render_inputs(owner_id=owner_id,key_prefix=key+'-complexa',generation_only=True,
                                          initial=values,connected_target=connected,include_jobs=False)
            updated['target_chains']=','.join(updated['target_chains'])
            values.update(updated)
            ready=not error
            if error:st.caption(error)
        else:
            _render_connection_card(node, graph)
            if kind == "rfd3":
                st.caption("Protein binder design · the connected Target block provides structure, chains and hotspots.")
            primary = [f for f in spec["fields"] if f.get("section") == "basic"
                       or (spec["category"] == "Analysis" and kind != "md_analysis")]
            optional = [f for f in spec["fields"] if f not in primary
                        and f["name"] not in {"attach_surface_predictions", "publish_benchmark_refolds"}]
            _, upstream = _connected_inputs(graph, node["id"])
            connected_target = next((n["data"]["params"] for n in upstream if n["data"]["kind"] == "target"), {})
            if any(field["name"] == "use_target_template" for field in primary):
                if connected_target.get("target_input") == "idr" or connected_target.get("target_type") == "fasta_idr":
                    primary = [field for field in primary if field["name"] != "use_target_template"]
                    st.caption("The connected target is a sequence. Refolding will use sequence input.")
                elif kind == "prediction_localfold":
                    from mn_molecular_design_studio import localfold
                    from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES

                    model = st.session_state.get(key + "-model", values.get("model", "alphafold3"))
                    if not localfold.profile_for(ENGINE_PROFILES["localfold"], model)["supports_templates"]:
                        primary = [field for field in primary if field["name"] != "use_target_template"]
                        st.caption("The selected LocalFold model uses sequence input.")
            if kind == "rfd4" and values["task"] == "cyclic_peptide_binder":
                primary = [field for field in primary if field["name"] not in {"input_mode", "length_min", "length_max"}]
                optional = [field for field in optional if field["name"] not in {"target_structure", "condition_spec", "input_files"}]
                st.caption("Upload the annotated cyclic complex in the Target step. "
                           "The receptor, ring and design conditions come from that file.")
            if kind in {"peptide_trap", "kejia_idr"} and connected_target.get("target_input") == "idr":
                primary = [field for field in primary if field["name"] != "target_sequence"]
                st.caption("The sequence comes from the connected Target step.")
            if kind == "kejia_idr":
                from mn_molecular_design_studio.target_editor import _target_storage_path

                primary = [field for field in primary if field["name"] != "template_structure"]
                optional = [field for field in optional if field["name"] not in {"binder_chain", "peptide_chain"}]
            bindcraft = kind in {"bindcraft2", "bindcraft2_generator"}
            if bindcraft:
                from mn_molecular_design_studio.engine.workflow_engine.workflows.bindcraft2 import (
                    BC2_PRESET_LENGTHS, BC2_SCAFFOLD_FORMATS, BC2_SCAFFOLD_EDIT_DEFAULTS,
                )
                primary = sorted(primary, key=lambda item: item["name"] != "modality")
            elif kind == "boltzgen":
                primary = sorted(primary, key=lambda item: item["name"] != "task")
            if primary:
                with st.container(border=True):
                    st.markdown("**Design settings**" if spec["category"].startswith("Design") else "**Prediction settings**" if spec["category"]=="Structure prediction" else "**Step settings**")
                    fields = primary
                    if kind == "rfd3":
                        lengths = str(values["binder_length"]).split("-",1)
                        try:
                            lo, hi = int(lengths[0]), int(lengths[-1])
                        except ValueError:
                            lo,hi=100,150
                        a,b = st.columns(2)
                        minimum = int(a.number_input("Minimum binder length",1,3000,lo,key=key+"-length-min"))
                        maximum = int(b.number_input("Maximum binder length",1,3000,hi,key=key+"-length-max"))
                        values["binder_length"] = f"{minimum}-{maximum}"
                        if maximum < minimum:
                            st.error("Maximum binder length must be at least the minimum.")
                            ready = False
                        fields = [f for f in primary if f["name"]!="binder_length"]
                    columns = st.columns(2)
                    scaffold = False
                    for i,field in enumerate(fields):
                        name = field["name"]
                        if bindcraft and name == "binder_length":
                            modality = values["modality"]
                            scaffold = modality in BC2_SCAFFOLD_FORMATS
                            if scaffold:
                                values["binder_length"] = ""
                                continue
                            if modality != node["data"]["params"].get("modality", "binder") or not values.get(name):
                                values[name] = "-".join(map(str, BC2_PRESET_LENGTHS[modality]))
                            with columns[i%2]:
                                values[name] = _render_field(field, values, key + "-" + modality)
                            continue
                        if bindcraft and name == "scaffold_edits":
                            if not scaffold:
                                values["scaffold_edits"] = ""
                                continue
                            existing = values[name] if modality == node["data"]["params"].get("modality") else ""
                            with columns[i%2]:
                                values[name] = st.text_area("Scaffold edit regions", value=existing, height=95,
                                    key=f"{key}-{modality}-{name}", placeholder=BC2_SCAFFOLD_EDIT_DEFAULTS[modality],
                                    help="Leave blank to use the native preset for this scaffold.")
                            continue
                        if kind == "boltzgen":
                            task_fields = {"binder_length": "protein", "peptide_sequence": "peptide",
                                           "cyclotide_sequence": "cyclotide", "scaffold_name": "nanobody"}
                            if name in task_fields and task_fields[name] != values["task"]:
                                continue
                        with columns[i%2]:
                            values[name] = _render_field(field, values, key)
                    if scaffold:
                        st.caption("The scaffold defines the framework. The edit regions specify which positions can change.")
            if optional:
                with st.expander("Optional settings", expanded=False):
                    columns = st.columns(2)
                    for i,field in enumerate(optional):
                        with columns[i%2]:
                            values[field["name"]] = _render_field(field,values,key)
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
                                raise ValueError("Upload the template structure again.")
                            chains = template_chains(template)
                            st.caption(template.name)
                            columns = st.columns(2)
                            for index, (name, label) in enumerate((("binder_chain", "Binder chain"), ("peptide_chain", "Peptide chain"))):
                                default = chains.index(values[name]) if values[name] in chains else index
                                values[name] = columns[index].selectbox(label, chains, index=default,
                                                                         key=f"{key}-{name}-{template.name}")
                            if values["binder_chain"] == values["peptide_chain"]:
                                raise ValueError("Choose distinct binder and peptide chains.")
                    except (ValueError, OSError) as exc:
                        st.error(str(exc))
                        ready = False
                else:
                    values["template_structure"] = ""
            if kind == "rfd4" and values["task"] in {"antibody", "tcr", "rna_design"} and values["input_mode"] == "guided":
                try:
                    options = json.loads(values["options_json"])
                    if not isinstance(options, dict):
                        raise ValueError("RFD4 task options must be a JSON object.")
                    if values["task"] == "rna_design":
                        options["rna_secondary_structure"] = st.text_input("RNA secondary structure (dot-bracket)",
                            value=options.get("rna_secondary_structure", ""), key=key + "-secondary-structure")
                    else:
                        st.caption("Load the full framework–target complex in the Target step and select the target chains there.")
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
            if kind == "rfd3" and values.get("low_memory_mode"):
                st.warning("Low memory mode uses a chunked path with partially missing checkpoint weights and may reduce prediction quality.")
            if kind == "boltz2":
                for notice in values.get("configuration_migration", []):
                    st.warning(notice)
                st.caption("Samples and recycles are the effective Boltz settings. The installed engine always writes full PAE, retained for ipSAE; confidence scores are not experimental binding probabilities.")
            if kind == "af2":
                from mn_molecular_design_studio.prediction_configuration import AF2_MODES
                st.caption(AF2_MODES[values.get("af2_validation_mode", "conditioned_self_consistency")])
            if kind == "md_analysis":
                from mn_molecular_design_studio.md_pipeline import validate_analysis_parameters

                try:
                    validate_analysis_parameters(values)
                except ValueError as exc:
                    st.error(str(exc))
                    ready = False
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
        if kind == "bindcraft2" and connected_target.get("target_input") == "idr":
            st.caption("BindCraft2 takes the target sequence. Residue annotations on Target are available to compatible branches.")
            values.pop("distributed_campaign", None)
        elif kind == "bindcraft2" or kind == "rfd4" and values["task"] == "protein_binder":
                shared_campaign = graph.get("shared_campaign") if isinstance(graph.get("shared_campaign"), dict) else {}
                has_stop_node = any(item.get("data", {}).get("kind") == "campaign_stop" for item in graph.get("nodes", []))
                if has_stop_node:
                    st.info("Campaign limits are configured in the connected Campaign Stop node. Keep this workflow's native stages and parameters here.")
                elif shared_campaign.get("enabled") and node["id"] in shared_campaign.get("generator_nodes", []):
                    st.info("This branch uses the graph’s shared campaign objective and distributed budgets. Configure them in the Shared campaign panel. Scientific filtering is optional; passing-count goals use explicitly configured criteria.")
                else:
                    with st.expander("Campaign objective (optional)", expanded=bool(values.get("distributed_campaign"))):
                        from mn_molecular_design_studio.distributed_campaign_config_ui import render_campaign_config_editor
                        campaign, campaign_ready = render_campaign_config_editor(
                            st, kind, values.get("distributed_campaign"), key=key + "-campaign",
                            seed=int(values.get("campaign_seed", values.get("seed", 0)) or 0),
                            generation_cpu_cores=values.get("cpu_cores"),
                        )
                        if campaign is None:
                            values.pop("distributed_campaign", None)
                        else:
                            values["distributed_campaign"] = campaign
                        ready = ready and campaign_ready
        node_updates, execution_ready = _render_step_execution(node, graph, key)
        ready = ready and execution_ready
        st.caption("Apply saves this step to the draft. The pipeline runs only when you choose Run pipeline on the canvas.")
        a,b,c = st.columns([1.3,1,1.3])
        if a.button("Reset to tool defaults", key=key+"-defaults", disabled=kind in {"target","binder_context","design_source","generation_source","backbone_source","project_design_source","results"}, use_container_width=True):
            action="reset"
        if b.button("Cancel", key=key+"-cancel", use_container_width=True):
            action="cancel"
        if c.button("Apply to pipeline", type="primary", key=key+"-apply", disabled=not ready, use_container_width=True):
            action="apply"
    result = (values, label, action, replacement_kind)
    return (*result, node_updates) if include_node_updates else result
