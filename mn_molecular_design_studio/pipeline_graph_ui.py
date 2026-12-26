"""Streamlit host for the freely movable pipeline canvas."""
from __future__ import annotations

import copy
import hashlib
import json
import re
import sqlite3
import uuid
from collections import Counter
from functools import lru_cache
from pathlib import Path
from urllib.parse import urlencode

import streamlit as st

from mn_molecular_design_studio import workspace_controls as controls_ui

import streamlit.components.v1 as components

from mn_molecular_design_studio.pipeline_graph import (
    ACTIVE_LEARNING_LAYOUT, NODE_CATALOG, accepts_trajectory_batch, clean_graph, consumer_kinds, fingerprint, is_screening_graph,
    find_definition, get_shared_pipeline_template, list_definitions,
    list_versions, migrate_template_graph, new_graph, screening_graph_issues,
    shared_template_starting_points, template_draft, validate_graph,
)
from mn_molecular_design_studio.api_client import StudioAPIConflictError
from mn_molecular_design_studio.tool_levels import ADVANCED, BASIC, pipeline_level
from mn_molecular_design_studio.result_details_ui import render_result_details
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json, read_json_raw
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path

_COMPONENTS = {}
_BUILD = Path(__file__).with_name("components") / "pipeline_editor" / "build"


@lru_cache(maxsize=2)
def _build_digest(files):
    return hashlib.sha256(b"".join(path.read_bytes() for path, _ in files)).hexdigest()[:12]


def _component():
    files = tuple((p, p.stat().st_mtime_ns) for p in sorted(_BUILD.rglob("*")) if p.is_file())
    digest = _build_digest(files)
    if digest not in _COMPONENTS:
        _COMPONENTS[digest] = components.declare_component("pipeline_canvas_" + digest, path=str(_BUILD))
    return _COMPONENTS[digest]


def _settings_digest(graph_id, node):
    """Bind the complete saved form to a specific draft and node, independent of layout."""
    def json_numbers(value):
        if isinstance(value, dict):
            return {key: json_numbers(item) for key, item in value.items()}
        if isinstance(value, list):
            return [json_numbers(item) for item in value]
        if isinstance(value, float) and value.is_integer():
            return int(value)
        return value

    settings = {key: value for key, value in node["data"].items() if key not in {"label", "description"}}
    payload = json.dumps([graph_id, node["id"], json_numbers(settings)], sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).digest()


def _publish_node_edit(prefix, previous, updated, node_id):
    """Mirror the canvas's 60-edit undo window without caching sensitive form contents."""
    node = next(n for n in updated["nodes"] if n["id"] == node_id)
    old = next(n for n in previous["nodes"] if n["id"] == node_id)
    history = st.session_state.setdefault(prefix + "-form-history", [])
    history.extend((_settings_digest(previous["id"], old), _settings_digest(updated["id"], node)))
    del history[:-120]
    st.session_state[prefix + "-graph"] = updated
    st.session_state[prefix + "-settings-update"] = {
        "id": uuid.uuid4().hex, "node_id": node_id, "data": node["data"], "replace_data": True,
    }


def _scheduler_digest(graph):
    # The reserved id cannot collide with a valid node id.
    return _settings_digest(graph["id"], {"id": ":scheduler:", "data": graph.get("candidate_execution", {})})


def _remember_bulk_edit(prefix, previous, updated):
    history = st.session_state.setdefault(prefix + "-schema-history", [])
    history.append({_settings_digest(previous["id"], node) for node in (*previous["nodes"], *updated["nodes"])}
                   | {_scheduler_digest(previous), _scheduler_digest(updated)})
    del history[:-60]


def _restore_component_parameters(component_graph, previous_graph, *, form_history=()):
    """Keep settings server-owned, including undo/redo of already accepted forms."""
    trusted = clean_graph(previous_graph)
    updated = clean_graph(component_graph)
    if not form_history or _scheduler_digest(updated) not in form_history:
        if "candidate_execution" in trusted:
            updated["candidate_execution"] = trusted["candidate_execution"]
        else:
            updated.pop("candidate_execution", None)
    known = {node["id"]: node for node in trusted.get("nodes", [])}
    for node in updated.get("nodes", []):
        previous = known.get(node["id"])
        if not previous:
            continue
        if form_history and _settings_digest(updated["id"], node) in form_history:
            continue
        data = previous["data"]
        if data.get("kind") == node["data"].get("kind"):
            node["data"]["params"] = copy.deepcopy(data["params"])
            if "interface_overrides" in data:
                node["data"]["interface_overrides"] = copy.deepcopy(data["interface_overrides"])
            else:
                node["data"].pop("interface_overrides", None)
        else:
            node["data"].pop("interface_overrides", None)
        for option in ("execution", "enabled", "retained_run_dir", "evidence_namespace"):
            if option in data:
                node["data"][option] = copy.deepcopy(data[option])
            else:
                node["data"].pop(option, None)
    return updated


def _edit_pipeline_schema(text, graph, *, preset=None):
    """Validate text edits without accepting changes to form-managed inputs or execution settings."""
    from mn_molecular_design_studio.tool_connections import canvas_catalog

    if not isinstance(text, str) or len(text) > 2_000_000:
        raise ValueError("Pipeline JSON must be text under 2 MB.")
    document = json.loads(text)
    if not isinstance(document, dict):
        raise ValueError("Pipeline JSON must contain a graph object.")
    nodes, edges = document.get("nodes"), document.get("edges")
    if not isinstance(nodes, list) or not isinstance(edges, list) or len(nodes) > 100 or len(edges) > 250:
        raise ValueError("Provide nodes and edges lists with at most 100 steps and 250 connections.")
    for edge in edges:
        if not isinstance(edge, dict) or any(not isinstance(edge.get(key), str) or not edge[key]
                                            for key in ("id", "source", "target")):
            raise ValueError("Each connection needs an ID, source and target.")
        if any(key in edge and not isinstance(edge[key], str) for key in ("sourceHandle", "targetHandle")):
            raise ValueError("Connection port IDs must be text.")

    previous = {node["id"]: node for node in clean_graph(graph)["nodes"]}
    available = canvas_catalog([])
    for index, node in enumerate(nodes):
        if (not isinstance(node, dict) or not isinstance(node.get("id"), str)
                or not isinstance(node.get("data"), dict) or not isinstance(node["data"].get("kind"), str)):
            raise ValueError("Each step needs an ID and a node kind in data.")
        data = node["data"]
        kind = data["kind"]
        prior_step = previous.get(node["id"], {})
        old = prior_step.get("data", {})
        if old.get("kind") != kind:
            if kind not in available or (preset and kind not in preset["nodes"]):
                raise ValueError(f"This tool is unavailable in the current canvas view: {kind}.")
            old = {}
        spec = NODE_CATALOG[kind]
        params = copy.deepcopy(old.get("params", {field["name"]: field["default"] for field in spec["fields"]}))
        supplied = data.get("params", {})
        if not isinstance(supplied, dict):
            raise ValueError("Step settings must be an object.")
        workflow = spec.get("workflow") or ""
        simple_settings = {field["name"] for field in spec["fields"]
                           if field["type"] in {"boolean", "number", "select"}} if (
            workflow.startswith(("analysis.", "refolding.")) or kind in {"filter", "results", "md_analysis"}
        ) else set()
        for key, value in supplied.items():
            if key in simple_settings:
                params[key] = value
            elif key not in params or value != params[key]:
                raise ValueError(f"Use Configure step to change {key} for {spec['label']}.")
        data["params"] = params
        for key in ("enabled", "retained_run_dir", "execution", "evidence_namespace", "interface_overrides"):
            if key in data and (key not in old or data[key] != old[key]):
                raise ValueError(f"Use Configure step to change {key} for {spec['label']}.")
            if key in old:
                data[key] = old[key]
        if "position" in node and not isinstance(node["position"], dict):
            raise ValueError("Step positions must have x and y coordinates.")
        node.setdefault("position", prior_step.get("position") or {"x": 70, "y": 100 + 260 * index})

    updated = clean_graph({**graph, **{key: document[key] for key in ("schema_version", "name", "viewport")
                                    if key in document}, "nodes": nodes, "edges": edges,
                           "layout_groups": document.get("layout_groups", [])})
    validate_graph(updated, allow_incomplete=True, require_files=False)
    return updated


def _matching_execution(graph, snapshot, execution):
    def keys(graph):
        plan = validate_graph(graph)
        nodes = {n["id"]: n for n in plan["graph"]["nodes"]}
        result = {}
        for node_id in plan["order"]:
            data = nodes[node_id]["data"]
            params = data["params"]
            if data.get("interface_overrides"):
                params = {**params, "interface_overrides": data["interface_overrides"]}
            result[node_id] = fingerprint(data["kind"], params, [result[p] for p in plan["incoming"][node_id]])
        return result
    try:
        current, previous = keys(graph), keys(snapshot)
        return {n: state for n, state in execution.get("nodes", {}).items() if current.get(n) == previous.get(n)}
    except (ValueError, KeyError):
        return {}


def _target_ancestor(graph, node_id):
    nodes = {node["id"]: node for node in graph.get("nodes", [])}
    pending = [edge["source"] for edge in graph.get("edges", []) if edge.get("target") == node_id]
    seen = set()
    while pending:
        source_id = pending.pop(0)
        if source_id in seen or source_id not in nodes:
            continue
        seen.add(source_id)
        source = nodes[source_id]
        if source["data"]["kind"] == "target":
            return source
        pending.extend(edge["source"] for edge in graph.get("edges", []) if edge.get("target") == source_id)
    return None


def _inherited_interface_constraints(graph, node_id):
    from mn_molecular_design_studio.binder_pipeline import effective_interface_constraints

    nodes = {node["id"]: node["data"] for node in graph.get("nodes", [])}
    upstream = {edge["target"]: edge["source"] for edge in graph.get("edges", [])
                if nodes.get(edge["source"], {}).get("kind") in {"target", "binder_context"}}
    previous = []
    seen = {node_id}
    while (source_id := upstream.get(node_id)) and source_id not in seen:
        seen.add(source_id)
        source = nodes[source_id]
        previous.append(source["params"])
        if source["kind"] == "target":
            break
        node_id = source_id
    inherited = {}
    for annotations in reversed(previous):
        inherited = effective_interface_constraints(annotations, inherited)
    return inherited


def _active_library_options():
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    result = []
    for record in MolecularDatabase().external_library_records():
        preparations = record.get("preparations") or []
        features = [item for item in preparations if item.get("schema_version") == "studio.library-fingerprints.v2"
                    and Path(str(item.get("path") or "")).is_file()]
        centroids = [item for item in preparations if item.get("schema_version") == "studio.library-centroids.v2"
                     and Path(str(item.get("path") or "")).is_file()]
        if features or centroids:
            result.append((record, features, centroids))
    return result


def _external_library_label(record, features=()):
    """Name a source by its registered database file, not by one sample run."""
    sources = record.get("sources") or []
    source_names = list(dict.fromkeys(
        Path(str(source.get("path") or "")).name
        for source in sources if source.get("path")
    ))
    name = ", ".join(source_names) if source_names else str(record.get("name") or record.get("id") or "External library")
    prepared_rows = max((int(item.get("rows") or 0) for item in features), default=0)
    if prepared_rows:
        name += f" · {prepared_rows:,} compounds prepared"
    return name


def _centroid_preparation_label(item):
    """Summarize a centroid output using its source population and method."""
    manifest = {}
    try:
        manifest = json.loads(Path(str(item.get("path") or "")).read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        pass

    input_rows = int(manifest.get("input_rows") or item.get("input_rows") or 0)
    centroid_rows = int(manifest.get("row_count") or item.get("rows") or 0)
    algorithm = manifest.get("algorithm")
    methods = {
        "exact_greedy_molecular_weight_order": "exact greedy",
        "random_balanced_sampled_best_first": "chunked OpenVS-style, sampled",
        "random_balanced_hierarchical_best_first": "chunked OpenVS-style, hierarchical",
    }
    method = methods.get(algorithm, str(algorithm or "centroid selection").replace("_", " "))
    threshold = manifest.get("similarity_threshold")
    threshold_label = f" · Tanimoto {float(threshold):.2f}" if threshold is not None else ""
    created_at = str(manifest.get("created_at") or item.get("created_at") or "")
    date_label = f" · {created_at[:10]}" if created_at else ""
    return (f"{input_rows:,} input → {centroid_rows:,} centroids · {method}"
            f"{threshold_label}{date_label}")


def _render_active_library(params, key, *, library_catalog_available=True, for_centroids=False):
    if not library_catalog_available:
        st.info("The live library catalog is unavailable in this development preview. Open the pipeline in Studio to choose prepared fingerprints.")
        return None
    libraries = [row for row in _active_library_options() if row[1]]
    if not libraries:
        st.info("No registered fingerprint manifests are accessible on this workstation. Check the library registration and preparation files in Library tools.")
        return None
    ids = [record["id"] for record, _features, _centroids in libraries]
    current_id = params.get("library_id")
    selected_id = current_id if current_id in ids else ids[0]
    selected_id = st.selectbox("Source compound database", ids,
        index=ids.index(selected_id),
        format_func=lambda value: next(_external_library_label(record, features)
            for record, features, _centroids in libraries if record["id"] == value),
        key=key + "-library")
    record, features, _centroids = next(row for row in libraries if row[0]["id"] == selected_id)
    feature_paths = [str(item["path"]) for item in features]
    feature_labels = {str(item["path"]): f"{int(item.get('rows') or 0):,} fingerprints · {Path(item['path']).parent.name}" for item in features}
    current_feature = params.get("feature_manifest")
    if current_feature not in feature_paths:
        current_feature = feature_paths[-1]
    feature_path = st.selectbox("Fingerprint dataset", feature_paths, index=feature_paths.index(current_feature),
        format_func=lambda value: feature_labels[value], key=key + "-features")
    if not for_centroids:
        st.caption("Prediction and random exploration use this compound library. The centroid input is selected independently in its own node.")
    return {"library_id": selected_id, "feature_manifest": feature_path}


def _render_active_centroids(params, key, *, library_catalog_available=True):
    if not library_catalog_available:
        st.info("The live library catalog is unavailable in this development preview. Open the pipeline in Studio to choose an existing centroid set.")
        return None
    libraries = [row for row in _active_library_options() if row[2]]
    if not libraries:
        st.info("No registered centroid manifests are accessible on this workstation. Check the library registration and preparation files in Library tools.")
        return None
    ids = [record["id"] for record, _features, _centroids in libraries]
    selected_id = params.get("library_id") if params.get("library_id") in ids else ids[0]
    selected_id = st.selectbox("Source compound database", ids, index=ids.index(selected_id),
        format_func=lambda value: next(_external_library_label(record, features)
            for record, features, _centroids in libraries if record["id"] == value),
        key=key + "-centroid-library")
    record, _features, centroids = next(row for row in libraries if row[0]["id"] == selected_id)
    centroid_paths = [str(item["path"]) for item in centroids]
    centroid_labels = {str(item["path"]): _centroid_preparation_label(item) for item in centroids}
    current_centroid = params.get("centroid_manifest")
    if current_centroid not in centroid_paths:
        current_centroid = centroid_paths[-1]
    source_names = [Path(str(source.get("path"))).name for source in record.get("sources") or [] if source.get("path")]
    if source_names:
        st.caption(f"Centroid preparations registered for {', '.join(dict.fromkeys(source_names))}. Select the prepared centroid set to use as the random docking seed.")
    else:
        st.caption("Centroid preparations registered for this source database. Select the set to use as the random docking seed.")
    centroid_path = st.selectbox("Centroid preparation", centroid_paths,
        index=centroid_paths.index(current_centroid), format_func=lambda value: centroid_labels[value],
        key=key + "-centroids")
    # The initial sample-size widget is rendered after this input. Clear its
    # cached value when the user switches centroid sets so a value larger than
    # the newly selected set cannot remain in Streamlit's widget state.
    sample_widget_key = key + "-sample_size"
    selected_manifest_key = key + "-selected-centroid-manifest"
    if st.session_state.get(selected_manifest_key) != centroid_path:
        st.session_state.pop(sample_widget_key, None)
        st.session_state[selected_manifest_key] = centroid_path
    st.caption("This centroid source can differ from the compound database used for prediction. Both must use compatible fingerprint settings.")
    return {"library_id": selected_id, "centroid_manifest": centroid_path}


def _render_active_target(params, key, project_id=""):
    from mn_molecular_design_studio.dataset_picker import choose

    files = choose("structure", "Receptor", key=key+"-target", project_id=project_id, include_metadata=True)
    previous_target = str(params.get("target_pdb") or "")
    if not files:
        if not previous_target:
            return None
        name = params.get("target_name") or Path(previous_target).name
        st.caption(f"Current receptor · {name}")
        return {"target_pdb": previous_target, "target_name": name}
    file, record = files[0]
    selected = str(file.path)
    result = {"target_pdb": selected, "target_name": record["name"]}
    box = record.get("docking_box")
    if selected != previous_target and isinstance(box, dict):
        center = box.get("center") or box.get("center_angstrom") or {}
        size = box.get("size") or box.get("size_angstrom") or {}
        if isinstance(center, (list, tuple)) and len(center) == 3:
            center = dict(zip(("x", "y", "z"), center))
        if isinstance(size, (list, tuple)) and len(size) == 3:
            size = dict(zip(("x", "y", "z"), size))
        if isinstance(center, dict) and isinstance(size, dict):
            for axis in "xyz":
                if center.get(axis) is not None:
                    result[f"center_{axis}"] = float(center[axis])
                if size.get(axis) is not None:
                    result[f"size_{axis}"] = float(size[axis])
        if "align_longest_axis_to_x" in box:
            result["align_longest_axis_to_x"] = bool(box["align_longest_axis_to_x"])
        if "alignment_ligand_sdf" in box:
            result["alignment_ligand_sdf"] = str(box["alignment_ligand_sdf"])
            result["reference_ligand_sdf"] = str(box["alignment_ligand_sdf"])
    return result


def _render_node_input(selected, owner_id, project_id, search_jobs, prefix, graph=None, *, library_catalog_available=True):
    from mn_molecular_design_studio.dataset_picker import choose

    if selected["data"]["kind"] == "ligand_sdf_input":
        from mn_molecular_design_studio.dataset_structure_input import readable_input_path

        params = selected["data"]["params"]
        files = choose("structure", "Ligand SDF", formats=("sdf",), project_id=project_id, key=prefix+"-sdf")
        path = files[0].path if files else readable_input_path(params.get("ligand_sdf"), formats=("sdf",))
        if path:
            st.caption(f"Selected {files[0].name if files else path.name}")
            params["ligand_sdf"] = str(path)
            return {selected["id"]: {"ligand_sdf": str(path)}}
        return {}
    if selected["data"]["kind"] == "run_source":
        from mn_molecular_design_studio.run_inputs_ui import select
        choice = select(project_id, prefix + "-run-output", require_complex=False, allow_docking=True,
                        reference=selected["data"]["params"].get("run_reference"),
                        selected_docking_poses=selected["data"]["params"].get("selected_docking_poses"))
        if choice:
            selected["data"]["params"].update(
                run_reference=choice["reference"],
                selected_docking_poses=choice.get("selected_docking_poses"),
            )
            return {selected["id"]: {
                "run_reference": choice["reference"],
                "selected_docking_poses": choice.get("selected_docking_poses"),
            }}
        return {}
    from mn_molecular_design_studio.target_editor import (
        TargetSource, _hash, _target_widget_keys, render_target_editor,
    )
    from mn_molecular_design_studio.design_validation import design_candidates
    from mn_molecular_design_studio.generation_io import generated_candidates
    contexts = {}
    node_id, params = selected["id"], selected["data"]["params"]
    key = f"{prefix}-{node_id}"
    if selected["data"]["kind"] == "target" and params.get("target_input") == "idr":
        from mn_molecular_design_studio.binder_pipeline import stage_idr_target

        records = choose("protein", "Target sequence", project_id=project_id, key=key+"-idr")
        sequence = records[0]["sequence"] if records else params.get("target_sequence", "")
        if sequence and not records:
            st.caption("Keeping the current target sequence.")
        if sequence.strip():
            try:
                values = stage_idr_target(sequence, owner_id)
                if values["target_sequence"] == params.get("target_sequence"):
                    values.pop("hotspots")  # Keep legacy selections for existing drafts.
            except (ValueError, OSError) as exc:
                st.error(str(exc))
                values = {"target_pdb": "", "target_sequence": ""}
        else:
            values = {"target_pdb": "", "target_sequence": ""}
        params.update(values)
        return {node_id: values} if values["target_sequence"] else {}
    if selected["data"]["kind"] == "target":
        from mn_molecular_design_studio.pipeline_graph import RFD4_ORIGINAL_DESIGN_NODES
        from mn_molecular_design_studio.rfd4_proteina_input import CYCLIC_TASK

        successors = {edge["target"] for edge in (graph or {}).get("edges", []) if edge["source"] == node_id}
        if any(node["id"] in successors and node["data"]["kind"] in RFD4_ORIGINAL_DESIGN_NODES
               and node["data"]["params"].get("task") == CYCLIC_TASK for node in (graph or {}).get("nodes", [])):
            from mn_molecular_design_studio import rfd4_proteina_input as inputs

            st.caption("Choose the saved annotated mmCIF with the receptor, peptide ring and design conditions.")
            files = choose("structure", "Annotated cyclic complex", formats=("cif", "mmcif"),
                           project_id=project_id, key=key+"-cyclic-complex")
            upload = files[0] if files else None
            try:
                path = resolve_stored_path(params.get("target_pdb"), must_exist=True) if params.get("target_pdb") else None
                if upload is not None:
                    path, = inputs.store_structure_uploads([upload], owner_id)
                if path is None:
                    return {}
                ring, receptors = inputs.cyclic_complex_chains(path)
            except (ValueError, OSError) as exc:
                st.error(str(exc))
                return {}
            st.caption(f"{path.name} · receptor chains {', '.join(receptors)} · cyclic chain {ring}")
            values = {"target_pdb": str(path), "target_chains": ",".join(receptors),
                      "hotspots": "", "coldspots": "", "target_source_molecule_id": "", "target_source_structure_id": ""}
            params.update(values)
            return {node_id: values}
        path = resolve_stored_path(params.get("target_pdb"), must_exist=True) if params.get("target_pdb") else None
        files = choose("structure", "Target structure", project_id=project_id, key=key+"-target",
                       initial_id=params.get("target_source_structure_id") if not path else "")
        if path and not files:
            st.caption("Keeping the current target. Choose another saved structure to replace it.")
        if files:
            file = files[0]
            source = TargetSource(file.path, Path(file.name).stem, owner_id,
                                  molecule_id=file.molecule_id, structure_id=file.structure_id)
        else:
            from .pipeline_saved_inputs import structure_names
            names = structure_names([path], project_id)
            source = TargetSource(path=path, name=names.get(str(path), path.stem) if path else "", owner_id=owner_id,
                                  molecule_id=params.get("target_source_molecule_id", ""),
                                  structure_id=params.get("target_source_structure_id", ""))
        if source.path:
            chain_key = f"{key}-chains-" + _hash(str(source.path))
            st.session_state.setdefault(chain_key, [c.strip() for c in params.get("target_chains", "A").split(",") if c.strip()])
        target = render_target_editor(
            source, key_prefix=key, label="Target Structure", show_structure_tools=False,
            allow_trimming=False, show_chain_selection=False, show_residue_selection=False,
            rerun_scope="fragment",
        )
        if target.design_path and target.ready and target.valid_trim_ranges:
            contexts[node_id] = {
                "target_pdb": str(target.design_path), "target_chains": ",".join(target.chains),
                "target_source_molecule_id": source.molecule_id,
                "target_source_structure_id": source.structure_id,
            }
            if target.design_path != path:
                contexts[node_id].update(hotspots="", coldspots="")
            params.update(contexts[node_id])
    elif selected["data"]["kind"] == "active_library":
        chosen = _render_active_library(params, key, library_catalog_available=library_catalog_available)
        if chosen:
            contexts[node_id] = chosen
            params.update(chosen)
    elif selected["data"]["kind"] == "active_seed":
        chosen = _render_active_centroids(params, key, library_catalog_available=library_catalog_available)
        if chosen:
            contexts[node_id] = chosen
            params.update(chosen)
    elif selected["data"]["kind"] == "active_target":
        chosen = _render_active_target(params, key, project_id)
        if chosen:
            contexts[node_id] = chosen
            params.update(chosen)
    elif selected["data"]["kind"] == "binder_context":
        target_node = _target_ancestor(graph or {}, node_id)
        target_params = target_node["data"]["params"] if target_node else {}
        path = resolve_stored_path(target_params.get("target_pdb"), must_exist=True) if target_params.get("target_pdb") else None
        if not path:
            st.info("Load a structure in the connected Target Structure step.")
            return contexts
        source = TargetSource(path=path, name=path.stem, owner_id=owner_id)
        chain_key = f"{key}-chains-" + _hash(str(source.path))
        selected_chains = target_params.get("target_chains", "")
        if isinstance(selected_chains, str):
            selected_chains = [chain.strip() for chain in selected_chains.replace(";", ",").split(",") if chain.strip()]
        st.session_state[chain_key] = list(selected_chains or [])
        widget_keys = _target_widget_keys(key, source.path)
        st.session_state.setdefault(widget_keys["hotspots"], params.get("hotspots", ""))
        st.session_state.setdefault(widget_keys["coldspots"], params.get("coldspots", ""))
        inherited = {} if params.get("clear_unselected") else _inherited_interface_constraints(graph or {}, node_id)
        target = render_target_editor(
            source, key_prefix=key, label="Interface constraints", show_structure_tools=False, allow_trimming=False,
            chain_selection_label="Target chains", chain_selection_disabled=True, residue_selection_title="Hotspot residues",
            residue_selection_caption="Choose residues the binder should contact.",
            residue_selection_input_label="Chosen hotspot residues", rerun_scope="fragment", inherited_interface=inherited,
        )
        if target.ready and not target.interface_conflict:
            contexts[node_id] = {"hotspots": target.hotspots, "coldspots": target.coldspots}
            params.update(contexts[node_id])
    else:
        project_design=selected['data']['kind']=='project_design_source'
        generated=selected['data']['kind'] in {'generation_source','backbone_source'}
        stage='generation.backbone' if selected['data']['kind']=='backbone_source' else 'generation.backbone_sequence'
        if project_design:
            from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import source_project_designs
            params['source_scope'] = st.selectbox("Source scope", ['designs', 'complex_results'],
                index=1 if params.get('source_scope') == 'complex_results' else 0,
                format_func=lambda value: 'Complex Results · any completed project job' if value == 'complex_results' else 'Design jobs', key=key+'-scope')
            candidate_loader=lambda path: source_project_designs(path, project_id,
                include_complex_results=params['source_scope'] == 'complex_results')[1]
        else:
            candidate_loader=(lambda path:generated_candidates(path,stage=stage)) if generated else design_candidates
        if not project_id:
            st.info("Select a project to choose its completed design jobs." if project_design else "Select a project to choose its completed generator jobs." if generated else "Select a project to choose its successful design jobs.")
            return contexts
        rows=[];cursor=None
        while True:
            page = search_jobs(project_id=project_id, task_group=None if project_design and params.get('source_scope') == 'complex_results' else "design", statuses=["completed", "succeeded"], limit=1000, cursor=cursor)
            rows.extend(page["items"]);cursor=page.get("next_cursor")
            if not cursor:
                break
        eligible = {}
        for row in rows:
            try:
                designs = candidate_loader(Path(row['run_dir']))
            except (ValueError, FileNotFoundError):
                continue
            if designs:
                eligible[str(row['run_dir'])] = (row, designs)
        if not eligible:
            st.info("This project has no completed jobs with structure-bearing design candidates." if project_design else "This project has no completed generator jobs with the required output type." if generated else "This project has no successful design jobs with filter-passing designs.")
            return contexts
        options = list(eligible)
        default = options.index(params["source_run_dir"]) if params.get("source_run_dir") in options else 0
        source_dir = st.selectbox("Completed design job" if project_design else "Generator job" if generated else "Successful design job", options, index=default, format_func=lambda p: f"{eligible[p][0].get('campaign_name') or eligible[p][0]['tool']} · {eligible[p][0].get('job_code')}", key=key+"-source")
        ids = [c["candidate_id"] for c in eligible[source_dir][1]]
        chosen = st.multiselect("Project design candidates" if project_design else "Generated designs" if generated else "Filter-passing designs", ids, default=[c for c in params.get("selected_candidate_ids", ids) if c in ids], key=key+"-designs-"+Path(source_dir).name)
        if project_design:st.caption("Choose saved structures with explicit target chains. Complex Results also includes non-binder predictions. Connect Candidate collection → Complex Analysis with Manual selection to analyze them without an acceptance decision.")
        elif generated:st.caption("These designs have not been validated. Connect sequence design and structure prediction steps to assess them.")
        contexts[node_id] = {"source_run_dir": source_dir, "selected_candidate_ids": chosen}
        if project_design:
            contexts[node_id]['source_scope'] = params['source_scope']
        params.update(contexts[node_id])
    return contexts


def _locate_connections(prefix, node_id):
    st.session_state[prefix + "-view"] = "editor"
    st.session_state[prefix + "-locate-step"] = {"id": uuid.uuid4().hex, "node_id": node_id}


def _open_node_editor(prefix, node_id):
    graph = st.session_state[prefix+"-graph"]
    node = next((n for n in graph["nodes"] if n["id"] == node_id), None)
    if node:
        _close_node_editor(prefix)
        st.session_state[prefix+"-editor"] = {"id": uuid.uuid4().hex, "node_id": node_id, "params": copy.deepcopy(node["data"]["params"]), "revision": 0}


def _close_node_editor(prefix):
    editor = st.session_state.pop(prefix+"-editor", None)
    if editor:
        _clear_node_editor_state(f"{prefix}-editor-{editor['id']}-{editor['revision']}")


def _clear_node_editor_state(key):
    for name in list(st.session_state):
        if name.startswith(key + "-") and name.endswith(("-dataset-picked", "-dataset-draft", "-dataset-scope")):
            st.session_state.pop(name, None)
    for suffix in ("-filter-rows", "-prediction-applied", "-surface-interface", "-surface-mode", "-remote-molview"):
        st.session_state.pop(key + suffix, None)


def _compound_set_choice(node, user, project_id, key):
    from mn_molecular_design_studio.pipeline_saved_inputs import compound_choice

    try:
        return compound_choice(node, user, project_id, key)
    except (ValueError, OSError, sqlite3.Error) as exc:
        st.error(f"Could not open saved compounds. {exc}")
        return {}, None


def _show_node_editor(prefix, *, owner_id, project_id, submit_api, search_jobs, stage_edits=False, preset=None,
                      library_catalog_available=True, database_user=None, search_cluster_runs=None, step_facts=None):
    from mn_molecular_design_studio.pipeline_input_previews import connected_inputs, observed_candidates
    from mn_molecular_design_studio.pipeline_node_ui import render_node_form
    editor = st.session_state.get(prefix+"-editor")
    if not editor:
        return
    graph = st.session_state[prefix+"-graph"]
    selected = next((n for n in graph["nodes"] if n["id"] == editor["node_id"]), None)
    if selected is None:
        _close_node_editor(prefix)
        return
    key = f"{prefix}-editor-{editor['id']}-{editor['revision']}"

    def close_md_import():
        editor.pop("md_import_open", None)
        editor.pop("md_record", None)
        editor.pop("md_batch_selection", None)

    if selected["data"]["kind"] == "md_source" and editor.get("md_import_open"):
        from mn_molecular_design_studio.md_pipeline import source_selections, source_workstation
        from mn_molecular_design_studio.md_source_ui import select_md_result, trajectory_label

        @st.dialog("MD Results", width="large", on_dismiss=close_md_import)
        def md_import_dialog():
            multiple = accepts_trajectory_batch(graph, selected["id"])
            if not multiple:
                st.caption("A connected step requires a single trajectory. Choose one production segment and its topology.")
            if "md_batch_selection" not in editor:
                try:
                    editor["md_batch_selection"] = list(source_selections(editor["params"])) if multiple else []
                except ValueError:
                    editor["md_batch_selection"] = []
            choices = editor["md_batch_selection"]
            result = select_md_result(editor["params"], user=database_user, project_id=project_id,
                                      key=key + "-md-results", indexed_record=editor.get("md_record"))
            if choices:
                with st.expander(f"Selected trajectories ({len(choices)})", expanded=len(choices) <= 5):
                    for index, selection in enumerate(choices):
                        caption, remove = st.columns([4, 1])
                        caption.text(trajectory_label(selection))
                        remove.button("Remove", key=f"{key}-md-remove-{index}", on_click=choices.remove, args=(selection,))
            back, add, confirm = st.columns(3)
            if back.button("Back to step", key=key + "-md-back"):
                close_md_import()
                st.rerun(scope="app")
            add_allowed = bool(result and result[0] not in choices)
            if add_allowed and choices and source_workstation(result[0]["source_run_dir"]) != source_workstation(choices[0]["source_run_dir"]):
                add_allowed = False
                st.caption("A batch uses trajectories on the same workstation.")
            if multiple:
                add.button("Add to batch", key=key + "-md-add", disabled=not add_allowed,
                           on_click=choices.append if add_allowed else None, args=(result[0],) if add_allowed else None)
            label = f"Use selected trajectories ({len(choices)})" if choices else "Use trajectory"
            if confirm.button(label, type="primary", key=key + "-md-import", disabled=not choices and result is None):
                selections = choices or [result[0]]
                editor["md_source_label"] = result[1] if result and selections == [result[0]] else None
                editor["params"].update(selections[0], md_selections=selections if len(selections) > 1 else [])
                close_md_import()
                st.rerun(scope="app")

        md_import_dialog()
        return

    if step_facts is None:
        # Run setup can open the same dialog without a canvas.
        from mn_molecular_design_studio.dataset_structure_input import readable_input_path
        from mn_molecular_design_studio.pipeline_canvas_preview import canvas_facts
        from mn_molecular_design_studio.pipeline_run_preview import review_pipeline
        from mn_molecular_design_studio.pipeline_saved_inputs import graph_structure_names

        step_facts = canvas_facts(review_pipeline(graph), read_path=readable_input_path,
                                  names=graph_structure_names(graph, project_id))

    @st.dialog("Configure pipeline step", width="large", on_dismiss=lambda: _close_node_editor(prefix))
    def dialog():
        key = f"{prefix}-editor-{editor['id']}-{editor['revision']}"
        working = copy.deepcopy(selected)
        working["data"]["params"] = copy.deepcopy(editor["params"])
        if editor.get("reset_interface_overrides"):
            working["data"]["interface_overrides"] = None
        if "md_step_label" in editor:
            working["data"]["label"] = editor["md_step_label"]
        inputs = connected_inputs(working, graph, project_id, search_jobs)
        snapshot = None
        def render_input():
            nonlocal snapshot
            if working["data"]["kind"] == "tile_library_centroids":
                chosen = _render_active_library(working["data"]["params"]["workflow_parameters"], key,
                                                library_catalog_available=library_catalog_available, for_centroids=True)
                return {working["id"]: chosen} if chosen else {}
            if working["data"]["kind"] in {"compound_set_input", "cofold_input", "tile_prepare_library"}:
                contexts, snapshot = _compound_set_choice(working, database_user, project_id, key)
                return contexts
            if working["data"]["kind"] == "molecule_source":
                from mn_molecular_design_studio.pipeline_saved_inputs import protein_choice

                snapshot = protein_choice(database_user, project_id, key,
                                          require_structure="foldseek" in consumer_kinds(graph, working["id"]))
                return {working["id"]: {}} if snapshot else {}
            if working["data"]["kind"] == "md_source":
                from mn_molecular_design_studio.md_source_ui import md_source_summary

                if st.button("Import from My Results", icon=":material/folder_open:", key=key + "-md-browse",
                             disabled=not project_id or not database_user):
                    editor["md_step_label"] = st.session_state[key + "-label"].strip() or selected["data"]["label"]
                    editor["md_import_open"] = True
                    st.rerun(scope="app")
                if not project_id:
                    st.info("Choose the project that owns the MD Results.")
                source = md_source_summary(working["data"]["params"], editor.get("md_source_label"))
                return {working["id"]: source} if source else {}
            return _render_node_input(
                working, owner_id, project_id, search_jobs, key, graph,
                library_catalog_available=library_catalog_available,
            )
        observations = observed_candidates(inputs) if working["data"]["kind"] == "filter" else ()
        if working["data"]["kind"] == "filter" and database_user:
            from . import screening_stages

            parents = {edge["source"] for edge in graph["edges"] if edge["target"] == working["id"]}
            for entry in graph["nodes"]:
                params = entry["data"]["params"]
                if (entry["id"] in parents and entry["data"]["kind"] == "docked_pose_source"
                        and params.get("pose_input") == screening_stages.MEASUREMENTS and params.get("source_step")):
                    try:
                        observations = screening_stages.measurement_sample(params, database_user, project_id)
                    except (ValueError, KeyError, OSError):
                        st.warning("Choose an available saved step to see its measurements.")
                        observations = ()
        values, label, action, replacement_kind, node_updates = render_node_form(
            working, graph, key=key, render_input=render_input, owner_id=owner_id,
            project_id=project_id, include_node_updates=True,
            observed_candidates=observations,
            tool_preset=preset, preview_inputs=inputs, search_cluster_runs=search_cluster_runs, step_facts=step_facts,
        )
        if action == "replace":
            try:
                from mn_molecular_design_studio.binder_pipeline import accepts_interface_overrides, interface_fields
                from mn_molecular_design_studio.pipeline_node_ui import replacement_node_data
                updated = copy.deepcopy(graph)
                node = next(n for n in updated["nodes"] if n["id"] == selected["id"])
                replacement_source = copy.deepcopy(selected)
                replacement_source["data"].update(params=values, label=label)
                replacement = replacement_node_data(replacement_source, replacement_kind)
                node["data"].update(replacement)
                for name, value in node_updates.items():
                    if name == "interface_overrides" and value is not None:
                        allowed = interface_fields(replacement_kind)
                        value = ({field: entry for field, entry in value.items()
                                  if field in allowed or field == "target_chains" or entry == ""}
                                 if accepts_interface_overrides(replacement_kind) else None)
                    if name in {"execution", "interface_overrides"} and value is None:
                        node["data"].pop(name, None)
                    else:
                        node["data"][name] = copy.deepcopy(value)
                updated = clean_graph(updated)
                validate_graph(updated, allow_incomplete=stage_edits)
                if project_id and not stage_edits:
                    _save_draft(prefix, project_id, updated, submit_api)
                _publish_node_edit(prefix, graph, updated, node["id"])
                _close_node_editor(prefix)
                st.rerun(scope="app")
            except (ValueError, OSError, RuntimeError, TypeError, KeyError) as exc:
                st.error(str(exc))
        if action == "reset":
            from mn_molecular_design_studio.pipeline_node_ui import node_form_defaults
            _clear_node_editor_state(key)
            editor["params"] = node_form_defaults(working["data"]["kind"])
            editor["reset_interface_overrides"] = True
            editor.pop("md_source_label", None)
            editor.pop("md_step_label", None)
            editor["revision"] += 1
            st.rerun(scope="fragment")
        if action == "cancel":
            _close_node_editor(prefix)
            st.rerun(scope="app")
        if action == "apply":
            try:
                if snapshot:
                    if working["data"]["kind"] == "tile_prepare_library":
                        from mn_molecular_design_studio.pipeline_saved_inputs import library_table
                        values["workflow_parameters"]["source_files"] = [library_table(snapshot())]
                    elif working["data"]["kind"] == "molecule_source":
                        values["source_run_dir"] = snapshot()
                    else:
                        values["compound_set_file"] = snapshot()
                updated = copy.deepcopy(graph)
                node = next(n for n in updated["nodes"] if n["id"] == selected["id"])
                node["data"].update(params=values, label=label)
                for name, value in node_updates.items():
                    if name in {"execution", "interface_overrides"} and value is None:
                        node["data"].pop(name, None)
                    else:
                        node["data"][name] = copy.deepcopy(value)
                updated = clean_graph(updated)
                if stage_edits:
                    validate_graph(updated, allow_incomplete=True)
                if project_id and not stage_edits:
                    _save_draft(prefix, project_id, updated, submit_api)
                _publish_node_edit(prefix, graph, updated, node["id"])
                _close_node_editor(prefix)
                st.rerun(scope="app")
            except (ValueError, OSError, sqlite3.Error, RuntimeError, TypeError, KeyError) as exc:
                st.error(str(exc))
    dialog()


def _draft_revision(prefix, graph):
    identifier, revision = st.session_state.get(prefix + "-draft-base", (None, None))
    return revision if identifier == graph["id"] else None


def _save_draft(prefix, project_id, graph, submit_api, *, version=False, from_canvas=False, keep_failed_edits=True):
    try:
        saved = submit_api("/api/v1/pipelines/save", {"project_id": project_id, "graph": graph,
            "version": version, "expected_revision": _draft_revision(prefix, graph)})
    except StudioAPIConflictError:
        if keep_failed_edits:
            st.session_state[prefix + "-graph"] = graph
        st.session_state.pop(prefix + "-save-error", None)
        st.session_state[prefix + "-draft-conflict"] = graph["id"]
        if not from_canvas and keep_failed_edits:
            st.session_state[prefix + "-reset"] = uuid.uuid4().hex
        raise
    except (ValueError, RuntimeError, OSError, TypeError, KeyError) as exc:
        # A temporary API outage must not discard an otherwise valid canvas.
        # Keep the last server revision for optimistic concurrency on retry.
        if from_canvas and keep_failed_edits:
            st.session_state[prefix + "-graph"] = graph
            st.session_state[prefix + "-save-error"] = (graph["id"], str(exc))
        raise
    if (saved or {}).get("revision"):
        st.session_state[prefix + "-draft-base"] = (graph["id"], saved["revision"])
    st.session_state.pop(prefix + "-draft-conflict", None)
    st.session_state.pop(prefix + "-save-error", None)
    return saved


def _sync_draft_link(prefix, project_id, graph_id):
    """Keep refresh on the active saved draft without reopening it on every rerun."""
    if not project_id:
        return
    if graph_id is None:
        if st.query_params.get("pipeline_project") == project_id:
            for field in ("pipeline", "pipeline_project"):
                st.query_params.pop(field, None)
            st.session_state.pop("pipeline-link-entry", None)
            st.session_state.pop(prefix + "-linked-pipeline", None)
        return
    if (st.query_params.get("pipeline"), st.query_params.get("pipeline_project")) != (graph_id, project_id):
        st.session_state[prefix + "-linked-pipeline"] = graph_id
        st.session_state["pipeline-link-entry"] = (graph_id, project_id)
        st.query_params.update({"pipeline": graph_id, "pipeline_project": project_id})


def _activate_graph(prefix, graph, revision=None):
    """Widget callback: replace the draft before its widgets are instantiated."""
    st.session_state.pop(prefix + "-save-ack", None)
    st.session_state.pop(prefix + "-form-history", None)
    st.session_state.pop(prefix + "-schema-history", None)
    st.session_state.pop(prefix + "-schema-response", None)
    st.session_state.pop(prefix + "-settings-update", None)
    st.session_state[prefix+"-graph"] = copy.deepcopy(graph)
    st.session_state[prefix + "-draft-base"] = (graph["id"], revision)
    st.session_state[prefix + "-view"] = "editor"
    st.session_state.pop(prefix + "-restore-viewport", None)
    st.session_state.pop(prefix + "-draft-conflict", None)
    st.session_state.pop(prefix + "-save-error", None)
    st.session_state.pop(prefix + "-run-check", None)
    st.session_state[prefix+"-reset"] = uuid.uuid4().hex
    st.session_state.pop(prefix + "-guided-open", None)
    st.session_state.pop(prefix + "-binder-open", None)
    _close_node_editor(prefix)


def _apply_canvas_schema(prefix, event, graph, *, project_id, submit_api, read_only, preset):
    response = {"id": event["id"]}
    try:
        if pipeline_level(preset) != ADVANCED:
            raise ValueError("Switch to Full to edit the schema.")
        if read_only or event.get("pipeline_id") != graph["id"]:
            raise ValueError("Open an editable pipeline before applying JSON.")
        updated = _edit_pipeline_schema(event.get("text"), graph, preset=preset)
        if updated != graph:
            if project_id:
                _save_draft(prefix, project_id, updated, submit_api, from_canvas=True, keep_failed_edits=False)
            _remember_bulk_edit(prefix, graph, updated)
            st.session_state[prefix + "-graph"] = updated
        response["applied"] = updated != graph
    except (ValueError, OSError, RuntimeError, TypeError, KeyError, OverflowError) as exc:
        response["error"] = str(exc)
    return response


def open_capability_graph(graph, prefix=None, *, project_id=None):
    if prefix is None:
        st.session_state.pop(_TEMPLATE_VIEW_PREFIX + "-open", None)
        st.session_state["pipeline-pending-draft"] = {"project_id": project_id, "graph": graph}
        st.session_state.setdefault("project-pending-selection", {})["visual-pipeline-project-id"] = project_id or ""
        st.session_state["pipeline-workspace-view"] = "Node canvas"
        st.session_state["page"] = "Pipelines"
    else:
        _activate_graph(prefix, graph)
    st.rerun()


def _binder_picker(key, *, connected_target=None):
    from mn_molecular_design_studio.binder_pipeline import (
        FORMATS, MULTIDOMAIN_TARGET, STRUCTURE_TARGET_INPUTS, TARGET_INPUTS, compatible_routes, legacy_sequence_carrier,
    )
    from mn_molecular_design_studio.design_capabilities import ACCESS, picker_tools
    from mn_molecular_design_studio.design_capabilities_ui import render_binder_preset

    if connected_target:
        params = connected_target["data"]["params"]
        if legacy_sequence_carrier(params):
            st.info("This legacy Target carries a sequence. Use New pipeline → Design a binder → Sequence to configure an IDR route.")
            return None
        target_input = params.get("target_input", "structure")
        st.caption(f"Target step · {connected_target['data']['label']}")
    else:
        sources = {TARGET_INPUTS[value]: value for value in STRUCTURE_TARGET_INPUTS}
        source = st.segmented_control("Target input", [*sources, "Sequence"], default="Structure", key=key + "-source")
        if source is None:
            return None
        target_input = sources.get(source)
        if source == "Sequence":
            target_input = st.selectbox("Target context", ["idr", "sequence"], index=None,
                                        format_func=TARGET_INPUTS.get, placeholder="Choose how to interpret the sequence",
                                        key=key + "-context")
            if target_input is None:
                return None
    if target_input == MULTIDOMAIN_TARGET:
        st.caption("These workflows use the supplied arrangement of the target domains. Select the relevant chains in the Target step.")
    binder_format = st.selectbox("Binder format", list(FORMATS), format_func=FORMATS.get, key=key + "-format")
    routes = compatible_routes(target_input, binder_format)
    additional = picker_tools(target_input, binder_format)
    engines = {}
    for route in routes:
        engine_name = route.engine if route.format == binder_format else f"{route.engine} ({FORMATS[route.format]})"
        engines[route.engine] = f"{engine_name} · {ACCESS['pipeline']}"
    for entry in additional:
        engines.setdefault(entry.engine, f"{entry.engine} · {ACCESS[entry.access]}")
    if not engines:
        st.info("No documented binder-design engine for this target input and format.")
        return None
    engine = st.selectbox("Design engine", list(engines), format_func=engines.get,
                          key=f"{key}-{target_input}-{binder_format}-engine")
    variants = [route for route in routes if route.engine == engine]
    if not variants:
        entry = next(entry for entry in additional if entry.engine == engine)
        st.info(entry.note)
        if entry.reference:
            st.markdown(f"[Project reference]({entry.reference})")
        return None
    return render_binder_preset(f"{key}-{target_input}-{binder_format}-{engine}", variants,
                                button_label="Add to canvas" if connected_target else "Create binder pipeline")


def _show_binder_branch(prefix, graph, project_id, submit_api):
    from mn_molecular_design_studio.binder_pipeline import new_binder_pipeline

    open_key = prefix + "-binder-open"
    target = next((node for node in graph["nodes"] if node["id"] == st.session_state.get(open_key)
                   and node["data"]["kind"] == "target"), None)
    if target is None:
        return

    @st.dialog("Design a binder", on_dismiss=lambda: st.session_state.pop(open_key, None))
    def dialog():
        preset = _binder_picker(f"{prefix}-{graph['id']}-{target['id']}-binder", connected_target=target)
        if preset is None:
            return
        try:
            created = new_binder_pipeline(**preset, graph=graph, target_node_id=target["id"])
            revision = _draft_revision(prefix, graph)
            if project_id and revision:
                saved = _save_draft(prefix, project_id, created, submit_api)
                created, revision = saved["graph"], saved["revision"]
        except (ValueError, RuntimeError, OSError, KeyError) as exc:
            st.error(str(exc))
            return
        _activate_graph(prefix, created, revision)
        st.rerun()

    dialog()


def _guided_saved_inputs(key, preset):
    from mn_molecular_design_studio.pipeline_starters import STARTERS, start_pipeline, starter_choices

    view = preset if preset is not None else {"nodes": list(NODE_CATALOG)}
    choices = starter_choices(view)
    if not choices:
        st.info("This tool view has no complete starter. Choose another preset or start with an empty canvas.")
        return
    st.caption("Start with saved data. Studio will connect the steps and add Results for you.")
    route = st.selectbox("What do you have?", list(choices), format_func=lambda k: STARTERS[k].label,
                         index=None, placeholder="Choose your inputs", key=key + "-source")
    if route not in choices:
        return
    methods = choices[route]
    method = st.selectbox("Which tool should process it?", methods, format_func=lambda k: NODE_CATALOG[k]["label"],
                          index=0 if len(methods) == 1 else None, placeholder="Choose a compatible tool",
                          key=key + "-method-" + route)
    if method not in methods:
        return
    try:
        draft = start_pipeline(view, route, method)
    except ValueError as exc:
        st.warning(str(exc))
        return
    with st.container(border=True):
        count = len(STARTERS[route].sources)
        labels = [node["data"]["label"] for node in draft["nodes"]]
        st.text(" → ".join([" + ".join(labels[:count]), *labels[count:]]))
        st.caption("Choose the records in each input step, then review the tool settings. Run opens a review before submission.")
    if st.button("Create connected pipeline", type="primary", key=key + "-start"):
        return draft


def _show_guided_pipeline_setup(prefix, graph, project_id, submit_api, preset=None):
    open_key = prefix + "-guided-open"
    if st.session_state.get(open_key) != graph["id"] or graph["nodes"]:
        return

    from mn_molecular_design_studio.pipeline_graph import MAIN_STARTERS
    from mn_molecular_design_studio.scientific_tasks_ui import render_task_setup

    @st.dialog("Start a pipeline", width="medium", on_dismiss=lambda: st.session_state.pop(open_key, None))
    def dialog():
        if st.session_state.pop(prefix + "-defaults-unavailable", False):
            st.warning("Local calculation defaults could not be read. Using Studio defaults for this draft.")
        if st.button("Start with an empty canvas", key=open_key + "-blank"):
            st.session_state.pop(open_key, None)
            st.rerun()
        categories = {"saved": "Connect saved inputs", **{value: name for name, value in MAIN_STARTERS.items()}}
        categories["targeted_protein_binder"] = "Design a binder"
        categories["advanced"] = "Advanced workflows"
        key = prefix + "-guided-" + graph["id"]
        task = "saved" if preset is not None else st.selectbox(
            "Workflow type", list(categories), format_func=categories.get, index=None, key=key + "-task")
        if task is None:
            return
        if task == "saved":
            created = _guided_saved_inputs(key, preset)
        elif task == "targeted_protein_binder":
            from mn_molecular_design_studio.binder_pipeline import new_binder_pipeline

            binder_preset = _binder_picker(key + "-binder")
            if binder_preset is None:
                return
            try:
                created = new_binder_pipeline(**binder_preset)
            except ValueError as exc:
                st.error(str(exc))
                return
        else:
            created = render_task_setup(key + "-" + task, task=task, compact=True)
        if created is None:
            return
        created["id"] = graph["id"]
        if "candidate_execution" in graph and "candidate_execution" not in created:
            created["candidate_execution"] = copy.deepcopy(graph["candidate_execution"])
        if graph["name"] != "Untitled pipeline":
            created["name"] = graph["name"]
        revision = _draft_revision(prefix, graph)
        if project_id and revision:
            try:
                saved = _save_draft(prefix, project_id, created, submit_api)
                created, revision = saved["graph"], saved["revision"]
            except (ValueError, RuntimeError, OSError, KeyError) as exc:
                st.error(str(exc))
                return
        _activate_graph(prefix, created, revision)
        if task == "saved":
            _open_node_editor(prefix, created["nodes"][0]["id"])
        st.rerun()

    dialog()


def _show_pipeline_save_project(prefix, graph, project_selector, submit_api, read_only_projects):
    open_key = prefix + "-save-project-open"
    if not st.session_state.get(open_key):
        return

    @st.dialog("Save pipeline to a project", on_dismiss=lambda: st.session_state.pop(open_key, None))
    def dialog():
        project_id = project_selector("visual-pipeline-save-destination")
        save, cancel = st.columns(2)
        writable = bool(project_id and project_id not in read_only_projects)
        if save.button("Save pipeline", type="primary", key=open_key + "-confirm", disabled=not writable):
            try:
                saved = submit_api("/api/v1/pipelines/save", {"project_id": project_id, "graph": graph})
                _activate_graph(f"visual-pipeline-{project_id}", saved["graph"], saved["revision"])
                st.session_state.setdefault("project-pending-selection", {})["visual-pipeline-project-id"] = project_id
                st.session_state.pop(prefix + "-graph", None)
                st.session_state.pop(open_key, None)
                st.rerun()
            except (ValueError, OSError, RuntimeError, KeyError, TypeError) as exc:
                st.error(str(exc))
        if cancel.button("Cancel", key=open_key + "-cancel"):
            st.session_state.pop(open_key, None)
            st.rerun()

    dialog()


def _show_pipeline_save_as(prefix, project_id, submit_api):
    """Create a separately named pipeline draft from the current canvas."""
    if not st.session_state.get(prefix + "-save-as-open"):
        return

    @st.dialog("Save pipeline as…", width="small")
    def dialog():
        state_key = prefix + "-graph"
        source = copy.deepcopy(st.session_state[state_key])
        name = st.text_input("Pipeline name", value=f"{source['name']} copy", key=prefix + "-save-as-name-" + source["id"]).strip()
        save_col, cancel_col = st.columns(2)
        save = save_col.button("Save as…", key=prefix + "-save-as-submit", type="primary", width="stretch")
        cancel = cancel_col.button("Cancel", key=prefix + "-save-as-cancel", width="stretch")
        if cancel:
            st.session_state[prefix + "-save-as-open"] = False
            st.rerun()
        if save:
            if not project_id:
                st.error("Choose a project before saving a pipeline.")
                return
            if not name:
                st.error("Enter a pipeline name.")
                return
            duplicate = copy.deepcopy(source)
            duplicate["id"] = uuid.uuid4().hex
            duplicate["name"] = name
            try:
                saved = submit_api("/api/v1/pipelines/save", {"project_id": project_id, "graph": duplicate})
                _activate_graph(prefix, duplicate, (saved or {}).get("revision"))
                st.session_state[prefix + "-save-as-open"] = False
                st.success(f"Saved as {name}.")
                st.rerun()
            except (ValueError, OSError, TypeError, KeyError) as exc:
                st.error(str(exc))

    dialog()


def _edit_pipeline_step_batches(graph, resource_key, source_types, edits_key):
    from mn_molecular_design_studio import candidate_execution
    from mn_molecular_design_studio.pipeline_run_preview import native_batch_fields

    def update_scheduler_size(node_id, widget_key, policy):
        size = st.session_state[widget_key]
        candidate_execution.apply_batch(policy, 'native' if size is None else 'sharded',
                                        policy['batch_size'] if size is None else size)
        st.session_state[edits_key][node_id] = candidate_execution.policy(policy)

    def follow_batch(node_id, widget_key, policy):
        st.session_state.pop(widget_key, None)
        st.session_state[edits_key][node_id] = {**policy, "inherit_batch": True}

    edits = st.session_state.setdefault(edits_key, {})
    for node in graph['nodes']:
        if node['id'] in edits:
            node['data']['execution'] = edits[node['id']]

    st.subheader("Batch size by step")
    editable = False
    for node in graph["nodes"]:
        data = node["data"]
        if not data.get("enabled", True) or data.get("retained_run_dir"):
            continue
        node_id, kind = node["id"], data["kind"]
        unit = candidate_execution.scheduler_batch_unit(kind, source_types[node_id])
        for field, nested in native_batch_fields(kind):
            params = data["params"]["workflow_parameters"] if nested else data["params"]
            name, default = field["name"], field["default"]
            current = params.get(name, default)
            size = st.number_input(f"{data['label']} · {field['label']}", value=current,
                                   min_value=field.get("min", 1), max_value=field.get("max"), step=1,
                                   key=f"{resource_key}-{node_id}-native-{name}", placeholder="Tool default")
            if size != current:
                params[name] = default if size is None else size
            editable = True
        if not unit or unit == "trajectory":
            continue
        editable = True
        policy = candidate_execution.node_policy(graph, data)
        current = policy["batch_size"] if policy["mode"] == "sharded" else None
        items = unit.capitalize() + "s"
        widget_key = f"{resource_key}-{node_id}-scheduler-size"
        if not candidate_execution.batch_override(data) and current is not None:
            widget_key += f"-inherited-{current}"
        st.number_input(f"{data['label']} · {items} per scheduler batch", value=current,
                        min_value=1, max_value=10_000, step=1, placeholder="Tool default", key=widget_key,
                        on_change=update_scheduler_size, args=(node_id, widget_key, policy),
                        help="Enter a size to split this step into scheduler jobs. Clear it to select native batching for this step.")
        if candidate_execution.batch_override(data):
            st.button("Use inherited batching", key=f"{resource_key}-{node_id}-inherit",
                      help=f"Use the parent or pipeline batch size for {data['label']}. Keep the step’s resource settings.",
                      on_click=follow_batch, args=(node_id, widget_key, policy))
        elif parent := candidate_execution.evaluation_batch_source(graph, data):
            st.caption(f"Inherited from {parent['label']}")
        else:
            st.caption("Uses pipeline defaults")
    if not editable:
        st.caption("The connected steps use their tool defaults.")


def _edit_fixed_run_budgets(graph, resource_key, generators, settings):
    from mn_molecular_design_studio.campaign_objectives_ui import render_time_limits
    from mn_molecular_design_studio.pipeline_node_ui import _render_field

    st.subheader("Fixed run budgets")
    campaign = graph.get("shared_campaign") or {}
    campaign_steps = set(campaign.get("generator_nodes", ())) if campaign.get("enabled") else set()
    pending = {node["id"] for node in graph["nodes"]
               if node["data"]["kind"] == "campaign_stop" and node["data"].get("enabled", True)}
    while pending:
        campaign_steps.update(pending)
        pending = {edge["source"] for edge in graph["edges"]
                   if edge["target"] in pending and edge["source"] not in campaign_steps and not edge.get("loop_back")}

    for node in generators:
        data = node["data"]
        params = data["params"]
        if node["id"] in campaign_steps or params.get("distributed_campaign"):
            continue
        field = next((field for field in NODE_CATALOG[data["kind"]]["fields"] if field["name"] == "num_designs"), None)
        if field:
            name = field["name"]
            value = params.get(name, field["default"])
            params[name] = _render_field({**field, "label": f"{data['label']} · {field['label']}"}, params,
                                         f"{resource_key}-{node['id']}-fixed-budget-{value}")

    if settings["mode"] != "sharded":
        st.caption("Turn on scheduler batching in Pipeline defaults to set a dispatch time limit.")
        return True
    st.caption("The duration is measured from the start of each eligible batched step. "
               "The deadline stops new submissions across those steps, and submitted batches can finish.")
    limits, ready = render_time_limits(st, settings, key=resource_key + "-resources-time")
    if ready:
        for name in ("max_runtime_seconds", "deadline_at"):
            settings.pop(name, None)
        settings.update(limits)
    return ready


def _advanced_scheduling(graph, resource_key, source_types, edits_key, settings):
    from mn_molecular_design_studio import candidate_execution
    from mn_molecular_design_studio.cluster.workstation_access import automatic_settings
    automatic_settings(settings)
    budget_editor = st.container()
    batch_editor = st.container()
    scheduler_steps = {}
    generators = []
    has_md_analysis = False
    for node in graph["nodes"]:
        data = node["data"]
        if not data.get("enabled", True) or data.get("retained_run_dir"):
            continue
        kind = data["kind"]
        unit = candidate_execution.scheduler_batch_unit(kind, source_types[node["id"]])
        if unit == "trajectory":
            has_md_analysis = True
        elif unit:
            scheduler_steps[node["id"]] = node
            if unit == "design attempt":
                generators.append(node)
    st.subheader("Pipeline defaults")
    sharded = st.checkbox(
        "Split compatible inputs into scheduler batches",
        value=settings["mode"] == "sharded", key=resource_key + "-resources-sharded",
        help="For MD Analysis, independent trajectories run on the workstation holding their files. Candidate adapters use the same scheduler controls.",
    )
    left, middle, right = st.columns(3)
    settings["gpu_device"] = left.text_input(
        "GPU selector", value=settings.get("gpu_device", "auto"), key=resource_key + "-resources-gpu",
        help="Auto lets the scheduler reserve the number of GPUs each step needs. You can also request all GPUs or specific device indices.",
    ).strip() or "auto"
    settings["cpu_cores"] = int(middle.number_input(
        "CPU cores per job", min_value=1, max_value=256, value=settings["cpu_cores"], key=resource_key + "-resources-cpu",
        help="For CPU-parallel pose assessment, this also sets the maximum number of pose workers inside each batch.",
    ))
    settings["min_vram_gb"] = float(right.number_input(
        "Minimum free VRAM (GiB)", min_value=0., value=float(settings["min_vram_gb"]), key=resource_key + "-resources-vram",
    ))

    if sharded:
        settings["mode"] = "sharded"
        settings["one_batch_per_workstation"] = st.checkbox(
            "Run one batch at a time per workstation", value=settings.get("one_batch_per_workstation", False),
            key=resource_key + "-resources-serial-batches",
            help="For each step, a workstation finishes its current batch before starting the next. Other workstations can run batches in parallel.",
        )
        columns = st.columns(4)
        settings["batch_size"] = int(columns[0].number_input(
            "Inputs per scheduler batch", min_value=1, max_value=10000, value=settings["batch_size"], key=resource_key + "-resources-batch",
        ))
        settings["max_in_flight"] = int(columns[1].number_input(
            "Batches in flight", min_value=1, max_value=32, value=settings["max_in_flight"], key=resource_key + "-resources-concurrency",
            help="The limit includes queued and running batches. Each workstation’s scheduler enforces its own worker and resource limits.",
        ))
        settings["ram_gb"] = float(columns[2].number_input(
            "RAM per job (GiB)", min_value=0., value=float(settings["ram_gb"]), key=resource_key + "-resources-ram",
        ))
        settings["retries"] = int(columns[3].number_input(
            "Retries per failed batch", min_value=0, max_value=5, value=settings["retries"], key=resource_key + "-resources-retries",
        ))
        settings["incremental_cpu"] = st.checkbox(
            "Process completed batches while prediction continues (CPU)", value=settings["incremental_cpu"], key=resource_key + "-resources-incremental",
        )
    else:
        settings["mode"] = "native"
        settings.pop("one_batch_per_workstation", None)
        settings.pop("workstation_pool", None)
        settings.pop("max_runtime_seconds", None)
        settings.pop("deadline_at", None)
    if sharded or has_md_analysis:
        settings["failure_policy"] = "partial" if st.checkbox(
            "Keep partial results and allow missing branches", value=settings["failure_policy"] == "partial",
            key=resource_key + "-resources-partial",
        ) else "all"
    with budget_editor:
        resources_ready = _edit_fixed_run_budgets(graph, resource_key, generators, settings)
    graph["candidate_execution"] = candidate_execution.policy(settings)
    with batch_editor:
        _edit_pipeline_step_batches(graph, resource_key, source_types, edits_key)
    if scheduler_steps:
        from mn_molecular_design_studio.pipeline_node_ui import render_step_scheduling

        selected = st.selectbox("Customize scheduling for a step", list(scheduler_steps), index=None,
            format_func=lambda node_id: scheduler_steps[node_id]["data"]["label"],
            placeholder="Choose a step", key=resource_key + "-scheduled-step")
        if selected and resources_ready:
            step = scheduler_steps[selected]
            updates, resources_ready = render_step_scheduling(step, graph, f"{resource_key}-{selected}",
                                                              batching_controlled=True)
            if updates:
                step["data"].update(updates)
    return resources_ready


def _show_pipeline_resources(prefix, owner_id, project_id, submit_api, *, level=ADVANCED, stage_edits=False):
    """Canvas toolbar dialog for shared scheduler and workstation defaults."""
    edits_key = prefix + "-pending-step-batches"
    if not st.session_state.get(prefix + "-resources-open"):
        st.session_state.pop(edits_key, None)
        return

    def close_settings():
        st.session_state[prefix + "-resources-open"] = False
        st.session_state.pop(edits_key, None)

    @st.dialog("Pipeline settings", width="large", on_dismiss=close_settings)
    def dialog():
        from mn_molecular_design_studio import candidate_execution

        state_key = prefix + "-graph"
        graph = copy.deepcopy(st.session_state[state_key])
        settings = candidate_execution.policy(graph.get("candidate_execution"))
        resource_key = prefix + "-" + graph["id"]
        source_types = candidate_execution.batch_source_types(graph)
        if level == BASIC:
            from mn_molecular_design_studio.pipeline_execution_review import resource_summary
            from mn_molecular_design_studio.pipeline_run_preview import batch_labels, review_pipeline

            st.subheader("How this pipeline will run")
            st.caption("These are requests per job. The scheduler checks availability when work starts.")
            steps = review_pipeline(graph).steps
            displayed = False
            for node in graph["nodes"]:
                data = node["data"]
                step = steps.get(node["id"])
                if not step:
                    continue
                labels = batch_labels(step)
                source = {"kind": data["kind"]} if step["editor"] == "pipeline" else data
                resources = resource_summary(data, step, candidate_execution.node_policy(graph, source))
                if not labels and not resources:
                    continue
                displayed = True
                st.text(data["label"])
                if resources:
                    st.caption(resources)
                if labels:
                    st.caption(" · ".join(labels))
                elif step["scheduler"] and resources != "No new job":
                    st.caption(step["scheduler"])
            if not displayed:
                st.caption("Add a tool to see its resource requests.")
            st.caption("Switch to Full to edit batches and resources.")
            if st.button("Done", key=resource_key + "-resources-close"):
                close_settings()
                st.rerun()
            return
        resources_ready = _advanced_scheduling(graph, resource_key, source_types, edits_key, settings)

        apply_col, cancel_col = st.columns(2)
        if cancel_col.button("Cancel", key=resource_key + "-resources-cancel", width="stretch"):
            close_settings()
            st.rerun()
        if apply_col.button("Apply pipeline settings", key=resource_key + "-resources-apply", type="primary", disabled=not resources_ready, width="stretch"):
            try:
                normalized = clean_graph(graph)
                if project_id and not stage_edits:
                    _save_draft(prefix, project_id, normalized, submit_api)
                previous = st.session_state[state_key]
                before = {node["id"]: node["data"] for node in previous["nodes"]}
                changed = {node["id"]: node["data"] for node in normalized["nodes"] if before[node["id"]] != node["data"]}
                if changed or previous.get("candidate_execution") != normalized["candidate_execution"]:
                    _remember_bulk_edit(prefix, previous, normalized)
                    st.session_state[prefix + "-settings-update"] = {
                        "id": uuid.uuid4().hex, "nodes": changed, "candidate_execution": normalized["candidate_execution"],
                    }
                st.session_state[state_key] = normalized
                close_settings()
                if not project_id and not stage_edits:
                    st.info("Select a project to save these pipeline settings.")
                st.rerun()
            except (ValueError, OSError, TypeError, KeyError) as exc:
                st.error(str(exc))

    dialog()


def _render_shared_campaign_editor(prefix, graph):
    """Render the optional shared objective editor inside the canvas Campaign dialog."""
    ready = True
    stage_error = None
    time_ready = True
    from mn_molecular_design_studio.workflow_modes import capability as design_capability
    from mn_molecular_design_studio.engine.workflow_engine.workflows.generator_capabilities import generator_capabilities
    eligible_campaign_nodes = []
    passing_campaign_nodes = []
    for candidate_node in graph['nodes']:
        route = design_capability(candidate_node['data']['kind'])
        if not route.get('modular_source') or not route.get('route_registered') or not route.get('design_count_field'):
            continue
        eligible_campaign_nodes.append(candidate_node)
        try:
            campaign = generator_capabilities(route.get('tool'))
        except ValueError:
            campaign = None
        if campaign and campaign.campaign_adapter:
            passing_campaign_nodes.append(candidate_node)
    shared_existing = graph.get('shared_campaign') if isinstance(graph.get('shared_campaign'), dict) else None
    shared_enabled = st.checkbox(
        'Use a shared campaign objective across design branches',
        value=bool(shared_existing), key=prefix + '-shared-campaign-enabled-' + graph['id'],
        help='Count outputs or validated passing designs across compatible native branches. Generation remains in each native workflow; the existing controller, scheduler and ledger coordinate campaign-enabled routes.',
    )
    if shared_enabled:
        from mn_molecular_design_studio.distributed_campaign_config_ui import _default_validation_stages
        existing_shared = shared_existing or {}
        from mn_molecular_design_studio.campaign_objectives import OBJECTIVE_LABELS
        available_objectives = ['generated'] + (['accepted', 'time'] if passing_campaign_nodes else [])
        old_objective = existing_shared.get('objective_type', 'generated')
        default_objective = old_objective if old_objective in available_objectives else 'generated'
        objective_type = st.selectbox(
            'Campaign objective', available_objectives,
            index=available_objectives.index(default_objective),
            format_func=OBJECTIVE_LABELS.get,
            key=prefix + '-shared-objective-type-' + graph['id'],
            help='Generated counts every native output, including rejected outputs. Passing counts only supported campaign adapters that complete the configured validation stages.',
        )
        objective_nodes = passing_campaign_nodes if objective_type in {'accepted', 'time'} else eligible_campaign_nodes
        branch_ids = [n['id'] for n in objective_nodes]
        selected_branches = st.multiselect(
            'Design branches in the shared objective', branch_ids,
            default=[node for node in existing_shared.get('generator_nodes', []) if node in branch_ids],
            format_func=lambda value: next(n['data']['label'] + ' · ' + value for n in objective_nodes if n['id'] == value),
            key=prefix + '-shared-campaign-generators-' + graph['id'],
        )
        planned_by_node = {}
        for branch_id in selected_branches:
            branch = next(n for n in objective_nodes if n['id'] == branch_id)
            count_field = design_capability(branch['data']['kind']).get('design_count_field')
            planned_by_node[branch_id] = max(1, int(branch['data']['params'].get(count_field, 1)))
        default_generated_target = sum(
            int((existing_shared.get('generator_limits') or {}).get(branch, {}).get('target_count') or planned_by_node[branch])
            for branch in selected_branches
        )
        default_target = int(existing_shared.get('accepted_target') or 1) if objective_type == 'accepted' else int(existing_shared.get('generated_target') or default_generated_target or 1)
        controls = st.columns(4)
        objective_target = None if objective_type == 'time' else int(controls[0].number_input(
            'Unique passing designs' if objective_type == 'accepted' else 'Generated-design target', min_value=1, value=default_target,
            step=1, key=prefix + '-shared-target-' + graph['id'],
        ))
        planned_total = sum(planned_by_node.values())
        max_attempts = int(controls[1].number_input(
            'Maximum generation attempts', min_value=1, value=int(existing_shared.get('max_attempts') or max(objective_target or 1000, planned_total, 1)),
            step=1, key=prefix + '-shared-attempts-' + graph['id'],
            help='Upper bound on generation tries across the selected branches. A try may yield no output or a candidate that fails acceptance. Separate from each engine’s GPU inference batch size.',
        ))
        max_jobs = int(controls[2].number_input(
            'Overall concurrent jobs', min_value=1, value=int(existing_shared.get('max_concurrent_jobs') or 2),
            step=1, key=prefix + '-shared-jobs-' + graph['id'],
        ))
        max_generation_jobs = int(controls[3].number_input(
            'Concurrent generation jobs', min_value=1,
            value=int(existing_shared.get('max_concurrent_generation_jobs') or min(max_jobs, 2)),
            step=1, key=prefix + '-shared-generation-jobs-' + graph['id'],
        ))
        from mn_molecular_design_studio.campaign_objectives_ui import render_time_limits
        time_limits, time_ready = render_time_limits(
            st, existing_shared, key=prefix + '-shared-time-' + graph['id'], required=objective_type == 'time',
        )
        max_compute = 0.0
        if objective_type == 'accepted':
            validation_left, validation_right = st.columns(2)
            max_validations = int(validation_left.number_input(
                'Concurrent downstream validations', min_value=1,
                value=int(existing_shared.get('max_concurrent_validations') or min(max_jobs, 2)),
                step=1, key=prefix + '-shared-validation-jobs-' + graph['id'],
            ))
            max_compute = float(validation_right.number_input(
                'Maximum shared GPU seconds (0 = no limit)', min_value=0.0,
                value=float(existing_shared.get('max_compute_seconds') or 0),
                key=prefix + '-shared-compute-' + graph['id'],
            ))
        else:
            max_validations = min(max_jobs, int(existing_shared.get('max_concurrent_validations') or max_jobs))
        workstation_selection = "auto"
        limits = {key: copy.deepcopy(value) for key, value in (existing_shared.get('generator_limits') or {}).items() if key in selected_branches}
        with st.expander('Optional per-generator limits', expanded=False):
            for branch_id in selected_branches:
                old_limit = limits.get(branch_id, {})
                branch_columns = st.columns(3 if objective_type == 'generated' else 2)
                branch_target = 0
                if objective_type == 'generated':
                    branch_target = int(branch_columns[0].number_input(
                        f'{branch_id} generated-design target', min_value=0,
                        value=int(old_limit.get('target_count') or planned_by_node[branch_id]), step=1,
                        key=prefix + '-shared-limit-target-' + graph['id'] + '-' + branch_id,
                    ))
                left, right = branch_columns[-2:]
                attempt_limit = int(left.number_input(
                    f'{branch_id} maximum attempts (0 = shared budget)', min_value=0,
                    value=int(old_limit.get('max_attempts') or 0), step=1,
                    key=prefix + '-shared-limit-attempts-' + graph['id'] + '-' + branch_id,
                ))
                concurrency_limit = int(right.number_input(
                    f'{branch_id} concurrent generation jobs (0 = shared cap)', min_value=0,
                    value=int(old_limit.get('max_concurrent_generation_jobs') or 0), step=1,
                    key=prefix + '-shared-limit-jobs-' + graph['id'] + '-' + branch_id,
                ))
                if attempt_limit or concurrency_limit:
                    limits[branch_id] = {
                        **({'target_count': branch_target} if objective_type == 'generated' and branch_target else {}),
                        **({'max_attempts': attempt_limit} if attempt_limit else {}),
                        **({'max_concurrent_generation_jobs': concurrency_limit} if concurrency_limit else {}),
                    }
                else:
                    if objective_type == 'generated' and branch_target:
                        limits[branch_id] = {'target_count': branch_target}
                    else:
                        limits.pop(branch_id, None)
        stages = existing_shared.get('validation_stages') or _default_validation_stages()
        stage_error = None
        acceptance_node = None
        if objective_type == 'accepted':
            filter_nodes = [node for node in graph['nodes'] if node['data']['kind'] == 'shared_filter']
            choices = [''] + [node['id'] for node in filter_nodes]
            existing_node = existing_shared.get('acceptance_node') or ''
            acceptance_node = st.selectbox(
                'Optional filter node whose passing decisions define the goal', choices,
                index=choices.index(existing_node) if existing_node in choices else 0,
                format_func=lambda value: 'Existing campaign-stage criteria (legacy)' if not value else next(
                    node['data']['label'] + ' · ' + value for node in filter_nodes if node['id'] == value),
                key=prefix + '-acceptance-node-' + graph['id'],
                help='Select the existing format-aware Validation & Acceptance filter. Count/timed campaigns can omit it and apply filtering later.',
            )
            if acceptance_node:
                st.caption('Mandatory filters, binder format, target type, informational scores and ranking come from the selected node. Edit that node to change them.')

            stages_text = st.text_area(
                'Independent prediction settings (JSON)' if acceptance_node else 'Common downstream prediction and acceptance criteria (JSON)',
                value=json.dumps(stages, indent=2), height=240,
                key=prefix + '-shared-validation-stages-' + graph['id'],
            )
            try:
                stages = json.loads(stages_text)
            except json.JSONDecodeError as exc:
                stages = None
                stage_error = f'Common validation stages must be valid JSON (line {exc.lineno}, column {exc.colno}).'
        graph['shared_campaign'] = {
            'enabled': True, 'objective_type': objective_type, 'generator_nodes': selected_branches,
            **({'accepted_target': objective_target} if objective_type == 'accepted' else
               {'generated_target': objective_target} if objective_type == 'generated' else {}),
            'max_attempts': max_attempts,
            'max_concurrent_jobs': max_jobs,
            'max_concurrent_generation_jobs': max_generation_jobs,
            'max_concurrent_validations': max_validations,
            'workstation_selection': workstation_selection,
            'generator_limits': limits, 'validation_stages': stages if objective_type == 'accepted' else [],
            **({'acceptance_node': acceptance_node} if acceptance_node else {}),
            **time_limits,
            **({'max_compute_seconds': max_compute} if objective_type == 'accepted' and max_compute else {}),
        }
        if stage_error:
            st.error(stage_error)
        if objective_type == 'accepted':
            st.caption('Only registered native campaign adapters are eligible. The shared target counts unique sequences that pass the configured predictor and downstream metrics; native rejection, downstream rejection, duplicate and unresolved outcomes remain visible.')
        elif objective_type == 'time':
            st.caption('The shared timer keeps supported branches producing until the duration, deadline, or attempt budget is reached. Acceptance filtering is optional and can run later.')
        else:
            st.caption(f'Planned native design count: {planned_total}. Every emitted candidate is recorded, including native-filter rejections and rows without an available native filter. Shared generated target: {objective_target}.')
        if not selected_branches:
            st.info('Choose at least one compatible design branch to enable the shared campaign objective.')
    else:
        graph.pop('shared_campaign', None)
    return (not shared_enabled) or (bool(selected_branches) and time_ready and stage_error is None)


def _show_pipeline_campaign(prefix, project_id, submit_api):
    if not st.session_state.get(prefix + "-campaign-open"):
        return

    @st.dialog("Campaign objective", width="large")
    def dialog():
        state_key = prefix + "-graph"
        graph = copy.deepcopy(st.session_state[state_key])
        ready = _render_shared_campaign_editor(prefix, graph)
        apply_col, cancel_col = st.columns(2)
        if cancel_col.button("Cancel", key=prefix + "-campaign-cancel", width="stretch"):
            st.session_state[prefix + "-campaign-open"] = False
            st.rerun()
        if apply_col.button("Apply campaign objective", key=prefix + "-campaign-apply", type="primary", disabled=not ready, width="stretch"):
            try:
                normalized = clean_graph(graph)
                if project_id:
                    _save_draft(prefix, project_id, normalized, submit_api)
                st.session_state[state_key] = normalized
                st.session_state[prefix + "-campaign-open"] = False
                st.rerun()
            except (ValueError, OSError, TypeError, KeyError) as exc:
                st.error(str(exc))

    dialog()


def _change_archive_status(draft, project_id, submit_api, *, archived):
    try:
        submit_api(f"/api/v1/pipelines/{draft['graph']['id']}/archive", {
            "project_id": project_id, "archived": archived, "expected_revision": draft["revision"]})
        return True
    except (ValueError, RuntimeError) as exc:
        st.error(str(exc))
        return False


def _open_saved_pipeline(prefix, draft):
    _activate_graph(prefix, draft["graph"], draft["revision"])


_TEMPLATE_VIEW_PREFIX = "visual-pipeline-shared-template"


def _open_template_view(template_id, return_prefix, project_id, *, working_routes=None, preset=None):
    working_routes = {} if working_routes is None else working_routes
    template = working_routes.get(template_id) or get_shared_pipeline_template(template_id)
    _activate_graph(_TEMPLATE_VIEW_PREFIX, template["graph"])
    st.session_state[_TEMPLATE_VIEW_PREFIX + "-restore-viewport"] = bool(
        template.get("restore_viewport", template.get("saved_at"))
    )
    st.session_state[_TEMPLATE_VIEW_PREFIX + "-open"] = {
        "id": template_id, "revision": template["revision"], "return_prefix": return_prefix,
        "return_project": project_id, "working_routes": working_routes,
        "preset": preset,
    }


def _show_save_pipeline_template(prefix, submit_api, project_id, can_edit_templates):
    from .pipeline_template_library import preview
    from . import pipeline_template_sync
    from .pipeline_templates_ui import show_diagram

    key = prefix + "-template-source"
    source = st.session_state.get(key)
    if not source:
        return

    @st.dialog("Save as template", on_dismiss=lambda: st.session_state.pop(key, None))
    def dialog():
        try:
            recipe = preview(source)
        except (ValueError, KeyError, TypeError) as exc:
            st.error(f"Check the steps and connections before saving a template. {exc}")
            return
        audiences = ["Personal"]
        if project_id:
            audiences.append("Project")
        if can_edit_templates:
            audiences.append("Lab")
        audience = st.segmented_control("Who can use this template?", audiences, default="Personal",
                                        required=True, key=key + "-scope")
        if audience == "Project":
            from .workspace import load_organization
            project = next((p["name"] for p in load_organization()["projects"] if p["id"] == project_id), "this project")
            st.caption("Everyone with access to " + project + " can use a copy.")
        elif audience == "Lab":
            st.caption("Everyone signed in to Studio can use a copy.")
        else:
            st.caption("Only you can use it, across your projects." +
                       ("" if project_id else " Choose a project first to share with its members."))
        show_diagram(recipe)
        st.write("Keeps steps, connections, method settings and batch sizes.")
        st.caption("Each person chooses their own inputs. Saved selections, results, custom labels and notes are excluded.")
        if pipeline_template_sync.enabled():
            st.caption("Templates sync across lab workstations. Offline workstations catch up when they reconnect.")
        with st.form(key + "-save", border=False):
            name = st.text_input("Template name", max_chars=160, placeholder="Give this workflow a reusable name",
                                 key=key + "-name-" + source["id"]).strip()
            save, cancel = st.columns(2)
            publish = save.form_submit_button("Save template", type="primary", width="stretch",
                                              key=prefix + "-publish-template")
            dismissed = cancel.form_submit_button("Cancel", width="stretch", key=key + "-cancel")
        if dismissed:
            st.session_state.pop(key, None)
            st.rerun()
        if publish:
            if not name:
                st.error("Enter a template name.")
                return
            try:
                saved = submit_api("/api/v1/pipelines/template-library/save", {
                    "graph": recipe, "name": name, "scope": audience.lower(),
                    **({"project_id": project_id} if audience == "Project" else {}),
                })
            except (ValueError, RuntimeError, OSError, LookupError) as exc:
                st.error(str(exc))
                return
            st.session_state.pop(key, None)
            st.session_state[prefix + "-view"] = "library"
            st.session_state[prefix + "-library-next-section"] = "Templates"
            st.session_state[prefix + "-show-template"] = {"id": saved["id"], "origin": audience}
            st.session_state[prefix + "-library-notice"] = f"Saved {name} to {audience} templates."
            st.rerun()

    dialog()


def _change_pipeline_trash(prefix, pipeline, project_id, submit_api, *, trashed):
    graph = pipeline["graph"]
    try:
        submit_api(f"/api/v1/pipelines/{graph['id']}/trash", {
            "project_id": project_id, "trashed": trashed, "expected_revision": pipeline["revision"],
        })
    except (ValueError, RuntimeError, OSError, LookupError) as exc:
        st.error(str(exc))
        return
    if trashed and (st.session_state.get(prefix + "-graph") or {}).get("id") == graph["id"]:
        for suffix in ("-graph", "-draft-base", "-draft-conflict"):
            st.session_state.pop(prefix + suffix, None)
    message = f"Moved {graph['name']} to Trash." if trashed else f"Restored {graph['name']}."
    st.session_state[prefix + "-library-notice"] = message
    st.session_state[prefix + "-library-next-section"] = "Saved pipelines"
    st.rerun()


def _edit_copy(prefix, graph):
    duplicate = dict(graph, id=uuid.uuid4().hex, name=graph["name"][:155] + " copy")
    _activate_graph(prefix, duplicate)
    st.session_state[prefix + "-restore-viewport"] = True
    st.rerun()


def _compatible_drafts(drafts, prefix):
    """Filter the student library by current graph rules. Never delete or rewrite old drafts."""
    # The storage layer has already verified the content hash. Cache only the
    # verdict, not potentially large graphs or settings belonging to students.
    key = prefix + "-compatibility"
    previous = st.session_state.get(key, {})
    valid = {}
    for draft in drafts:
        revision = draft["revision"]
        if revision in previous:
            valid[revision] = previous[revision]
            continue
        try:
            graph = draft["graph"]
            if any(not isinstance(edge, dict) for edge in graph["edges"]):
                raise ValueError("Invalid connection.")
            validate_graph(graph, allow_incomplete=True, require_files=False)
        except (ValueError, KeyError, TypeError, AttributeError, IndexError, OverflowError, RecursionError):
            valid[revision] = False
        else:
            valid[revision] = True
    st.session_state[key] = valid
    return [draft for draft in drafts if valid[draft["revision"]]]


def _matches_draft(graph, query):
    labels = [graph.get("name", ""), graph.get("id", "")]
    for node in graph.get("nodes", []):
        data = node.get("data") or {}
        kind = data.get("kind") or ""
        labels.extend((data.get("label") or "", kind, NODE_CATALOG.get(kind, {}).get("label", "")))
    haystack = " ".join(labels).casefold().replace("_", " ")
    return all(word in haystack for word in query.casefold().replace("_", " ").split())


def start_new_pipeline(prefix):
    from mn_molecular_design_studio.calculation_defaults import new_pipeline_settings
    from mn_molecular_design_studio.pipeline_blocks import blank_program

    graph = blank_program()
    try:
        if settings := new_pipeline_settings():
            graph["candidate_execution"] = settings
    except (OSError, ValueError, OverflowError):
        st.session_state[prefix + "-defaults-unavailable"] = True
    _activate_graph(prefix, graph)
    st.session_state[prefix + "-guided-open"] = graph["id"]


def _start_template_setup(project_id, graph, *, key=None, restore=False, direct=False):
    # Use the same handoff as Datasets and My Results. A draft with unsaved
    # edits must be dealt with before replacing its canvas.
    st.session_state["pipeline-pending-draft"] = {
        "project_id": project_id, "graph": template_draft(graph), "template_setup": not direct,
        "template_key": key, "restore": restore,
    }


def _render_template_setup(prefix, project_id, graph, owner_id, level):
    from .pipeline_run_preview import review_pipeline
    from .pipeline_run_review_ui import show_review
    from .pipeline_templates_ui import show_diagram

    with controls_ui.header("template-setup-heading"):
        st.subheader("Set up your pipeline", anchor=False, width="content")
        if st.button("Back to templates", icon=":material/arrow_back:", key=prefix + "-setup-cancel",
                     help="Discard this setup and return to the gallery."):
            _close_node_editor(prefix)
            for suffix in ("-graph", "-draft-base", "-resources-open", "-settings-update", "-form-history"):
                st.session_state.pop(prefix + suffix, None)
            st.session_state[prefix + "-view"] = "library"
            st.session_state[prefix + "-library-next-section"] = "Templates"
            st.rerun()
    if not project_id:
        st.session_state["pipeline-setup-awaiting-project"] = graph["id"]
        st.info("Choose a project above to see its datasets and results. You can also explore the canvas without a project.")
    name_col, preview = st.columns(2, vertical_alignment="center")
    name = name_col.text_input("Pipeline name", graph["name"], key=prefix + "-setup-name-" + graph["id"],
                               max_chars=160).strip()
    if name:
        graph["name"] = name
    with preview:
        show_diagram(graph)
    review = review_pipeline(graph)
    show_review(prefix, project_id, graph, review, _open_node_editor, reuse=False, owner_id=owner_id,
                search_jobs=None, basic=level == BASIC, setup=True)
    with st.container(horizontal=True, vertical_alignment="center"):
        if controls_ui.primary("Open canvas", prefix + "-setup-open", "account_tree", disabled=not name):
            restore = st.session_state.get(prefix + "-restore-viewport", False)
            if key := st.session_state.pop(prefix + "-setup-template", None):
                st.session_state[prefix + "-last-template"] = key
            _activate_graph(prefix, graph)
            st.session_state[prefix + "-restore-viewport"] = restore
            st.rerun()
        if level != BASIC:
            st.button("Batch sizes and resources", icon=":material/tune:", key=prefix + "-setup-resources",
                      on_click=st.session_state.update, args=({prefix + "-resources-open": True},))
        st.caption("You can finish on the canvas. Only Run submits jobs.")


def _render_pipeline_library(prefix, owner_id, project_id, definitions, archived, trashed,
                             submit_api, search_jobs, search_cluster_runs, *, can_edit_templates=False, database_user=None, preset=None):
    with st.container(key="pipeline-library"):
        section_key = prefix + "-library-section"
        if next_section := st.session_state.pop(prefix + "-library-next-section", None):
            st.session_state[section_key] = next_section
        has_work = bool(definitions or archived or st.session_state.get(prefix + "-graph"))
        st.session_state.setdefault(section_key, "Saved pipelines" if has_work else "Templates")
        with controls_ui.header("pipelines-header"):
            controls_ui.title(st, "Pipelines")
            if controls_ui.primary("New pipeline", prefix + "-new", "add"):
                start_new_pipeline(prefix)
                st.rerun()
        sections = ["Saved pipelines", "Templates"] if has_work else ["Templates", "Saved pipelines"]
        sections.append("Runs")
        if pipeline_level(preset) != BASIC:
            sections.append("Row cleanup")
            if not preset:
                sections.append("Capabilities")
        sections.append("Trash")
        if st.session_state[section_key] not in sections:
            st.session_state[section_key] = "Saved pipelines"
        section = st.segmented_control(
            "Pipeline library view", sections, required=True, wrap=True,
            selection_mode="single", label_visibility="collapsed", key=section_key,
        ) or "Saved pipelines"
        if notice := st.session_state.pop(prefix + "-library-notice", None):
            st.success(notice)
        if section == "Row cleanup":
            from mn_molecular_design_studio.review_rules_ui import review_draft

            if updated := review_draft(owner_id, prefix + "-review", definitions):
                _edit_copy(prefix, updated)
            return
        if section == "Capabilities":
            from mn_molecular_design_studio.design_capabilities_ui import render_capabilities

            render_capabilities(prefix + "-design-capabilities",
                                lambda graph: open_capability_graph(graph, prefix),
                                database_user=database_user, project_id=project_id, drafts=definitions)
            return
        if section == "Runs":
            _render_pipeline_runs(prefix, project_id, search_jobs, search_cluster_runs, user_id=owner_id,
                                  submit_api=submit_api)
            return
        if section == "Trash":
            st.subheader("Trashed pipelines")
            if not trashed:
                st.caption("Trash is empty." if project_id else "Choose a project to open its Trash.")
            for item in trashed:
                graph = item["graph"]
                desc, restore = st.columns([3, 1], vertical_alignment="center")
                desc.write(graph["name"])
                desc.caption(f"Moved to Trash {item['trashed_at'][:10]} · {graph['id'][:8]}")
                if restore.button("Restore pipeline", key=prefix + "-restore-trash-" + graph["id"]):
                    _change_pipeline_trash(prefix, item, project_id, submit_api, trashed=False)
            return
        if section == "Templates":
            from .pipeline_templates_ui import gallery

            if not project_id:
                st.info("Choose a project above to see saved work, or preview a template first.")
            with controls_ui.header("pipeline-template-heading"):
                st.subheader("What would you like to do?", anchor=False, width="content")
                if st.button("Start from inputs", icon=":material/database:", key=prefix + "-from-inputs"):
                    st.session_state[prefix + "-choose-inputs"] = not st.session_state.get(prefix + "-choose-inputs")
            if st.session_state.get(prefix + "-choose-inputs"):
                with st.container(border=True):
                    draft = _guided_saved_inputs(prefix + "-library-inputs", preset)
                    if draft:
                        _start_template_setup(project_id, draft)
                        st.session_state.pop(prefix + "-choose-inputs", None)
                        st.rerun()
            choice = gallery(prefix, owner_id, project_id, preset, user=database_user,
                             can_edit_templates=can_edit_templates)
            if choice:
                action, item = choice
                if action == "copy":
                    st.session_state[prefix + "-template-source"] = item.graph
                elif action == "remove":
                    st.session_state[prefix + "-template-removal"] = item
                else:
                    try:
                        if action == "preview":
                            _open_template_view(item.key, prefix, project_id, preset=preset)
                        else:
                            _start_template_setup(project_id, item.graph, key=item.key, direct=action == "canvas")
                        st.rerun()
                    except (ValueError, RuntimeError, OSError, LookupError) as exc:
                        st.error(str(exc))
            if removal := st.session_state.get(prefix + "-template-removal"):
                from .pipeline_templates_ui import confirm_removal
                confirm_removal(prefix, removal, project_id, submit_api)
            else:
                _show_save_pipeline_template(prefix, submit_api, project_id, can_edit_templates)
            return
        if not project_id:
            st.info("Choose a project to access saved pipelines and run history.")
        elif not definitions:
            st.info("No saved pipelines in this project. Start a new canvas or choose a template.")
        current = st.session_state.get(prefix + "-graph")
        if current and not any(item["graph"]["id"] == current["id"] for item in (*definitions, *archived, *trashed)):
            if st.button(f"Continue editing {current['name']}", key=prefix + "-resume"):
                st.session_state[prefix + "-view"] = "editor"
                st.session_state[prefix + "-restore-viewport"] = True
                st.rerun()
        if definitions:
            names = Counter(row["graph"]["name"].casefold() for row in definitions)
            query = controls_ui.search("Search saved pipelines", "Pipeline name, ID, tool or step name",
                                       prefix + "-library-search").casefold()
            visible = [row for row in definitions if not query or _matches_draft(row["graph"], query)]
            if not visible:
                st.caption("No pipelines match this search.")
            cards = st.columns(3)
            for index, draft in enumerate(visible):
                graph = draft["graph"]
                steps = len(graph["nodes"])
                versions = draft["versions"]
                with cards[index % len(cards)], st.container(border=True):
                    if st.button(graph["name"], key=prefix + "-open-" + graph["id"], width="stretch"):
                        _open_saved_pipeline(prefix, draft)
                        st.rerun()
                    details, actions = st.columns([2, 1], vertical_alignment="center")
                    details.caption(f"{steps} {'step' if steps == 1 else 'steps'} · {versions} saved {'version' if versions == 1 else 'versions'}")
                    updated = draft["saved_at"][:19].replace("T", " ")
                    identifier = f" · {graph['id'][:8]}" if names[graph["name"].casefold()] > 1 else ""
                    details.caption(f"Updated {updated} UTC{identifier}")
                    with actions.popover("Actions", width="stretch"):
                        if st.button("Edit a copy", key=prefix + "-fork-" + graph["id"]):
                            _edit_copy(prefix, graph)
                        if st.button("Save as template…", key=prefix + "-save-template-" + graph["id"]):
                            st.session_state[prefix + "-template-source"] = graph
                        if st.button("Move to Trash", key=prefix + "-trash-" + graph["id"]):
                            _change_pipeline_trash(prefix, draft, project_id, submit_api, trashed=True)

        if archived:
            with st.expander("Archived pipelines"):
                selected = st.selectbox("Archived pipeline", archived, format_func=lambda row: row["graph"]["name"],
                                        key=prefix + "-archived-pipeline")
                if st.button("Restore pipeline", key=prefix + "-unarchive"):
                    if _change_archive_status(selected, project_id, submit_api, archived=False):
                        _activate_graph(prefix, selected["graph"], selected["revision"])
                        st.rerun()
        _show_save_pipeline_template(prefix, submit_api, project_id, can_edit_templates)


def _show_pipeline_versions(prefix, owner_id, project_id, graph, draft, submit_api):
    open_key = prefix + "-versions-open"
    if not st.session_state.get(open_key):
        return

    @st.dialog("Pipeline versions", width="medium", on_dismiss=lambda: st.session_state.pop(open_key, None))
    def dialog():
        st.write(graph["name"])
        if not project_id:
            st.info("Choose a project before saving a version.")
            return
        if st.button("Save a version", type="primary", key=prefix + "-version-save"):
            try:
                _save_draft(prefix, project_id, graph, submit_api, version=True)
            except StudioAPIConflictError:
                st.session_state.pop(open_key, None)
                st.rerun()
            except (ValueError, OSError, RuntimeError) as exc:
                st.error(str(exc))
            else:
                st.success("Version saved.")
        versions = _compatible_drafts(list_versions(owner_id, project_id, graph["id"]), prefix + "-versions")
        if versions:
            version = st.selectbox("Saved version", versions, key=prefix + "-version-" + graph["id"],
                format_func=lambda row: f"{row['saved_at'][:19].replace('T', ' ')} UTC · {row['revision'][:10]}")
            if st.button("Restore to editor", key=prefix + "-restore"):
                try:
                    _save_draft(prefix, project_id, version["graph"], submit_api)
                except StudioAPIConflictError:
                    st.session_state.pop(open_key, None)
                    st.rerun()
                except (ValueError, OSError, RuntimeError) as exc:
                    st.error(str(exc))
                else:
                    _activate_graph(prefix, version["graph"], _draft_revision(prefix, graph))
                    st.session_state.pop(open_key, None)
                    st.rerun()
        else:
            st.caption("No saved versions yet.")
        if draft and st.button("Archive pipeline", key=prefix + "-archive"):
            current = dict(draft, revision=_draft_revision(prefix, graph) or draft["revision"])
            if _change_archive_status(current, project_id, submit_api, archived=True):
                for suffix in ("-graph", "-draft-base", "-draft-conflict", "-versions-open"):
                    st.session_state.pop(prefix + suffix, None)
                st.session_state[prefix + "-view"] = "library"
                st.rerun()

    dialog()


def _render_pipeline_run_setup(prefix, project_id, graph, submit_api, execution_available, owner_id=None,
                               search_jobs=None, *, level=ADVANCED):
    from mn_molecular_design_studio.cluster.ui import _job_details_reference
    from mn_molecular_design_studio.calculation_ui import placement_summary
    from mn_molecular_design_studio.cluster.workstation_access import automatic_graph
    from mn_molecular_design_studio.grouped_dataset_inputs import FIELD as GROUPED_INPUTS
    from mn_molecular_design_studio.pipeline_graph import SCREENING_STAGES
    from mn_molecular_design_studio.pipeline_run_preview import review_pipeline
    from mn_molecular_design_studio.tool_submission_ui import validation_message, _open_results
    from mn_molecular_design_studio.pipeline_run_review_ui import (
        show_problems, show_readiness, show_review, show_workstations,
    )

    graph = automatic_graph(graph)
    view_key = prefix + "-view"

    with st.container(horizontal=True, vertical_alignment="center"):
        st.button("Back to canvas", icon=":material/arrow_back:", key=prefix + "-run-back",
                  on_click=st.session_state.update, args=({view_key: "editor"},))
        st.subheader("Run setup", anchor=False, width="content")
        st.text(graph["name"])
    if not project_id:
        st.session_state["pipeline-setup-awaiting-project"] = graph["id"]
        st.info("Choose a project above to continue with this draft. Selecting a project won’t start any jobs.")
    if not execution_available:
        st.info("Job submission is unavailable in this development preview.")
    save_error = st.session_state.get(prefix + "-save-error")
    if save_error and save_error[0] == graph["id"]:
        st.warning(f"Could not save this draft. Run setup shows your current edits. {save_error[1]}")
    grouped = next((node["data"]["params"][GROUPED_INPUTS] for node in graph["nodes"]
                    if node["data"]["params"].get(GROUPED_INPUTS)), None)
    if grouped:
        groups = grouped["groups"]
        st.caption(f"{len(groups):,} target groups · {sum(len(group['design_ids']) for group in groups):,} selected designs · one pipeline run")
    screen = is_screening_graph(graph) and all(node["data"]["kind"] in SCREENING_STAGES for node in graph["nodes"])
    saved_docking_input = any(node["data"]["kind"] == "docked_pose_source"
                                 and node["data"].get("enabled", True) for node in graph["nodes"])

    review = review_pipeline(graph)
    reuse_key = prefix + "-run-reuse-" + graph["id"]
    reuse = not screen and st.session_state.get(reuse_key, st.session_state.get(prefix + "-reuse", True))
    conflict = st.session_state.get(prefix + "-draft-conflict") == graph["id"]
    if conflict:
        st.warning("This pipeline changed in another tab. Return to the canvas to open the latest version "
                   "or save your edits as a copy before running.")
    show_problems(prefix, review, graph, _open_node_editor, _locate_connections)
    reuse_summary = show_review(prefix, project_id, graph, review, _open_node_editor, reuse=reuse,
                                owner_id=owner_id, search_jobs=search_jobs, basic=level == BASIC)
    with st.container(border=True, gap="small"):
        st.caption("Placement · " + placement_summary(local=saved_docking_input))
        if execution_available and owner_id:
            show_workstations(prefix, owner_id)
        if screen:
            reuse = False
            st.write("Start a new screening campaign")
        else:
            with st.container(horizontal=True, vertical_alignment="center"):
                reuse = st.checkbox("Reuse unchanged completed steps", value=st.session_state.get(prefix + "-reuse", True),
                                    key=reuse_key, help="Estimates use the 20 most recent local pipeline runs in this project. "
                                    "The assigned workstation verifies files and software before reuse. "
                                    "Clearing this still keeps explicitly selected saved results.")
                if reuse_summary:
                    st.caption(reuse_summary)
            st.session_state[prefix + "-reuse"] = reuse
            if saved_docking_input:
                st.caption("The controller reads the saved docking poses on this workstation. "
                           "Studio assigns assessment batches automatically.")
        request = {"project_id": project_id, "graph": graph, "reuse_completed": reuse, "gpu_device": "auto"}
        if saved_docking_input:
            request["execution"] = {"placement": "local"}
        check_key = prefix + "-run-check"
        signature = hashlib.sha256(json.dumps(request, sort_keys=True).encode()).hexdigest()
        saved_check = st.session_state.get(check_key) or {}
        available = bool(project_id and execution_available and review.ready and not conflict)
        if not available or saved_check.get("signature") != signature:
            st.session_state.pop(check_key, None)
            saved_check = {}
        check = saved_check.get("result") or {}
        readiness = st.container()
        if not review.ready:
            st.caption("Resolve the items above to enable Check readiness and Run pipeline.")
        elif not project_id:
            st.caption("Select a project above to enable Check readiness and Run pipeline.")
        if project_id:
            st.caption("Project members can see this run and its included inputs after submission.")
        with st.container(horizontal=True, vertical_alignment="center"):
            if not screen:
                st.button("View run settings" if level == BASIC else "Batch sizes and resources", key=prefix + "-run-resources", on_click=st.session_state.update,
                          args=({prefix + "-resources-open": True},))
            st.space("stretch")
            check_requested = st.button("Check readiness", key=prefix + "-preflight", disabled=not available,
                                        help="Check connections and saved inputs without submitting jobs.")
            run_requested = st.button("Run pipeline", key=prefix + "-submit-run", type="primary", disabled=not available,
                                      help="Check this configuration and submit the pipeline once.")
        if available and (check_requested or (run_requested and not check.get("valid"))):
            st.session_state.pop(check_key, None)
            try:
                with st.spinner("Checking saved inputs…"):
                    result = submit_api("/api/v1/pipelines/validate", request)
                if not isinstance(result, dict) or result.get("valid") is not True:
                    raise ValueError("The pipeline did not pass validation.")
                check = {key: result[key] for key in ("valid", "ready_to_run", "file_validation", "warnings")
                         if key in result}
            except (ValueError, OSError, RuntimeError, TypeError) as exc:
                check = {"error": validation_message(exc)}
            st.session_state[check_key] = {"signature": signature, "result": check}
        with readiness:
            if available and not check:
                st.caption("Check readiness verifies inputs without starting jobs. Run pipeline submits the checked setup.")
            show_readiness(check, graph=graph, prefix=prefix, open_editor=_open_node_editor)
        if available and run_requested and check.get("valid"):
            try:
                with st.spinner("Queueing pipeline…"):
                    job = submit_api("/api/v1/pipelines/run", request)["job"]
                    if not isinstance(job, dict) or not (job.get("cluster_job_id") or
                                                        job.get("task_group") and job.get("run_id")):
                        raise ValueError("No pipeline job reference was returned.")
                st.session_state[prefix + "-last-job"] = job
                st.session_state[prefix + "-last-job-graph"] = graph["id"]
                st.session_state["last_submitted_job"] = job
                st.session_state.pop(check_key, None)
                st.session_state[view_key] = "runs"
                st.session_state[prefix + "-run-notice"] = job.get("job_code") or _job_details_reference(job)
                st.rerun()
            except (ValueError, OSError, RuntimeError, TypeError, KeyError) as exc:
                st.error("Submission could not be confirmed. Check My Results before retrying.")
                st.text(validation_message(exc))
                _open_results("", project_id)


def _decision_event(event, owner_id, graph, execution):
    from mn_molecular_design_studio import outcome_routing
    from mn_molecular_design_studio.pipeline_run_results_ui import _needs_review

    response = {"id": event.get("id")}
    try:
        if event.get("pipeline") != graph["id"] or event.get("action") not in ("save", "preview"):
            raise ValueError("Reopen the current pipeline before saving decisions.")
        flow = event.get("flow")
        targets = {node["id"] for node in graph["nodes"]}
        outcome_routing.validate(flow, targets)
        sample = not execution
        rows = []
        for index, node in enumerate(graph["nodes"]):
            state = execution.get(node["id"]) or {}
            status = ("completed", "failed", "pending")[index % 3] if sample else state.get("status") or "unknown"
            row = {"id": node["id"], "label": node["data"]["label"], "status": status,
                   "worker_batch_statuses": state.get("worker_batch_statuses") or {}}
            rows.append({**row, "attention": _needs_review(row)})
        response["preview"] = {"rows": outcome_routing.evaluate(flow, rows),
            "source": "Example statuses on your steps" if sample else "Last recorded step statuses"}
        if event["action"] == "save":
            saved = outcome_routing.save(owner_id, graph["id"], flow, targets, event.get("revision"))
            response["revision"] = saved["revision"]
    except (ValueError, KeyError, TypeError, OSError, RecursionError) as exc:
        response["error"] = str(exc)
    return response


def _confirm_incoming(prefix, project_id, graph, saved, pending, submit_api):
    """Stop before changing a canvas that has edits outside the saved revision."""
    from .project_work_ui import _unsaved

    if not graph or not _unsaved(prefix, graph, saved):
        return True
    with st.container(border=True):
        st.subheader("Keep your current edits?")
        st.write(f"“{graph['name']}” has unsaved changes. Opening “{pending['graph']['name']}” "
                 "will replace this canvas.")
        if project_id and st.button("Save changes and open", type="primary", key=prefix + "-save-before-open"):
            try:
                _save_draft(prefix, project_id, graph, submit_api)
            except (OSError, ValueError, RuntimeError, TypeError, KeyError) as exc:
                st.error(f"Could not save your edits. Your canvas is still open. {exc}")
            else:
                return True
        if st.button("Keep editing current canvas", key=prefix + "-keep-before-open"):
            st.session_state.pop("pipeline-pending-draft", None)
            st.session_state[prefix + "-view"] = "editor"
            st.rerun()
        if st.button("Discard edits and open", key=prefix + "-discard-before-open"):
            return True
    return False


def render_pipeline_builder(*, owner_id, project_selector, submit_api, search_jobs,
                            read_only_projects=(), execution_available=True, search_cluster_runs=None,
                            library_catalog_available=True, save_project_selector=None, can_edit_templates=False,
                            database_user=None, preset_selector=None):
    template_key = _TEMPLATE_VIEW_PREFIX + "-open"
    opened_template = st.session_state.get(template_key)
    template_read_only = bool(opened_template and not can_edit_templates)
    starting_points = shared_template_starting_points(opened_template["id"]) if opened_template else ()
    preset = None
    if preset_selector and not template_read_only:
        project_column, picker, level_col = st.container(key="pipeline-directory-controls").columns(
            [1.8, 1.05, .9], vertical_alignment="bottom")
        with picker:
            preset = preset_selector(level_column=level_col)
        with project_column:
            project_id = None if opened_template else project_selector("visual-pipeline")
    else:
        project_id = None if opened_template else project_selector("visual-pipeline")
        if opened_template:
            preset = opened_template.get("preset")
    if preset and starting_points:
        from .pipeline_templates import catalog
        entries, _ = catalog(owner_id, None, preset)
        allowed = {entry.key for entry in entries}
        starting_points = [dict(point, routes=routes) for point in starting_points
                           if (routes := [r for r in point["routes"] if r["id"] in allowed])]
    level = pipeline_level(preset)
    prefix = _TEMPLATE_VIEW_PREFIX if opened_template else f"visual-pipeline-{project_id or 'unassigned'}"
    state_key = prefix + "-graph"
    current = st.session_state.get(state_key)
    requested_pipeline = st.query_params.get("pipeline")
    request_key = prefix + "-linked-pipeline"
    opening_link = requested_pipeline and st.session_state.get(request_key) != requested_pipeline
    saved_drafts = []
    if project_id:
        if (project_id in read_only_projects or not current or opening_link
                or st.session_state.get(prefix + "-view") == "library"):
            saved_drafts = list_definitions(owner_id, project_id, include_archived=True, include_trashed=True)
            saved_drafts = _compatible_drafts(saved_drafts, prefix)
        else:
            try:
                draft = find_definition(owner_id, project_id, current["id"])
            except (OSError, ValueError, RecursionError):
                # Keep the editor available during a temporary read error.
                st.warning("Could not read the latest saved pipeline. Check the project storage before saving.")
            else:
                if draft:
                    saved_drafts = [draft]
    definitions = [item for item in saved_drafts if not (item.get("archived_at") or item.get("trashed_at"))]
    archived = [item for item in saved_drafts if item.get("archived_at")]
    trashed = [item for item in saved_drafts if item.get("trashed_at")]
    if project_id in read_only_projects:
        controls_ui.title(st, "Pipelines")
        st.info("This project is read-only. You can inspect and download its saved pipeline graphs.")
        if st.button("Browse shared templates", key=prefix + "-browse-shared-templates"):
            st.session_state.setdefault("project-pending-selection", {})["visual-pipeline-project-id"] = ""
            st.session_state["visual-pipeline-unassigned-view"] = "library"
            st.session_state["visual-pipeline-unassigned-library-next-section"] = "Templates"
            st.rerun()
        if saved_drafts:
            draft = st.selectbox("Saved pipeline", saved_drafts, format_func=lambda item: item["graph"]["name"],
                                 key=prefix + "-archived-draft")
            versions = _compatible_drafts(list_versions(owner_id, project_id, draft["graph"]["id"]), prefix + "-versions")
            snapshot = st.selectbox("Revision", [draft, *versions], key=prefix + "-archived-revision",
                format_func=lambda item: ("Saved pipeline" if "versions" in item else "Saved version")
                + " · " + item["saved_at"][:19] + " · " + item["revision"][:10])
            st.download_button("Download pipeline graph", json.dumps(snapshot["graph"], indent=2),
                               file_name=f"pipeline-{snapshot['revision'][:10]}.json", mime="application/json")
            with st.expander("Pipeline steps and connections"):
                graph = snapshot["graph"]
                steps = {node["id"]: node["data"].get("label") or node["data"]["kind"] for node in graph["nodes"]}
                st.dataframe([{"Step": steps[node["id"]], "Tool": node["data"]["kind"]} for node in graph["nodes"]],
                             hide_index=True)
                if graph["edges"]:
                    st.dataframe([{"From": steps.get(edge["source"], edge["source"]),
                                   "To": steps.get(edge["target"], edge["target"])} for edge in graph["edges"]],
                                 hide_index=True)
                if steps:
                    selected_step = st.selectbox(
                        "Step settings", list(steps), format_func=steps.get, key=prefix + "-archived-step",
                    )
                    node = next(node for node in graph["nodes"] if node["id"] == selected_step)
                    render_result_details(st, node["data"].get("params") or {})
        else:
            st.caption("No saved pipelines in this project.")
        return
    pending = st.session_state.get("pipeline-pending-draft")
    unassigned = "visual-pipeline-unassigned"
    setup_id = st.session_state.pop("pipeline-setup-awaiting-project", None) if project_id else None
    setup_view = st.session_state.get(unassigned + "-view")
    if (not opened_template and project_id and not pending and not opening_link
            and setup_view in {"template-setup", "run-setup"}
            and setup_id and st.session_state.get(unassigned + "-graph", {}).get("id") == setup_id):
        # A first project choice belongs to the in-progress setup. Never
        # transfer selected project inputs between two assigned projects.
        pending = st.session_state["pipeline-pending-draft"] = {
            "project_id": project_id, "graph": st.session_state[unassigned + "-graph"],
            "template_setup": setup_view == "template-setup", "from_unassigned": True,
            "run_setup": setup_view == "run-setup", "reuse": st.session_state.get(unassigned + "-reuse", True),
            "template_key": st.session_state.get(unassigned + "-setup-template"),
            "restore": st.session_state.get(unassigned + "-restore-viewport", False),
        }
    incoming = not opened_template and pending and pending["project_id"] == project_id
    if not opened_template and opening_link and not incoming:
        st.session_state[request_key] = requested_pipeline
        linked = next((draft for draft in definitions if draft["graph"]["id"] == requested_pipeline), None)
        if linked:
            _open_saved_pipeline(prefix, linked)
        else:
            st.info("This saved pipeline is unavailable in the selected project.")
    if state_key not in st.session_state:
        preview_prefix = f"pipeline-blocks-{project_id or 'unassigned'}"
        from_preview = st.session_state.get(preview_prefix + "-graph")
        if from_preview:
            _activate_graph(prefix, from_preview, _draft_revision(preview_prefix, from_preview))
    reuse_key = prefix + "-reuse"
    st.session_state.setdefault(reuse_key, True)
    if incoming:
        current = st.session_state.get(state_key)
        saved = next((item for item in definitions if current and item["graph"]["id"] == current["id"]), None)
        if not _confirm_incoming(prefix, project_id, current, saved, pending, submit_api):
            return
        _activate_graph(prefix, pending["graph"])
        st.session_state.pop("pipeline-pending-draft", None)
        if pending.get("template_setup"):
            st.session_state[prefix + "-view"] = "template-setup"
            st.session_state[prefix + "-restore-viewport"] = pending["restore"]
            st.session_state[prefix + "-setup-template"] = pending.get("template_key")
        elif pending.get("template_key"):
            st.session_state[prefix + "-last-template"] = pending["template_key"]
        if pending.get("run_setup"):
            st.session_state[prefix + "-view"] = "run-setup"
            st.session_state[reuse_key] = pending["reuse"]
        if pending.get("from_unassigned"):
            _close_node_editor(unassigned)
            st.session_state.pop(unassigned + "-graph", None)
            st.session_state[unassigned + "-view"] = "library"
        if pending.get("md_record"):
            source_node = next(node for node in pending["graph"]["nodes"] if node["data"]["kind"] == "md_source")
            _open_node_editor(prefix, source_node["id"])
            st.session_state[prefix + "-editor"].update(md_record=pending["md_record"], md_import_open=True)
    current_graph = st.session_state.get(state_key)
    view_key = prefix + "-view"
    view = st.session_state.get(view_key, "editor" if current_graph else "library")
    if view == "library" or current_graph is None:
        _sync_draft_link(prefix, project_id, None)
        _render_pipeline_library(prefix, owner_id, project_id, definitions, archived, trashed,
                                 submit_api, search_jobs, search_cluster_runs, can_edit_templates=can_edit_templates, database_user=database_user, preset=preset)
        return
    if view == "runs":
        _render_pipeline_runs(prefix, project_id, search_jobs, search_cluster_runs, graph=current_graph,
                              user_id=owner_id, submit_api=submit_api, can_submit=execution_available)
        return
    if not opened_template:
        from mn_molecular_design_studio.pipeline_graph import upgrade_benchmark_refold_selection

        migrated_graph = upgrade_benchmark_refold_selection(migrate_template_graph(current_graph))
        if migrated_graph is not current_graph:
            _activate_graph(prefix, migrated_graph, _draft_revision(prefix, current_graph))
            if view == "template-setup":
                st.session_state[view_key] = view

    graph = st.session_state[state_key]
    saved_draft = next((item for item in definitions if item["graph"]["id"] == graph["id"]), None)
    in_trash = any(item["graph"]["id"] == graph["id"] for item in trashed)
    if in_trash or any(item["graph"]["id"] == graph["id"] for item in archived):
        state = "in Trash" if in_trash else "archived"
        st.warning(f"This saved pipeline is {state}. Restore it to edit or run it.")
        st.download_button("Download pipeline graph", json.dumps(graph, indent=2),
                           file_name="pipeline.json", mime="application/json", on_click="ignore")
        if st.button("Back to pipeline library", key=prefix + "-trashed-run-back"):
            st.session_state[view_key] = "library"
            st.session_state[prefix + "-library-next-section"] = "Trash" if in_trash else "Saved pipelines"
            st.rerun()
        return
    revision = _draft_revision(prefix, graph)
    _sync_draft_link(prefix, project_id, graph["id"] if revision else None)
    if view in {"template-setup", "run-setup"}:
        setup = view == "template-setup"
        if setup:
            _render_template_setup(prefix, project_id, graph, owner_id, level)
        else:
            _render_pipeline_run_setup(prefix, project_id, graph, submit_api, execution_available, owner_id, search_jobs, level=level)
        _show_pipeline_resources(prefix, owner_id, project_id, submit_api, level=level, stage_edits=setup)
        _show_node_editor(prefix, preset=preset, owner_id=owner_id, project_id=project_id, submit_api=submit_api,
                          search_jobs=search_jobs, stage_edits=setup, library_catalog_available=library_catalog_available, database_user=database_user,
                          search_cluster_runs=search_cluster_runs)
        return
    if st.session_state.get(prefix + "-draft-conflict") == graph["id"]:
        st.warning("The saved pipeline has changed. Your edits are still in this tab. Open the latest saved pipeline or save your edits as a copy.")
        if saved_draft:
            st.button("Open latest saved pipeline", key=prefix + "-open-latest", on_click=_activate_graph,
                args=(prefix, saved_draft["graph"], saved_draft["revision"]))
        if st.button("Save edits as a copy", key=prefix + "-copy-edits"):
            st.session_state[prefix + "-save-as-open"] = True
    failure = st.session_state.get(prefix + "-save-error")
    if failure and failure[0] == graph["id"]:
        st.error(f"Could not save this pipeline. Your edits are still in this tab. {failure[1]}")
        st.caption("Use Save to retry. Download your edits before leaving this tab.")
        st.download_button("Download unsaved pipeline", json.dumps(graph, indent=2),
                           file_name="unsaved-pipeline.json", mime="application/json", on_click="ignore")

    from mn_molecular_design_studio import candidate_execution
    settings = candidate_execution.policy(graph.get("candidate_execution"))
    graph["candidate_execution"] = settings
    if opened_template:
        if can_edit_templates:
            st.caption("Saving updates the open route for everyone." if starting_points
                       else "Saving updates the shared template for everyone.")
        else:
            st.caption("Choose Use template to create an editable pipeline.")
    elif not project_id:
        st.info("Save lets you choose a project for this pipeline. Running it requires a project.")
    if notice := st.session_state.pop(prefix + "-save-notice", None):
        st.success(notice)
    launch_panel = st.container()
    last_job = st.session_state.get(prefix+"-last-job", {})
    if st.session_state.get(prefix + "-last-job-graph") != graph["id"]:
        last_job = {}
    execution = {}
    if last_job.get("run_dir"):
        last_path = Path(last_job["run_dir"])
        execution = _matching_execution(graph, read_json(last_path/"graph_snapshot.json"), read_json(last_path/"graph_execution.json"))
    reset_token = st.session_state[prefix + "-reset"]
    from mn_molecular_design_studio.tool_connections import canvas_catalog, editor_connections
    round_outline = None
    screen_issues = screening_graph_issues(graph) if is_screening_graph(graph) else None
    if screen_issues == []:
        from mn_molecular_design_studio.pipeline_blocks import program
        try:
            round_outline = program(graph)
        except (KeyError, ValueError):
            pass  # The runnable-graph check below explains the draft issue.
    elif screen_issues:
        from mn_molecular_design_studio.pipeline_graph import restore_screening_connections
        try:
            restored = restore_screening_connections(graph)
            validate_graph(restored, allow_incomplete=True)
        except ValueError:
            pass  # The checklist below explains the missing stages.
        else:
            if not template_read_only and restored != graph and st.button("Restore screening connections", key=prefix + "-restore-screen"):
                _activate_graph(prefix, restored, _draft_revision(prefix, graph))
                if opened_template:
                    st.session_state[prefix + "-restore-viewport"] = True
                st.rerun()
    from mn_molecular_design_studio.studio_layout import render_page_layout

    render_page_layout("wide")
    routing = None
    response_key = prefix + "-decision-response-" + graph["id"]
    schema_key = prefix + "-schema-response"
    if not opened_template and project_id and owner_id:
        from mn_molecular_design_studio import outcome_routing
        try:
            routing = {**outcome_routing.load(owner_id, graph["id"]), "tests": outcome_routing.PREDICATES}
        except (ValueError, OSError, RecursionError):
            st.warning("The saved decision nodes are unavailable. The pipeline can still be edited.")
    from mn_molecular_design_studio.tool_presets_ui import canvas_rows
    from mn_molecular_design_studio.pipeline_run_preview import batch_labels, review_pipeline
    from mn_molecular_design_studio.dataset_structure_input import readable_input_path
    from mn_molecular_design_studio.pipeline_canvas_preview import canvas_facts

    review = review_pipeline(graph)
    from mn_molecular_design_studio.pipeline_saved_inputs import graph_structure_names
    names = graph_structure_names(graph, project_id)
    facts = canvas_facts(review, read_path=readable_input_path, names=names)
    readiness = {key: {"status": step["status"], "issues": []} for key, step in review.steps.items()}
    for issue in review.issues:
        if issue.node_id in readiness and not issue.unfinished:
            readiness[issue.node_id]["issues"].append(issue.message)
    step_batches = {node_id: labels for node_id, step in review.steps.items() if (labels := batch_labels(step))}
    display_catalog = canvas_rows(canvas_catalog(graph["nodes"]), preset)
    value = _component()(graph=graph, catalog=display_catalog, screening_positions=ACTIVE_LEARNING_LAYOUT,
                         routing=routing, decision_response=st.session_state.get(response_key),
                         schema_response=st.session_state.get(schema_key),
                         connections=editor_connections(), round_outline=round_outline,
                         reset_token=reset_token, input_contexts={},
                         draft_saved=bool(revision), save_ack=st.session_state.get(prefix + "-save-ack"),
                         draft_revision=str(revision or ""),
                         recovery_scope=hashlib.sha256(json.dumps([owner_id, project_id, graph["id"]]).encode()).hexdigest()
                         if owner_id and project_id and revision else None,
                         autosave=bool(project_id),
                         save_warning=bool(failure or st.session_state.get(prefix + "-draft-conflict")),
                         shared_template=bool(opened_template), template_read_only=template_read_only,
                         template_id=opened_template["id"] if opened_template else None,
                         starting_points=starting_points,
                         can_edit_templates=can_edit_templates,
                         tool_preset=preset, compact_view=level == BASIC, review_ready=review.ready,
                         binder_picker=not preset and not opened_template and not in_trash,
                         guided_setup=not opened_template and not graph["nodes"],
                         restore_viewport=bool(_draft_revision(prefix, graph) or st.session_state.get(prefix + "-restore-viewport")),
                         execution=execution, step_batches=step_batches, readiness=readiness, step_facts=facts,
                         general_issues=[i.message for i in review.issues if not i.node_id and not i.unfinished],
                         locate_step=st.session_state.pop(prefix + "-locate-step", None),
                         settings_update=st.session_state.get(prefix+"-settings-update"),
                         key=f"{prefix}-canvas-{reset_token}", default=None)
    if value and isinstance(value.get("schema_edit"), dict):
        event = value["schema_edit"]
        if isinstance(event.get("id"), str) and event["id"] != st.session_state.get(schema_key, {}).get("id"):
            st.session_state[schema_key] = _apply_canvas_schema(
                prefix, event, graph, project_id=project_id, submit_api=submit_api,
                read_only=template_read_only, preset=preset,
            )
            st.rerun()
    if value and routing and isinstance(value.get("decision"), dict):
        event = value["decision"]
        if event.get("id") and event["id"] != st.session_state.get(response_key, {}).get("id"):
            st.session_state[response_key] = _decision_event(event, owner_id, graph, execution)
            st.rerun()
    if value and (value.get("graph") or {}).get("id") == graph["id"]:
        signature = json.dumps(value, sort_keys=True)
        if signature != st.session_state.get(prefix+"-last-value"):
            st.session_state[prefix+"-last-value"] = signature
            try:
                component_graph = copy.deepcopy(graph if template_read_only else value["graph"])
                for field_name in ("template_id", "workflow_mode", "task_configuration", "shared_campaign"):
                    if field_name in graph:
                        component_graph[field_name] = copy.deepcopy(graph[field_name])
                    else:
                        component_graph.pop(field_name, None)
                history = set()
                if value.get("restore_settings") is True:
                    history.update(st.session_state.get(prefix + "-form-history", ()))
                    history.update(*st.session_state.get(prefix + "-schema-history", ()))
                updated = _restore_component_parameters(component_graph, graph, form_history=history)
                updated["name"] = component_graph.get("name") or graph["name"]
                action=value.get("action") or {}
                new_action = action.get("id") and action["id"] != st.session_state.get(prefix+"-handled-action")
                action_type = action.get("type") if new_action else None
                changed = dict(updated, viewport=graph.get("viewport")) != graph
                autosave_failed = False
                if project_id and action_type not in {"save_as", "save_template"} and (changed or failure or action_type == "save"):
                    try:
                        _save_draft(prefix, project_id, updated, submit_api, from_canvas=True)
                    except (ValueError, RuntimeError, OSError, TypeError, KeyError):
                        if action_type not in {"edit_node", "resources", "run"}:
                            raise
                        # The draft is retained by _save_draft so it can still be reviewed.
                        autosave_failed = True
                st.session_state[state_key] = graph = updated
                sync_id = value.get("sync_id")
                acknowledged = (isinstance(sync_id, str) and len(sync_id) == 32 and project_id
                                and not autosave_failed and action_type not in {"save_as", "save_template"})
                if acknowledged:
                    st.session_state[prefix + "-save-ack"] = sync_id
                if new_action:
                    st.session_state[prefix+"-handled-action"] = action["id"]
                    if action_type == "edit_node" and not template_read_only:
                        _open_node_editor(prefix, action.get("node_id"))
                    elif opened_template:
                        if action_type == "template_route":
                            requested = action.get("template_id")
                            allowed = {route["id"] for point in starting_points for route in point["routes"]}
                            if requested in allowed and requested != opened_template["id"]:
                                working_routes = opened_template["working_routes"]
                                working_routes[opened_template["id"]] = {
                                    "graph": graph, "revision": opened_template["revision"],
                                    "restore_viewport": can_edit_templates or st.session_state.get(prefix + "-restore-viewport"),
                                }
                                _open_template_view(requested, opened_template["return_prefix"],
                                                    opened_template["return_project"], working_routes=working_routes, preset=preset)
                                st.rerun()
                        if action_type == "save" and can_edit_templates:
                            saved = submit_api("/api/v1/pipelines/shared-templates/save", {
                                "graph": graph, "template_id": opened_template["id"],
                                "expected_revision": opened_template["revision"],
                            })
                            opened_template["revision"] = saved["revision"]
                            _activate_graph(prefix, saved["graph"])
                            st.session_state[prefix + "-restore-viewport"] = True
                            st.session_state[prefix + "-save-notice"] = f"Saved shared template {saved['name']}."
                            st.rerun()
                        if action_type in {"library", "use_template"}:
                            destination = opened_template["return_prefix"]
                            st.session_state.pop(template_key, None)
                            st.session_state.setdefault("project-pending-selection", {})["visual-pipeline-project-id"] = (
                                opened_template["return_project"] or ""
                            )
                            if action_type == "use_template":
                                from .pipeline_templates_ui import SCREENING_WORKFLOWS
                                _start_template_setup(opened_template["return_project"], graph, key=opened_template["id"],
                                                      direct=opened_template["id"] in SCREENING_WORKFLOWS,
                                                      restore=can_edit_templates or st.session_state.get(prefix + "-restore-viewport", False))
                            else:
                                st.session_state[destination + "-view"] = "library"
                                st.session_state[destination + "-library-next-section"] = "Templates"
                            st.rerun()
                    elif action_type == "guided_setup" and not graph["nodes"]:
                        st.session_state[prefix + "-guided-open"] = graph["id"]
                    elif action_type == "binder_picker":
                        st.session_state[prefix + "-binder-open"] = action.get("node_id")
                    elif action["type"] == "campaign":
                        st.session_state[prefix + "-campaign-open"] = True
                    elif action["type"] == "resources":
                        st.session_state[prefix + "-resources-open"] = True
                    elif action["type"] == "versions":
                        st.session_state[prefix + "-versions-open"] = True
                    elif action["type"] in {"library", "runs", "run"}:
                        if not st.session_state.get(prefix + "-draft-conflict"):
                            if action["type"] == "run":
                                st.session_state[prefix + "-resources-open"] = False
                            st.session_state[view_key] = "run-setup" if action["type"] == "run" else action["type"]
                            st.rerun()
                    elif action["type"] == "save":
                        if not project_id:
                            st.session_state[prefix + "-save-project-open"] = True
                        else:
                            st.success(f"Saved {graph['name']}.")
                            link = urlencode({"pipeline": graph["id"], "pipeline_project": project_id})
                            st.markdown(f"[Open saved pipeline](?{link})")
                    elif action_type == "save_template" and not in_trash:
                        st.session_state[prefix + "-template-source"] = graph
                    elif action["type"] == "save_as":
                        if not project_id:
                            st.warning("Choose a project before saving a pipeline.")
                        else:
                            st.session_state[prefix + "-save-as-open"] = True
                if autosave_failed:
                    st.rerun()
                if failure and not st.session_state.get(prefix + "-save-error"):
                    st.session_state[prefix + "-save-notice"] = f"Saved {graph['name']}."
                    st.rerun()
                if acknowledged and action_type == "save":
                    st.session_state[prefix + "-save-notice"] = f"Saved {graph['name']}."
                if acknowledged or (changed and not action_type):
                    st.rerun()
            except StudioAPIConflictError:
                st.rerun()
            except (ValueError, RuntimeError, OSError, TypeError, KeyError) as exc:
                if st.session_state.get(prefix + "-save-error") != failure:
                    st.rerun()
                launch_panel.error(str(exc))
    if opened_template:
        if can_edit_templates:
            _show_node_editor(prefix, preset=preset, owner_id=owner_id, project_id=None, submit_api=submit_api,
                              search_jobs=search_jobs, stage_edits=True, library_catalog_available=library_catalog_available,
                              step_facts=facts)
        return
    from mn_molecular_design_studio.cluster.ui import _job_details_reference, _navigate_to_job_details
    with launch_panel:
        if last_job:
            reference = _job_details_reference(last_job)
            st.caption(f"Last submission · {last_job.get('job_code') or reference}")
            if st.button("Open run results", key=prefix + "-open-latest-result"):
                _navigate_to_job_details(reference, final_results=graph.get("template_id") == "unidock_active_learning")
    _show_guided_pipeline_setup(prefix, graph, project_id, submit_api, preset)
    if not opened_template and not in_trash:
        _show_binder_branch(prefix, graph, project_id, submit_api)
    if level == ADVANCED:
        _show_pipeline_campaign(prefix, project_id, submit_api)
    else:
        st.session_state.pop(prefix + "-campaign-open", None)
    _show_pipeline_resources(prefix, owner_id, project_id, submit_api, level=level)
    _show_pipeline_versions(prefix, owner_id, project_id, graph, saved_draft, submit_api)
    if not in_trash:
        _show_save_pipeline_template(prefix, submit_api, project_id, can_edit_templates)
    _show_pipeline_save_as(prefix, project_id, submit_api)
    _show_pipeline_save_project(prefix, graph, save_project_selector or project_selector, submit_api, read_only_projects)
    _show_node_editor(prefix, preset=preset, owner_id=owner_id, project_id=project_id, submit_api=submit_api,
                      search_jobs=search_jobs, library_catalog_available=library_catalog_available, database_user=database_user,
                      search_cluster_runs=search_cluster_runs, step_facts=facts)


def _pipeline_run_graph(row):
    if not row.get("run_dir"):
        return {}
    run_dir = Path(row["run_dir"])
    snapshot = read_json(run_dir / "graph_snapshot.json")
    if snapshot:
        return snapshot
    params = read_json(run_dir / "input.json").get("params")
    return (params.get("graph") or {}) if isinstance(params, dict) else {}


def _merge_pipeline_runs(rows, local_node_id):
    """Reconcile catalog copies by execution identity and queued submission ID."""
    executions, submissions = {}, {}
    merged = []
    for row in rows:
        reference = row.get("local_reference")
        group = row.get("task_group")
        if not reference and group and group != "pending" and row.get("run_id"):
            reference = f"{group}/{row['run_id']}"
        execution = (row.get("node_id") or local_node_id, reference) if reference else None
        submission = row.get("cluster_job_id")
        existing = executions.get(execution) or submissions.get(submission)
        if existing is None:
            existing = dict(row)
            merged.append(existing)
        else:
            for field in ("node_name", "pipeline_graph_id", "pipeline_with_issues"):
                if not existing.get(field) and row.get(field):
                    existing[field] = row[field]
        if execution:
            executions[execution] = existing
        if submission:
            submissions[submission] = existing
    return merged


def _render_pipeline_runs(prefix, project_id, search_jobs, search_cluster_runs, *, graph=None, user_id=None,
                          submit_api=None, can_submit=True):
    from mn_molecular_design_studio.cluster import config
    from mn_molecular_design_studio.cluster.ui import _job_details_reference, _navigate_to_job_details

    with st.container(horizontal=True, vertical_alignment="center"):
        if graph:
            st.button("Back to canvas", icon=":material/arrow_back:", key=prefix + "-runs-back",
                      on_click=st.session_state.update, args=({prefix + "-view": "editor"},))
            st.text(graph["name"])
        else:
            st.subheader("Pipeline runs", anchor=False, width="content")
        st.button("Refresh runs", key=prefix + "-refresh-runs", icon=":material/refresh:")
    submitted = st.session_state.pop(prefix + "-run-notice", None)
    if submitted:
        from .tool_submission_ui import _receipt
        receipt = st.session_state.get(prefix + "-last-job")
        if receipt and (not graph or st.session_state.get(prefix + "-last-job-graph") == graph["id"]):
            _receipt({"job": receipt}, "Pipeline", project_id, pipeline=True)
    if not project_id:
        st.info("Choose a project to view pipeline runs.")
        return

    def pages(search, **filters):
        page = search(project_id=project_id, tools=["visual_pipeline"], limit=100, offset=0, **filters)
        rows = list(page["items"])
        while len(rows) < page.get("total", len(rows)):
            more = search(project_id=project_id, tools=["visual_pipeline"], limit=100, offset=len(rows), **filters)["items"]
            if not more:
                break
            rows.extend(more)
        return rows

    local_rows = pages(search_jobs, task_group="campaign")
    remote_rows = []
    if search_cluster_runs:
        try:
            remote_rows = [{key: value for key, value in row.items() if key != "run_dir"}
                           for row in pages(search_cluster_runs)]
        except (OSError, RuntimeError, ValueError) as exc:
            st.caption(f"Could not load shared run history. {exc}")
    rows = local_rows + remote_rows
    last_job = st.session_state.get(prefix + "-last-job")
    if last_job and (not graph or st.session_state.get(prefix + "-last-job-graph") == graph["id"]):
        submitted_row = {**last_job, "pipeline_graph_id": st.session_state.get(prefix + "-last-job-graph")}
        if submitted_row.get("cluster_job_id"):
            # Only the local catalog can establish that a shared run has files here.
            submitted_row.pop("run_dir", None)
        rows.append(submitted_row)
    from mn_molecular_design_studio.pipeline_run_results import group_controllers

    local_node = config.identity()
    rows = group_controllers(_merge_pipeline_runs(rows, local_node), local_node)

    if graph:
        rows = [row for row in rows
                if (row.get("pipeline_graph_id") or _pipeline_run_graph(row).get("id")) == graph["id"]]
    if not rows:
        st.info("No runs recorded for this pipeline." if graph else "No pipeline runs in this project yet.")
        return
    rows.sort(key=lambda row: str(row.get("created_at") or ""), reverse=True)
    def describe(row):
        name = row.get("pipeline_name") or row.get("campaign_name") or (graph or {}).get("name") or "Pipeline run"
        return config.display_text(name)

    def label(row):
        code = str(row.get("job_code") or _job_details_reference(row))
        stamp = str(row.get("created_at") or "")[:16].replace("T", " ")
        return " · ".join(filter(None, (code, stamp, row.get("node_name"))))

    def return_link(row, root):
        return {"reference": _job_details_reference(row), "project": project_id,
                "root": _job_details_reference(root), "graph": (graph or {}).get("id")}

    def open_results(row, root, *, child=False):
        reference = _job_details_reference(row)
        if st.button("Child results" if child else "Open results", key=prefix + "-results-" + reference):
            st.session_state["pipeline-history-return"] = return_link(row, root)
            snapshot = _pipeline_run_graph(row)
            _navigate_to_job_details(reference, final_results=(snapshot or graph or {}).get("template_id") == "unidock_active_learning")

    from .pipeline_outcome import WITH_ISSUES, completed_with_issues
    from .runtime import runs_root
    local_root = runs_root()

    def status(row):
        if completed_with_issues(row, local_root=local_root if row.get("run_dir") else None):
            st.badge(WITH_ISSUES, color="orange")
            return
        value = row.get("status") or "submitted"
        color = {"completed": "green", "succeeded": "green", "failed": "red", "partial": "orange",
                 "running": "blue", "paused": "orange"}.get(value, "gray")
        st.badge(str(value).replace("_", " ").capitalize(), color=color)

    inspectable = {_job_details_reference(row): row for row in rows if row.get("run_dir")}
    selected = None
    selected_key, widget_key = prefix + "-selected-run", prefix + "-run-progress"
    if inspectable:
        preferred = st.session_state.get(selected_key)
        if submitted and last_job:
            preferred = _job_details_reference(last_job)
        # Do not show an older local graph under a new shared submission's confirmation.
        remote = next((r for r in rows if not r.get("run_dir") and _job_details_reference(r) == preferred), None)
        if remote:
            st.session_state[selected_key] = preferred
            preferred = None
        elif preferred not in inspectable:
            preferred = next(iter(inspectable))
        if submitted or st.session_state.get(widget_key) not in inspectable:
            st.session_state[widget_key] = preferred
        with st.container(horizontal=True, vertical_alignment="center"):
            st.caption(f"{len(rows)} {'run' if len(rows) == 1 else 'runs'}")
            ref = st.selectbox("Monitor run", list(inspectable), key=widget_key, index=None,
                               placeholder="Monitor a local run",
                               format_func=lambda value: label(inspectable[value]) +
                               (" · " + describe(inspectable[value]) if not graph else ""),
                               label_visibility="collapsed")
            selected = inspectable.get(ref)
            if selected:
                st.session_state[selected_key] = ref
                # A local worker can change state before the searchable catalog catches up.
                if observed := read_json_raw(Path(selected["run_dir"]) / "metadata.json").get("status"):
                    selected["status"] = observed
                status(selected)
                open_results(selected, selected)
        if remote and not selected:
            st.info(f"Use Open results in Run history to follow {label(remote)} on its workstation.")
        if selected and selected.get("node_name"):
            st.caption("Controller · " + config.display_name(selected["node_name"]))
        if selected and selected["children"]:
            with st.expander(f"Child pipelines · {len(selected['children'])}"):
                for child in selected["children"]:
                    with st.container(horizontal=True, vertical_alignment="center"):
                        st.text(describe(child))
                        st.caption(label(child))
                        status(child)
                        open_results(child, selected, child=True)

    if selected:
        from mn_molecular_design_studio.pipeline_run_results_ui import render_monitor
        st.session_state["pipeline-history-return"] = return_link(selected, selected)
        render_monitor(selected, _pipeline_run_graph(selected), _component(), _render_pipeline_run_progress,
                       user_id, submit_api, can_submit)

    others = [row for row in rows if row is not selected]
    if others:
        others.sort(key=lambda row: _job_details_reference(row) != st.session_state.get(selected_key))
        with st.expander("Run history", expanded=not selected):
            page_size = 15
            page_count = (len(others) + page_size - 1) // page_size
            page = 1
            if page_count > 1:
                page = st.number_input("Page", min_value=1, max_value=page_count, value=1,
                                       key=prefix + "-runs-page-" + (graph["id"] if graph else "all"))
            for row in others[(page-1)*page_size:page*page_size]:
                with st.container(horizontal=True, vertical_alignment="center"):
                    with st.container():
                        st.text(describe(row))
                        st.caption(label(row))
                    status(row)
                    if row.get("run_dir"):
                        ref = _job_details_reference(row)
                        st.button("Monitor", key=prefix + "-monitor-" + ref, on_click=st.session_state.update,
                                  args=({widget_key: ref, selected_key: ref},))
                    open_results(row, row)


def _render_pipeline_run_progress(run_dir, snapshot):
    execution = read_json(run_dir / "graph_execution.json")
    if execution.get("comparison_status") == "partial":
        st.warning("Comparison partially completed: successful branches are available in Results. Failed branches and their errors are listed below.")
    shared_progress = execution.get('shared_campaign')
    if isinstance(shared_progress, dict):
        # Overall progress is shown above the canvas. Keep the breakdown here.
        from .pipeline_monitor import campaign_diagnostics

        st.caption(campaign_diagnostics(shared_progress))
        if shared_progress.get('per_generator'):
            st.dataframe([
                {'Generator branch': branch, **counts}
                for branch, counts in shared_progress['per_generator'].items()
            ], hide_index=True, width="stretch")
    batch_rows = []
    for node_id, step in execution.get('nodes', {}).items():
        for batch in step.get('batches', []):
            attempt = (batch.get('attempts') or [{}])[-1]
            batch_rows.append({'Step': node_id, 'Batch': batch.get('batch_id'), 'Status': batch.get('status'),
                'Worker': attempt.get('worker', batch.get('worker', '')),
                'GPU': str((attempt.get('allocation') or {}).get('gpu_device', '')),
                'Completed inputs': batch.get('completed_units') or 0, 'Total inputs': batch.get('unit_count') or 0,
                'Retries': max(0, len(batch.get('attempts', []))-1), 'Detail': batch.get('error') or batch.get('wait_reason', '')})
    queued_steps = sum(step.get('status') in {'queued', 'pending'} for step in execution.get('nodes', {}).values())
    queued_chunks = sum(batch['Status'] in {'queued', 'pending', 'retrying', 'submitting'} for batch in batch_rows)
    st.caption(f'Queued/pending stages: {queued_steps} · Queued/pending processing jobs: {queued_chunks}')
    if batch_rows:
        completed = sum(b['Completed inputs'] for b in batch_rows)
        total = sum(b['Total inputs'] for b in batch_rows)
        st.progress(min(1.0, max(0.0, completed / total)) if total else 0, text=f'{completed}/{total} batch inputs completed')
        st.dataframe(batch_rows, hide_index=True, width="stretch")
    if execution.get("nodes"):
        st.dataframe([{"Step": next((n["data"]["label"] for n in snapshot.get("nodes", []) if n["id"]==nid),nid), "Status": state.get("status"), "Job":state.get("job_code", ""), "Candidates":state.get("candidate_count"),
            **{key: state.get('native_execution', {}).get(key) for key in ('collection_chunks', 'native_invocations', 'docker_processes', 'gpu_allocation_events', 'gpu_slots', 'prediction_outputs')},
            "Detail":state.get("error", "")} for nid,state in execution["nodes"].items()], hide_index=True, width="stretch")
        stage_rows = [{'Step': nid, 'Stage count': name, 'Count': count} for nid, step in execution['nodes'].items()
                      for name, count in step.get('stage_counts', {}).items()]
        if stage_rows:
            st.dataframe(stage_rows, hide_index=True, width="stretch")
