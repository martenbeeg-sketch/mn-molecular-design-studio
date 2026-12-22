"""Frozen Database selections passed to the existing tool input pages."""
from __future__ import annotations
from pathlib import Path
import hashlib
import uuid

from . import selection_inputs

from mn_molecular_design_studio.md_repetition import MD_WORKFLOWS


def _records(database, user, ids, structures):
    # A browser result can have multiple models. Its default evaluation or
    # most recent group need not be the one selected in the viewer.
    if structures is None or getattr(database, "input_only", False):
        return database.list_molecules(user, molecule_ids=ids, limit=len(ids), collection="all")["items"]
    import json
    records = database.molecules_by_ids(user, ids)
    with database.connection() as connection:
        files = database.selection_structures(connection, user, [sid for sid in structures.values() if sid])
    for row in records:
        file = files.get(structures.get(row["id"]))
        if file and file["molecule_id"] != row["id"]:
            raise ValueError("This structure no longer matches the selected molecule.")
        row["structures"] = [{**file, "context": json.loads(file["context"])}] if file else []
    return records


def _structure(record, structures, *, required=False):
    """None in an explicit selection means the user deselected coordinates."""
    identifier = record["id"]
    requested = structures.get(identifier) if structures is not None else None
    files = [row for row in (record.get("representations") or record["structures"]) if row["format"] in {"pdb", "ent", "cif", "mmcif"}]
    if structures is not None and requested is None:
        files = []
    elif requested:
        files = [row for row in files if row["id"] == requested]
    if requested == "" or len(files) > 1:
        raise ValueError(f"Choose one structure version for {record['name']} before continuing.")
    if not files and (required or requested):
        raise ValueError(f"Choose an available PDB or mmCIF structure for {record['name']}.")
    return files[0] if files else None


def selected_members(database, user, ids, project_id, memberships):
    from collections import defaultdict
    from mn_molecular_design_studio import datasets

    groups = {g["id"]: g for g in datasets.catalog(database, user)
              if datasets.in_scope(g, user, project_id)}
    members = defaultdict(list)
    for identifier in ids:
        group_id = memberships.get(identifier)
        if group_id not in groups:
            raise PermissionError("A selected dataset is no longer available.")
        members[group_id].append(identifier)
    scoped = {}
    for group_id, identifiers in members.items():
        view = datasets.DatasetView(database, group_id, saved_results=groups[group_id]["source_kind"] == "results")
        scoped.update({row["id"]: row for row in view.molecules_by_ids(user, identifiers)})
    return [scoped[identifier] for identifier in ids]


def freeze_protein_selection(database, user, ids, project_id, *, name="Database selection", memberships=None, structures=None):
    import shutil
    from mn_molecular_design_studio.auth import require_project_access
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import write_json
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import write_candidates
    require_project_access(user, project_id)
    if memberships is None:
        records = _records(database, user, ids, structures)
    else:
        records = selected_members(database, user, ids, project_id, memberships)
    by_id = {row["id"]: row for row in records}
    if set(ids) != set(by_id):
        raise PermissionError("Some selected molecules are inaccessible.")
    if any(not any(component["type"] == "protein" for component in row["components"]) for row in records):
        raise ValueError("A protein pipeline selection must contain protein molecules or complexes.")
    with selection_inputs.stage(user, project_id, name) as directory:
        candidates = []
        for identifier in ids:
            record = by_id[identifier]
            proteins = [row for row in record["components"] if row["type"] == "protein"]
            lead = next((row for row in proteins if row.get("role") in {"lead", "binder"}), proteins[0])
            structure = _structure(record, structures)
            path = None
            if structure:
                source = database.structure_file(user, structure["id"], materialize=True)
                path = directory / "artifacts/structures" / (identifier + source.suffix)
                path.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(source, path)
            candidates.append({"candidate_id": identifier, "source_tool": "database_selection", "stage": "generation.backbone_sequence",
                               "binder_sequence": lead["sequence"], "binder_chains": [lead["chain"]],
                               "target_chains": [row["chain"] for row in record["components"] if row["chain"] != lead["chain"]],
                               "complex_pdb": str(path) if path else None, "binder_pdb": str(path) if path and len(record["components"]) == 1 else None,
                               "metrics": {"library_selection": True}, "raw_metadata": {
                                   "studio_molecule_id": identifier, "name": record["name"],
                                   "source_group_id": record.get("group_id") or getattr(database, "group_id", None),
                                   "structure_id": structure["id"] if structure else None,
                                   "metadata": record.get("metadata") or {}, "components": record["components"],
                               },
                               "parents": [{"molecule_id": identifier}]})
        write_json(directory / "selection_snapshot.json", {"schema_version": 1, "owner_id": user["id"], "project_id": project_id,
                   "molecule_ids": ids, "structure_ids": {c["candidate_id"]: c["raw_metadata"]["structure_id"] for c in candidates},
                   "molecules": [{"id": row["id"], "name": row["name"],
                                                         "metadata": row.get("metadata") or {},
                                                         "components": row["components"]} for row in records]})
        write_candidates(directory, "database_selection", candidates)
    return directory


def freeze_ligand_selection(database, user, ids, project_id, *, structures=None):
    """Stage the exact selected poses and their verified receptors privately."""
    import shutil

    from rdkit import Chem

    from mn_molecular_design_studio.auth import require_project_access
    from mn_molecular_design_studio.bound_docking import is_bound_pose, pose_molecule
    from mn_molecular_design_studio.data_browser import saved_receptor_file
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import write_candidates
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import write_json
    from mn_molecular_design_studio.evaluations import file_digest

    if structures is None:
        database = getattr(database, "database", database)
    require_project_access(user, project_id)
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("Select one or more distinct molecules.")
    rows = _records(database, user, ids, structures)
    if {row["id"] for row in rows} != set(ids):
        raise PermissionError("Some selected molecules are inaccessible.")
    sources = []
    for row in rows:
        selected = (structures or {}).get(row["id"])
        if structures is not None and not selected:
            raise ValueError(f"Select one saved pose for {row['name']} before opening the analysis.")
        choices = [item for item in (row.get("representations") or row["structures"]) if (not selected or item["id"] == selected)
                   and (is_bound_pose(item) or item["format"] in {"pdb", "ent", "cif", "mmcif"})]
        ligands = [item for item in row["components"] if item.get("type") == "small_molecule" and item.get("smiles")]
        proteins = [item for item in row["components"] if item.get("type") == "protein"]
        if len(choices) != 1 or len(ligands) != 1:
            raise ValueError(f"{row['name']} needs one exact saved pose and one ligand with a recorded chemical graph.")
        structure, ligand = choices[0], ligands[0]
        path = database.structure_file(user, structure["id"], materialize=True)
        receptor = saved_receptor_file(getattr(database, "database", database), user, structure) if not proteins and is_bound_pose(structure) else None
        if receptor is None and not proteins:
            raise ValueError(f"{row['name']} needs saved receptor coordinates.")
        pose_smiles = ligand["smiles"]
        if receptor and path.suffix.casefold() == ".pdbqt":
            from mn_molecular_design_studio.engine.workflow_engine.workflows.quality_ligands import prepared_pdbqt_smiles

            pose_smiles = prepared_pdbqt_smiles(path, pose_smiles)
        pose = pose_molecule(path, structure["context"], pose_smiles) if receptor else None
        sources.append((row, structure, ligand, path, receptor, pose, pose_smiles))
    with selection_inputs.stage(user, project_id, "Saved ligand poses") as directory:
        staged = directory / "artifacts/structures"
        staged.mkdir(parents=True)
        receptors = {}
        candidates = []
        for row, structure, ligand, path, receptor, pose, pose_smiles in sources:
            identifier = row["id"]
            target = None
            if receptor:
                receptor_digest = file_digest(receptor)
                if receptor_digest not in receptors:
                    target = staged / (receptor_digest + ".pdb")
                    shutil.copyfile(receptor, target)
                    receptors[receptor_digest] = target
                target = receptors[receptor_digest]
                local = staged / (identifier + ".sdf")
                with Chem.SDWriter(str(local)) as writer:
                    writer.write(pose)
            else:
                local = staged / (identifier + Path(path).suffix)
                shutil.copyfile(path, local)
            candidates.append({"candidate_id": identifier, "source_tool": "database_selection", "stage": "analysis",
                "complex_pdb": str(local), "target_pdb": str(target) if target else None,
                "raw_metadata": {"studio_molecule_id": identifier, "compound_id": identifier,
                    "compound_name": row["name"], "ligand_smiles": pose_smiles,
                    "source_ligand_smiles": ligand["smiles"],
                    "components": [{**item, "smiles": pose_smiles} if item is ligand else item for item in row["components"]],
                    "saved_pose": {"group_id": structure["group_id"], "structure_id": structure["id"],
                                   "structure_sha256": file_digest(path)}}})
        write_json(directory / "selection_snapshot.json", {"schema_version": 1, "owner_id": user["id"],
            "project_id": project_id, "molecule_ids": ids, "selection_type": "ligand_poses/v1"})
        write_candidates(directory, "database_selection", candidates)
    return directory


def pipeline_for_selection(database, user, ids, project_id, action, *, structures, versions=None):
    """Build the draft before navigating, so the caller can keep or fork its current canvas."""
    from . import auth, dataset_handoff_ui as handoff

    auth.require_project_access(user, project_id)
    if action == "compounds-input":
        snapshot = database.compound_snapshot(user, ids, name="Selected compounds", project_id=project_id)
        return handoff.input_graph("Selected compounds", [
            ("compound_set_input", {"compound_set_file": snapshot["path"]}, None)])
    if action == "structure-input":
        if versions is None:
            rows = _records(database, user, ids, structures)
            versions = {row["id"]: [_structure(row, structures, required=True)] for row in rows}
        if set(versions) != set(ids) or not all(versions.values()):
            raise ValueError("Choose structures for every selected molecule.")
        files = [{"structure_id": f["id"], "molecule_id": mid} for mid in ids for f in versions[mid]]
        return handoff.pipeline_inputs(database, user, project_id, "Selected structures", {"structure": files})
    if action == "sequence-input":
        records = [{"name": row["name"], "sequence": ":".join(
            c["sequence"] for c in row["components"] if c["type"] == "protein")}
            for row in database.molecules_by_ids(user, ids)]
        return handoff.pipeline_inputs(database, user, project_id, "Selected sequences", {"protein": records})
    if action not in {"pipeline", "ligand-pose-pipeline"}:
        raise ValueError("Choose a compatible pipeline input.")
    ligand_poses = action == "ligand-pose-pipeline"
    from mn_molecular_design_studio import pipeline_graph
    source = (freeze_ligand_selection(database, user, ids, project_id, structures=structures) if ligand_poses
              else freeze_protein_selection(database, user, ids, project_id, structures=structures))
    title = "Saved ligand poses" if ligand_poses else "Database selection"
    graph = {"schema_version": pipeline_graph.SCHEMA, "id": uuid.uuid4().hex, "name": title, "nodes": [
        {"id": "database-input", "type": "studio", "position": {"x": 100, "y": 100}, "data": {"kind": "molecule_source", "label": title, "params": {"source_run_dir": str(source)}}},
        {"id": "database-results", "type": "studio", "position": {"x": 600, "y": 100}, "data": {"kind": "results", "label": "Results", "params": {}}}],
        "edges": [{"id": "database-edge", "source": "database-input", "sourceHandle": "out", "target": "database-results", "targetHandle": "in"}],
        "viewport": {"x": 0, "y": 0, "zoom": 1}}
    return pipeline_graph.clean_graph(graph)


def queue_pipeline(project_id, graph):
    import streamlit as st
    st.session_state.pop("visual-pipeline-shared-template-open", None)
    st.session_state["pipeline-pending-draft"] = {"project_id": project_id, "graph": graph}
    st.session_state.setdefault("project-pending-selection", {})["visual-pipeline-project-id"] = project_id
    st.session_state["pipeline-workspace-view"] = "Node canvas"
    st.session_state["page"] = "Pipelines"


def editor_model(record):
    from mn_molecular_design_studio.cofolding_input import default_model
    model = default_model()
    model["compound_name"] = str(record.get("name") or "")
    model["compound_id"] = str((record.get("metadata") or {}).get("compound_id") or record.get("name") or "")
    model["cards"] = []
    for index, component in enumerate(record["components"], 1):
        ligand = component["type"] == "small_molecule"
        model["cards"].append({"id": index, "kind": "ligand" if ligand else component["type"],
                               "mode": "smiles" if component.get("smiles") else "ccd",
                               "value": component.get("sequence") or component.get("smiles") or component.get("ccd"),
                               "copies": 1, "modifications": [], "editing": False})
    return model


def set_editor_selection(prefix, record):
    set_editor_model(prefix, editor_model(record))


def set_editor_model(prefix, model):
    """Refresh the editor component after an explicit selection from outside the iframe."""
    import streamlit as st
    for key in list(st.session_state):
        if key == prefix + "-editor" or key.startswith(prefix + "-editor-library-"):
            st.session_state.pop(key, None)
    st.session_state[prefix + "-editor-model"] = model
    st.session_state[prefix + "-library-epoch"] = st.session_state.get(prefix + "-library-epoch", 0) + 1


def _analysis_candidate_map(database, user, ids):
    """Map a selected Database cohort to source runs that contain every molecule."""
    records = database.list_molecules(
        user, molecule_ids=ids, limit=max(1, len(ids)), collection="all"
    )["items"]
    molecule_ids = {str(value) for value in ids}
    candidates_by_run: dict[str, set[str]] = {}
    molecules_by_run: dict[str, set[str]] = {}
    for record in records:
        molecule_id = str(record["id"])
        for source in record.get("sources") or []:
            task_group = str(source.get("task_group") or "").strip()
            run_id = str(source.get("run_id") or "").strip()
            candidate_id = str(source.get("candidate_id") or "").strip()
            if not task_group or not run_id or not candidate_id:
                continue
            reference = f"{task_group}/{run_id}"
            candidates_by_run.setdefault(reference, set()).add(candidate_id)
            molecules_by_run.setdefault(reference, set()).add(molecule_id)
    # A single source job is the scheduler's affinity unit. Only offer a
    # candidate subset when that one run accounts for the complete selection.
    return {
        reference: sorted(candidates_by_run[reference])
        for reference, molecule_set in molecules_by_run.items()
        if molecule_set == molecule_ids
    }


def open_in_tool(database, user, ids, workflow, project_id, *, structures=None, receptor_id=None):
    import streamlit as st
    from mn_molecular_design_studio.auth import require_project_access
    require_project_access(user, project_id)
    if workflow in MD_WORKFLOWS:
        if len(ids) != 1:
            raise ValueError("Select one bound docking pose for MD.")
        sid = (structures or {}).get(ids[0])
        if structures is not None and not sid:
            raise ValueError("Choose exactly one saved pose before continuing.")
        open_bound_pose_in_md(database, user, ids[0], workflow, project_id, structure_id=sid)
        return
    if workflow in {"compounds-input", "structure-input", "sequence-input", "pipeline", "ligand-pose-pipeline"}:
        graph = pipeline_for_selection(database, user, ids, project_id, workflow, structures=structures)
        queue_pipeline(project_id, graph)
        return
    from mn_molecular_design_studio.quality_tools import WORKFLOWS as quality_workflows
    if workflow in quality_workflows:
        if quality_workflows[workflow]["kind"] == "sequence":
            structures = dict.fromkeys(ids)
        if workflow == "analysis.ipsae":
            candidate_map = _analysis_candidate_map(database, user, ids)
            suffix = f"{workflow}-{project_id}"
            st.session_state["analysis-source-candidate-map-" + suffix] = candidate_map
            st.session_state["analysis-source-selection-from-database-" + suffix] = {
                "molecule_count": len(ids),
                "source_count": len(candidate_map),
            }
            st.session_state["analysis-source-job-prefill-" + suffix] = True
            if not candidate_map:
                st.session_state.pop("analysis-source-job-" + suffix, None)
            st.session_state.setdefault("project-pending-selection", {})[f"workflow-{workflow}-project-id"] = project_id
            st.session_state["selected_workflow"] = workflow
            st.session_state["page"] = "Workflow setup"
            return
        source = (
            freeze_ligand_selection(database, user, ids, project_id, structures=structures)
            if quality_workflows[workflow]["kind"] == "ligand"
            else freeze_protein_selection(database, user, ids, project_id, structures=structures)
        )
        reference = source.parent.name + "/" + source.name
        label = f"Database selection · {len(ids):,} {'molecule' if len(ids) == 1 else 'molecules'}"
        st.session_state["quality-source-selection-" + workflow] = {
            "reference": reference, "label": label, "row": {"run_dir": str(source), "candidate_count": len(ids)}}
        st.session_state[f"analysis-source-job-{workflow}-{project_id}"] = reference
        st.session_state.setdefault("project-pending-selection", {})[f"workflow-{workflow}-project-id"] = project_id
        st.session_state["selected_workflow"] = workflow
        st.session_state["page"] = "Workflow setup"
        return
    rows = (_records(database, user, ids, structures) if workflow.endswith(":receptor")
            else database.molecules_by_ids(user, ids))
    if workflow == "boltz2":
        if all(len(row["components"]) == 1 and row["components"][0].get("smiles") for row in rows):
            key = f"design-validation-boltz2-{project_id}"
            st.session_state[key + "-kind"] = "Compound collection"
            st.session_state[key + "-collection-selected"] = database.compound_snapshot(user, ids, name="Database selection", project_id=project_id)
        elif len(rows) == 1:
            st.session_state[f"design-validation-boltz2-{project_id}-kind"] = "New molecular inputs"
            set_editor_selection("optimized-boltz2-1", rows[0])
        else:
            key = f"design-validation-boltz2-{project_id}"
            st.session_state[key + "-kind"] = "Database molecules"
            for suffix in ("picked", "draft"):
                st.session_state.pop(key + "-collection-library-dataset-" + suffix, None)
            st.session_state[key + "-collection-molecules"] = rows
        st.session_state["selected_workflow"] = "refolding.optimized_prediction"
        st.session_state["selected_workflow_engine"] = "boltz2"
        st.session_state.setdefault("project-pending-selection", {})["optimized-prediction-boltz2-project-id"] = project_id
    else:
        receptor = workflow.endswith(":receptor")
        workflow = workflow.removesuffix(":receptor")
        state = {}
        if receptor:
            if len(rows) != 1:
                raise ValueError("Choose a single receptor.")
            receptor_id = _structure(rows[0], structures, required=True)["id"]
        if receptor_id:
            state["vina-target-path"] = str(database.structure_file(user, receptor_id, materialize=True))
        if not receptor:
            selection = database.compound_snapshot(user, ids, name="Database selection", project_id=project_id)
            selection["group_id"] = "selection:" + hashlib.sha256(selection["path"].encode()).hexdigest()[:24]
            selection["source_path"] = selection["path"]
            st.session_state["database-pending-compound-selection"] = selection
            state.update({"vina-compound-input": selection, "vina-ligand-format": "Database compound set",
                          "ligand-tool-compound-set-ligand.docking.vina": selection["group_id"]})
            st.session_state["ligand-tool-compound-set-" + workflow] = selection["group_id"]
        if workflow.startswith("ligand.docking."):
            from mn_molecular_design_studio import docking_preparations
            record = docking_preparations.save(user["id"], project_id, workflow, str(uuid.uuid4()), state)
            picker = "docking-preparation-choice-" + hashlib.sha256(f"{user['id']}:{project_id}:{workflow}".encode()).hexdigest()[:16]
            st.session_state[picker] = record["id"]
        st.session_state["selected_workflow"] = workflow
        st.session_state.pop("selected_workflow_engine", None)
        st.session_state.setdefault("project-pending-selection", {})[f"ligand-tool-{workflow}-project-id"] = project_id
    st.session_state.pop("selected_workflow_group", None)
    st.session_state["page"] = "Workflow setup"


def open_bound_pose_in_md(database, user, molecule_id, workflow, project_id, *, structure_id=None):
    import streamlit as st
    from mn_molecular_design_studio.auth import require_project_access
    from mn_molecular_design_studio.bound_docking import prepare_bound_inputs
    if workflow not in MD_WORKFLOWS:
        raise ValueError("Choose OpenMM or GROMACS for bound-pose MD.")
    require_project_access(user, project_id)
    if structure_id and getattr(database, "input_only", False):
        database.structure_file(user, structure_id)
    prepared = prepare_bound_inputs(getattr(database, "database", database), user, molecule_id, structure_id=structure_id)
    st.session_state["database-pending-md-selection"] = {**prepared, "workflow": workflow, "project_id": project_id}
    st.session_state.setdefault("project-pending-selection", {})[f"ligand-tool-{workflow}-project-id"] = project_id
    st.session_state["selected_workflow"] = workflow
    st.session_state.pop("selected_workflow_engine", None)
    st.session_state["page"] = "Workflow setup"
