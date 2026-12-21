"""Frozen Database selections passed to the existing tool input pages."""
from __future__ import annotations
import hashlib
import uuid

from mn_molecular_design_studio.md_repetition import MD_WORKFLOWS


def freeze_protein_selection(database, user, ids, project_id, *, name="Database selection", memberships=None):
    from pathlib import Path
    import shutil
    from mn_molecular_design_studio.auth import require_project_access
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import create_job, finish_job, write_json
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import write_candidates
    from mn_molecular_design_studio.workspace import mark_studio_job
    require_project_access(user, project_id)
    if memberships is None:
        records = database.list_molecules(user, molecule_ids=ids, limit=100_000)["items"]
    else:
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
        records = [scoped[identifier] for identifier in ids]
    by_id = {row["id"]: row for row in records}
    if set(ids) != set(by_id):
        raise PermissionError("Some selected molecules are inaccessible.")
    if any(not any(component["type"] == "protein" for component in row["components"]) for row in records):
        raise ValueError("A protein pipeline selection must contain protein molecules or complexes.")
    job = create_job("molecule-selections", "molecule_selection", "database_selection", {},
                     {"job_name": name, "molecule_ids": ids, "selection_type": "protein_candidates/v1"})
    candidates = []
    for identifier in ids:
        record = by_id[identifier]
        proteins = [row for row in record["components"] if row["type"] == "protein"]
        lead = next((row for row in proteins if row.get("role") in {"lead", "binder"}), proteins[0])
        structures = [row for row in record["structures"] if row["format"] in {"pdb", "ent", "cif", "mmcif"}]
        path = None
        if structures:
            source = database.structure_file(user, structures[0]["id"])
            path = job.run_dir / "artifacts/structures" / (identifier + source.suffix)
            path.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, path)
        candidates.append({"candidate_id": identifier, "source_tool": "database_selection", "stage": "generation.backbone_sequence",
                           "binder_sequence": lead["sequence"], "binder_chains": [lead["chain"]],
                           "target_chains": [row["chain"] for row in record["components"] if row["chain"] != lead["chain"]],
                           "complex_pdb": str(path) if path else None, "binder_pdb": str(path) if path and len(record["components"]) == 1 else None,
                           "metrics": {"library_selection": True}, "raw_metadata": {
                               "studio_molecule_id": identifier, "name": record["name"],
                               "metadata": record.get("metadata") or {}, "components": record["components"],
                           },
                           "parents": [{"molecule_id": identifier}]})
    write_json(job.run_dir / "selection_snapshot.json", {"schema_version": 1, "owner_id": user["id"], "project_id": project_id,
               "molecule_ids": ids, "molecules": [{"id": row["id"], "name": row["name"],
                                                     "metadata": row.get("metadata") or {},
                                                     "components": row["components"]} for row in records]})
    write_candidates(job.run_dir, "database_selection", candidates)
    finish_job(job.run_dir, True, {"outputs": {"selection": "selection_snapshot.json"}, "metrics": {"molecule_count": len(ids)}})
    mark_studio_job({"run_dir": str(job.run_dir)}, project_id=project_id, owner_id=user["id"])
    return job.run_dir


def freeze_ligand_selection(database, user, ids, project_id, *, structures=None):
    """Stage selected poses with their verified receptors as one Results source."""
    from pathlib import Path
    import shutil

    from rdkit import Chem

    from mn_molecular_design_studio.auth import require_project_access
    from mn_molecular_design_studio.bound_docking import is_bound_pose, pose_molecule
    from mn_molecular_design_studio.data_browser import saved_receptor_file
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import write_candidates
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import create_job, finish_job, write_json
    from mn_molecular_design_studio.evaluations import file_digest
    from mn_molecular_design_studio.workspace import mark_studio_job

    database = getattr(database, "database", database)
    require_project_access(user, project_id)
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("Select one or more distinct molecules.")
    rows = database.list_molecules(user, molecule_ids=ids, limit=len(ids), collection="all")["items"]
    if {row["id"] for row in rows} != set(ids):
        raise PermissionError("Some selected molecules are inaccessible.")
    sources = []
    for row in rows:
        selected = (structures or {}).get(row["id"])
        if selected == "":
            raise ValueError(f"Select one saved pose for {row['name']} before opening the analysis.")
        choices = [item for item in row["structures"] if (not selected or item["id"] == selected)
                   and (is_bound_pose(item) or item["format"] in {"pdb", "ent", "cif", "mmcif"})]
        ligands = [item for item in row["components"] if item.get("type") == "small_molecule" and item.get("smiles")]
        proteins = [item for item in row["components"] if item.get("type") == "protein"]
        if len(choices) != 1 or len(ligands) != 1:
            raise ValueError(f"{row['name']} needs one exact saved pose and one ligand with a recorded chemical graph.")
        structure, ligand = choices[0], ligands[0]
        path = database.structure_file(user, structure["id"], materialize=True)
        receptor = saved_receptor_file(database, user, structure) if not proteins and is_bound_pose(structure) else None
        if receptor is None and not proteins:
            raise ValueError(f"{row['name']} needs saved receptor coordinates.")
        pose_smiles = ligand["smiles"]
        if receptor and path.suffix.casefold() == ".pdbqt":
            from mn_molecular_design_studio.engine.workflow_engine.workflows.quality_ligands import prepared_pdbqt_smiles

            pose_smiles = prepared_pdbqt_smiles(path, pose_smiles)
        pose = pose_molecule(path, structure["context"], pose_smiles) if receptor else None
        sources.append((row, structure, ligand, path, receptor, pose, pose_smiles))
    job = create_job("molecule-selections", "molecule_selection", "database_selection", {},
                     {"job_name": "Saved ligand poses", "molecule_ids": ids, "selection_type": "ligand_poses/v1"})
    staged = job.run_dir / "artifacts/structures"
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
    write_json(job.run_dir / "selection_snapshot.json", {"schema_version": 1, "owner_id": user["id"],
        "project_id": project_id, "molecule_ids": ids, "selection_type": "ligand_poses/v1"})
    write_candidates(job.run_dir, "database_selection", candidates)
    finish_job(job.run_dir, True, {"outputs": {"selection": "selection_snapshot.json"},
                                 "metrics": {"molecule_count": len(ids)}})
    mark_studio_job({"run_dir": str(job.run_dir)}, project_id=project_id, owner_id=user["id"])
    return job.run_dir


def open_in_pipeline(database, user, ids, project_id, *, ligand_poses=False, structures=None):
    import streamlit as st
    from mn_molecular_design_studio import pipeline_graph
    source = (freeze_ligand_selection(database, user, ids, project_id, structures=structures) if ligand_poses
              else freeze_protein_selection(database, user, ids, project_id))
    title = "Saved ligand poses" if ligand_poses else "Database selection"
    graph = {"schema_version": pipeline_graph.SCHEMA, "id": uuid.uuid4().hex, "name": title, "nodes": [
        {"id": "database-input", "type": "studio", "position": {"x": 100, "y": 100}, "data": {"kind": "molecule_source", "label": title, "params": {"source_run_dir": str(source)}}},
        {"id": "database-results", "type": "studio", "position": {"x": 600, "y": 100}, "data": {"kind": "results", "label": "Results", "params": {}}}],
        "edges": [{"id": "database-edge", "source": "database-input", "sourceHandle": "out", "target": "database-results", "targetHandle": "in"}],
        "viewport": {"x": 0, "y": 0, "zoom": 1}}
    prefix = f"visual-pipeline-{project_id}"
    st.session_state[prefix + "-graph"] = pipeline_graph.clean_graph(graph)
    st.session_state[prefix + "-reset"] = uuid.uuid4().hex
    st.session_state[prefix + "-name"] = title
    st.session_state[prefix + "-view"] = "editor"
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
        open_bound_pose_in_md(database, user, ids[0], workflow, project_id)
        return
    rows = database.molecules_by_ids(user, ids)
    if workflow == "pipeline":
        open_in_pipeline(database, user, ids, project_id)
        return
    if workflow == "ligand-pose-pipeline":
        open_in_pipeline(database, user, ids, project_id, ligand_poses=True, structures=structures)
        return
    from mn_molecular_design_studio.quality_tools import WORKFLOWS as quality_workflows
    if workflow in quality_workflows:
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
            else freeze_protein_selection(database, user, ids, project_id)
        )
        reference = source.parent.name + "/" + source.name
        st.session_state["quality-source-selection-" + workflow] = {"reference": reference, "label": f"Database selection · {len(ids)} molecules", "row": {"run_dir": str(source)}}
        st.session_state[f"analysis-source-job-{workflow}-{project_id}"] = reference
        st.session_state.setdefault("project-pending-selection", {})[f"workflow-{workflow}-project-id"] = project_id
        st.session_state["selected_workflow"] = workflow
        st.session_state["page"] = "Workflow setup"
        return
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
            record = database.list_molecules(user, molecule_ids=ids)["items"][0]
            structure = next((row for row in record["structures"] if row["format"] in {"pdb", "ent", "cif", "mmcif"}), None)
            if structure is None:
                raise ValueError("This molecule has no receptor structure usable by the selected tool.")
            receptor_id = structure["id"]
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
    prepared = prepare_bound_inputs(database, user, molecule_id, structure_id=structure_id)
    st.session_state["database-pending-md-selection"] = {**prepared, "workflow": workflow, "project_id": project_id}
    st.session_state.setdefault("project-pending-selection", {})[f"ligand-tool-{workflow}-project-id"] = project_id
    st.session_state["selected_workflow"] = workflow
    st.session_state.pop("selected_workflow_engine", None)
    st.session_state["page"] = "Workflow setup"
