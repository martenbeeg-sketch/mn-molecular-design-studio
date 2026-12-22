"""Read-only navigation across exact molecular contents and recorded run lineage."""
from __future__ import annotations

import hashlib
import json
import socket
from functools import lru_cache
from pathlib import PurePosixPath

from mn_molecular_design_studio.database_browser_labels import descriptive_target_name, readable_name
from mn_molecular_design_studio.md_browser import MD_FIELDS


_MEMBER_FIELDS = ("dataset_input", "design_target_molecule_id", "target_molecule_id", "design_target_name", "target_name",
                  "studio_naming", "native_candidate_id",
                  "target_identity_type", "output_kind", "source_to_prediction_components", "protein_chains",
                  "target_chains", "binder_chains", "source_stage", "stage", "source_tool", "workflow_role",
                  "generator_engine", "prediction_engine", "acceptance_status", "validation_acceptance.status",
                  "validation_acceptance.policy", "distributed_campaign.validated_acceptance", "distributed_campaign.validation_required",
                  "distributed_campaign.campaign_id")
_SOURCE_FIELDS = ("target_molecule_id", "target_id", "design_target_molecule_id", "run_id", "task_group", "run_dir",
                  "target_pdb_id",
                  "target_receptor",
                  "_replica_node", "source_node", "source_node_id", "workstation", "source_workstation", "tool",
                  "source_tool", "studio_run_id", "organizer_node_id", "pipeline_parent_node_id",
                  "campaign_id", "campaign_name", "parent_campaign_run_dir", "pipeline_parent_run_dir",
                  "input_role", "collection_kind", "candidate_id", "target_name", "design_target_name", "status")
_TARGET_INPUT_ROLES = {"target", "receptor", "modeled_target", "sequence_defined_target", "target_ligand"}
_OBSERVATION_FIELDS = (*_SOURCE_FIELDS, "source_molecule_id", "source_structure_id", "source_reference_kind",
    "source_structure_digest", "structure_digest", "content_sha256", "portable_sha256", "model_id", "model_index",
    "target_structure_digest", "target_artifact_sha256", "legacy_run_id", "row.replicate", "row.compound_id",
    "workflow_role", "workflow", "workflow_id", "generator_engine", "prediction_engine", "source_stage", "saved_selection", "pipeline_refold_input",
    "acceptance_decision", "acceptance_status", "acceptance_stage", "validation_acceptance", "distributed_campaign", "calculation_recorded",
    "candidate.candidate_id", "candidate.model_id", "candidate.stage", "candidate.source_tool",
    "candidate.raw_metadata.validation_acceptance", "candidate.raw_metadata.distributed_campaign",
    "candidate.raw_metadata.pipeline_refold_input", "candidate.raw_metadata.workflow_role",
    "candidate.raw_metadata.design_representation", "design_representation_role", *MD_FIELDS)


def _projection(column, fields):
    return "json_extract(" + column + "," + ",".join("'$." + field + "'" for field in fields) + ")"


def _expanded_projection(fields, values):
    result = {}
    for field, value in zip(fields, values):
        if value is None:
            continue
        target = result
        parts = field.split(".")
        for part in parts[:-1]:
            target = target.setdefault(part, {})
        target[parts[-1]] = value
    return result


def _component_identity(component):
    field = next((field for field in ("sequence", "smiles", "ccd") if component.get(field)), "")
    return (component["type"], field, component[field]) if field else None


def _member_roles(molecule, components, metadata):
    mapping = metadata.get("source_to_prediction_components") or {}
    declared = list(metadata.get("protein_chains") or [])
    for kind, role in (("target", "target"), ("designed_binder", "binder")):
        for entry in mapping.get(kind, []) if isinstance(mapping, dict) else []:
            if isinstance(entry, dict):
                declared.append({"chain": entry.get("prediction_chain"), "sequence": entry.get("prediction_sequence"), "role": role})
    for component in components:
        identity = _component_identity(component)
        if identity is None:
            continue
        roles = molecule["component_roles"].setdefault(identity, set())
        if component.get("role"):
            roles.add(str(component["role"]).casefold())
        for entry in declared:
            if not isinstance(entry, dict):
                continue
            if str(entry.get("chain") or entry.get("id") or "") == str(component.get("chain") or ""):
                if not entry.get("sequence") or entry["sequence"] == component.get("sequence"):
                    roles.add(str(entry.get("role") or "").casefold())
        for field, role in (("target_chains", "target"), ("binder_chains", "binder")):
            if isinstance(metadata.get(field), list) and component.get("chain") in metadata[field]:
                roles.add(role)
        if metadata.get("target_identity_type") and not metadata.get("output_kind"):
            roles.add("target")


def _is_input(index, molecule_id, group_id, context, table):
    if context.get("input_role") or context.get("collection_kind") == "inputs":
        return True
    if table == "molecule_observations":
        return False
    group = index["groups"][group_id]
    molecule = index["molecules"][molecule_id]
    return (molecule.get("target_record") and not molecule.get("output_record") or
            group.get("collection_kind") == "inputs" or
            group.get("import_method") == "tool_inputs" and not molecule.get("output_record"))


@lru_cache(maxsize=8192)
def _directory_reference(directory):
    path = PurePosixPath(directory)
    return path.parent.name, path.name


@lru_cache(maxsize=8192)
def _reference_key(reference):
    return _key(reference)


def _key(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _run_reference(provenance):
    run_id = str(provenance.get("run_id") or "")
    task_group = str(provenance.get("task_group") or "")
    directory = str(provenance.get("run_dir") or "")
    if directory:
        parent, name = _directory_reference(directory)
        if not run_id:
            run_id = name
        if not task_group and name == run_id:
            task_group = parent
    return task_group, run_id


def _campaign_reference(provenance, node, owner, project):
    node = str(provenance.get("organizer_node_id") or provenance.get("pipeline_parent_node_id") or node)
    for field in ("parent_campaign_run_dir", "pipeline_parent_run_dir"):
        if directory := str(provenance.get(field) or ""):
            path = PurePosixPath("/" + directory.removeprefix("runs:///")) if directory.startswith("runs:///") else PurePosixPath(directory)
            if path.is_absolute() and path.name and path.parent.name:
                return (node, path.parent.name, path.name, owner, project)
    if campaign_id := str(provenance.get("campaign_id") or ""):
        return (node, "campaign", campaign_id, owner, project)
    return None


def library_node(database):
    from .cluster import config
    from .runtime import app_home

    # Peers may keep the cluster journal outside the library's parent.
    # Mounted libraries must retain their own source identity.
    node_file = database.root.parent / "cluster/node-id"
    if database.root.resolve() == (app_home() / "database").resolve() and config.is_peer():
        node_file = config.home() / "node-id"
    return node_file.read_text().strip() if node_file.is_file() else "local"


def build_browser_index(database, user, *, project_id="", scope="all", methods=None,
                        collection="library", hide_smoke_test=True, include_related=False, hide_pipeline_batches=False):
    visible = database.groups(user, project_id=project_id, scope=scope, methods=methods,
                              collection=collection, hide_smoke_test=hide_smoke_test)
    accessible = database.groups(user, project_id=project_id, scope=scope, collection="all",
                                 hide_smoke_test=hide_smoke_test)
    groups = {row["id"]: row for row in accessible}
    visible_json = json.dumps([row["id"] for row in visible])
    accessible_json = json.dumps(list(groups))
    if not visible:
        return {"molecules": {}, "runs": {}, "groups": groups, "visible_ids": set(), "evidence_runs": {}}
    local_node = library_node(database)
    molecules = {}
    runs = {}
    visible_ids = set()
    evidence_runs = {}
    evidence_inputs = set()
    target_names = {}
    target_references = {}
    target_reference_names = {}
    unreferenced_targets = set()
    pdb_md_contexts = {}
    hostname = socket.gethostname().split(".")[0].casefold()
    group_references = {group_id: _run_reference(group["origin"]) for group_id, group in groups.items()}
    with database.connection() as connection:
        connection.execute("BEGIN")
        from mn_molecular_design_studio.entity_names import visible_records
        entity_names = visible_records(connection, groups, user)
        members = connection.execute(
            "SELECT m.id,m.components,m.created_at,mm.components AS member_components,mm.group_id,mm.name," +
            _projection("mm.metadata", _MEMBER_FIELDS) + " AS metadata_fields,"
            "mm.group_id IN (SELECT value FROM json_each(?)) AS visible FROM molecules m "
            "JOIN molecule_members mm ON mm.molecule_id=m.id "
            "WHERE mm.group_id IN (SELECT value FROM json_each(?)) " + ("" if include_related else "AND EXISTS "
            "(SELECT 1 FROM molecule_members selected WHERE selected.molecule_id=m.id "
            "AND selected.group_id IN (SELECT value FROM json_each(?))) ") +
            "ORDER BY m.id,mm.added_at DESC,mm.group_id",
            [visible_json, accessible_json, *([] if include_related else [visible_json])],
        ).fetchall()
        for row in members:
            molecule = molecules.setdefault(row["id"], {
                "id": row["id"], "name": row["name"], "names": set(),
                "components": json.loads(row["components"]), "created_at": row["created_at"],
                "group_ids": set(), "run_keys": set(), "linked_to": set(), "metadata_links": set(),
                "component_roles": {}, "component_roles_by_group": {}, "target_names": set(), "import_names": set(), "output_record": False,
                "target_record": False, "member_names": {},
                "metadata_links_by_group": {},
                "member_receipts": {}, "has_coordinates": False,
            })
            metadata = dict(zip(_MEMBER_FIELDS, json.loads(row["metadata_fields"])))
            if metadata.get("dataset_input") is True:
                molecule.setdefault("input_dataset_groups", set()).add(row["group_id"])
            receipt = {key: metadata[key] for key in ("source_stage", "stage", "source_tool", "workflow_role",
                       "generator_engine", "prediction_engine", "acceptance_status", "design_target_molecule_id") if metadata.get(key) is not None}
            for field in ("validation_acceptance", "distributed_campaign"):
                nested = {key.split(".", 1)[1]: value for key, value in metadata.items()
                          if key.startswith(field + ".") and value is not None}
                if nested:
                    receipt[field] = nested
            molecule["member_receipts"][row["group_id"]] = receipt
            group_roles = {"component_roles": {}}
            _member_roles(group_roles, json.loads(row["member_components"]), metadata)
            molecule["component_roles_by_group"][row["group_id"]] = group_roles["component_roles"]
            for identity, roles in group_roles["component_roles"].items():
                molecule["component_roles"].setdefault(identity, set()).update(roles)
            molecule["output_record"] |= bool(metadata.get("output_kind")) or groups[row["group_id"]].get("collection_kind") == "generated"
            molecule["target_record"] |= bool(metadata.get("target_identity_type")) and not metadata.get("output_kind")
            if (groups[row["group_id"]].get("collection_kind") == "generated"
                    and group_references[row["group_id"]][0] == "design" and len(molecule["components"]) == 1
                    and molecule["components"][0]["type"] != "small_molecule"):
                identity = _component_identity(molecule["components"][0])
                if identity and "target" not in molecule["component_roles"].get(identity, set()):
                    molecule["component_roles"].setdefault(identity, set()).add("binder")
                    group_roles["component_roles"].setdefault(identity, set()).add("binder")
            if metadata.get("target_identity_type"):
                molecule["target_names"].add(row["name"])
            if groups[row["group_id"]]["import_method"] in {"user_uploads", "agent_inputs"} and not metadata.get("output_kind"):
                molecule["import_names"].add(row["name"])
            molecule["names"].add(row["name"])
            naming = metadata.get("studio_naming") or {}
            molecule["names"].update(naming.get("native_names") or [])
            molecule["member_names"][row["group_id"]] = row["name"]
            molecule.setdefault("member_naming", {})[row["group_id"]] = {
                **naming, "native_candidate_id": metadata.get("native_candidate_id") or naming.get("native_candidate_id") or ""}
            molecule["group_ids"].add(row["group_id"])
            links = {value for value in (metadata["design_target_molecule_id"], metadata["target_molecule_id"])
                     if isinstance(value, str) and value}
            molecule["metadata_links"].update(links)
            molecule["metadata_links_by_group"][row["group_id"]] = links
            if isinstance(metadata.get("design_target_molecule_id"), str) and metadata.get("design_target_name"):
                target_names.setdefault(metadata["design_target_molecule_id"], set()).add(str(metadata["design_target_name"]))
            molecule["linked_to"].update(molecule["metadata_links"])
            if row["visible"]:
                visible_ids.add(row["id"])
        ids_json = json.dumps(list(molecules))
        projections = []
        for table, column, run_column, id_column in (("molecule_observations", "context", "run_id", "id"),
                                                    ("molecule_sources", "provenance", "NULL", "source_key"),
                                                    ("molecule_structures", "context", "NULL", "id")):
            projections.append((table, connection.execute(
                "SELECT " + id_column + " AS evidence_id,molecule_id,group_id," + run_column + " AS recorded_run_id,"
                + ("namespace" if table == "molecule_observations" else "NULL") + " AS evidence_namespace,"
                + _projection(column, _SOURCE_FIELDS) + " AS provenance_fields "
                "FROM " + table + " WHERE molecule_id IN (SELECT value FROM json_each(?)) "
                "AND group_id IN (SELECT value FROM json_each(?))", (ids_json, accessible_json),
            ).fetchall()))

    recorded_pairs = set()

    index = {"molecules": molecules, "groups": groups}

    def add_run(molecule_id, group_id, provenance, table="membership"):
        group = groups[group_id]
        origin = group["origin"]
        task_group, run_id = _run_reference(provenance)
        if not run_id:
            return
        origin_reference = group_references[group_id]
        if not task_group and origin_reference[1] == run_id:
            task_group = origin_reference[0]
        workstation = str(provenance.get("workstation") or provenance.get("source_workstation") or origin.get("workstation") or "")
        fallback_node = ("workstation:" + workstation.casefold() if workstation
                         and workstation.split(".")[0].casefold() != hostname
                         else local_node)
        node = str(provenance.get("_replica_node") or provenance.get("source_node") or provenance.get("source_node_id")
                   or origin.get("_replica_node") or origin.get("source_node") or fallback_node)
        reference = (node, task_group, run_id, group["owner_id"], group["project_id"])
        run_key = _reference_key(reference if task_group else (*reference, group_id))
        run = runs.setdefault(run_key, {
            "id": run_key, "reference": reference, "name": run_id, "run_id": run_id,
            "task_group": task_group, "node": node, "owner_id": group["owner_id"],
            "project_id": group["project_id"], "molecule_ids": set(), "group_ids": set(),
            "tools": set(), "workstations": set(), "campaign_references": set(),
            "campaign_names": set(), "updated_at": "",
            "output_molecule_ids": set(), "target_molecule_ids": set(),
        })
        run["molecule_ids"].add(molecule_id)
        run["group_ids"].add(group_id)
        molecule = molecules[molecule_id]
        logical = provenance.get("studio_run_id") or origin.get("studio_run_id")
        if isinstance(logical, str) and logical.strip():
            run.setdefault("logical_run_ids", set()).add(logical)
        if provenance.get("input_role") in _TARGET_INPUT_ROLES:
            for component in molecule["components"]:
                identity = _component_identity(component)
                if identity:
                    molecule["component_roles"].setdefault(identity, set()).add("target")
            molecule["target_names"].update(molecule["import_names"] or molecule["names"])
            if not any(roles & {"binder", "designed_binder", "design"} for roles in molecule["component_roles"].values()):
                molecule["target_record"] = True
            run["target_molecule_ids"].add(molecule_id)
        elif not _is_input(index, molecule_id, group_id, provenance, table):
            run["output_molecule_ids"].add(molecule_id)
            if (task_group == "design" and provenance.get("candidate_id") and len(molecule["components"]) == 1
                    and molecule["components"][0]["type"] != "small_molecule"):
                identity = _component_identity(molecule["components"][0])
                if identity:
                    molecule["component_roles"].setdefault(identity, set()).add("binder")
                    molecule["component_roles_by_group"][group_id].setdefault(identity, set()).add("binder")
        run["updated_at"] = max(run["updated_at"], group.get("updated_at") or "")
        if tool := str(provenance.get("tool") or provenance.get("source_tool") or ""):
            run["tools"].add(tool)
        run["workstations"].add(workstation or node)
        if task_group == "analysis" and table == "molecule_observations":
            # A single imported evaluation may contain observations from several workers.
            directory = str(provenance.get("run_dir") or "")
            station = provenance.get("workstation") or provenance.get("source_workstation")
            receipt = (_reference_key((str(station), directory)) if station and directory
                       and _directory_reference(directory)[1] == run_id else None)
            run.setdefault("analysis_receipts", set()).add(receipt)
        lineage_sources = [provenance]
        if origin_reference == (task_group, run_id):
            lineage_sources.append(origin)
            if group.get("collection_kind") not in {"evaluation", "inputs"}:
                run["name"] = min(run["name"], group["name"]) if run["name"] != run_id else group["name"]
        for source in lineage_sources:
            if campaign := _campaign_reference(source, node, group["owner_id"], group["project_id"]):
                run["campaign_references"].add(campaign)
                if source.get("organizer_node_id") or source.get("pipeline_parent_node_id"):
                    run["explicit_organizer"] = True
                if name := str(source.get("campaign_name") or ""):
                    run["campaign_names"].add(name)
        molecules[molecule_id]["run_keys"].add(run_key)
        recorded_pairs.add((molecule_id, group_id))
        return run_key

    for table, rows in projections:
        for row in rows:
            if table == "molecule_structures":
                molecules[row["molecule_id"]]["has_coordinates"] = True
            values = json.loads(row["provenance_fields"])
            provenance = dict(zip(_SOURCE_FIELDS, values))
            provenance["run_id"] = row["recorded_run_id"] or provenance["run_id"]
            evidence_runs[(table, row["evidence_id"])] = add_run(row["molecule_id"], row["group_id"], provenance, table)
            pdb = str(provenance.get("target_pdb_id") or "").upper()
            if pdb and str(row["evidence_namespace"] or "").startswith("md.") and row["molecule_id"] in visible_ids:
                reference = pdb_md_contexts.setdefault(pdb, {"molecule_ids": set(), "group_ids": set(), "run_keys": set()})
                reference["molecule_ids"].add(row["molecule_id"])
                reference["group_ids"].add(row["group_id"])
                reference["run_keys"].add(evidence_runs[(table, row["evidence_id"])])
            if _is_input(index, row["molecule_id"], row["group_id"], provenance, table):
                evidence_inputs.add((table, row["evidence_id"]))
            molecules[row["molecule_id"]]["linked_to"].update(value for value in
                (provenance["target_molecule_id"], provenance["target_id"], provenance["design_target_molecule_id"])
                if isinstance(value, str) and value in molecules)
            target = provenance.get("target_molecule_id") or provenance.get("target_id")
            pdb = provenance.get("target_pdb_id")
            if isinstance(target, str) and target in molecules and isinstance(pdb, str) and len(pdb) == 4 and pdb.isalnum():
                target_references.setdefault(target, set()).add(pdb.upper())
                if isinstance(provenance.get("target_receptor"), str) and provenance["target_receptor"]:
                    target_reference_names.setdefault(pdb.upper(), set()).add(provenance["target_receptor"])
            elif (table == "molecule_observations" and isinstance(target, str) and target in molecules and not pdb
                    and groups[row["group_id"]].get("collection_kind") not in {"inputs", "intermediate"}):
                unreferenced_targets.add(target)
    for molecule_id, molecule in molecules.items():
        for group_id in sorted(molecule["group_ids"]):
            group = groups[group_id]
            if ((molecule_id, group_id) in recorded_pairs or group.get("collection_kind") in {"evaluation", "inputs"}
                    or group.get("import_method") == "tool_inputs"):
                continue
            origin = group["origin"]
            evidence_runs[("membership", molecule_id, group_id)] = add_run(molecule_id, group_id, origin.get("source_run") or origin)
    referenced_targets = set().union(*(molecule["linked_to"] for molecule in molecules.values())) if molecules else set()
    for molecule_id, molecule in molecules.items():
        molecule["target_names"].update(target_names.get(molecule_id, set()))
        if molecule_id in referenced_targets and len(molecule["components"]) == 1:
            identity = _component_identity(molecule["components"][0])
            if identity and not molecule["component_roles"].get(identity, set()) & {"binder", "designed_binder", "design"}:
                molecule["component_roles"].setdefault(identity, set()).add("target")
                molecule["target_record"] = True
                molecule["target_names"].update(molecule["import_names"])
    index = {"molecules": molecules, "runs": runs, "groups": groups, "local_node": local_node,
            "visible_ids": visible_ids, "evidence_runs": evidence_runs, "evidence_inputs": evidence_inputs,
            "entity_names": entity_names}
    index["target_references"] = target_references
    index["target_reference_names"] = target_reference_names
    index["unreferenced_targets"] = unreferenced_targets
    index["pdb_md_contexts"] = pdb_md_contexts
    if hide_pipeline_batches and runs:
        from mn_molecular_design_studio.cluster.transport import ClusterUnavailable
        from mn_molecular_design_studio.logical_runs import pipeline_batch_references, recorded_pipeline_batch_references

        scopes = {(row["owner_id"], row["project_id"]) for row in runs.values()}
        batches = recorded_pipeline_batch_references(database, scopes)
        try:
            batches.update(pipeline_batch_references(user, project_id=project_id))
        except ClusterUnavailable:
            pass
        index["pipeline_batch_run_keys"] = {key for key, row in runs.items() if row["reference"] in batches}
    from mn_molecular_design_studio.entity_names import component_id, target_names as canonical_target_names
    for molecule in molecules.values():
        if len(molecule["components"]) != 1 or molecule.get("output_record"):
            continue
        identity = _component_identity(molecule["components"][0])
        if molecule.get("component_roles", {}).get(identity, set()) & {"binder", "designed_binder", "design"}:
            continue
        labels = canonical_target_names(index, component_id(molecule["components"][0]), molecule["group_ids"])
        if labels:
            molecule["canonical_name"] = " / ".join(sorted({label["name"] for label in labels}))
            molecule["name"] = molecule["canonical_name"]
            for label in labels:
                molecule["names"].update([label["name"], *label["aliases"]])
    return index


def molecular_subjects(index, *, individual_sequences=False):
    subjects = {}
    for molecule_id, molecule in index["molecules"].items():
        components = molecule["components"]
        contents = [(row["type"], "sequence" if row.get("sequence") else "smiles" if row.get("smiles") else "ccd",
                     row.get("sequence") or row.get("smiles") or row.get("ccd") or "") for row in components]
        if individual_sequences:
            identities = sorted({(item,) for item in contents if item[1] == "sequence" and item[2]})
        else:
            identities = [tuple(sorted(contents))]
        for identity in identities:
            complete = bool(identity) and all(item[2] for item in identity)
            key = _key(identity if complete else (identity, molecule_id))
            subject = subjects.setdefault(key, {
                "id": key, "name": molecule["name"], "names": set(), "molecule_ids": set(),
                "group_ids": set(), "run_keys": set(), "updated_at": "", "identity": identity,
                "type": " / ".join(sorted({item[0] for item in identity})),
                "sequence": " · ".join(item[2] for item in identity),
            })
            subject["names"].update(molecule["names"])
            subject["molecule_ids"].add(molecule_id)
            subject["group_ids"].update(molecule["group_ids"])
            subject["run_keys"].update(molecule["run_keys"])
            subject["updated_at"] = max(subject["updated_at"], molecule["created_at"])
    for subject in subjects.values():
        canonical = {index["molecules"][molecule_id]["canonical_name"] for molecule_id in subject["molecule_ids"]
                     if index["molecules"][molecule_id].get("canonical_name")}
        subject["name"] = " / ".join(sorted(canonical)) if canonical else min(subject["names"], key=lambda value: (value.casefold(), value))
    visible = index.get("visible_ids", set(index["molecules"]))
    return [subject for subject in subjects.values() if subject["molecule_ids"] & visible]


def component_subjects(index, *, role="all"):
    """Keep binding-target roles separate from designed components and input aliases."""
    subjects = {}
    linked_by_target = {}
    runs_by_target = {}
    output_runs = {}
    for run_key, run in index["runs"].items():
        for target_id in run.get("target_molecule_ids", set()):
            runs_by_target.setdefault(target_id, set()).add(run_key)
        for molecule_id in run.get("output_molecule_ids", set()):
            output_runs.setdefault(molecule_id, set()).add(run_key)
    for molecule_id, molecule in index["molecules"].items():
        for target_id in molecule.get("linked_to", set()):
            linked_by_target.setdefault(target_id, set()).add(molecule_id)
        for component in molecule["components"]:
            identity = _component_identity(component)
            if not identity:
                continue
            subject = subjects.setdefault(identity, {
                "id": _key(["component", identity]), "name": "", "names": set(), "preferred_names": set(),
                "molecule_ids": set(), "direct_molecule_ids": set(), "group_ids": set(), "run_keys": set(),
                "updated_at": "", "type": identity[0], "sequence": identity[2],
                "identity": identity,
                "target_record_ids": set(), "target_component_ids": set(), "designed_record_ids": set(), "target_names": set(),
                "reference_names": set(),
            })
            subject["direct_molecule_ids"].add(molecule_id)
            subject["names"].update(molecule["names"])
            roles = molecule.get("component_roles", {}).get(identity, set())
            if roles & {"binder", "designed_binder", "design"}:
                subject["designed_record_ids"].add(molecule_id)
            elif roles & {"target", "receptor"}:
                subject["target_component_ids"].add(molecule_id)
                if molecule.get("target_record"):
                    subject["target_record_ids"].add(molecule_id)
                    subject["target_names"].update(molecule.get("target_names", set()))
            if len(molecule["components"]) == 1:
                subject["preferred_names"].update(molecule["names"])
                if not roles & {"binder", "designed_binder", "design"}:
                    subject["reference_names"].update(molecule.get("import_names", set()))
            elif component.get("name"):
                subject["preferred_names"].add(component["name"])
                if roles & {"target", "receptor"} and not roles & {"binder", "designed_binder", "design"}:
                    subject["reference_names"].add(component["name"])
    visible = index.get("visible_ids", set(index["molecules"]))
    visible_targets = set().union(*(index["molecules"][molecule_id].get("linked_to", set()) for molecule_id in visible)) if visible else set()
    for run in index["runs"].values():
        if run.get("output_molecule_ids", set()) & visible:
            visible_targets.update(run.get("target_molecule_ids", set()))
    result = []
    for identity, subject in subjects.items():
        direct = subject["direct_molecule_ids"]
        if not direct & visible and not subject["target_record_ids"] & visible_targets:
            continue
        anchors = subject["target_record_ids"]
        is_target = bool(anchors or subject["target_component_ids"])
        subject["role"] = ("Target" if is_target else "Ligand" if identity[0] == "small_molecule"
                           else "Designed molecule" if subject["designed_record_ids"] else "Unassigned")
        if role == "targets" and not is_target and identity[0] != "small_molecule":
            continue
        if role == "designs" and not subject["designed_record_ids"]:
            continue
        if role == "unassigned" and subject["role"] != "Unassigned":
            continue
        if role == "targets":
            direct = direct - subject["designed_record_ids"]
            subject["direct_molecule_ids"] = direct
        linked = set().union(*(linked_by_target.get(target_id, set()) for target_id in subject["target_record_ids"]))
        subject["target_run_keys"] = set()
        for run_key in set().union(*(runs_by_target.get(target_id, set()) for target_id in anchors)):
            run = index["runs"][run_key]
            targets = run.get("target_molecule_ids", set())
            if targets & anchors:
                identities = {tuple(sorted(filter(None, map(_component_identity, index["molecules"][target]["components"]))))
                              for target in targets}
                if len(identities) == 1:
                    subject["target_run_keys"].add(run_key)
                    linked.update(run.get("output_molecule_ids", set()))
        subject["molecule_ids"] = direct | linked
        for molecule_id in subject["molecule_ids"]:
            molecule = index["molecules"][molecule_id]
            subject["group_ids"].update(molecule["group_ids"])
            subject["updated_at"] = max(subject["updated_at"], molecule["created_at"])
        subject["run_keys"] = set().union(*(output_runs.get(molecule_id, set()) for molecule_id in subject["molecule_ids"]))
        if is_target:
            names = {name for name in subject["target_names"] if descriptive_target_name(name)}
            if not names:
                names = {name for name in subject["reference_names"] if descriptive_target_name(name)}
            if not names:
                names = {name for name in subject["target_names"] if readable_name(name) and name.strip().casefold() != "sequence-defined target"}
        else:
            names = {name for name in subject["preferred_names"] if readable_name(name) and name.strip().casefold() != "sequence-defined target"}
        fallback = identity[0].replace("_", " ").title() + (" target" if is_target else "")
        if identity[1] == "sequence":
            fallback += f" · {len(identity[2])} {'aa' if identity[0] == 'protein' else 'nt'}"
        if identity[0] == "small_molecule":
            fallback = "Unnamed ligand"
        subject["name"] = min(names, key=lambda value: (value.casefold(), value)) if names else fallback
        from mn_molecular_design_studio.entity_names import target_names
        labels = target_names(index, subject["id"], subject["group_ids"])
        subject["canonical_names"] = labels
        if labels:
            canonical = {label["name"] for label in labels}
            subject["name"] = next(iter(canonical)) if len(canonical) == 1 else " / ".join(sorted(canonical))
            for label in labels:
                subject["names"].update([label["name"], *label["aliases"]])
        subject["names"].add(subject["name"])
        result.append(subject)
    return result


def _folder_aliases(index, references):
    """Unify display folders only. Keep the original run keys and evidence intact."""
    host = socket.gethostname().split(".")[0].casefold()
    local = index.get("local_node")
    aliases = {}
    analyses = {}
    campaigns = {}
    participants = {}
    for key, run in index["runs"].items():
        node, task, identifier, owner, project = run["reference"]
        if not task:
            continue
        receipts = run.get("analysis_receipts", ())
        if (len(receipts) == 1 and None not in receipts and not run["campaign_references"]
                and len(run["group_ids"]) == 1):
            receipt = (owner, project, task, identifier, next(iter(run["group_ids"])), next(iter(receipts)),
                       frozenset(run.get("logical_run_ids", ())))
            analyses.setdefault(receipt, []).append(key)
        # Older local reports use our hostname in place of our node UUID.
        if local and str(node).casefold() == host:
            actual = references.get((local, task, identifier, owner, project))
            if actual and actual != key:
                other = index["runs"][actual]
                if all(run.get(field) == other.get(field) for field in
                       ("group_ids", "molecule_ids", "campaign_references", "logical_run_ids")):
                    aliases[key] = actual
        logical = run.get("logical_run_ids", ())
        if len(logical) != 1 or len(run["campaign_references"]) > 1:
            continue
        # An organizer's receipt and a worker's evaluation can record the same
        # child. Require the exact scope, collection and membership as well.
        studio_id = next(iter(logical))
        child = (studio_id, owner, project, task, identifier, frozenset(run["group_ids"]),
                 frozenset(run["molecule_ids"]))
        participants.setdefault(child, []).append(key)
        if run["campaign_references"]:
            parent = next(iter(run["campaign_references"]))
            if parent not in references:
                campaigns.setdefault((studio_id, *parent[1:]), []).append(key)
    for keys in analyses.values():
        if len(keys) > 1:
            representative = min(keys, key=lambda k: (index["runs"][k]["node"] != local, k))
            aliases.update(dict.fromkeys(keys, representative))
    for keys in campaigns.values():
        explicit = {next(iter(index["runs"][k]["campaign_references"])) for k in keys
                    if index["runs"][k].get("explicit_organizer")}
        if len(explicit) > 1:
            continue
        # The worker is only a fallback when an organizer is absent.
        representative = min(keys, key=lambda k: (not index["runs"][k].get("explicit_organizer"), k))
        for key in keys:
            aliases[key] = representative
    for keys in participants.values():
        parents = {aliases.get(k, k) for k in keys if index["runs"][k]["campaign_references"]}
        if len(parents) == 1:
            for key in keys:
                aliases[key] = next(iter(parents))
    return aliases


def run_subjects(index, *, combine_campaigns=True):
    references = {tuple(run["reference"]): key for key, run in index["runs"].items() if run["task_group"]}
    aliases = _folder_aliases(index, references) if combine_campaigns else {}

    def campaign_root(run_key):
        visited = set()
        current = run_key
        while current not in visited:
            visited.add(current)
            run = index["runs"][current]
            candidates = run["campaign_references"]
            if len(candidates) != 1:
                return run_key
            reference = next(iter(candidates))
            parent = references.get(reference)
            if parent is None or parent == current:
                return _key(reference)
            current = parent
            if not index["runs"][current]["campaign_references"]:
                return current
        return run_key

    subjects = {}
    for run_key, run in index["runs"].items():
        key = campaign_root(aliases.get(run_key, run_key)) if combine_campaigns else run_key
        subject = subjects.setdefault(key, {
            "id": key, "name": run["name"], "names": set(), "molecule_ids": set(),
            "group_ids": set(), "run_keys": set(), "updated_at": "", "tools": set(),
            "workstations": set(),
        })
        subject["names"].add(run["name"])
        subject["names"].update(run["campaign_names"])
        subject["molecule_ids"].update(run["molecule_ids"])
        subject["group_ids"].update(run["group_ids"])
        subject["run_keys"].add(run_key)
        subject["tools"].update(run["tools"])
        subject["workstations"].update(run["workstations"])
        subject["updated_at"] = max(subject["updated_at"], run["updated_at"])
    for subject in subjects.values():
        parent = index["runs"].get(subject["id"])
        subject["name"] = parent["name"] if parent else min(subject["names"], key=lambda value: (value.casefold(), value))
    visible = index.get("visible_ids", set(index["molecules"]))
    return [subject for subject in subjects.values() if subject["molecule_ids"] & visible]


def browse_subjects(subjects, index, *, query="", sort="Most jobs"):
    terms = query.casefold().split()
    result = []
    for subject in subjects:
        run_rows = [index["runs"][key] for key in subject["run_keys"]]
        text = " ".join([*subject["names"], subject.get("sequence", ""),
                         *subject["molecule_ids"], *subject["group_ids"],
                         *[index["groups"][key]["name"] for key in subject["group_ids"]],
                         *[str(value) for row in run_rows for value in
                           (row["run_id"], row["task_group"], *row["tools"], *row["workstations"])]]).casefold()
        if all(term in text for term in terms):
            result.append(subject)
    result.sort(key=lambda row: (row["name"].casefold(), row["id"]))
    if sort == "Most jobs":
        result.sort(key=lambda row: len(row["run_keys"]), reverse=True)
    elif sort == "Most molecules":
        result.sort(key=lambda row: len(row["molecule_ids"]), reverse=True)
    elif sort == "Recently added":
        result.sort(key=lambda row: row["updated_at"], reverse=True)
    return result


def includes_record(index, subject, molecule_id, group_id, run_key, context, *, run_view=False):
    if subject.get("target_pdb_id") and str(context.get("target_pdb_id") or "").upper() != subject["target_pdb_id"]:
        return False
    if subject.get("without_pdb_reference") and context.get("target_pdb_id"):
        return False
    if run_view:
        return run_key in subject["run_keys"]
    if molecule_id in subject.get("direct_molecule_ids", subject["molecule_ids"]):
        return True
    targets = subject.get("target_record_ids", set())
    target = context.get("target_molecule_id") or context.get("target_id") or context.get("design_target_molecule_id")
    if run_key in subject.get("pdb_md_run_keys", set()) and context.get("study_id") and (
        not target or isinstance(target, str) and target not in index["molecules"]
    ):
        return True
    if target:
        return isinstance(target, str) and target in targets
    molecule = index["molecules"][molecule_id]
    metadata_links = molecule.get("metadata_links_by_group", {}).get(group_id, set())
    run_targets = index["runs"].get(run_key, {}).get("target_molecule_ids", set())
    if metadata_links:
        return bool(metadata_links & targets) and (not run_targets or bool(run_targets & targets))
    if run_targets:
        return run_key in subject.get("target_run_keys", set())
    links = molecule.get("metadata_links", set())
    return bool(links & targets) if len(links) == 1 else False


def _attach_model_metadata(results, structures, groups=None):
    """Resolve coordinate identities only within this authorized snapshot."""
    by_id = {row["id"]: row for row in structures}
    replicas = None
    for result in results:
        models = result["model_digests"] = {}
        source = result.get("source_structure_id")
        identifiers = list(result["structure_ids"])
        if source and result["receipt"].get("representation_role") == "refolded_validation":
            identifiers.append(source)
        for identifier in identifiers:
            row = by_id.get(identifier)
            # Older replicas retained the owner's ID for the generated model.
            # Only translate a missing ID within its authorized replica group.
            is_source = identifier not in result["structure_ids"]
            if not row and is_source and groups and result.get("source_structure_digest"):
                group_id = result["group_id"]
                node = groups[group_id]["origin"].get("_replica_node")
                if not isinstance(node, str) or not node:
                    continue
                if replicas is None:
                    replicas = _replica_sources(structures)
                row = replicas.get((node, group_id, result["molecule_id"], source))
                if row and row["id"] in result["structure_ids"]:
                    continue
            if not row or row["molecule_id"] != result["molecule_id"]:
                continue
            context = row["context"]
            digest = str(context.get("portable_sha256") or context.get("sha256") or context.get("content_sha256") or "").lower()
            if len(digest) != 64 or not all(c in "0123456789abcdef" for c in digest):
                digest = ""
            if is_source:
                if result.get("source_structure_digest") and digest != str(result["source_structure_digest"]).lower():
                    continue
                identifier = result["source_structure_id"] = row["id"]
            models[identifier] = digest
            if row.get("label"):
                result.setdefault("model_labels", {})[identifier] = row["label"]
            # MN-Ligand kept the ligand as the sole component of older cofolds.
            # Require the saved prediction to match the evaluated coordinates.
            if (digest and digest == str(result.get("structure_digest")).lower()
                    and identifier in result["structure_ids"] and context.get("task_group") == "refolding"
                    and context.get("database_structure_policy") == "best_prediction"):
                result["has_saved_prediction"] = True


def _replica_sources(structures):
    """Keep ambiguous owner references unresolved, even if the files match."""
    replicas = {}
    for row in structures:
        context = row["context"]
        node, source = context.get("_replica_node"), context.get("_replica_structure")
        if isinstance(node, str) and node and isinstance(source, str) and source:
            key = (node, row["group_id"], row["molecule_id"], source)
            replicas[key] = None if key in replicas else row
    return replicas


def subject_results(database, index, subject, *, run_view=False, include_inputs=False, include_metrics=False):
    """Read individual evidence rows; never combine scores from different evaluations."""
    from mn_molecular_design_studio.evaluations import PROJECTION_VERSION, evaluation_descriptor, model_identity
    from mn_molecular_design_studio.database_outcomes import outcome_receipt

    molecule_ids = json.dumps(sorted(subject["molecule_ids"]))
    group_ids = json.dumps(sorted(subject["group_ids"] & index["groups"].keys()))
    pdb_clause = " AND UPPER(COALESCE(json_extract(o.context,'$.target_pdb_id'),''))=?" if subject.get("target_pdb_id") else ""
    pdb_parameters = (subject["target_pdb_id"],) if subject.get("target_pdb_id") else ()
    with database.connection() as connection:
        connection.execute("BEGIN")
        observations = connection.execute(
            "SELECT o.id,o.molecule_id,o.group_id,o.namespace,o.run_id,o.created_at,"
            "CASE WHEN e.projection_version=? THEN NULL ELSE o.context END AS context,e.descriptor," +
            "CASE WHEN e.projection_version=? THEN " + _projection("o.context", _OBSERVATION_FIELDS) + " ELSE NULL END AS context_fields," +
            ("o.metrics" if include_metrics else "NULL AS metrics") +
            ",json_extract(o.metrics,'$.native_pass_filters','$.pass_filters','$.replicate') AS metric_fields "
            "FROM molecule_observations o LEFT JOIN molecule_evaluations e ON e.observation_id=o.id "
            "WHERE o.molecule_id IN (SELECT value FROM json_each(?)) "
            "AND o.group_id IN (SELECT value FROM json_each(?))" + pdb_clause + " ORDER BY o.created_at DESC,o.id",
            (PROJECTION_VERSION, PROJECTION_VERSION, molecule_ids, group_ids, *pdb_parameters),
        ).fetchall()
        structures = connection.execute(
            "SELECT id,molecule_id,group_id,label,context,created_at FROM molecule_structures "
            "WHERE molecule_id IN (SELECT value FROM json_each(?)) AND group_id IN (SELECT value FROM json_each(?))",
            (molecule_ids, group_ids),
        ).fetchall()
        sources = connection.execute(
            "SELECT source_key,molecule_id,group_id,provenance FROM molecule_sources "
            "WHERE molecule_id IN (SELECT value FROM json_each(?)) AND group_id IN (SELECT value FROM json_each(?))",
            (molecule_ids, group_ids),
        ).fetchall()
    evidence_runs = index["evidence_runs"]
    source_contexts = {}
    source_metadata = {}
    for row in sources:
        source_metadata[row["source_key"]] = json.loads(row["provenance"])
        source_contexts.setdefault((row["molecule_id"], row["group_id"],
            evidence_runs.get(("molecule_sources", row["source_key"]))), []).append(source_metadata[row["source_key"]])
    direct = subject.get("direct_molecule_ids", subject["molecule_ids"])
    targets = subject.get("target_record_ids", set())
    pipeline_batch_keys = index.get("pipeline_batch_run_keys", set())
    suppressed_members = set()

    def included(molecule_id, group_id, run_key, context):
        if (run_key in pipeline_batch_keys and index["groups"][group_id]["origin"].get("type") == "job"
                and not context.get("saved_selection")):
            suppressed_members.add((molecule_id, group_id))
            return False
        return includes_record(index, subject, molecule_id, group_id, run_key, context, run_view=run_view)

    def make_result(kind, evidence_id, molecule_id, group_id, run_key, context, created_at, **values):
        molecule = index["molecules"][molecule_id]
        run = index["runs"].get(run_key, {})
        candidate_id = context.get("candidate_id") or (context.get("candidate") or {}).get("candidate_id") or ""
        model_id = model_identity(context.get("model_id"), (context.get("candidate") or {}).get("model_id"))
        candidates = [source for source in source_contexts.get((molecule_id, group_id, run_key), [])
                      if candidate_id and source.get("candidate_id") == candidate_id
                      and (not model_identity(source.get("model_id")) or model_identity(source.get("model_id")) == model_id)]
        source = candidates[0] if len(candidates) == 1 else {}
        member = molecule.get("member_receipts", {}).get(group_id) or {}
        if kind != "Molecule":
            member = {key: value for key, value in member.items()
                      if key not in {"validation_acceptance", "distributed_campaign", "acceptance_status"}}
        receipt = outcome_receipt(context, source=source, origin=index["groups"][group_id].get("origin"),
            member=member, native_flags=values.pop("native_flags", None))
        # A replica has a local group ID. Use the owning workstation's reference
        # for saved links, including runs whose identity includes the group.
        original = index["groups"][group_id].get("origin", {}).get("_replica_group")
        link = {}
        if original and run:
            reference = run["reference"]
            link = {"source_collection_id": original,
                    "source_run_key": run_key if reference[1] else _reference_key((*reference, original))}
        return {"id": _key([kind, evidence_id]), "kind": kind, "molecule_id": molecule_id, **link,
                "group_id": group_id, "name": molecule.get("member_names", {}).get(group_id, molecule["name"]), "run_key": run_key,
                "run_id": run.get("run_id") or context.get("run_id") or "",
                "tool": context.get("tool") or context.get("source_tool") or ", ".join(sorted(run.get("tools", set()))),
                "workstation": ", ".join(sorted(run.get("workstations", set()))),
                "collection": index["groups"][group_id]["name"], "group_ids": {group_id}, "created_at": created_at,
                "evaluation_id": "", "observation_id": "", "structure_ids": [],
                "evaluation": {}, "metrics": {},
                "compound_code": (context.get("row") or {}).get("compound_id")
                    if isinstance(context.get("row"), dict) else None,
                "receipt": receipt,
                "md": _expanded_projection(MD_FIELDS, [context.get(field) if "." not in field else
                    context.get("settings", {}).get("md_engine") for field in MD_FIELDS]),
                "target_pdb_id": str(context.get("target_pdb_id") or "").upper(),
                "source_molecule_id": context.get("source_molecule_id") or "",
                "source_structure_id": context.get("source_structure_id") or "",
                "source_reference_kind": context.get("source_reference_kind") or "",
                "source_structure_digest": context.get("source_structure_digest") or "",
                "structure_digest": context.get("structure_digest") or context.get("content_sha256")
                                    or context.get("portable_sha256") or "",
                "model": "", "status": "", "relation": ("Target reference / evaluation" if molecule_id in targets else
                    "Contains selected target" if targets and molecule_id in direct else
                    "Molecule / complex" if molecule_id in direct else "Recorded target link"),
                **values}

    result = []
    covered = set()
    used_structures = set()
    prepared_structures = [{**dict(row), "context": json.loads(row["context"])} for row in structures]
    structures_by_molecule = {}
    for structure in prepared_structures:
        structures_by_molecule.setdefault(structure["molecule_id"], []).append(structure)

    def retained_structure_ids(molecule_id, group_id, run_key, context):
        candidate_id = context.get("candidate_id")
        model_id = model_identity(context.get("model_id"), context.get("candidate_model_id"), context.get("source_model_id"))
        return [structure["id"] for structure in structures_by_molecule.get(molecule_id, [])
                if structure["group_id"] == group_id
                and evidence_runs.get(("molecule_structures", structure["id"])) == run_key
                and not _is_input(index, molecule_id, group_id, structure["context"], "molecule_structures")
                and (not candidate_id or structure["context"].get("candidate_id") == candidate_id)
                and (not model_id or model_identity(structure["context"].get("model_id"),
                     structure["context"].get("candidate_model_id"), structure["context"].get("source_model_id")) == model_id)]

    def recover_structure(row, context, evaluation):
        from mn_molecular_design_studio.database_browser_labels import tool_label

        digest = context.get("structure_digest") or context.get("content_sha256") or context.get("portable_sha256") or ""
        if not isinstance(digest, str) or len(digest) != 64 or any(character not in "0123456789abcdef" for character in digest.lower()):
            return []
        matches = []
        for structure in structures_by_molecule.get(row["molecule_id"], []):
            saved = structure["context"]
            source_row, saved_row = context.get("row") or {}, saved.get("row") or {}
            if not isinstance(source_row, dict) or not isinstance(saved_row, dict):
                continue
            checksum = saved.get("portable_sha256") or saved.get("content_sha256") or saved.get("sha256") or ""
            if structure["group_id"] != row["group_id"] or not evaluation["run_id"] or saved.get("run_id") != evaluation["run_id"]:
                continue
            if str(checksum).lower() != digest.lower() or tool_label(saved.get("tool")) != tool_label(row["namespace"]):
                continue
            if saved.get("input_role") or ((saved.get("collection_kind") == "inputs" or
                index["groups"][row["group_id"]].get("collection_kind") == "inputs") and
                saved.get("database_structure_policy") not in ("best_docking_pose", "best_prediction", "bound_docking_complex")):
                continue
            pairs = [(context.get("legacy_run_id"), saved.get("legacy_run_id")),
                     (context.get("target_pdb_id"), saved.get("target_pdb_id")),
                     (source_row.get("replicate"), saved_row.get("replicate")),
                     (source_row.get("compound_id"), saved_row.get("compound_id")),
                     (context.get("target_structure_digest") or context.get("target_artifact_sha256"),
                      saved.get("target_structure_digest") or saved.get("target_artifact_sha256")),
                     (evaluation["model_id"], model_identity(saved.get("model_id"), saved.get("candidate_model_id"), saved.get("source_model_id")))]
            if any(expected not in (None, "") and str(expected) != str(actual) for expected, actual in pairs):
                continue
            if context.get("target_molecule_id") and saved.get("target_molecule_id") and context["target_molecule_id"] != saved["target_molecule_id"]:
                continue
            if evaluation["candidate_id"] and saved.get("candidate_id") and evaluation["candidate_id"] != saved["candidate_id"]:
                continue
            matches.append(structure)
        return matches if len(matches) == 1 else []
    for row in observations:
        context = (json.loads(row["context"]) if row["context"] is not None else
                   _expanded_projection(_OBSERVATION_FIELDS, json.loads(row["context_fields"])))
        observation = {**dict(row), "context": context}
        run_key = evidence_runs.get(("molecule_observations", row["id"]))
        if not include_inputs and ("molecule_observations", row["id"]) in index.get("evidence_inputs", set()):
            continue
        if not included(row["molecule_id"], row["group_id"], run_key, observation["context"]):
            continue
        evaluation = json.loads(row["descriptor"]) if row["context"] is None else evaluation_descriptor(observation)
        matches = [structure for structure in structures_by_molecule.get(row["molecule_id"], []) if
                   (structure["id"] == evaluation["representation_id"] if evaluation["representation_id"] else
                        structure["group_id"] == row["group_id"] and evaluation["run_id"]
                        and structure["context"].get("run_id") == evaluation["run_id"]
                        and (not evaluation["candidate_id"] or structure["context"].get("candidate_id") == evaluation["candidate_id"])
                        and (not evaluation["model_id"] or str(structure["context"].get("model_id", "")) == evaluation["model_id"]))]
        recovered = not matches and bool(evaluation["representation_id"])
        if recovered:
            matches = recover_structure(row, context, evaluation)
        structure_ids = [structure["id"] for structure in matches]
        used_structures.update(structure_ids)
        covered.add((row["molecule_id"], row["group_id"], run_key))
        native, passed, replicate = json.loads(row["metric_fields"])
        if isinstance(context.get("row"), dict) and context["row"].get("replicate") is not None:
            replicate = context["row"]["replicate"]
        result.append(make_result("Evaluation", row["id"], row["molecule_id"], row["group_id"], run_key,
            observation["context"], row["created_at"], evaluation_id=evaluation["id"], observation_id=row["id"],
            structure_link_status="Recovered by checksum and source context" if recovered and matches else "",
            structure_ids=structure_ids, tool=evaluation["evaluator"],
            evaluation=evaluation, metrics=json.loads(row["metrics"]) if include_metrics else {},
            native_flags={"native_pass_filters": native, "pass_filters": passed},
            model=evaluation["model_id"] or evaluation["pose_id"], candidate=evaluation["candidate_id"], status=evaluation["status"],
            replicate=replicate,
            kind_label=evaluation["stage"] or "Evaluation"))
    for row in prepared_structures:
        run_key = evidence_runs.get(("molecule_structures", row["id"]))
        is_input = (("molecule_structures", row["id"]) in index.get("evidence_inputs", set())
                    or _is_input(index, row["molecule_id"], row["group_id"], row["context"], "molecule_structures"))
        if is_input and not include_inputs:
            continue
        ensemble = None
        if row["context"].get("bioemu_ensemble"):
            from .bioemu_ensemble import saved_system
            ensemble = saved_system(row["context"])
        if (row["id"] in used_structures and not ensemble) or not included(
                row["molecule_id"], row["group_id"], run_key, row["context"]):
            continue
        covered.add((row["molecule_id"], row["group_id"], run_key))
        result.append(make_result("Structure", row["id"], row["molecule_id"], row["group_id"], run_key,
                                 row["context"], row["created_at"], structure_ids=[row["id"]], kind_label="Input / reference" if is_input else "Structure",
                                 model=str(row["context"].get("model_id", "")),
                                 **({"bioemu_ensemble": ensemble} if ensemble else {})))
    for row in sources:
        context = source_metadata[row["source_key"]]
        is_input = (("molecule_sources", row["source_key"]) in index.get("evidence_inputs", set())
                    or _is_input(index, row["molecule_id"], row["group_id"], context, "molecule_sources"))
        if is_input and not include_inputs:
            continue
        run_key = evidence_runs.get(("molecule_sources", row["source_key"]))
        pair = (row["molecule_id"], row["group_id"], run_key)
        if pair in covered or not included(row["molecule_id"], row["group_id"], run_key, context):
            continue
        covered.add(pair)
        group = index["groups"][row["group_id"]]
        result.append(make_result("Molecule", row["source_key"], row["molecule_id"], row["group_id"], run_key,
                                 context, group.get("updated_at", ""),
                                 structure_ids=retained_structure_ids(row["molecule_id"], row["group_id"], run_key, context),
                                 kind_label="Input / reference" if is_input else "Output record" if run_key else "Imported molecule"))
    covered_members = {pair[:2] for pair in covered} | suppressed_members
    for molecule_id in sorted(subject["molecule_ids"]):
        molecule = index["molecules"][molecule_id]
        for group_id in sorted(molecule["group_ids"] & subject["group_ids"]):
            if (molecule_id, group_id) in covered_members:
                continue
            run_key = evidence_runs.get(("membership", molecule_id, group_id))
            is_input = _is_input(index, molecule_id, group_id, {}, "membership")
            if is_input and not include_inputs:
                continue
            if included(molecule_id, group_id, run_key, {}):
                result.append(make_result("Molecule", [molecule_id, group_id], molecule_id, group_id, run_key,
                    {}, molecule["created_at"],
                    structure_ids=retained_structure_ids(molecule_id, group_id, run_key, {}),
                    kind_label="Input / reference" if is_input else "Output record" if run_key else "Saved molecule"))
    evidence_pairs = {(row["molecule_id"], row["run_key"]) for row in result if row["kind"] != "Molecule" and row["run_key"]}
    combined = {}
    for row in sorted(result, key=lambda row: row["id"]):
        if row["kind"] != "Molecule":
            combined[row["id"]] = row
            continue
        pair = (row["molecule_id"], row["run_key"])
        if pair in evidence_pairs:
            continue
        row["id"] = _key(["molecule-result", *pair])
        existing = combined.setdefault(row["id"], row)
        existing["group_ids"].update(row["group_ids"])
        existing["collection"] = ", ".join(sorted(index["groups"][group_id]["name"] for group_id in existing["group_ids"]))
    result = list(combined.values())
    _attach_model_metadata(result, prepared_structures, index["groups"])
    result.sort(key=lambda row: (row["name"].casefold(), row["id"]))
    result.sort(key=lambda row: row["created_at"], reverse=True)
    result.sort(key=lambda row: (bool(row["structure_ids"]), bool(row["evaluation_id"])), reverse=True)
    return result


def load_result_record(database, user, result, *, project_id="", scope="all", hide_smoke_test=True):
    """Hydrate only the selected original result, with no unrelated latest evaluation."""
    records = database.list_molecules(user, molecule_ids=[result["molecule_id"]], group_id=result["group_id"],
        project_id=project_id, scope=scope, collection="all", hide_smoke_test=hide_smoke_test, limit=1,
        evaluation_filters={"evaluation_id": result["evaluation_id"]} if result["evaluation_id"] else {})["items"]
    if not records:
        return None
    record = records[0]
    if result["evaluation_id"]:
        selected = record.get("selected_evaluation") or {}
        if selected.get("id") != result["evaluation_id"]:
            return None
        record["observations"] = [row for row in record["observations"] if row["id"] == result["observation_id"]]
    else:
        record["selected_evaluation"] = None
        record["observations"] = []
        record["scores"] = {}
        record["score_sources"] = {}
    record["structures"] = [row for row in record["representations"] if row["id"] in result["structure_ids"]]
    record["representations"] = list(record["structures"])
    return record
