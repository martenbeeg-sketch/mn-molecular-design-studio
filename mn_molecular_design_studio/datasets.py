"""Reusable SQL datasets and project references, separate from result admission."""
from __future__ import annotations

import hashlib
import json
import uuid


class DatasetConflictError(ValueError):
    pass


def registration(group):
    origin = group.get("origin") or {}
    origin = json.loads(origin) if isinstance(origin, str) else origin
    value = origin.get("dataset_registration") or {}
    return value if isinstance(value, dict) and value.get("version") == 1 else {}


def is_input_dataset(group):
    return registration(group).get("role") == "inputs"


def is_dataset(group):
    from mn_molecular_design_studio.scientific_browser_tree import is_dataset as legacy_dataset
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    kind = group.get("collection_kind") or MolecularDatabase._collection_kind(group)
    return is_input_dataset(group) or legacy_dataset({**group, "collection_kind": kind})


def project_references(group):
    values = registration(group).get("project_ids") or []
    if not isinstance(values, list) or any(not isinstance(value, str) for value in values):
        return []
    return sorted(set(values) | ({group["project_id"]} if group.get("project_id") else set()))


def in_scope(group, user, project_id):
    """Limit already authorised inputs to the active project, owner or lab."""
    if not group["project_id"] and group["owner_id"] == user["id"]:
        return True
    if group.get("visibility") == "lab":
        return True
    if not project_id:
        return False
    if project_id in group.get("shared_projects", ()):
        return True
    return not group.get("shared_reader") and project_id in project_references(group)


def associated_projects(group):
    """Discovery only. Source projects must never expand input permissions."""
    return sorted(set(group["project_references"]) | set(group.get("shared_projects", []))
                  | set(group.get("source_projects", [])))


def install_schema(connection):
    missing = not connection.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='dataset_project_links'").fetchone()
    connection.execute("CREATE TABLE IF NOT EXISTS dataset_project_links ("
        "group_id TEXT NOT NULL REFERENCES molecule_groups(id) ON DELETE CASCADE, "
        "project_id TEXT NOT NULL, PRIMARY KEY(group_id,project_id))")
    connection.execute("CREATE INDEX IF NOT EXISTS dataset_project_lookup ON dataset_project_links(project_id,group_id)")
    projection = ("DELETE FROM dataset_project_links WHERE group_id=NEW.id; "
        "INSERT OR IGNORE INTO dataset_project_links SELECT NEW.id,value FROM json_each(NEW.origin,'$.dataset_registration.project_ids') "
        "WHERE json_extract(NEW.origin,'$.dataset_registration.version')=1 AND type='text' AND length(value)>0;")
    for action in ("INSERT", "UPDATE"):
        connection.execute("CREATE TRIGGER IF NOT EXISTS dataset_projects_" + action.lower() + " AFTER " + action
            + " ON molecule_groups BEGIN " + projection + " END")
    connection.execute("CREATE TRIGGER IF NOT EXISTS dataset_projects_delete AFTER DELETE ON molecule_groups BEGIN "
        "DELETE FROM dataset_project_links WHERE group_id=OLD.id; END")
    if missing:
        connection.execute("INSERT OR IGNORE INTO dataset_project_links SELECT g.id,reference.value FROM molecule_groups g, "
            "json_each(g.origin,'$.dataset_registration.project_ids') reference "
            "WHERE json_extract(g.origin,'$.dataset_registration.version')=1 AND reference.type='text' AND length(reference.value)>0")


def validate_projects(user, project_ids):
    from mn_molecular_design_studio.auth import require_project_access
    from mn_molecular_design_studio.project_lifecycle import require_mutable_project
    from mn_molecular_design_studio.workspace import load_organization
    if not isinstance(project_ids, (list, tuple)) or any(not isinstance(value, str) for value in project_ids):
        raise ValueError("Project references must be a list of project IDs.")
    selected = sorted(set(project_ids))
    if len(selected) > 100:
        raise ValueError("Link at most 100 projects at a time.")
    projects = {project["id"] for project in load_organization().get("projects", []) if not project.get("deleted_at")}
    if set(selected) - projects:
        raise ValueError("A referenced project no longer exists.")
    for project_id in selected:
        require_project_access(user, project_id)
        require_mutable_project(project_id)
    return selected


def input_origin(user, project_ids=(), *, source_kind="imported"):
    if not user.get("id") or user.get("disabled"):
        raise PermissionError("An active signed-in account is required.")
    return {"type": "user", "user_id": user["id"], "collection_kind": "curated", "dataset_registration": {
        "version": 1, "role": "inputs", "source_kind": source_kind, "project_ids": validate_projects(user, project_ids) if project_ids else [],
        "revision": uuid.uuid4().hex}}


def input_records(records):
    return [{**record, "metadata": {**(record.get("metadata") or {}), "dataset_input": True}} for record in records]


def source_revision(group):
    return hashlib.sha256(json.dumps([group["project_id"], group["owner_id"], group.get("origin")], sort_keys=True).encode()).hexdigest()


def result_source_key(run_key, group_id):
    """Match the original workstation/run and collection without copying private labels."""
    return hashlib.sha256(json.dumps([run_key, group_id]).encode()).hexdigest()


def result_collections(database, user, group_ids):
    """Use only the original collections represented in the selection, even within a campaign."""
    ids = set(group_ids)
    if not ids:
        return set(), {}
    from mn_molecular_design_studio.auth import accessible_project_ids
    from mn_molecular_design_studio.dataset_access import can_read

    projects = None if user.get("role") == "admin" else set(accessible_project_ids(user))
    with database.connection() as connection:
        rows = connection.execute("SELECT id,project_id,owner_id,origin FROM molecule_groups "
                                  "WHERE id IN (SELECT value FROM json_each(?))", (json.dumps(list(ids)),)).fetchall()
        if len(rows) != len(ids) or not all(can_read(row, user, projects) for row in rows):
            raise PermissionError("Some source collections are missing or inaccessible. Review the selected outputs.")
    originals = {row["id"]: json.loads(row["origin"]).get("_replica_group") or row["id"] for row in rows}
    return {row["project_id"] for row in rows if row["project_id"]}, originals


def _project_key(pid):
    # Like result links, resolve against current access. Never copy a private project label.
    return hashlib.sha256(("source-project:" + pid).encode()).hexdigest()


def result_provenance(entries):
    """Use the same selection evidence in the Results browser and the import wizard."""
    from collections import defaultdict
    from mn_molecular_design_studio.dataset_inventory import OUTCOME_ORIGINS

    sources, origins = set(), defaultdict(set)
    for entry in entries:
        row = entry["result"]
        if row.get("run_key") and row.get("group_id"):
            sources.add((row.get("source_run_key") or row["run_key"], row["group_id"]))
        kind = (entry.get("outcome") or {}).get("outcome_kind")
        if kind:
            origins[row["molecule_id"]].add(OUTCOME_ORIGINS.get(kind, "Saved result"))
    return {"result_sources": sorted(sources), "member_origins": dict(origins)}


def create_dataset(database, user, name, *, molecule_ids=(), project_ids=(), from_results=None, source_groups=None,
                   source_structures=(), result_sources=(), member_origins=None, extra_records=(), expected_digests=None,
                   source_job=None):
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    writable = MolecularDatabase(database.root)
    from_results = bool(molecule_ids) if from_results is None else from_results
    origin = input_origin(user, project_ids, source_kind="results" if from_results else "imported")
    if from_results:
        if source_job:
            origin["dataset_registration"]["source_job"] = source_job
        sources = set(result_sources)
        # A linked pose can live in another collection. Its file must pass the
        # exact membership checks in _stage_selection independently of the result's origin.
        groups = set((source_groups or {}).values()) | {gid for _, gid in sources}
        projects, originals = result_collections(writable, user, groups)
        if projects:
            origin["dataset_registration"]["source_project_keys"] = sorted(_project_key(p) for p in projects)
        if sources:
            origin["dataset_registration"]["result_sources"] = sorted({
                result_source_key(run, originals[group]) for run, group in sources})
    group_id = writable.create_group_with_members(user, name, molecule_ids, origin=origin, source_groups=source_groups,
                                                  source_structures=source_structures, member_origins=member_origins,
                                                  extra_records=extra_records, expected_digests=expected_digests)
    return writable.group(group_id, user)


def save_project_references(database, user, group_id, project_ids, *, expected_revision):
    from mn_molecular_design_studio.molecular_database import MolecularDatabase, _json, _now
    writable = MolecularDatabase(database.root)
    group = writable.group(group_id, user, write=True)
    if not is_dataset(group):
        raise ValueError("Project references can only be edited for reusable datasets, not automatic result collections.")
    selected = validate_projects(user, project_ids)
    with writable.connection() as connection:
        connection.execute("BEGIN IMMEDIATE")
        current = connection.execute("SELECT * FROM molecule_groups WHERE id=?", (group_id,)).fetchone()
        if current is None or not writable._can_read(current, user):
            raise PermissionError("The dataset is no longer accessible.")
        current = {**dict(current), "origin": json.loads(current["origin"])}
        if source_revision(current) != expected_revision:
            raise DatasetConflictError("The dataset changed in another session. Reopen its project references before saving.")
        if current["origin"].get("_replica_node"):
            raise PermissionError("Edit project references on the dataset’s source workstation.")
        if connection.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='project_lifecycle_locks'").fetchone():
            if connection.execute("SELECT 1 FROM project_lifecycle_locks WHERE project_id IN (SELECT value FROM json_each(?)) "
                    "AND state IN ('locked','deleted')", (json.dumps(selected),)).fetchone():
                raise PermissionError("A referenced project is locked for cleanup or deleted.")
        previous = registration(current)
        updated = {**previous, "version": 1, "project_ids": selected, "revision": uuid.uuid4().hex}
        origin = {**current["origin"], "dataset_registration": updated}
        connection.execute("UPDATE molecule_groups SET origin=?,updated_at=? WHERE id=?", (_json(origin), _now(), group_id))
    return writable.group(group_id, user)


def _member_summaries(database, persisted, project_inputs, cache):
    from mn_molecular_design_studio import dataset_inventory as inventory
    from mn_molecular_design_studio.browser_revision import revision

    def version():
        if cache is None:
            return None
        stat = database.path.stat()
        with database.connection() as connection:
            current = revision(connection)
        if current is None:  # Older libraries have no edit tracking.
            return None
        return stat.st_dev, stat.st_ino, current

    registered = tuple(sorted(group["id"] for group in persisted))
    captured = tuple(sorted(group["id"] for group in project_inputs))
    token = version()
    key = token, registered, captured
    if token and cache.get("key") == key:
        return cache["summaries"]
    summaries = inventory.summarize(database, registered)
    summaries.update(inventory.summarize(database, captured, project_inputs=True))
    if token and token == version():
        cache.update(key=key, summaries=summaries)
    return summaries


def catalog(database, user, *, project_id="", query="", kind="", source="", summary_cache=None):
    from mn_molecular_design_studio import dataset_inventory as inventory

    candidates = database.groups(user, collection="all", scope="all")
    persisted = [group for group in candidates if is_dataset(group) or
                 (inventory.recorded_project_inputs(group) and not inventory.filtered_project_inputs(group))]
    project_inputs = [group for group in candidates if inventory.filtered_project_inputs(group)]
    # Always refresh permissions and labels, even on a member-count cache hit.
    summaries = _member_summaries(database, persisted, project_inputs, summary_cache)
    result = []
    visible_projects = None
    for group in persisted + project_inputs:
        summary = summaries.get(group["id"], {})
        if not summary and inventory.filtered_project_inputs(group):
            continue
        member_kinds = dict(summary.get("member_kinds", {}))
        category = (
            "Empty datasets" if not member_kinds else
            "Small-molecule libraries" if set(member_kinds) == {"small_molecule"} else
            "Reference structures" if summary["has_coordinates"] else
            "Protein & sequence libraries" if set(member_kinds) <= {"protein", "dna", "rna"} else
            "Mixed molecular datasets"
        )
        source_kind = inventory.source_kind(group, summary)
        references = project_references(group)
        source_projects = []
        if keys := registration(group).get("source_project_keys"):
            if visible_projects is None:
                from mn_molecular_design_studio.auth import accessible_project_ids
                visible_projects = {_project_key(pid): pid for pid in accessible_project_ids(user)}
            source_projects = sorted(visible_projects[key] for key in keys if isinstance(key, str) and key in visible_projects)
        if ((project_id and project_id not in references + group["shared_projects"] + source_projects)
                or (kind and category != kind)
                or (source == "imported" and source_kind == "results")
                or (source and source != "imported" and source_kind != source)):
            continue
        result.append({**group, "category": category, "source_kind": source_kind,
                       "project_references": references, "source_projects": source_projects, "member_kinds": member_kinds,
                       "molecule_count": sum(member_kinds.values()),
                       "reference_revision": source_revision(group)})
    if query.strip():
        with database.connection() as connection:
            result = [group for group in result if inventory.matches_group_search(connection, group, query)]
    return sorted(result, key=lambda group: (group["name"].casefold(), group["id"]))


def cleanup_references(group, project_id):
    return sorted(set(project_references(group)) - {project_id}) if is_dataset(group) else []


def display_labels(groups, projects):
    from collections import Counter
    names = {project["id"]: project["name"] for project in projects}
    duplicates = Counter(group["name"].casefold() for group in groups)
    labels = {}
    for group in groups:
        label = group["name"]
        if duplicates[label.casefold()] > 1:
            context = names.get(group.get("project_id")) or " · ".join(filter(None, (
                group.get("visibility", "").title(), group.get("owner_label")))) or "Independent library"
            label += " · " + context
            if peer := (group.get("origin") or {}).get("_replica_node"):
                label += " · " + peer[:8]
        labels[group["id"]] = label
    collisions = Counter(label.casefold() for label in labels.values())
    return {identifier: label + " · " + identifier[:8] if collisions[label.casefold()] > 1 else label
            for identifier, label in labels.items()}


def search_folders(database, groups, query, *, member_kinds=(), surface=None, coordinates=None,
                   project_names=None, saved_results=False, origin_filter=""):
    """Filter authorized catalog entries and specify the remaining search for each table.

    A folder-name match opens the whole folder. Otherwise the member table
    shows just the matching entries. Never materialize an entire library to
    discover whether it has a hit.
    """
    from mn_molecular_design_studio import dataset_inventory as inventory

    if not groups or (not query and not origin_filter and coordinates is None and (surface is None or not member_kinds)):
        return {group["id"]: "" for group in groups}
    matches = {}
    with database.connection() as connection:
        connection.execute("BEGIN")
        labels = connection.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='entity_names'").fetchone()
        for group in groups:
            gid = group["id"]
            names = [group["name"], group.get("owner_name", ""), *group.get("name_aliases", []),
                     *group.get("entity_properties", {}).values()]
            names.extend((project_names or {}).get(pid, "") for pid in associated_projects(group))
            member_query = "" if any(query.casefold() in str(name).casefold() for name in names) else query
            if not member_query and not origin_filter and coordinates is None and (surface is None or not member_kinds):
                matches[gid] = ""
                continue
            view = DatasetView(database, gid, saved_results=saved_results or group.get("source_kind") == "results")
            clause, params, join = view._member_clause(
                connection, group, labels, inventory.filtered_project_inputs(group), query=member_query, coordinates=coordinates,
                member_kinds=member_kinds, origin_filter=origin_filter, molecule_ids=list(surface.get(gid, {})) if surface is not None else None)
            if connection.execute("SELECT 1 FROM molecule_members mm" + join + " WHERE " + clause + " LIMIT 1", params).fetchone():
                matches[gid] = member_query
    return matches


class DatasetView:
    input_only = True

    def __init__(self, database, group_id, *, saved_results=False, structure_ids=None):
        self.database = database
        self.saved_results = saved_results
        self.group_id = group_id
        self.root = database.root
        self.path = database.path
        self._selected_structures = None if structure_ids is None else json.dumps(sorted(set(structure_ids)))

    def _structure_scope(self, project_inputs, *, input_only):
        from mn_molecular_design_studio import dataset_inventory as inventory

        scope = f" AND ({inventory.PROJECT_REPRESENTATION})" if project_inputs else ""
        if input_only:
            scope += f" AND ({inventory.INPUT_COORDINATES})"
        parameters = ()
        if self._selected_structures is not None:
            scope += " AND s.id IN (SELECT value FROM json_each(?))"
            parameters = (self._selected_structures,)
        return scope, parameters

    def _member_clause(self, connection, group, labels, project_inputs, *, query="", member_kinds=(), molecule_ids=None,
                       coordinates=None, origin_filter=""):
        """Use identical visibility, type and literal search predicates for folders and rows."""
        from mn_molecular_design_studio import dataset_inventory as inventory
        from mn_molecular_design_studio.entity_names import component_id, group_scope
        from mn_molecular_design_studio.entity_properties import entry_subject

        scope, scope_parameters = self._structure_scope(project_inputs, input_only=not self.saved_results)
        member_kind = inventory.member_kind_sql(project_inputs=project_inputs)
        clause, parameters = "mm.group_id=?", [self.group_id]
        if project_inputs:
            clause += " AND (" + inventory.PROJECT_MEMBER + ")"
        if self._selected_structures is not None and coordinates is False:
            clause += " AND 0"  # A scoped PDB view can only contain members with selected files.
        elif self._selected_structures is not None or coordinates is not None:
            clause += " AND NOT " if coordinates is False else " AND "
            clause += ("EXISTS (SELECT 1 FROM molecule_structures s "
                       "WHERE s.group_id=mm.group_id AND s.molecule_id=mm.molecule_id" + scope + ")")
            parameters.extend(scope_parameters)
        if origin_filter:
            origins = inventory.member_origins_sql(saved_results=self.saved_results, project_inputs=project_inputs)
            clause += f" AND ? IN (SELECT value FROM json_each({origins}))"
            parameters.append(origin_filter)
        if member_kinds:
            clause += f" AND ({member_kind}) IN (SELECT value FROM json_each(?))"
            parameters.append(json.dumps(list(member_kinds)))
        if molecule_ids is not None:
            clause += " AND mm.molecule_id IN (SELECT value FROM json_each(?))"
            parameters.append(json.dumps(molecule_ids))
        if query:
            # Match literal identifiers and values, not SQL wildcards or
            # ubiquitous JSON keys such as compound_id.
            needle = "%" + query.replace("!", "!!").replace("%", "!%").replace("_", "!_") + "%"
            # Most members won't match. Only parse components that could
            # contain the text, including JSON with escaped characters.
            match = (
                "mm.name LIKE ? ESCAPE '!' OR "
                "((mm.components LIKE ? ESCAPE '!' OR instr(mm.components, char(92))) AND EXISTS ("
                "SELECT 1 FROM json_each(mm.components) c WHERE json_extract(c.value,'$.sequence') LIKE ? ESCAPE '!' "
                "OR json_extract(c.value,'$.smiles') LIKE ? ESCAPE '!' OR json_extract(c.value,'$.ccd') LIKE ? ESCAPE '!')) "
                "OR (mm.metadata <> '{}' AND EXISTS (SELECT 1 FROM json_each(mm.metadata) WHERE value LIKE ? ESCAPE '!')) "
                "OR EXISTS (SELECT 1 FROM molecule_structures s WHERE s.group_id=? AND s.molecule_id=mm.molecule_id "
                f"{scope} AND (s.label LIKE ? ESCAPE '!' OR json_extract(s.context,'$.source_filename') LIKE ? ESCAPE '!' "
                f"OR ({inventory.ACCESSION_SEARCH}) LIKE ? ESCAPE '!' "
                "OR json_extract(s.context,'$.input_version.label') LIKE ? ESCAPE '!'))"
            )
            parameters.extend((*([needle] * 6), self.group_id, *scope_parameters, needle, needle, needle, needle))
            if labels:
                connection.create_function("studio_component_id", 1, component_id, deterministic=True)
                connection.create_function("studio_dataset_entry", 1, lambda identifier: entry_subject(group, identifier), deterministic=True)
                match += (" OR EXISTS (SELECT 1 FROM entity_names label WHERE label.scope=? AND (label.name LIKE ? ESCAPE '!' OR label.aliases LIKE ? ESCAPE '!') "
                    "AND ((label.kind='entry' AND label.subject_id=studio_dataset_entry(mm.molecule_id)) OR (? AND label.kind='target' AND EXISTS "
                    "(SELECT 1 FROM json_each(mm.components) component WHERE label.subject_id=studio_component_id(component.value)))))")
                parameters.extend([group_scope(group), needle, needle, not group.get("shared_reader")])
            clause += " AND (" + match + ")"
        count_join = " JOIN molecules m ON mm.molecule_id=m.id" if project_inputs or member_kinds else ""
        return clause, parameters, count_join

    def list_molecules(self, user, **kwargs):
        from mn_molecular_design_studio import dataset_inventory as inventory
        from mn_molecular_design_studio.entity_names import group_scope, resolve_record, visible_records
        from mn_molecular_design_studio.entity_properties import entry_subject, label_for
        group = self.database.group(self.group_id, user)
        limit, offset = int(kwargs.get("limit", 100)), int(kwargs.get("offset", 0))
        if not 1 <= limit <= 100_000 or offset < 0:
            raise ValueError("Invalid dataset page size or offset.")
        project_inputs = inventory.filtered_project_inputs({**group, "collection_kind": self.database._collection_kind(group)})
        scope, scope_parameters = self._structure_scope(project_inputs, input_only=not self.saved_results)
        member_kind = inventory.member_kind_sql(project_inputs=project_inputs)
        with self.database.connection() as connection:
            connection.execute("BEGIN")
            labels = visible_records(connection, {group["id"]: group}, user)
            clause, parameters, count_join = self._member_clause(
                connection, group, labels, project_inputs, query=kwargs.get("query"),
                member_kinds=kwargs.get("member_kinds"), molecule_ids=kwargs.get("molecule_ids"),
                coordinates=kwargs.get("coordinates"), origin_filter=kwargs.get("origin_filter"))
            total = connection.execute("SELECT count(*) FROM molecule_members mm" + count_join +
                " WHERE " + clause, parameters).fetchone()[0]
            origins = inventory.member_origins_sql(saved_results=self.saved_results, project_inputs=project_inputs)
            rows = connection.execute(f"SELECT m.*,mm.name,mm.metadata,mm.components AS member_components, "
                f"{member_kind} AS member_kind, {origins} AS member_origins "
                "FROM molecules m JOIN molecule_members mm ON mm.molecule_id=m.id WHERE " + clause
                + " ORDER BY mm.added_at,mm.molecule_id LIMIT ? OFFSET ?", [*parameters, limit, offset]).fetchall()
            records = {row["id"]: {**dict(row), "member_origins": json.loads(row["member_origins"]),
                "components": json.loads(row["member_components"]), "metadata": json.loads(row["metadata"]),
                "groups": [{"id": group["id"], "name": group["name"]}], "origin": group["origin"], "schema": group["schema"],
                "structures": [], "sources": [], "scores": {}, "score_sources": {}, "observations": [], "selected_evaluation": None}
                for row in rows}
            selected = json.dumps(list(records))
            seen_coordinates = set()
            for structure in connection.execute("SELECT * FROM molecule_structures s WHERE group_id=? "
                    "AND molecule_id IN (SELECT value FROM json_each(?))" + scope + " ORDER BY created_at DESC,id",
                    (self.group_id, selected, *scope_parameters)):
                context = json.loads(structure["context"])
                digest = context.get("portable_sha256") or context.get("sha256") or context.get("content_sha256")
                coordinate = (structure["molecule_id"], structure["format"], digest or structure["path"])
                if project_inputs and coordinate in seen_coordinates:
                    continue
                seen_coordinates.add(coordinate)
                representation = {**dict(structure), "context": context}
                representation["label"] = inventory.version_label(context, representation["label"])
                records[structure["molecule_id"]]["structures"].append(representation)
            for source in connection.execute("SELECT * FROM molecule_sources WHERE group_id=? "
                    "AND molecule_id IN (SELECT value FROM json_each(?))", (self.group_id, selected)):
                records[source["molecule_id"]]["sources"].append({"source_key": source["source_key"], **json.loads(source["provenance"])})
        for record in records.values():
            resolve_record(record, labels, {group["id"]: group})
            entry = label_for(labels, "entry", entry_subject(group, record["id"]), group_scope(group))
            if entry:
                record["original_name"] = record.get("original_name", record["name"])
                record["name"] = entry["name"]
                record["name_aliases"] = sorted(set(record.get("name_aliases", [])) | set(entry["aliases"]))
                record["metadata"].update(entry.get("properties", {}))
            record["representations"] = list(record["structures"])
        return {"items": list(records.values()), "total": total,
            "next_offset": offset + len(rows) if offset + len(rows) < total else None}

    def matching_ids(self, user, ids, *, query="", member_kinds=(), coordinates=None, origin_filter=""):
        """Recheck off-page selections without loading their molecules or structures."""
        from mn_molecular_design_studio import dataset_inventory as inventory
        from mn_molecular_design_studio.entity_names import visible_records

        if not ids:
            return set()
        group = self.database.group(self.group_id, user)
        project_inputs = inventory.filtered_project_inputs({**group, "collection_kind": self.database._collection_kind(group)})
        with self.database.connection() as connection:
            connection.execute("BEGIN")
            labels = visible_records(connection, {self.group_id: group}, user) if query else []
            clause, parameters, join = self._member_clause(
                connection, group, labels, project_inputs, query=query, member_kinds=member_kinds,
                molecule_ids=list(ids), coordinates=coordinates, origin_filter=origin_filter)
            return {row[0] for row in connection.execute(
                "SELECT mm.molecule_id FROM molecule_members mm" + join + " WHERE " + clause, parameters)}

    def molecules_by_ids(self, user, ids):
        records = self.list_molecules(user, molecule_ids=ids, limit=100_000)["items"]
        if {record["id"] for record in records} != set(ids):
            raise PermissionError("Some selected molecules are not in this dataset or are inaccessible.")
        return records

    def compound_snapshot(self, user, ids, *, project_id, name=""):
        return self.database.compound_member_snapshot(user, [(self.group_id, mid) for mid in ids],
                                                      project_id=project_id)

    def structure_file(self, user, structure_id, *, materialize=False):
        from mn_molecular_design_studio import dataset_inventory as inventory

        group = self.database.group(self.group_id, user)
        project_inputs = inventory.filtered_project_inputs({**group, "collection_kind": self.database._collection_kind(group)})
        scope, parameters = self._structure_scope(project_inputs, input_only=not self.saved_results)
        with self.database.connection() as connection:
            if not connection.execute("SELECT 1 FROM molecule_structures s WHERE id=? AND group_id=?" + scope,
                                      (structure_id, self.group_id, *parameters)).fetchone():
                raise PermissionError("This structure is outside the selected input view.")
        if materialize:
            return self.database.structure_file(user, structure_id, materialize=True)
        return self.database.structure_file(user, structure_id)


    def preparation_versions(self, user, structure_ids):
        """Traverse only explicit, checksum-linked parent/child versions in this input view."""
        from mn_molecular_design_studio import dataset_inventory as inventory

        if self.saved_results or not structure_ids:
            return []
        group = self.database.group(self.group_id, user)
        project_inputs = inventory.filtered_project_inputs({**group, "collection_kind": self.database._collection_kind(group)})
        scope, params = self._structure_scope(project_inputs, input_only=True)
        with self.database.connection() as connection:
            if not connection.execute("""
                    SELECT 1 FROM molecule_structures WHERE group_id=? AND
                        json_extract(context,'$.derived_from_structure_id') IS NOT NULL LIMIT 1
                    """, (self.group_id,)).fetchone():
                return []
            rows = connection.execute(f"""
                WITH RECURSIVE visible AS (
                    SELECT s.id, s.molecule_id, s.label, s.context, s.created_at,
                        json_extract(s.context, '$.derived_from_structure_id') AS parent,
                        json_extract(s.context, '$.preparation_history.source_sha256') AS source_sha,
                        coalesce(json_extract(s.context,'$.portable_sha256'), json_extract(s.context,'$.content_sha256'),
                                 json_extract(s.context,'$.sha256')) AS digest
                    FROM molecule_structures s WHERE s.group_id=? {scope}
                ), links AS (
                    SELECT child.id, parent.id AS parent FROM visible child JOIN visible parent
                        ON child.parent=parent.id AND child.source_sha=parent.digest
                ), related(id) AS (
                    SELECT id FROM visible WHERE id IN (SELECT value FROM json_each(?))
                    UNION SELECT l.id FROM related r JOIN links l ON l.parent=r.id
                    UNION SELECT l.parent FROM related r JOIN links l ON l.id=r.id
                )
                SELECT v.id, v.molecule_id, v.label, v.context FROM visible v JOIN related r ON v.id=r.id
                WHERE EXISTS (SELECT 1 FROM links WHERE id=r.id OR parent=r.id)
                ORDER BY v.created_at, v.id
            """, (self.group_id, *params, json.dumps(structure_ids))).fetchall()
        return [{"id": row["id"], "molecule_id": row["molecule_id"],
                 "label": inventory.version_label(json.loads(row["context"]), row["label"])} for row in rows]

    def input_versions(self, user, family):
        """Read the exact versions explicitly linked inside this Dataset."""
        self.database.group(self.group_id, user)
        scope, parameters = self._structure_scope(False, input_only=True)
        with self.database.connection() as connection:
            return [
                {"id": row["id"], "molecule_id": row["molecule_id"], **json.loads(row["version"])}
                for row in connection.execute(
                    "SELECT s.id,s.molecule_id,json_extract(s.context,'$.input_version') AS version "
                    "FROM molecule_structures s WHERE s.group_id=? "
                    "AND json_extract(s.context,'$.input_version.family')=? "
                    f"{scope} "
                    "ORDER BY json_extract(s.context,'$.input_version.order'),s.created_at DESC,s.id",
                    (self.group_id, family, *parameters),
                )
            ]
