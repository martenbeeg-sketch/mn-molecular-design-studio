"""Durable molecular identities, collections, structures and score observations.

Group membership grants visibility. Scientific observations and representations
retain their own group/project context, even when molecular identities coincide.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import sqlite3
import tempfile
import time
import uuid
from contextlib import closing, contextmanager
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from mn_molecular_design_studio import dataset_access, molecule_imports as imports
from mn_molecular_design_studio.preparation_history import validate_history
from mn_molecular_design_studio.runtime import app_home
from mn_molecular_design_studio.output_vocabulary import PREFIX, normalize_metrics, sql_common_metrics

IMPORT_METHODS = {"user_uploads": "User uploads", "tool_inputs": "Tool inputs", "tool_output": "Tool output", "agent_inputs": "Agent inputs"}
COLLECTION_KINDS = {"curated", "generated", "reference", "inputs", "evaluation", "intermediate"}
_SYNC_TIMES: dict[str, float] = {}
_CAPTURE_REVISION_SCHEMA_READY: set[str] = set()
_BROWSER_REVISION_SCHEMA_READY: set[tuple] = set()


class ReviewConflictError(ValueError):
    """The human review changed since the editor's saved base revision."""


def _set_preparation_history(connection, structure_id, history):
    return connection.execute("""
        UPDATE molecule_structures
        SET context=json_set(context, '$.preparation_history', json(?))
        WHERE id=? AND json_extract(context, '$.preparation_history') IS NULL
    """, (_json(history), structure_id)).rowcount


def _save_import_row_source(connection, group_id, batch_key, source_name, checksum, row, molecule_id):
    provenance = {
        "type": "table_import_row", "import_batch_id": batch_key, "source_name": source_name,
        "source_sha256": checksum, "source_row": row["row_number"], "source_line": row.get("source_line"), "source_id": row.get("source_id") or "",
        "validation_status": row["status"], "raw_smiles": row["raw_smiles"], "canonical_smiles": row["canonical_smiles"],
        "warnings": row.get("warnings") or [], "errors": row.get("errors") or [],
    }
    if row.get("corrected_smiles"):
        provenance["corrected_smiles"] = row["corrected_smiles"]
    if row.get("review"):
        provenance["compound_review"] = row["review"]
    batch_id = batch_key.removeprefix("import-batch-")
    connection.execute("INSERT INTO molecule_sources VALUES (?,?,?,?) ON CONFLICT(source_key) DO UPDATE SET "
                       "molecule_id=excluded.molecule_id,group_id=excluded.group_id,provenance=excluded.provenance",
                       (f"import-row:{batch_id}:{row['row_number']}", molecule_id, group_id, _json(provenance)))


def _observation_identity(context):
    """Keep supplied selectors (including zero) without guessing missing lineage."""
    candidate = context.get("candidate") or {}
    raw = candidate.get("raw_metadata") or {}
    selection = raw.get("complex_analysis_selection") or {}
    layers = (context, candidate, raw, selection, context.get("row") or {})
    selectors = {}
    for key in ("candidate_id", "model_id", "model_index", "model", "pose_id", "pose_rank",
                "legacy_run_id", "replicate", "compound_id"):
        values = {str(layer[key]).strip() for layer in layers
                  if layer.get(key) is not None and str(layer[key]).strip()}
        if key == "pose_id":
            values.update(str(pose["id"]) for layer in layers
                          if isinstance(pose := layer.get("pose_identity"), dict) and pose.get("id") is not None)
        if values:
            selectors[key] = values
    # Source and calculation coordinates may differ (normalization/protonation).
    # A source digest identifies the retained representation; never replace the
    # recorded calculation digest with the source file's current bytes.
    digests = {str(layer["source_structure_digest"]) for layer in layers if layer.get("source_structure_digest")}
    if not digests:
        digests = {str(layer[key]) for layer in layers for key in ("structure_digest", "calculation_structure_digest", "pose_digest")
                   if layer.get(key)}
    if digests:
        selectors["digest"] = digests
    return selectors


def _observation_structure_matches(provenance, run_id, selectors):
    if provenance.get("run_id") != run_id:
        return False
    for key, values in selectors.items():
        if key == "digest":
            actual = provenance.get("portable_sha256") or provenance.get("sha256") or provenance.get("content_sha256")
        elif key == "pose_id":
            pose = provenance.get("pose_identity") or {}
            actual = provenance.get(key) if provenance.get(key) is not None else (pose.get("id") if isinstance(pose, dict) else pose)
        else:
            actual = provenance.get(key)
            if actual is None and key in {"legacy_run_id", "replicate", "compound_id"}:
                actual = (provenance.get("row") or {}).get(key)
        if actual is None or values != {str(actual).strip()}:
            return False
    return True


def _structure_model_evidence_compatible(path, content, existing_context, incoming_context):
    """Conservatively reconcile absent legacy model metadata from single-model coordinates."""
    model_fields = ("model_id", "model_index", "model")
    existing_values = {key: str(existing_context[key]).strip() for key in model_fields
                       if existing_context.get(key) is not None and str(existing_context[key]).strip()}
    incoming_values = {key: str(incoming_context[key]).strip() for key in model_fields
                       if incoming_context.get(key) is not None and str(incoming_context[key]).strip()}
    if existing_values and incoming_values and existing_values == incoming_values:
        return True
    if existing_values and incoming_values and existing_values != incoming_values:
        return False
    suffix = str(path).casefold()
    if suffix.endswith(".gz"):
        suffix = suffix[:-3]
    if not suffix.endswith((".pdb", ".ent", ".cif", ".mmcif")):
        return False
    try:
        parsed = imports.parse_structure(
            bytes(content), Path(path).name, include_ligands=True, require_model_selection=True,
        )[0]
    except (OSError, ValueError, TypeError):
        return False
    actual_model = str(parsed.get("model_id") or "")
    if not actual_model:
        return False
    # A missing value is unknown. Reuse is allowed only when the bytes contain
    # exactly one model and every recorded selector identifies that model.
    return all(value == actual_model for value in (*existing_values.values(), *incoming_values.values()))


def _json(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, allow_nan=False, default=str)


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="microseconds")


def _id(prefix, value):
    return prefix + hashlib.sha256(str(value).encode()).hexdigest()[:32]


def _finish_projection_upgrade(connection, rebuild_missing):
    """Complete public-query projection readiness through bounded batches."""
    while rebuild_missing(connection, batch_size=500):
        pass


def _local_capture_revision_triggers(connection):
    """Track local library edits without invalidating capture on peer imports."""
    connection.execute("BEGIN IMMEDIATE")
    try:
        connection.execute(
            "CREATE TABLE IF NOT EXISTS molecular_database_sync_state ("
            "singleton INTEGER PRIMARY KEY CHECK(singleton=1), "
            "local_revision INTEGER NOT NULL DEFAULT 0)"
        )
        connection.execute(
            "INSERT OR IGNORE INTO molecular_database_sync_state(singleton,local_revision) VALUES (1,0)"
        )

        def local_json(expression):
            return (
                f"(CASE WHEN json_valid({expression}) "
                f"THEN COALESCE(json_extract({expression}, '$._replica_node'), '') "
                f"ELSE '' END = '')"
            )

        def group_is_local(row):
            return local_json(f"(SELECT origin FROM molecule_groups WHERE id={row}.group_id)")

        triggers = {}
        triggers["molecule_groups"] = {
            "insert": local_json("NEW.origin"),
            "update": f"({local_json('NEW.origin')} OR {local_json('OLD.origin')})",
            "delete": local_json("OLD.origin"),
        }
        for table in ("molecule_members", "molecule_structures", "molecule_observations", "molecule_sources"):
            triggers[table] = {
                "insert": group_is_local("NEW"),
                "update": f"({group_is_local('NEW')} OR {group_is_local('OLD')})",
                "delete": group_is_local("OLD"),
            }
        triggers["external_library_records"] = {
            "insert": local_json("NEW.record_json"),
            "update": f"({local_json('NEW.record_json')} OR {local_json('OLD.record_json')})",
            "delete": local_json("OLD.record_json"),
        }
        # Human review annotations are replicated with the same peer stream as
        # molecular records.  They are not scientific Evaluations, but changes
        # must invalidate the peer-capture cache just like other local edits.
        triggers["complex_review_annotations"] = {
            "insert": "1",
            "update": "1",
            "delete": "1",
        }
        for table, conditions in triggers.items():
            for action, condition in conditions.items():
                event = action.upper()
                name = f"molecular_capture_revision_{table}_{action}"
                connection.execute(
                    f"CREATE TRIGGER IF NOT EXISTS {name} AFTER {event} ON {table} "
                    f"WHEN {condition} BEGIN "
                    "UPDATE molecular_database_sync_state SET local_revision=local_revision+1 WHERE singleton=1; "
                    "END"
                )
        connection.commit()
    except Exception:
        connection.rollback()
        raise


class MolecularDatabase:
    def __init__(self, root: Path | None = None):
        self.root = Path(root) if root is not None else app_home() / "database"
        self.root.mkdir(parents=True, exist_ok=True)
        self.path = self.root / "molecular_library.sqlite3"

    @contextmanager
    def connection(self):
        with closing(sqlite3.connect(self.path, timeout=30)) as connection:
            self._initialize_connection(connection)
            with connection:
                yield connection

    def _initialize_connection(self, connection):
        connection.row_factory = sqlite3.Row
        connection.create_function("studio_common_metrics", 3, sql_common_metrics, deterministic=True)
        connection.execute("PRAGMA foreign_keys=ON")
        connection.execute("PRAGMA busy_timeout=30000")
        connection.execute("PRAGMA journal_mode=WAL")
        connection.executescript('''
            CREATE TABLE IF NOT EXISTS molecules (
                id TEXT PRIMARY KEY, fingerprint TEXT NOT NULL UNIQUE,
                type TEXT NOT NULL, components TEXT NOT NULL, created_at TEXT NOT NULL
            );
            CREATE INDEX IF NOT EXISTS molecular_molecules_created
                ON molecules(created_at DESC,id ASC);
            CREATE TABLE IF NOT EXISTS molecule_groups (
                id TEXT PRIMARY KEY, name TEXT NOT NULL, owner_id TEXT NOT NULL,
                project_id TEXT NOT NULL DEFAULT '', import_method TEXT NOT NULL,
                origin TEXT NOT NULL DEFAULT '{}', schema_json TEXT NOT NULL DEFAULT '{}',
                created_at TEXT NOT NULL, updated_at TEXT NOT NULL
            );
            CREATE INDEX IF NOT EXISTS molecular_groups_access ON molecule_groups(project_id,owner_id);
            CREATE TABLE IF NOT EXISTS molecule_members (
                group_id TEXT NOT NULL REFERENCES molecule_groups(id),
                molecule_id TEXT NOT NULL REFERENCES molecules(id),
                name TEXT NOT NULL, components TEXT NOT NULL, metadata TEXT NOT NULL DEFAULT '{}',
                added_at TEXT NOT NULL, PRIMARY KEY(group_id,molecule_id)
            );
            CREATE INDEX IF NOT EXISTS molecular_members_by_molecule ON molecule_members(molecule_id);
            CREATE INDEX IF NOT EXISTS molecular_members_page ON molecule_members(group_id,added_at,molecule_id);
            CREATE TABLE IF NOT EXISTS molecule_structures (
                id TEXT PRIMARY KEY, molecule_id TEXT NOT NULL REFERENCES molecules(id),
                group_id TEXT NOT NULL REFERENCES molecule_groups(id), path TEXT NOT NULL,
                label TEXT NOT NULL, format TEXT NOT NULL, context TEXT NOT NULL,
                created_at TEXT NOT NULL
            );
            CREATE INDEX IF NOT EXISTS molecular_structure_lookup ON molecule_structures(molecule_id,group_id);
            CREATE INDEX IF NOT EXISTS molecular_structure_path ON molecule_structures(path);
            CREATE TABLE IF NOT EXISTS complex_review_annotations (
                id TEXT PRIMARY KEY,
                source_kind TEXT NOT NULL,
                subject_id TEXT NOT NULL,
                structure_ref TEXT NOT NULL DEFAULT '',
                evaluation_id TEXT NOT NULL DEFAULT '',
                user_id TEXT NOT NULL,
                status TEXT NOT NULL,
                note TEXT NOT NULL DEFAULT '',
                created_at TEXT NOT NULL,
                updated_at TEXT NOT NULL,
                UNIQUE(source_kind,subject_id,structure_ref,evaluation_id,user_id)
            );
            CREATE INDEX IF NOT EXISTS complex_review_lookup
                ON complex_review_annotations(source_kind,subject_id,structure_ref,evaluation_id,user_id);
            -- Local edit generations, not a second review store or peer identity.
            -- Keep deletion generations to reject stale forms after delete/recreate.
            CREATE TABLE IF NOT EXISTS complex_review_versions (
                id TEXT PRIMARY KEY, revision INTEGER NOT NULL
            );
            CREATE TRIGGER IF NOT EXISTS complex_review_version_insert
            AFTER INSERT ON complex_review_annotations BEGIN
                INSERT INTO complex_review_versions(id,revision) VALUES (NEW.id,1)
                ON CONFLICT(id) DO UPDATE SET revision=revision+1;
            END;
            CREATE TRIGGER IF NOT EXISTS complex_review_version_update
            AFTER UPDATE ON complex_review_annotations
            WHEN NEW.status IS NOT OLD.status OR NEW.note IS NOT OLD.note
                OR NEW.updated_at IS NOT OLD.updated_at OR NEW.created_at IS NOT OLD.created_at
            BEGIN
                INSERT INTO complex_review_versions(id,revision) VALUES (NEW.id,1)
                ON CONFLICT(id) DO UPDATE SET revision=revision+1;
            END;
            CREATE TRIGGER IF NOT EXISTS complex_review_version_delete
            AFTER DELETE ON complex_review_annotations BEGIN
                INSERT INTO complex_review_versions(id,revision) VALUES (OLD.id,1)
                ON CONFLICT(id) DO UPDATE SET revision=revision+1;
            END;
            CREATE INDEX IF NOT EXISTS target_residue_numbering_by_digest ON molecule_structures (
                coalesce(json_extract(context,'$.portable_sha256'), json_extract(context,'$.sha256'),
                         json_extract(context,'$.content_sha256'))
            ) WHERE json_type(context, '$.target_residue_numbering') = 'object';
            CREATE INDEX IF NOT EXISTS target_numbering_author_records ON molecule_structures(id)
                WHERE json_type(context, '$.target_numbering_maps') = 'object';
            CREATE TABLE IF NOT EXISTS complex_reference_contexts (
                id TEXT PRIMARY KEY,
                user_id TEXT NOT NULL,
                source_molecule_id TEXT NOT NULL,
                source_structure_id TEXT NOT NULL,
                source_group_id TEXT NOT NULL,
                source_structure_digest TEXT NOT NULL,
                source_model_id TEXT NOT NULL DEFAULT '',
                source_component_chain TEXT NOT NULL,
                reference_molecule_id TEXT NOT NULL,
                reference_structure_id TEXT NOT NULL,
                reference_group_id TEXT NOT NULL,
                reference_structure_digest TEXT NOT NULL,
                reference_model_id TEXT NOT NULL DEFAULT '',
                reference_component_chain TEXT NOT NULL,
                mapping_json TEXT NOT NULL,
                created_at TEXT NOT NULL,
                updated_at TEXT NOT NULL,
                UNIQUE(user_id,source_molecule_id,source_structure_id,source_component_chain)
            );
            CREATE INDEX IF NOT EXISTS complex_reference_context_lookup
                ON complex_reference_contexts(user_id,source_molecule_id,source_structure_id,source_component_chain);
            CREATE TABLE IF NOT EXISTS molecule_observations (
                id TEXT PRIMARY KEY, molecule_id TEXT NOT NULL REFERENCES molecules(id),
                group_id TEXT NOT NULL REFERENCES molecule_groups(id), namespace TEXT NOT NULL,
                run_id TEXT NOT NULL, metrics TEXT NOT NULL, context TEXT NOT NULL,
                created_at TEXT NOT NULL
            );
            CREATE INDEX IF NOT EXISTS molecular_results_by_run ON molecule_observations(run_id,group_id);
            CREATE INDEX IF NOT EXISTS molecular_score_lookup ON molecule_observations(molecule_id,namespace,created_at);
            CREATE INDEX IF NOT EXISTS molecular_pending_owner_structure ON molecule_observations(id)
                WHERE COALESCE(json_extract(context,'$.source_structure_owner_node'),'')!=''
                AND COALESCE(json_extract(context,'$.source_structure_owner_group_id'),'')!=''
                AND COALESCE(json_extract(context,'$.source_structure_owner_structure_id'),'')!=''
                AND COALESCE(json_extract(context,'$.source_structure_reference_status'),'')!='resolved';
            CREATE TABLE IF NOT EXISTS molecule_sources (
                source_key TEXT PRIMARY KEY, molecule_id TEXT NOT NULL REFERENCES molecules(id),
                group_id TEXT NOT NULL REFERENCES molecule_groups(id), provenance TEXT NOT NULL
            );
            CREATE INDEX IF NOT EXISTS molecular_saved_sources_by_run
                ON molecule_sources(json_extract(provenance,'$.run_id'),json_extract(provenance,'$.task_group'))
                WHERE json_extract(provenance,'$.saved_selection')=1;
            CREATE INDEX IF NOT EXISTS molecular_source_lookup ON molecule_sources(molecule_id,group_id);
            CREATE INDEX IF NOT EXISTS molecular_observation_lookup ON molecule_observations(molecule_id,group_id);
            CREATE TABLE IF NOT EXISTS molecular_ingestions (
                source_key TEXT PRIMARY KEY, signature TEXT NOT NULL, updated_at TEXT NOT NULL
            );
            CREATE TABLE IF NOT EXISTS molecule_import_batches (
                id TEXT PRIMARY KEY,
                group_id TEXT NOT NULL REFERENCES molecule_groups(id),
                created_by TEXT NOT NULL,
                source_name TEXT NOT NULL,
                source_sha256 TEXT NOT NULL,
                source_path TEXT NOT NULL DEFAULT '',
                mapping_json TEXT NOT NULL,
                summary_json TEXT NOT NULL,
                created_at TEXT NOT NULL
            );
            CREATE INDEX IF NOT EXISTS molecular_import_batches_group ON molecule_import_batches(group_id,created_at DESC);
            CREATE TABLE IF NOT EXISTS molecule_import_rows (
                batch_id TEXT NOT NULL REFERENCES molecule_import_batches(id) ON DELETE CASCADE,
                row_number INTEGER NOT NULL,
                source_id TEXT NOT NULL DEFAULT '',
                name TEXT NOT NULL DEFAULT '',
                raw_smiles TEXT NOT NULL DEFAULT '',
                canonical_smiles TEXT NOT NULL DEFAULT '',
                connectivity_smiles TEXT NOT NULL DEFAULT '',
                status TEXT NOT NULL,
                duplicate_of_row INTEGER,
                stereo_variant_of_row INTEGER,
                warnings_json TEXT NOT NULL DEFAULT '[]',
                errors_json TEXT NOT NULL DEFAULT '[]',
                descriptors_json TEXT NOT NULL DEFAULT '{}',
                source_data_json TEXT NOT NULL DEFAULT '{}',
                molecule_id TEXT REFERENCES molecules(id),
                matched_existing INTEGER NOT NULL DEFAULT 0,
                PRIMARY KEY(batch_id,row_number)
            );
            CREATE INDEX IF NOT EXISTS molecular_import_rows_status ON molecule_import_rows(batch_id,status,row_number);
            CREATE INDEX IF NOT EXISTS molecular_import_rows_molecule ON molecule_import_rows(molecule_id);
            CREATE TABLE IF NOT EXISTS external_library_records (
                id TEXT PRIMARY KEY, record_json TEXT NOT NULL,
                created_at TEXT NOT NULL, updated_at TEXT NOT NULL
            );
        ''')
        schema_key = str(self.path.resolve())
        if schema_key not in _CAPTURE_REVISION_SCHEMA_READY:
            _local_capture_revision_triggers(connection)
            _CAPTURE_REVISION_SCHEMA_READY.add(schema_key)
        from mn_molecular_design_studio.evaluations import install_schema
        install_schema(connection)
        from mn_molecular_design_studio.scientific_lineage import install_schema as install_lineage
        install_lineage(connection)
        from mn_molecular_design_studio.entity_names import install_schema as install_names
        install_names(connection)
        from mn_molecular_design_studio.datasets import install_schema as install_datasets
        install_datasets(connection)
        identity = self.path.stat()
        browser_key = (schema_key, identity.st_dev, identity.st_ino)
        browser_installed = browser_key not in _BROWSER_REVISION_SCHEMA_READY
        if browser_installed:
            from mn_molecular_design_studio.browser_revision import install_schema as install_browser_revision
            install_browser_revision(connection)
        # Bootstrap writes must finish before callers can begin their own
        # transaction or open another connection during peer replay.
        connection.commit()
        if browser_installed:
            _BROWSER_REVISION_SCHEMA_READY.add(browser_key)

    _can_read = staticmethod(dataset_access.can_read)

    def group(self, group_id: str, user: dict, *, write=False) -> dict:
        with self.connection() as connection:
            return self._named_group(connection, group_id, user, write=write)

    def _named_group(self, connection, group_id, user, *, write=False):
        from mn_molecular_design_studio.entity_names import records
        from mn_molecular_design_studio.entity_properties import project_groups

        result = self._group(connection, group_id, user, write=write)
        project_groups([result], records(connection))
        return result

    def _group(self, connection, group_id, user, *, write=False):
        row = connection.execute("SELECT * FROM molecule_groups WHERE id=?", (group_id,)).fetchone()
        if not row or not self._can_read(row, user):
            raise PermissionError("This molecule group is not accessible.")
        if write and json.loads(row["origin"]).get("preparation_release"):
            raise PermissionError("Review snapshots are immutable. Save a personal version to make changes.")
        if write and row["project_id"]:
            from mn_molecular_design_studio.project_lifecycle import require_mutable_project
            require_mutable_project(row["project_id"])
        if write and user.get("role") != "admin" and row["owner_id"] != user["id"]:
            raise PermissionError("Only the group owner or an administrator can change this group.")
        if write and json.loads(row["origin"]).get("_replica_node"):
            raise PermissionError("Edit this group on its source workstation, or create a local group from the selection.")
        result = dict(row)
        result["origin"] = json.loads(result["origin"])
        result["schema"] = json.loads(result.pop("schema_json"))
        return dataset_access.describe(result, user)

    @staticmethod
    def _collection_kind(group) -> str:
        origin = group.get("origin") if isinstance(group, dict) else None
        if isinstance(origin, str):
            try:
                origin = json.loads(origin)
            except (TypeError, ValueError):
                origin = {}
        origin = origin if isinstance(origin, dict) else {}
        kind = origin.get("collection_kind")
        if kind in COLLECTION_KINDS:
            return kind
        # Old automatically indexed job groups are kept in the all-indexed
        # view. Groups created or imported by users remain in the library.
        return "intermediate" if origin.get("type") == "job" else "curated"

    @staticmethod
    def _is_smoke_test_group(group) -> bool:
        from mn_molecular_design_studio.molecular_database_visibility import is_confirmed_development_group
        return is_confirmed_development_group(group)

    def groups(self, user: dict, *, project_id="", scope="organization", methods=None, collection="all",
               hide_smoke_test=False) -> list[dict]:
        if collection not in {"all", "library"}:
            raise ValueError("Collection must be 'all' or 'library'.")
        if scope not in {"organization", "all", "mine", "shared"}:
            raise ValueError("Scope must be 'mine', 'shared', or 'all'.")
        if user.get("role") == "admin":
            accessible_projects = None
        else:
            from mn_molecular_design_studio.auth import accessible_project_ids
            accessible_projects = set(accessible_project_ids(user))
        with self.connection() as connection:
            rows = connection.execute("SELECT g.*, COUNT(mm.molecule_id) AS molecule_count FROM molecule_groups g "
                                      "LEFT JOIN molecule_members mm ON mm.group_id=g.id GROUP BY g.id ORDER BY g.updated_at DESC").fetchall()
            from mn_molecular_design_studio.entity_names import records
            labels = records(connection)
        result = []
        for row in rows:
            item = {**dict(row), "origin": json.loads(row["origin"]), "schema": json.loads(row["schema_json"])}
            if not dataset_access.can_read(item, user, accessible_projects):
                continue
            dataset_access.describe(item, user, accessible_projects)
            item["collection_kind"] = self._collection_kind(item)
            if project_id and project_id not in item["shared_projects"]:
                continue
            if scope == "mine" and (row["owner_id"] != user["id"] or bool(row["project_id"])):
                continue
            if scope == "shared" and item["visibility"] == "personal":
                continue
            if collection == "library":
                from mn_molecular_design_studio.molecular_database_visibility import is_unreviewed_screening_shortlist
                if is_unreviewed_screening_shortlist(item):
                    continue
            if hide_smoke_test and self._is_smoke_test_group(item):
                continue
            if not row["molecule_count"] and row["import_method"] not in {"user_uploads", "agent_inputs"}:
                continue
            if collection == "library" and item["collection_kind"] not in {"curated", "generated", "reference"}:
                continue
            if methods and row["import_method"] not in methods:
                continue
            result.append(item)
        from mn_molecular_design_studio.entity_properties import project_groups
        return project_groups(result, labels)

    def _authorize_group_ids_for_query(self, user: dict, group_ids: list[str]) -> set[str]:
        """Authorize only the requested group IDs instead of rescanning the catalog."""
        requested = list(dict.fromkeys(str(value) for value in group_ids if str(value)))
        if not requested:
            return set()
        with self.connection() as connection:
            rows = connection.execute(
                "SELECT id,owner_id,project_id,origin FROM molecule_groups "
                "WHERE id IN (SELECT value FROM json_each(?))", (_json(requested),)
            ).fetchall()
        found = {str(row["id"]) for row in rows}
        if found != set(requested):
            raise PermissionError("One or more selected Database collections are not accessible.")
        from mn_molecular_design_studio.auth import accessible_project_ids
        projects = None if user.get("role") == "admin" else set(accessible_project_ids(user))
        if any(not dataset_access.can_read(row, user, projects) for row in rows):
            raise PermissionError("One or more selected Database collections are not accessible.")
        return found

    def create_group(self, user: dict, name: str, *, project_id="", import_method="user_uploads", origin=None, group_id=None, schema=None) -> str:
        with self.connection() as connection:
            return self._create_group(connection, user, name, project_id=project_id, import_method=import_method,
                                      origin=origin, group_id=group_id, schema=schema)

    def selection_structures(self, connection, user, structure_ids):
        """Resolve only explicitly chosen files, including poses linked across result groups."""
        if not structure_ids:
            return {}
        rows = connection.execute("""
            SELECT s.*, g.owner_id, g.project_id, g.origin
            FROM molecule_structures s JOIN molecule_groups g ON g.id=s.group_id
            JOIN molecule_members mm ON mm.group_id=s.group_id AND mm.molecule_id=s.molecule_id
            WHERE s.id IN (SELECT value FROM json_each(?))
        """, (_json(list(structure_ids)),))
        access, found = {}, {}
        for row in rows:
            group = row["group_id"]
            if group not in access:
                access[group] = self._can_read(row, user)
            if access[group]:
                found[row["id"]] = dict(row)
        if set(found) != set(structure_ids):
            raise PermissionError("Some selected structures are missing or inaccessible. Refresh the selection.")
        return found

    def _stage_selection(self, user, selected, source_structures, *, linked_results=False, expected_digests=None):
        # Fetch verified bytes before taking the write lock. Group membership,
        # permissions and file references are checked again inside the transaction.
        with self.connection() as connection:
            rows = self.selection_structures(connection, user, [sid for _, _, sid in source_structures])
        files = {}
        for group, molecule, sid in source_structures:
            row = rows[sid]
            if molecule not in selected or (row["group_id"], row["molecule_id"]) != (group, molecule):
                raise ValueError("A selected structure does not match its source collection and molecule.")
            if sid in files:
                continue
            content, _ = self._read_authorized_structure(row, user)
            if expected_digests is not None and hashlib.sha256(content).hexdigest() != expected_digests.get(sid):
                raise ValueError("This file no longer matches the selected version. Reopen the result.")
            path = self._store_file("selection." + row["format"], content)
            source = json.loads(row["context"])
            # Retain coordinate provenance, never replica pointers or result admission flags.
            context = {key: source[key] for key in (
                "input_version", "preparation_history", "source_filename", "pdb_id", "pdb_provenance",
                "coordinate_partner_type", "source_model_number", "source_model_id", "source_sha256",
                "source_archive", "archive_member", "source_pdb_id", "target_pdb_id", "source_run_id",
                "molecule_index", "dimensions", "source_row", "preparation_run_id",
            ) if key in source}
            context.update(source_group_id=group, source_structure_id=sid, content_sha256=path.stem)
            if linked_results:
                # The saved link resolves the run with live permissions. Do not
                # embed a private run label in a file that can later be shared.
                context.pop("source_run_id", None)
            elif source.get("run_id"):
                context["source_run_id"] = source["run_id"]
            context.update(portable=True, portable_sha256=path.stem)
            files[sid] = (str(path), _json(context))
        return rows, files

    def create_group_with_members(self, user, name, ids, *, project_id="", origin=None, source_groups=None,
                                  source_structures=(), member_origins=None, extra_records=(), expected_digests=None):
        """Create a collection from the selected memberships in a single database snapshot."""
        selected = list(dict.fromkeys(ids))
        if source_groups is not None and (set(source_groups) != set(selected) or
                any(not isinstance(value, str) or not value for value in source_groups.values())):
            raise ValueError("Select a source collection for each molecule.")
        from mn_molecular_design_studio.molecule_schema import validate_record

        if source_structures:
            linked = ((origin or {}).get("dataset_registration") or {}).get("result_sources")
            originals, files = self._stage_selection(user, set(selected), source_structures,
                                                    linked_results=bool(linked), expected_digests=expected_digests)
        with self.connection() as connection:
            connection.execute("BEGIN IMMEDIATE")
            if source_structures and self.selection_structures(connection, user, originals) != originals:
                raise ValueError("The selected structures changed during save. Refresh the selection.")
            if release := (origin or {}).get("preparation_release"):
                if len(selected) != 1 or len(source_structures) != 1:
                    raise ValueError("A review must cover exactly one structure.")
                context = json.loads(files[source_structures[0][2]][1])
                history = context.get("preparation_history")
                if (context.get("content_sha256") != release["sha256"]
                        or hashlib.sha256(_json(history).encode()).hexdigest() != release["history_sha256"]):
                    raise ValueError("The preparation changed before submission.")
                if connection.execute("""
                    SELECT 1 FROM molecule_groups WHERE owner_id=?
                    AND json_extract(origin,'$.preparation_release.sha256')=?
                    AND json_extract(origin,'$.preparation_release.state') IN ('pending','approved')
                    LIMIT 1""", (user["id"], release["sha256"])).fetchone():
                    raise ValueError("You already submitted these exact coordinates.")
            group_id = self._create_group(connection, user, name, project_id=project_id, origin=origin)
            if not selected and not extra_records:
                return group_id
            # One identity can have different names and metadata in several
            # collections. Never substitute a newer row for an explicit source.
            rows = connection.execute("""
                SELECT mm.*, g.owner_id, g.project_id, g.origin
                FROM molecule_members mm JOIN molecule_groups g ON g.id=mm.group_id
                WHERE mm.molecule_id IN (SELECT value FROM json_each(?))
                ORDER BY mm.added_at DESC, mm.group_id
            """, (_json(selected),))
            access, found = {}, set()
            stamp = _now()
            for row in rows:
                identifier, source = row["molecule_id"], row["group_id"]
                if identifier in found or (source_groups is not None and source_groups[identifier] != source):
                    continue
                if source not in access:
                    access[source] = self._can_read(row, user)
                if not access[source]:
                    continue
                metadata = json.loads(row["metadata"])
                if member_origins and identifier in member_origins:
                    metadata["dataset_origins"] = sorted(set(member_origins[identifier]))
                validate_record({"components": json.loads(row["components"]), "metadata": metadata}, {})
                connection.execute("INSERT INTO molecule_members VALUES (?,?,?,?,?,?)",
                    (group_id, identifier, row["name"], row["components"], _json(metadata), stamp))
                found.add(identifier)
            if found != set(selected):
                raise PermissionError("Some selected molecules are missing or inaccessible. Refresh the selection.")
            if source_structures:
                for sid, (path, context) in files.items():
                    row = originals[sid]
                    connection.execute("INSERT INTO molecule_structures VALUES (?,?,?,?,?,?,?,?)", (
                        _id("structure-", _json([group_id, sid])), row["molecule_id"], group_id,
                        path, row["label"], row["format"], context, stamp))
            # Registered screens and MD snapshots have no corresponding input
            # membership. Commit their verified bytes with the SQL selections.
            for record in extra_records:
                validate_record(record, {})
                if any("path" in item or not isinstance(item.get("content"), bytes)
                       for item in record.get("files", ())):
                    raise ValueError("Provide the original file contents for each imported structure.")
                self._put(connection, group_id, record, preserve_existing=True)
            return group_id

    def _create_group(self, connection, user: dict, name: str, *, project_id="", import_method="user_uploads", origin=None, group_id=None, schema=None) -> str:
        from mn_molecular_design_studio.molecule_schema import validate_schema
        validate_schema(schema or {})
        from mn_molecular_design_studio.auth import require_project_access
        require_project_access(user, project_id or None)
        if not str(name).strip():
            raise ValueError("Name the group.")
        if import_method not in IMPORT_METHODS:
            raise ValueError("Unknown import method.")
        group_id = group_id or str(uuid.uuid4())
        if len(group_id) > 160:
            raise ValueError("Invalid group ID.")
        stamp = _now()
        existing = connection.execute("SELECT * FROM molecule_groups WHERE id=?", (group_id,)).fetchone()
        if existing:
            if not self._can_read(existing, user) or (existing["owner_id"] != user["id"] and user.get("role") != "admin"):
                raise PermissionError("The group ID belongs to another owner.")
            return group_id
        connection.execute("INSERT INTO molecule_groups VALUES (?,?,?,?,?,?,?,?,?)", (
            group_id, str(name).strip()[:250], str(user["id"]), str(project_id or ""), import_method,
            _json(origin or {"type": "user", "user_id": user["id"]}), _json(schema or {}), stamp, stamp))
        return group_id

    def set_group_project(self, user: dict, group_id: str, project_id: str) -> dict:
        """Move an existing molecule collection into a project without changing identities."""
        from mn_molecular_design_studio.auth import require_project_access
        from mn_molecular_design_studio.workspace import validate_project_id

        selected_project = validate_project_id(project_id)
        if not selected_project:
            raise ValueError("Choose a valid project for this molecule collection.")
        require_project_access(user, selected_project)
        group = self.group(group_id, user, write=True)
        stamp = _now()
        with self.connection() as connection:
            connection.execute(
                "UPDATE molecule_groups SET project_id=?,updated_at=? WHERE id=?",
                (selected_project, stamp, group_id),
            )
        return self.group(group_id, user)

    def _put(self, connection, group_id: str, record: dict, *, source_key="", origin=None, stamp=None,
             preserve_existing=False):
        components, fingerprint, kind = imports.canonical_components(record["components"])
        if record.get("identity_context"):
            fingerprint = hashlib.sha256((fingerprint + _json(record["identity_context"])).encode()).hexdigest()
        molecule_id = "mol-" + fingerprint[:32]
        stamp = stamp or _now()
        connection.execute("INSERT OR IGNORE INTO molecules VALUES (?,?,?,?,?)",
                           (molecule_id, fingerprint, kind, _json(components), stamp))
        existing = connection.execute("SELECT name,metadata FROM molecule_members WHERE group_id=? AND molecule_id=?", (group_id, molecule_id)).fetchone()
        supplied_metadata = record.get("metadata") or {}
        if preserve_existing:
            metadata = dict(supplied_metadata)
            if existing:
                for key, value in json.loads(existing["metadata"]).items():
                    if value not in (None, ""):
                        metadata[key] = value
            saved_name = existing["name"] if existing else str(record.get("name") or molecule_id)[:250]
        else:
            metadata = {**(json.loads(existing["metadata"]) if existing else {}), **supplied_metadata}
            saved_name = str(record.get("name") or molecule_id)[:250]
        if existing:
            from mn_molecular_design_studio.design_creation import valid_creation
            original_creation = json.loads(existing["metadata"]).get("design_creation")
            if valid_creation(original_creation):
                metadata["design_creation"] = original_creation
        if not existing:
            from mn_molecular_design_studio.scientific_naming import prepare_design_name
            saved_name, metadata = prepare_design_name(connection, group_id, {**record, "name": saved_name}, metadata, origin or {})
        connection.execute("INSERT INTO molecule_members VALUES (?,?,?,?,?,?) ON CONFLICT(group_id,molecule_id) "
                           "DO UPDATE SET metadata=excluded.metadata", (
                               group_id, molecule_id, saved_name, _json(components), _json(metadata), stamp))
        if source_key:
            connection.execute("INSERT INTO molecule_sources VALUES (?,?,?,?) ON CONFLICT(source_key) DO UPDATE SET "
                               "molecule_id=excluded.molecule_id,group_id=excluded.group_id,provenance=excluded.provenance",
                               (source_key, molecule_id, group_id, _json({**(origin or {}), **record.get("import_source", {})})))
        for item in record.get("files") or []:
            source_path = item.get("path")
            path = Path(source_path) if source_path else self._store_file(item["name"], item["content"])
            context = {**(origin or {}), **{key: value for key, value in item.items() if key not in {"path", "content", "name", "label"}}}
            content = path.read_bytes()
            content_digest = hashlib.sha256(content).hexdigest()
            if content_digest:
                context.setdefault("content_sha256", content_digest)
            history = context.pop("preparation_history", None)
            if history:
                validate_history(history, content_digest)
            structure_id = _id("structure-", _json([molecule_id, group_id, str(path), context]))
            original_label = str(item.get("label") or path.name)
            path = self._retain_structure(path, content, context)
            inserted = connection.execute("INSERT OR IGNORE INTO molecule_structures VALUES (?,?,?,?,?,?,?,?)", (
                structure_id, molecule_id, group_id, str(path), original_label,
                path.suffix.lower().lstrip("."), _json(context), stamp))
            if not inserted.rowcount:
                # Reimports keep the existing structure ID and any saved annotations.
                connection.execute("UPDATE molecule_structures SET path=?,context=json_set(context, '$.portable', json('true'), "
                                   "'$.portable_sha256', ?) WHERE id=?", (str(path), content_digest, structure_id))
            if history:
                _set_preparation_history(connection, structure_id, history)
        connection.execute("UPDATE molecule_groups SET updated_at=? WHERE id=?", (stamp, group_id))
        return molecule_id

    def _retain_structure(self, path, content, context):
        digest = hashlib.sha256(content).hexdigest()
        if not content or any(context.get(field) and context[field] != digest
                              for field in ("portable_sha256", "content_sha256", "sha256", "validated_content_sha256")):
            raise ValueError("The structure does not match its recorded checksum.")
        destination = self._store_file(path.name, content)
        context.update(portable=True, portable_sha256=digest)
        return destination

    def _store_file(self, name: str, content: bytes) -> Path:
        suffix = Path(name).suffix.lower()
        if suffix not in {".pdb", ".ent", ".cif", ".mmcif", ".pdbqt", ".sdf", ".mol", ".mol2", ".fasta", ".fa"}:
            raise ValueError("Unsupported molecular structure file.")
        return self._store_molecular_blob(suffix, content)

    def _store_molecular_blob(self, suffix, content):
        digest = hashlib.sha256(content).hexdigest()
        directory = self.root / "molecular_files" / digest[:2]
        directory.mkdir(parents=True, exist_ok=True)
        path = directory / (digest + suffix)
        if path.exists():
            if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
                raise ValueError("Stored molecular file content digest mismatch.")
        else:
            with tempfile.NamedTemporaryFile(dir=directory, delete=False) as temporary:
                temporary.write(content)
                temporary_path = Path(temporary.name)
            os.replace(temporary_path, path)
        return path

    def _import_source_path(self, name, digest):
        if not re.fullmatch(r"[a-f0-9]{64}", digest):
            raise ValueError("Invalid source checksum.")
        suffix = Path(name).suffix.lower()
        if suffix not in {".csv", ".tsv", ".txt", ".xlsx", ".xlsm", ".xls", ".smi", ".smiles"}:
            suffix = ".bin"
        path = self.root.resolve() / "molecular_import_sources" / digest[:2] / (digest + suffix)
        if path.resolve() != path:
            raise ValueError("The saved upload is outside its original storage location.")
        return path

    def _store_import_source(self, name: str, content: bytes) -> Path:
        """Atomically store verified bytes, repairing any damaged copy of the same upload."""
        digest = hashlib.sha256(content).hexdigest()
        path = self._import_source_path(name, digest)
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.is_file() and path.stat().st_size == len(content):
            with path.open("rb") as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() == digest:
                    return path
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as temporary:
            temporary_path = Path(temporary.name)
            try:
                temporary.write(content)
                temporary.flush()
                os.replace(temporary_path, path)
            finally:
                temporary_path.unlink(missing_ok=True)
        return path

    def group_identity_map(self, user, group_id, *, fingerprints=None):
        """Return canonical structure fingerprints already present in a group."""
        self.group(group_id, user)
        # Drive small append previews from the source IDs and use the unique
        # fingerprint index. The destination may contain many more entries.
        source = "molecules m"
        parameters = [group_id]
        if fingerprints is not None:
            source = "json_each(?) incoming CROSS JOIN molecules m ON m.fingerprint=incoming.value"
            parameters.insert(0, _json(list(fingerprints)))
        with self.connection() as connection:
            rows = connection.execute(
                f"SELECT m.fingerprint,m.id,mm.name FROM {source} "
                "JOIN molecule_members mm ON mm.molecule_id=m.id WHERE mm.group_id=?", parameters,
            ).fetchall()
        return {row["fingerprint"]: {"id": row["id"], "name": row["name"]} for row in rows}

    def external_library_record(self, library_id):
        """Read metadata for an external compound library; compounds stay in their source files."""
        with self.connection() as connection:
            row = connection.execute("SELECT record_json FROM external_library_records WHERE id=?", (str(library_id),)).fetchone()
        if not row:
            raise KeyError("External library metadata record not found.")
        return json.loads(row["record_json"])

    def external_library_records(self):
        with self.connection() as connection:
            rows = connection.execute("SELECT record_json FROM external_library_records ORDER BY updated_at DESC,id").fetchall()
        return [json.loads(row["record_json"]) for row in rows]

    def save_external_library_record(self, record):
        """Store one metadata-only library record in the app's SQLite database."""
        library_id = str(record.get("id") or "")
        if not library_id.startswith("lib-"):
            raise ValueError("External library records require a valid library ID.")
        stamp = _now()
        with self.connection() as connection:
            existing = connection.execute("SELECT created_at FROM external_library_records WHERE id=?", (library_id,)).fetchone()
            created_at = str(record.get("created_at") or (existing["created_at"] if existing else stamp))
            record = {**record, "created_at": created_at, "updated_at": stamp}
            connection.execute(
                "INSERT INTO external_library_records VALUES (?,?,?,?) "
                "ON CONFLICT(id) DO UPDATE SET record_json=excluded.record_json,updated_at=excluded.updated_at",
                (library_id, _json(record), created_at, stamp),
            )
        return record

    def _save_import_audit(self, connection, user, group_id, audit, records, molecule_ids, source_content=None, batch_id=None):
        if not audit:
            return
        batch_id = str(batch_id or uuid.uuid4().hex)
        if not re.fullmatch(r"[A-Za-z0-9_-]{1,100}", batch_id):
            raise ValueError("Invalid import batch ID.")
        source_name = Path(str(audit.get("source_name") or "source file")).name[:250]
        source_sha256 = str(audit.get("source_sha256") or "")
        if not re.fullmatch(r"[0-9a-f]{64}", source_sha256):
            raise ValueError("The import source checksum is invalid.")
        if source_content is not None and hashlib.sha256(source_content).hexdigest() != source_sha256:
            raise ValueError("The uploaded source no longer matches its validation report.")
        if source_content is not None and len(source_content) > imports.MAX_BYTES:
            raise ValueError("The original import file exceeds 100 MB.")
        mapping = audit.get("mapping") or {}
        summary = audit.get("summary") or {}
        rows = audit.get("rows") or []
        if len(rows) > imports.MAX_ROWS:
            raise ValueError("An import report can contain at most 100,000 rows.")
        source_path = ""
        if source_content is not None:
            source_path = str(self._import_source_path(source_name, source_sha256))
        molecule_by_smiles = {}
        for record, molecule_id in zip(records, molecule_ids):
            smiles = next((component.get("smiles") for component in record.get("components", [])
                           if component.get("type") == "small_molecule"), None)
            if smiles:
                molecule_by_smiles.setdefault(smiles, molecule_id)
        batch_key = "import-batch-" + batch_id
        created_at = _now()
        connection.execute(
            "INSERT INTO molecule_import_batches VALUES (?,?,?,?,?,?,?,?,?)",
            (batch_key, group_id, str(user["id"]), source_name, source_sha256, source_path,
             _json(mapping), _json(summary), created_at),
        )
        for row in rows:
            row_number = int(row.get("row_number") or 0)
            if row_number < 1:
                raise ValueError("Invalid source row number in the import report.")
            canonical = str(row.get("canonical_smiles") or "")
            molecule_id = molecule_by_smiles.get(canonical)
            if molecule_id and row.get("status") in {"valid", "duplicate"}:
                row["molecule_id"] = molecule_id
            if molecule_id:
                _save_import_row_source(connection, group_id, batch_key, source_name, source_sha256, row, molecule_id)
            source_data = row.get("source_data") or {}
            descriptors = dict(row.get("descriptors") or {})
            if row.get("corrected_smiles"):
                descriptors["corrected_smiles"] = row["corrected_smiles"]
            if row.get("review"):
                descriptors["compound_review"] = row["review"]
            descriptors["source_line"] = row.get("source_line")
            descriptors["normalized_compound_id"] = row.get("compound_id") or ""
            descriptors["annotation_stripped_candidate"] = row.get("annotation_stripped_candidate") or ""
            descriptors["candidate_status"] = row.get("candidate_status") or ""
            if row.get("report_only"):
                descriptors["report_only"] = True
            if row.get("suggested_smiles"):
                descriptors["suggested_smiles"] = row["suggested_smiles"]
            connection.execute(
                "INSERT INTO molecule_import_rows VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (batch_key, row_number, str(row.get("source_id") or "")[:250], str(row.get("name") or "")[:250],
                 str(row.get("raw_smiles") or ""), canonical, str(row.get("connectivity_smiles") or ""),
                 str(row.get("status") or "unknown"), row.get("duplicate_of_row"), row.get("stereo_variant_of_row"),
                 _json(row.get("warnings") or []), _json(row.get("errors") or []), _json(descriptors),
                 _json(source_data), molecule_id, int(bool(row.get("matched_existing")))),
            )

        # Do not publish a file for a malformed audit row or a failed insert.
        if source_content is not None:
            self._store_import_source(source_name, source_content)

    def restore_compound_reviews(self, user, group_id, batch_id, revised):
        """Resolve rejected rows in place using verified and revalidated review evidence."""
        from mn_molecular_design_studio.datasets import input_records, is_dataset
        from mn_molecular_design_studio.molecule_schema import validate_record

        group = self.group(group_id, user, write=True)
        if not is_dataset(group):
            raise ValueError("Select the original compound Dataset.")
        reviewed = [row for row in revised["rows"] if row.get("review")]
        structures = {record["components"][0]["smiles"]: record for record in input_records(revised["records"])}
        restored = added = 0
        with self.connection() as connection:
            connection.execute("BEGIN IMMEDIATE")
            batch = connection.execute("SELECT * FROM molecule_import_batches WHERE id=? AND group_id=?",
                                       (batch_id, group_id)).fetchone()
            saved_mapping = {key: value for key, value in json.loads(batch["mapping_json"]).items()
                             if key != "corrections"} if batch else {}
            proposed_mapping = {key: value for key, value in revised["mapping"].items() if key != "corrections"}
            if not batch or revised["source_sha256"] != batch["source_sha256"] or proposed_mapping != saved_mapping:
                raise ValueError("The revalidated reviews must match the original file and column mapping.")
            for row in reviewed:
                number = row["row_number"]
                original = connection.execute("SELECT * FROM molecule_import_rows WHERE batch_id=? AND row_number=?",
                                              (batch_id, number)).fetchone()
                if not original or any(original[key] != row[key] for key in ("source_id", "raw_smiles")):
                    raise ValueError("A reviewed row differs from the original import.")
                descriptors = json.loads(original["descriptors_json"])
                if descriptors.get("compound_review") == row["review"]:
                    continue
                if original["status"] not in {"invalid", "empty"}:
                    raise ValueError("A row already has a different accepted result.")
                canonical = row["canonical_smiles"]
                record = structures[canonical]
                _, fingerprint, _ = imports.canonical_components(record["components"])
                match = connection.execute("SELECT m.id FROM molecules m JOIN molecule_members mm ON mm.molecule_id=m.id "
                                           "WHERE mm.group_id=? AND m.fingerprint=?", (group_id, fingerprint)).fetchone()
                duplicate = connection.execute("SELECT MIN(row_number) FROM molecule_import_rows "
                    "WHERE batch_id=? AND canonical_smiles=? AND status IN ('valid','duplicate')", (batch_id, canonical)).fetchone()[0]
                if match:
                    molecule_id = match["id"]
                else:
                    validate_record(record, group["schema"])
                    molecule_id = self._put(connection, group_id, record)
                    added += 1
                effective = {**row, "status": "duplicate" if duplicate else "valid"}
                descriptors.update(row["descriptors"], corrected_smiles=row["corrected_smiles"], compound_review=row["review"])
                connection.execute("""
                    UPDATE molecule_import_rows SET status=?,canonical_smiles=?,connectivity_smiles=?,duplicate_of_row=?,
                        stereo_variant_of_row=?,warnings_json=?,errors_json=?,descriptors_json=?,molecule_id=?,matched_existing=?
                    WHERE batch_id=? AND row_number=?
                """, (effective["status"], canonical, row["connectivity_smiles"], duplicate, row.get("stereo_variant_of_row"),
                      _json(row["warnings"]), _json(row["errors"]), _json(descriptors), molecule_id, int(bool(match)), batch_id, number))
                _save_import_row_source(connection, group_id, batch_id, batch["source_name"], batch["source_sha256"], effective, molecule_id)
                restored += 1
            if restored:
                summary = {**json.loads(batch["summary_json"]), **revised["summary"]}
                if "reviewable_unique_structures" in summary:
                    summary["reviewable_unique_structures"] = summary["unique_structures"]
                connection.execute("UPDATE molecule_import_batches SET summary_json=? WHERE id=?", (_json(summary), batch_id))
                connection.execute("UPDATE molecule_groups SET updated_at=? WHERE id=?", (_now(), group_id))
        return {"restored_rows": restored, "added_molecules": added}

    def import_batches(self, user, group_id):
        with self.connection() as connection:
            if self._group(connection, group_id, user)["shared_reader"]:
                return []
            rows = connection.execute(
                "SELECT * FROM molecule_import_batches WHERE group_id=? ORDER BY created_at DESC,id DESC", (group_id,)
            ).fetchall()
        return [{**dict(row), "mapping": json.loads(row["mapping_json"]),
                 "summary": json.loads(row["summary_json"])} for row in rows]

    def _checked_batch(self, connection, user, batch_id):
        batch = connection.execute("SELECT * FROM molecule_import_batches WHERE id=?", (batch_id,)).fetchone()
        if not batch:
            raise ValueError("Import report not found.")
        if self._group(connection, batch["group_id"], user)["shared_reader"]:
            raise PermissionError("Sharing a dataset does not share the original import report.")
        return batch

    @staticmethod
    def _decode_import_row(row):
        descriptors = json.loads(row["descriptors_json"])
        return {
            **dict(row),
            "warnings": json.loads(row["warnings_json"]),
            "errors": json.loads(row["errors_json"]),
            "compound_id": descriptors.get("normalized_compound_id", ""),
            "source_line": descriptors.get("source_line"),
            "annotation_stripped_candidate": descriptors.get("annotation_stripped_candidate", ""),
            "candidate_status": descriptors.get("candidate_status", ""),
            "report_only": bool(descriptors.get("report_only")),
            "suggested_smiles": descriptors.get("suggested_smiles") or descriptors.get("annotation_stripped_candidate", ""),
            "review": descriptors.get("compound_review"),
            "descriptors": descriptors,
            "source_data": json.loads(row["source_data_json"]),
        }

    def iter_import_batch_rows(self, user, batch_id):
        """Export a stable report without retaining a second in-memory copy of every row."""
        with self.connection() as connection:
            connection.execute("BEGIN")
            self._checked_batch(connection, user, batch_id)
            for row in connection.execute(
                "SELECT * FROM molecule_import_rows WHERE batch_id=? ORDER BY row_number", (batch_id,)
            ):
                yield self._decode_import_row(row)

    def import_batch_rows(self, user, batch_id):
        return list(self.iter_import_batch_rows(user, batch_id))

    def import_batch_page(self, user, batch_id, *, limit=100, offset=0, view="all", query=""):
        """Read only one authorized page. Keep totals and rows in one SQLite snapshot."""
        if not 1 <= limit <= imports.MAX_ROWS or offset < 0:
            raise ValueError("Invalid import report page.")
        filters = {
            "all": "1",
            "issues": "status IN ('invalid','empty')",
            "duplicates": "status='duplicate'",
            "reviewed": """(json_extract(descriptors_json,'$.compound_review') IS NOT NULL
                            OR coalesce(json_extract(descriptors_json,'$.corrected_smiles'),'') <> '')""",
        }
        if view not in filters:
            raise ValueError("Unknown report filter.")
        where = "batch_id=? AND " + filters[view]
        args = [batch_id]
        query = query.strip()
        if query.startswith("#") and query[1:].isascii() and query[1:].isdigit():
            where += " AND row_number=?"
            args.append(query[1:])
        elif query:
            where += (" AND (instr(lower(name),lower(?)) OR instr(lower(source_id),lower(?))"
                      " OR instr(lower(json_extract(descriptors_json,'$.normalized_compound_id')),lower(?))"
                      " OR instr(lower(raw_smiles),lower(?)) OR instr(lower(canonical_smiles),lower(?))"
                      " OR instr(lower(json_extract(descriptors_json,'$.corrected_smiles')),lower(?))"
                      " OR instr(lower(errors_json),lower(?)))")
            args.extend([query] * 7)
        with self.connection() as connection:
            connection.execute("BEGIN")
            self._checked_batch(connection, user, batch_id)
            total = connection.execute("SELECT count(*) FROM molecule_import_rows WHERE " + where, args).fetchone()[0]
            rows = connection.execute(
                "SELECT * FROM molecule_import_rows WHERE " + where + " ORDER BY row_number LIMIT ? OFFSET ?",
                (*args, limit, offset),
            ).fetchall()
        return {"items": [self._decode_import_row(row) for row in rows], "total": total,
                "offset": offset, "limit": limit}

    def verified_import_source(self, user, batch_id):
        """Return the exact bytes that passed validation, independent of stored absolute paths."""
        with self.connection() as connection:
            batch = self._checked_batch(connection, user, batch_id)
        path = self._import_source_path(batch["source_name"], batch["source_sha256"])
        if Path(batch["source_path"]).name != path.name or not path.is_file():
            raise FileNotFoundError("The original import file is unavailable on this workstation.")
        with path.open("rb") as stream:
            content = stream.read(imports.MAX_BYTES + 1)
        if len(content) > imports.MAX_BYTES or hashlib.sha256(content).hexdigest() != batch["source_sha256"]:
            raise ValueError("The saved upload no longer matches its checksum. The validation report is still available.")
        return path, content

    def import_source_file(self, user, batch_id):
        return self.verified_import_source(user, batch_id)[0]

    def import_records(self, user: dict, records: list[dict], *, name="Imported molecules", project_id="", group_id=None, import_method="user_uploads", origin=None, import_audit=None, source_content=None,
                       request_id=None, expected_matches=None, expected_revision=None) -> dict:
        from mn_molecular_design_studio.molecule_schema import validate_record
        if (not records and not import_audit) or len(records) > imports.MAX_ROWS:
            raise ValueError("Import between 1 and 100,000 molecules, or save a validation report.")
        if import_method == "user_uploads":
            imports.check_compound_import_size(sum(
                bool(record["components"]) and all(str(component.get("type", "")).lower() == "small_molecule"
                                                   for component in record["components"])
                for record in records
            ))
        fingerprints = {imports.canonical_components(row["components"])[1] for row in records}
        audit_batch_id = uuid.uuid4().hex if import_audit else None
        # The local receipt commits with this dialog's writes. A failed attempt can be retried.
        with self.connection() as connection:
            connection.execute("BEGIN IMMEDIATE")
            if request_id:
                connection.execute("""CREATE TABLE IF NOT EXISTS dataset_import_receipts (
                    user_id TEXT NOT NULL, request_id TEXT NOT NULL,
                    group_id TEXT NOT NULL REFERENCES molecule_groups(id) ON DELETE CASCADE,
                    PRIMARY KEY(user_id,request_id))""")
                if connection.execute("SELECT 1 FROM dataset_import_receipts WHERE user_id=? AND request_id=?",
                                      (user["id"], request_id)).fetchone():
                    raise ValueError("This import was already saved. Reopen Datasets to see it.")
            if not group_id:
                group_id = self._create_group(connection, user, name, project_id=project_id,
                                              import_method=import_method, origin=origin)
            group = self._group(connection, group_id, user, write=True)
            if expected_revision is not None:
                from mn_molecular_design_studio.datasets import source_revision, DatasetConflictError
                if source_revision(group) != expected_revision:
                    raise DatasetConflictError("Dataset sharing or links changed. Review the destination again.")
            if expected_matches is not None:
                actual = {row[0] for row in connection.execute(
                    "SELECT mm.molecule_id FROM json_each(?) incoming JOIN molecules m ON m.fingerprint=incoming.value "
                    "JOIN molecule_members mm ON mm.molecule_id=m.id WHERE mm.group_id=?",
                    (_json(list(fingerprints)), group_id))}
                if actual != set(expected_matches):
                    raise ValueError("The destination changed during review. Refresh the preview and check the matches.")
            if request_id:
                connection.execute("INSERT INTO dataset_import_receipts VALUES (?,?,?)", (user["id"], request_id, group_id))
            from mn_molecular_design_studio.datasets import is_input_dataset
            preserve = bool(import_audit or is_input_dataset(group) or expected_matches is not None)
            for record in records:
                validate_record(record, group["schema"])
            origin = dict(origin or {"type": "user", "user_id": user["id"]})
            # A registration revision belongs to the dataset, not the file identity.
            # Uploading the same file after editing references must not create another version.
            if is_input_dataset(group) and origin.get("type") == "user":
                origin.pop("dataset_registration", None)
                origin.pop("collection_kind", None)
            if self._collection_kind(group) == "curated" and origin.get("run_id") and origin.get("task_group"):
                # Explicit imports into a curated collection are saved selections,
                # even when their provenance retains the source run identity.
                origin["saved_selection"] = True
            ids = []
            for index, record in enumerate(records):
                source_key = record.get("source_key") or _id("import-", _json([group_id, index, record["name"]]))
                if record.get("import_source") and not record.get("source_key"):
                    source_key = _id("import-", _json([group_id, record["import_source"], record["components"]]))
                if audit_batch_id and record.get("source_row_number"):
                    source_key = f"import-row:{audit_batch_id}:{int(record['source_row_number'])}"
                ids.append(self._put(connection, group_id, record, source_key=source_key, origin=origin,
                                     preserve_existing=preserve))
            self._save_import_audit(connection, user, group_id, import_audit, records, ids,
                                    source_content=source_content, batch_id=audit_batch_id)
        return {"group_id": group_id, "molecule_ids": list(dict.fromkeys(ids)), "imported_count": len(records), "unique_count": len(set(ids)),
                "import_batch_id": "import-batch-" + audit_batch_id if audit_batch_id else None}

    def add_observation(self, group_id, molecule_id, namespace, run_id, metrics, *, context=None, source_key=None, created_at=None):
        from mn_molecular_design_studio.evaluations import file_digest
        context = dict(context or {})
        if context.get("target_path"):
            context.setdefault("target_structure_digest", file_digest(context["target_path"]))
        clean = {str(key): value for key, value in metrics.items() if value is not None and
                 not (isinstance(value, float) and not math.isfinite(value))}
        base_observation_id = _id("score-", source_key or _json([group_id, molecule_id, namespace, run_id, context or {}]))
        with self.connection() as connection:
            if not connection.execute("SELECT 1 FROM molecule_members WHERE group_id=? AND molecule_id=?", (group_id, molecule_id)).fetchone():
                raise ValueError("The observation's molecule must belong to its source group.")
            if not context.get("representation_id") and context.get("is_representative") is not False:
                structures = connection.execute("SELECT * FROM molecule_structures WHERE molecule_id=? AND group_id=? ORDER BY created_at DESC,id DESC",
                                                (molecule_id, group_id)).fetchall()
                selectors = _observation_identity(context)
                matches = []
                for structure in structures:
                    provenance = json.loads(structure["context"])
                    if _observation_structure_matches(provenance, run_id, selectors):
                        matches.append((structure, provenance))
                if len(matches) == 1:
                    structure, provenance = matches[0]
                    context["representation_id"] = structure["id"]
                    digest = provenance.get("portable_sha256") or provenance.get("sha256") or provenance.get("content_sha256")
                    if digest:
                        context.setdefault("structure_digest", digest)
            # Canonicalize only this new observation, not historical projections.
            # Evaluation descriptors must retain a recorded zero-valued model.
            if context.get("model_id") in (None, ""):
                selectors = _observation_identity(context)
                model = next((values for key in ("model_id", "model_index", "model")
                              if len(values := selectors.get(key, set())) == 1), None)
                if model:
                    context["model_id"] = next(iter(model))
            else:
                context["model_id"] = str(context["model_id"])
            metrics_json, context_json = _json(clean), _json(context or {})
            identical = connection.execute(
                "SELECT id FROM molecule_observations WHERE id=? AND molecule_id=? AND group_id=? "
                "AND namespace=? AND run_id=? AND metrics=? AND context=?",
                (base_observation_id, molecule_id, group_id, namespace, run_id, metrics_json, context_json),
            ).fetchone()
            if identical:
                return str(identical["id"])
            existing = connection.execute(
                "SELECT id FROM molecule_observations WHERE id=?", (base_observation_id,)
            ).fetchone()
            if existing:
                evidence = _json([group_id, molecule_id, namespace, run_id, clean, context or {}])
                observation_id = _id("score-", _json([base_observation_id, evidence]))
            else:
                observation_id = base_observation_id
            identical_revision = connection.execute(
                "SELECT id FROM molecule_observations WHERE id=? AND molecule_id=? AND group_id=? "
                "AND namespace=? AND run_id=? AND metrics=? AND context=?",
                (observation_id, molecule_id, group_id, namespace, run_id, metrics_json, context_json),
            ).fetchone()
            if identical_revision:
                return str(identical_revision["id"])
            connection.execute("INSERT OR IGNORE INTO molecule_observations VALUES (?,?,?,?,?,?,?,?)", (
                observation_id, molecule_id, group_id, namespace, run_id, metrics_json, context_json, created_at or _now()))
        return observation_id

    def attach_structure(self, group_id, molecule_id, item, *, context=None, created_at=None):
        """Attach a run representation to an existing identity without editing its annotations."""
        with self.connection() as connection:
            if not connection.execute("SELECT 1 FROM molecule_members WHERE group_id=? AND molecule_id=?", (group_id, molecule_id)).fetchone():
                raise ValueError("The structure's molecule must belong to its source group.")
            if connection.execute("SELECT 1 FROM molecule_groups WHERE id=? AND "
                                  "json_type(origin,'$.preparation_release')='object'", (group_id,)).fetchone():
                raise PermissionError("Review snapshots cannot accept additional structures.")
            path = Path(item["path"]) if item.get("path") else self._store_file(item["name"], item["content"])
            structure_context = {**(context or {}), **{key: value for key, value in item.items() if key not in {"path", "content", "name", "label"}}}
            # Coordinate revisions are immutable scientific subjects. A path
            # can be reused by a producer, so its bytes must participate in
            # representation identity before a portable copy replaces it.
            content_bytes = path.read_bytes()
            content_digest = hashlib.sha256(content_bytes).hexdigest()
            validated_digest = str(item.get("validated_content_sha256") or "")
            if validated_digest and validated_digest != content_digest:
                raise ValueError("The source structure changed after molecular validation.")
            preparation_history = structure_context.get("preparation_history")
            if preparation_history:
                validate_history(preparation_history, content_digest)
            revision_fields = ("source_file_field", "representation_type",
                               "database_structure_label", "database_structure_policy", "binder_chains",
                               "target_chains", "pose_id", "pose_rank", "ligand_selection", "candidate_id",
                               "run_id", "tool", "legacy_run_id", "replicate", "target_structure_digest")
            existing_rows = connection.execute(
                "SELECT id,path,context FROM molecule_structures WHERE molecule_id=? AND group_id=? ORDER BY id",
                (molecule_id, group_id),
            ).fetchall()
            for existing in existing_rows:
                existing_context = json.loads(existing["context"] or "{}")
                existing_digest = (str(existing_context.get("portable_sha256") or existing_context.get("content_sha256") or "")
                                   or (hashlib.sha256(Path(existing["path"]).read_bytes()).hexdigest()
                                       if Path(existing["path"]).is_file() else ""))
                if existing_digest != content_digest:
                    continue
                if not _structure_model_evidence_compatible(
                        path, content_bytes, existing_context, structure_context):
                    continue
                if any((existing_context.get("row") or {}).get(key) != (structure_context.get("row") or {}).get(key)
                       for key in ("legacy_run_id", "replicate", "compound_id")):
                    continue
                if all(existing_context.get(key) == structure_context.get(key)
                       for key in revision_fields
                       if key in existing_context or (key in structure_context and key != "candidate_id")):
                    # Candidate identity was not persisted by older Phase 1
                    # structure rows. Treat that missing value as unknown so
                    # identical legacy evidence keeps its established ID.
                    if (existing_context.get("candidate_id") and structure_context.get("candidate_id")
                            and existing_context.get("candidate_id") != structure_context.get("candidate_id")):
                        continue
                    if not existing_context.get("portable") and not existing_context.get("_replica_node"):
                        saved = self._retain_structure(path, content_bytes, existing_context)
                        connection.execute("UPDATE molecule_structures SET path=?,context=? WHERE id=?",
                                           (str(saved), _json(existing_context), existing["id"]))
                    if preparation_history and not existing_context.get("preparation_history"):
                        _set_preparation_history(connection, existing["id"], preparation_history)
                    connection.execute("UPDATE molecule_groups SET updated_at=? WHERE id=?", (created_at or _now(), group_id))
                    return str(existing["id"])
            structure_context.setdefault("content_sha256", content_digest)
            identity_context = {key: value for key, value in structure_context.items()
                                if key not in {"preparation_history", "target_residue_numbering", "target_numbering_maps"}}
            structure_id = _id("structure-", _json([molecule_id, group_id, str(path), content_digest, identity_context]))
            label = str(item.get("label") or path.name)
            path = self._retain_structure(path, content_bytes, structure_context)
            stamp = created_at or _now()
            connection.execute("INSERT OR IGNORE INTO molecule_structures VALUES (?,?,?,?,?,?,?,?)", (
                structure_id, molecule_id, group_id, str(path), label,
                path.suffix.lower().lstrip("."), _json(structure_context), stamp))
            connection.execute("UPDATE molecule_groups SET updated_at=? WHERE id=?", (stamp, group_id))
        return structure_id

    def record_preparation_history(self, user, structure_id, history):
        """Attach verified history to the existing representation ID."""
        with self.connection() as connection:
            row = connection.execute("SELECT * FROM molecule_structures WHERE id=?", (structure_id,)).fetchone()
        if not row:
            raise FileNotFoundError("The structure is unavailable.")
        self.group(row["group_id"], user, write=True)
        content = self._verified_structure_content(row, Path(row["path"]))
        digest = hashlib.sha256(content).hexdigest()
        validate_history(history, digest)
        with self.connection() as connection:
            connection.execute("BEGIN IMMEDIATE")
            current = connection.execute("SELECT path, context FROM molecule_structures WHERE id=?", (structure_id,)).fetchone()
            if not current or current["path"] != row["path"] or current["context"] != row["context"]:
                raise ValueError("The saved structure changed. Reload it before attaching preparation history.")
            if not _set_preparation_history(connection, structure_id, history):
                return False
            connection.execute("UPDATE molecule_groups SET updated_at=? WHERE id=?", (_now(), row["group_id"]))
        return True

    def make_structure_portable(self, user, structure_id):
        """Keep a structure in the Database store so peer workstations can replicate it."""
        with self.connection() as connection:
            row = connection.execute("SELECT * FROM molecule_structures WHERE id=?", (structure_id,)).fetchone()
        if not row:
            raise FileNotFoundError("Structure not found.")
        self.group(row["group_id"], user, write=True)
        source = Path(row["path"])
        if not source.is_file():
            raise FileNotFoundError("The source structure is unavailable on this workstation.")
        content = self._verified_structure_content(row, source)
        digest = hashlib.sha256(content).hexdigest()
        destination = self._store_file(source.name, content)
        context = json.loads(row["context"])
        context.update(portable=True, portable_sha256=digest)
        with self.connection() as connection:
            connection.execute("UPDATE molecule_structures SET path=?,context=? WHERE id=?",
                               (str(destination), _json(context), structure_id))
        return {"structure_id": structure_id, "path": str(destination), "sha256": digest}

    def retain_rfd4_pae(self, user, structure_id, pae, model, evidence):
        """Save the native OpenFold3 model and its matrix on one exact refold."""
        from mn_molecular_design_studio.rfd4_pae import verified_pae_pair

        with self.connection() as connection:
            row = connection.execute("SELECT group_id,context FROM molecule_structures WHERE id=?", (structure_id,)).fetchone()
        if not row:
            raise FileNotFoundError("Structure not found.")
        self.group(row["group_id"], user, write=True)
        context = json.loads(row["context"])
        if context.get("design_representation_role") != "refolded_validation":
            raise ValueError("RFD4 confidence requires its refolded validation structure.")
        refolded_sha256 = context.get("portable_sha256") or context.get("content_sha256")
        payload, pae_bytes, model_bytes = verified_pae_pair(
            pae, model, refolded_sha256, pae_sha256=evidence["pae_sha256"],
            oracle_model_sha256=evidence["oracle_model_sha256"])
        self._store_molecular_blob(".json", pae_bytes)
        self._store_file("oracle_model.cif", model_bytes)
        retained = {"pae_sha256": evidence["pae_sha256"],
                    "oracle_model_sha256": payload["oracle_model_sha256"],
                    "refolded_sha256": refolded_sha256}
        with self.connection() as connection:
            connection.execute("UPDATE molecule_structures SET context=json_set(context,'$.rfd4_pae',json(?)) WHERE id=?",
                               (_json(retained), structure_id))
        return retained

    def rfd4_pae_file(self, user, structure_id, kind):
        """Authorize and verify one file belonging to a saved refold's confidence pair."""
        from mn_molecular_design_studio.cache_provenance import file_digest

        fields = {"matrix": ("pae_sha256", ".json"), "model": ("oracle_model_sha256", ".cif")}
        if not isinstance(kind, str) or kind not in fields:
            raise ValueError("Unknown RFD4 confidence file.")
        with self.connection() as connection:
            row = connection.execute("SELECT group_id,context FROM molecule_structures WHERE id=?", (structure_id,)).fetchone()
        if not row:
            raise FileNotFoundError("Structure not found.")
        self.group(row["group_id"], user)
        context = json.loads(row["context"])
        evidence = context.get("rfd4_pae") or {}
        field, suffix = fields[kind]
        digest = evidence.get(field)
        if not digest or evidence.get("refolded_sha256") != (context.get("portable_sha256") or context.get("content_sha256") or context.get("sha256")):
            raise FileNotFoundError("No RFD4 confidence was retained for this structure.")
        if not re.fullmatch(r"[0-9a-f]{64}", str(digest)):
            raise ValueError("Invalid saved RFD4 confidence digest.")
        path = self.root / "molecular_files" / digest[:2] / (digest + suffix)
        if not path.is_file() and context.get("_replica_node"):
            from mn_molecular_design_studio.molecular_database_peer import fetch_rfd4_pae

            content = fetch_rfd4_pae(user, context, kind)
            if hashlib.sha256(content).hexdigest() != digest:
                raise ValueError("Remote RFD4 confidence digest mismatch.")
            path = self._store_molecular_blob(suffix, content)
        if not path.is_file():
            raise FileNotFoundError("Saved RFD4 confidence file is unavailable.")
        if file_digest(path) != digest:
            raise ValueError("Saved RFD4 confidence digest mismatch.")
        return path

    def _visible_ids(self, user, group_id="", project_id="", scope="organization", methods=None, collection="all",
                     hide_smoke_test=False):
        groups = self.groups(user, project_id=project_id, scope=scope, methods=methods, collection=collection,
                             hide_smoke_test=hide_smoke_test)
        if group_id:
            groups = [row for row in groups if row["id"] == group_id]
        return [row["id"] for row in groups]

    def list_structure_records(self, user, *, project_id="", scope="organization", methods=None, collection="all",
                               group_id="", group_ids=None, restrict_structure_groups=False, query="",
                               molecule_type="", limit=1000, offset=0, molecule_ids=None,
                               hide_smoke_test=False):
        """Return lightweight, ACL-filtered molecule rows with accessible structures.

        This is for structure pickers, not scientific result display. It avoids
        evaluation projection rebuilding and observation/source hydration; callers
        should use ``list_molecules`` for the small set of selected records.
        """
        if not 1 <= int(limit) <= 5000 or int(offset) < 0:
            raise ValueError("Invalid structure-discovery page size or offset.")
        if collection not in {"all", "library"}:
            raise ValueError("Collection must be 'all' or 'library'.")
        visible_ids = self._visible_ids(user, group_id=group_id, project_id=project_id, scope=scope, methods=methods,
                                        collection=collection, hide_smoke_test=hide_smoke_test)
        selected_group_ids = None
        if group_ids is not None:
            requested_groups = list(dict.fromkeys(str(value) for value in group_ids if str(value)))
            visible_set = set(visible_ids)
            if set(requested_groups) - visible_set:
                raise PermissionError("One or more selected Database collections are not accessible.")
            selected_group_ids = requested_groups
            visible_ids = [value for value in visible_ids if value in set(requested_groups)]
        # As in list_molecules, collection selection limits which identities are
        # discovered, while structures can come from any group the user may read.
        accessible_ids = self._visible_ids(user, project_id=project_id, collection="all",
                                           hide_smoke_test=hide_smoke_test)
        if restrict_structure_groups and selected_group_ids is not None:
            accessible_ids = [value for value in selected_group_ids if value in set(accessible_ids)]
        if not visible_ids or not accessible_ids:
            return {"items": [], "next_offset": None}
        visible_json, accessible_json = _json(visible_ids), _json(accessible_ids)
        parameters: list[Any] = [visible_json, accessible_json]
        clause = (
            "EXISTS (SELECT 1 FROM molecule_members mm WHERE mm.molecule_id=m.id "
            "AND mm.group_id IN (SELECT value FROM json_each(?))) "
            "AND EXISTS (SELECT 1 FROM molecule_structures s WHERE s.molecule_id=m.id "
            "AND s.group_id IN (SELECT value FROM json_each(?)))"
        )
        if query:
            needle = "%" + query + "%"
            clause += (
                " AND (m.components LIKE ? OR EXISTS (SELECT 1 FROM molecule_members search_mm "
                "WHERE search_mm.molecule_id=m.id AND search_mm.group_id IN (SELECT value FROM json_each(?)) "
                "AND (search_mm.name LIKE ? OR search_mm.metadata LIKE ?)) OR EXISTS "
                "(SELECT 1 FROM molecule_structures search_s WHERE search_s.molecule_id=m.id "
                "AND search_s.group_id IN (SELECT value FROM json_each(?)) AND ("
                "json_extract(search_s.context,'$.candidate_id') LIKE ? OR "
                "json_extract(search_s.context,'$.native_candidate_id') LIKE ? OR "
                "json_extract(search_s.context,'$.source_tool') LIKE ? OR "
                "json_extract(search_s.context,'$.generator') LIKE ? OR "
                "json_extract(search_s.context,'$.prediction_engine') LIKE ? OR "
                "json_extract(search_s.context,'$.target_identity') LIKE ? OR "
                "json_extract(search_s.context,'$.target_id') LIKE ? OR "
                "json_extract(search_s.context,'$.target_molecule_id') LIKE ?)))"
            )
            parameters.extend([needle, visible_json, needle, needle, accessible_json,
                               *([needle] * 8)])
        if molecule_type:
            clause += " AND m.type=?"
            parameters.append(molecule_type)
        if molecule_ids is not None:
            clause += " AND m.id IN (SELECT value FROM json_each(?))"
            parameters.append(_json(molecule_ids))
        with self.connection() as connection:
            rows = connection.execute(
                "SELECT m.id,m.type,COALESCE((SELECT mm.components FROM molecule_members mm "
                "WHERE mm.molecule_id=m.id AND mm.group_id IN (SELECT value FROM json_each(?)) "
                "ORDER BY mm.added_at DESC LIMIT 1),m.components) AS components,"
                "(SELECT mm.name FROM molecule_members mm "
                "WHERE mm.molecule_id=m.id AND mm.group_id IN (SELECT value FROM json_each(?)) "
                "ORDER BY mm.added_at DESC LIMIT 1) AS name,"
                "COALESCE((SELECT CASE WHEN json_valid(mm.metadata) "
                "AND COALESCE(json_extract(mm.metadata,'$.target_chain_inference'),'')<>'' "
                "AND (COALESCE(json_extract(mm.metadata,'$.target_fasta'),'')<>'' "
                "OR COALESCE(json_extract(mm.metadata,'$.target_pdb'),'')<>'') "
                "THEN 1 ELSE 0 END FROM molecule_members mm "
                "WHERE mm.molecule_id=m.id AND mm.group_id IN (SELECT value FROM json_each(?)) "
                "ORDER BY mm.added_at DESC LIMIT 1),0) AS source_target_provenance "
                "FROM molecules m WHERE " + clause +
                " ORDER BY m.created_at DESC NULLS LAST,m.id LIMIT ? OFFSET ?",
                [visible_json, visible_json, visible_json, *parameters, int(limit) + 1, int(offset)],
            ).fetchall()
            has_more = len(rows) > int(limit)
            rows = rows[:int(limit)]
            ids_json = _json([row["id"] for row in rows])
            if rows:
                structures = connection.execute(
                    "SELECT id,molecule_id,group_id,label,format,created_at,"
                    "json_object('model_index',json_extract(context,'$.model_index'),"
                    "'model',json_extract(context,'$.model'),'sample',json_extract(context,'$.sample'),"
                    "'candidate_id',json_extract(context,'$.candidate_id'),"
                    "'native_candidate_id',json_extract(context,'$.native_candidate_id'),"
                    "'source_tool',json_extract(context,'$.source_tool'),"
                    "'generator',json_extract(context,'$.generator'),"
                    "'prediction_engine',json_extract(context,'$.prediction_engine'),"
                    "'model_id',json_extract(context,'$.model_id'),"
                    "'target_id',json_extract(context,'$.target_id'),"
                    "'target_identity',json_extract(context,'$.target_identity'),"
                    "'target_molecule_id',json_extract(context,'$.target_molecule_id'),"
                    "'acceptance_status',json_extract(context,'$.acceptance_decision.status'),"
                    "'database_structure_policy',json_extract(context,'$.database_structure_policy')) AS context "
                    "FROM molecule_structures WHERE molecule_id IN (SELECT value FROM json_each(?)) "
                    "AND group_id IN (SELECT value FROM json_each(?)) ORDER BY created_at DESC",
                    (ids_json, accessible_json),
                ).fetchall()
            else:
                structures = []
        result = {
            row["id"]: {**dict(row), "components": json.loads(row["components"]),
                        "source_target_provenance": bool(row["source_target_provenance"]), "groups": [],
                        "structures": [], "representations": []}
            for row in rows
        }
        for structure in structures:
            result[structure["molecule_id"]]["structures"].append(
                {**dict(structure), "context": json.loads(structure["context"])}
            )
        for record in result.values():
            record["representations"] = list(record["structures"])
        next_offset = int(offset) + len(rows) if has_more else None
        return {"items": list(result.values()), "next_offset": next_offset}

    def collection_statistics(self, user, group_ids: list[str] | None = None) -> dict[str, dict[str, int | None]]:
        """Return lightweight member, structure, and saved-Evaluation counts for visible groups."""
        if group_ids is None:
            requested = [str(row["id"]) for row in self.groups(user, collection="all") if row.get("id")]
        else:
            requested = list(dict.fromkeys(str(value) for value in group_ids if str(value)))
            self._authorize_group_ids_for_query(user, requested)
        if not requested:
            return {}
        with self.connection() as connection:
            has_evaluations = connection.execute(
                "SELECT 1 FROM sqlite_master WHERE type='table' AND name='molecule_evaluations'"
            ).fetchone() is not None
            requested_json = _json(requested)
            # Aggregate each fact table once for this authorized collection
            # page. Correlated COUNT subqueries made SQLite rescan the large
            # structure table once per group, which stalled the production
            # Complex Analysis page as collections accumulated.
            counts = [
                "member_counts AS ("
                "SELECT group_id, COUNT(DISTINCT molecule_id) AS molecule_count "
                "FROM molecule_members WHERE group_id IN (SELECT value FROM json_each(?)) GROUP BY group_id)",
                "structure_counts AS ("
                "SELECT group_id, COUNT(DISTINCT id) AS structure_count "
                "FROM molecule_structures WHERE group_id IN (SELECT value FROM json_each(?)) GROUP BY group_id)",
            ]
            if has_evaluations:
                counts.append(
                    "evaluation_counts AS ("
                    "SELECT group_id, COUNT(DISTINCT molecule_id) AS evaluation_count "
                    "FROM molecule_evaluations WHERE group_id IN (SELECT value FROM json_each(?)) GROUP BY group_id)"
                )
            evaluation_select = (
                "COALESCE(ec.evaluation_count,0) AS evaluation_count " if has_evaluations else "NULL AS evaluation_count "
            )
            evaluation_join = "LEFT JOIN evaluation_counts ec ON ec.group_id=g.id " if has_evaluations else ""
            rows = connection.execute(
                "WITH " + ", ".join(counts) + " "
                "SELECT g.id, COALESCE(mc.molecule_count,0) AS molecule_count, "
                "COALESCE(sc.structure_count,0) AS structure_count, " + evaluation_select
                + "FROM molecule_groups g "
                "LEFT JOIN member_counts mc ON mc.group_id=g.id "
                "LEFT JOIN structure_counts sc ON sc.group_id=g.id " + evaluation_join
                + "WHERE g.id IN (SELECT value FROM json_each(?))",
                tuple(requested_json for _ in counts) + (requested_json,),
            ).fetchall()
        return {str(row["id"]): {"molecule_count": int(row["molecule_count"] or 0),
                                 "structure_count": int(row["structure_count"] or 0),
                                 "evaluated_design_count": (int(row["evaluation_count"] or 0)
                                                            if row["evaluation_count"] is not None else None)}
                for row in rows}

    def cohort_statistics(self, user, cohorts: dict[str, list[str]]) -> dict[str, dict]:
        """Count distinct Database designs/models across authorized source groups.

        Cohorts are a presentation/query grouping, not a new scientific identity.
        A molecule or structure present in multiple source groups is counted once
        within a cohort, while its original memberships and provenance remain intact.
        """
        if not isinstance(cohorts, dict):
            raise ValueError("Cohorts must map stable UI keys to source group IDs.")
        rows = []
        for cohort_id, group_ids in cohorts.items():
            key = str(cohort_id or "")
            if not key or not isinstance(group_ids, (list, tuple)):
                raise ValueError("Each cohort requires a stable key and a list of source groups.")
            for group_id in dict.fromkeys(str(value) for value in group_ids if str(value)):
                rows.append({"cohort_id": key, "group_id": group_id})
        if not rows:
            return {}
        group_to_cohorts: dict[str, set[str]] = {}
        for row in rows:
            group_to_cohorts.setdefault(row["group_id"], set()).add(row["cohort_id"])
        requested_json = _json(list(group_to_cohorts))
        self._authorize_group_ids_for_query(user, list(group_to_cohorts))
        molecule_ids = {key: set() for key in cohorts}
        structure_ids = {key: set() for key in cohorts}
        evaluated_molecules = {key: set() for key in cohorts}
        validation_counts = {key: {"passed": 0, "rejected": 0, "unresolved": 0,
                                   "not_recorded": 0, "policies": set(), "source_memberships": 0}
                            for key in cohorts}
        with self.connection() as connection:
            has_evaluations = connection.execute(
                "SELECT 1 FROM sqlite_master WHERE type='table' AND name='molecule_evaluations'"
            ).fetchone() is not None
            member_rows = connection.execute(
                "SELECT group_id,molecule_id, "
                "json_extract(metadata,'$.validation_acceptance.status') AS validation_status, "
                "COALESCE(json_extract(metadata,'$.validation_acceptance.policy.schema'), "
                "json_extract(metadata,'$.recorded_policy_id')) AS validation_policy "
                "FROM molecule_members "
                "WHERE group_id IN (SELECT value FROM json_each(?))", (requested_json,)
            ).fetchall()
            structure_rows = connection.execute(
                "SELECT group_id,id FROM molecule_structures "
                "WHERE group_id IN (SELECT value FROM json_each(?))", (requested_json,)
            ).fetchall()
            evaluation_rows = (connection.execute(
                "SELECT DISTINCT group_id,molecule_id FROM molecule_evaluations "
                "WHERE group_id IN (SELECT value FROM json_each(?))", (requested_json,)
            ).fetchall() if has_evaluations else [])
        for row in member_rows:
            for cohort_id in group_to_cohorts.get(str(row["group_id"]), ()):
                molecule_ids[cohort_id].add(str(row["molecule_id"]))
                summary = validation_counts[cohort_id]
                summary["source_memberships"] += 1
                status = str(row["validation_status"] or "").casefold()
                if status in {"accepted", "pass", "passed"}:
                    summary["passed"] += 1
                elif status in {"rejected", "fail", "failed"}:
                    summary["rejected"] += 1
                elif status in {"pending", "unresolved", "unknown"}:
                    summary["unresolved"] += 1
                else:
                    summary["not_recorded"] += 1
                if row["validation_policy"]:
                    summary["policies"].add(str(row["validation_policy"]))
        for row in structure_rows:
            for cohort_id in group_to_cohorts.get(str(row["group_id"]), ()):
                structure_ids[cohort_id].add(str(row["id"]))
        for row in evaluation_rows:
            for cohort_id in group_to_cohorts.get(str(row["group_id"]), ()):
                evaluated_molecules[cohort_id].add(str(row["molecule_id"]))
        return {str(cohort_id): {
            "molecule_count": len(molecule_ids.get(str(cohort_id), set())),
            "structure_count": len(structure_ids.get(str(cohort_id), set())),
            "evaluated_design_count": (len(evaluated_molecules.get(str(cohort_id), set()))
                                       if has_evaluations else None),
            "validation_acceptance": {
                **{name: int(count) for name, count in validation_counts.get(str(cohort_id), {}).items()
                   if name != "policies"},
                "policies": sorted(validation_counts.get(str(cohort_id), {}).get("policies", set())),
            },
        } for cohort_id in cohorts}

    def metric_fields(self, user, *, group_id="", project_id="", scope="organization", methods=None, collection="all",
                      hide_smoke_test=False):
        from mn_molecular_design_studio.evaluations import _projectable_metrics
        ids = self._visible_ids(user, group_id, project_id, scope, methods, collection, hide_smoke_test)
        # Collection selection controls which molecules are listed, while
        # scientific history may accumulate through any group the user can read.
        accessible = self._visible_ids(user, project_id=project_id, collection="all", hide_smoke_test=hide_smoke_test)
        with self.connection() as connection:
            rows = connection.execute("SELECT DISTINCT o.namespace,j.key FROM molecule_observations o, json_each(o.metrics) j "
                                      "WHERE o.group_id IN (SELECT value FROM json_each(?)) AND o.molecule_id IN "
                                      "(SELECT molecule_id FROM molecule_members WHERE group_id IN (SELECT value FROM json_each(?))) "
                                      "AND j.type IN ('real','integer') ORDER BY 1,2", (_json(accessible), _json(ids))).fetchall()
            common = connection.execute("SELECT DISTINCT j.key FROM molecule_observations o, "
                                        "json_each(studio_common_metrics(o.metrics,o.namespace,o.context)) j "
                                        "WHERE o.group_id IN (SELECT value FROM json_each(?)) AND o.molecule_id IN "
                                        "(SELECT molecule_id FROM molecule_members WHERE group_id IN (SELECT value FROM json_each(?))) "
                                        "ORDER BY j.key", (_json(accessible), _json(ids))).fetchall()
        return [*[PREFIX + row[0] for row in common],
                *[f"{row[0]}.{row[1]}" for row in rows if _projectable_metrics({row[1]: None}, row[0])]]

    def list_molecules(self, user, *, group_id="", project_id="", scope="organization", methods=None, collection="all",
                       query="", molecule_type="", limit=100, offset=0, sort="added", descending=True, metric_filters=None, molecule_ids=None,
                       evaluation_filters=None, hide_smoke_test=False):
        from mn_molecular_design_studio.evaluations import rebuild_missing, selection_clause, project_observation
        if group_id and evaluation_filters is None:
            group = next((g for g in self.groups(user, collection="all") if g["id"] == group_id), {})
            saved = (group.get("origin") or {}).get("comparison_spec") or {}
            evaluation_filters = saved.get("evaluation_filters")
        if not 1 <= int(limit) <= 100_000 or int(offset) < 0:
            raise ValueError("Invalid molecular page size or offset.")
        if metric_filters is not None and (not isinstance(metric_filters, list) or any(not isinstance(value, dict) for value in metric_filters)):
            raise ValueError("Metric filters must be a list of comparisons.")
        visible = self._visible_ids(user, group_id, project_id, scope, methods, collection, hide_smoke_test)
        visibility = _json(visible)
        # Keep observations and representations from every accessible group,
        # even when the displayed collection is filtered to curated library.
        accessible = _json(self._visible_ids(user, project_id=project_id, collection="all", hide_smoke_test=hide_smoke_test))
        parameters: list[Any] = [visibility]
        clause = "EXISTS (SELECT 1 FROM molecule_members mm WHERE mm.molecule_id=m.id AND mm.group_id IN (SELECT value FROM json_each(?)))"
        if molecule_type:
            clause += " AND m.type=?"
            parameters.append(molecule_type)
        if molecule_ids is not None:
            clause += " AND m.id IN (SELECT value FROM json_each(?))"
            parameters.append(_json(molecule_ids))
        def selected_evaluation(params):
            params.append(accessible)
            selected = selection_clause(evaluation_filters, params)
            return ("(SELECT e.observation_id FROM molecule_evaluations e WHERE e.molecule_id=m.id "
                    "AND e.group_id IN (SELECT value FROM json_each(?)) AND " + selected +
                    " ORDER BY e.preferred DESC,e.created_at DESC,e.observation_id DESC LIMIT 1)")

        def metric_expression(field, params):
            if "." not in field:
                raise ValueError("Invalid metric field.")
            params.append(field)
            return "(SELECT v.value_number FROM molecule_metric_values v WHERE v.field=? AND v.observation_id=" + selected_evaluation(params) + ")"
        if evaluation_filters:
            clause += " AND " + selected_evaluation(parameters) + " IS NOT NULL"
        for item in metric_filters or []:
            operator = item.get("operator", ">=")
            if operator not in {">", ">=", "<", "<=", "="}:
                raise ValueError("Unsupported score comparison.")
            expression = metric_expression(str(item["field"]), parameters)
            clause += f" AND CAST({expression} AS REAL) {operator} ?"
            parameters.append(float(item["value"]))
        with self.connection() as connection:
            _finish_projection_upgrade(connection, rebuild_missing)
            from mn_molecular_design_studio.entity_names import component_id, resolve_record, visible_records
            name_groups = {row["id"]: {**dict(row), "origin": json.loads(row["origin"])} for row in connection.execute(
                "SELECT id,project_id,owner_id,import_method,origin FROM molecule_groups WHERE id IN (SELECT value FROM json_each(?))", (accessible,))}
            canonical_names = visible_records(connection, name_groups, user)
            shared = [g for g in name_groups.values() if dataset_access.is_reader(g, user)]
            if shared:
                from mn_molecular_design_studio.auth import accessible_project_ids
                projects = set(accessible_project_ids(user))
                for group in shared:
                    dataset_access.describe(group, user, projects)
            if query:
                needle = "%" + query + "%"
                match = "m.components LIKE ? OR EXISTS (SELECT 1 FROM molecule_members mm WHERE mm.molecule_id=m.id AND mm.group_id IN (SELECT value FROM json_each(?)) AND (mm.name LIKE ? OR mm.metadata LIKE ?))"
                parameters.extend([needle, visibility, needle, needle])
                if canonical_names:
                    connection.create_function("studio_component_id", 1, component_id, deterministic=True)
                    match += (" OR EXISTS (SELECT 1 FROM json_each(m.components) component JOIN entity_names label "
                        "ON label.subject_id=studio_component_id(component.value) AND label.kind='target' "
                        "WHERE (label.name LIKE ? OR label.aliases LIKE ?) AND label.scope IN (SELECT value FROM json_each(?)))")
                    parameters.extend([needle, needle, _json(sorted({row["scope"] for row in canonical_names if row["kind"] == "target"}))])
                clause += " AND (" + match + ")"
            total = connection.execute("SELECT COUNT(*) FROM molecules m WHERE " + clause, parameters).fetchone()[0]
            ordering_params = []
            if sort == "name":
                ordering = "(SELECT mm.name FROM molecule_members mm WHERE mm.molecule_id=m.id AND mm.group_id IN (SELECT value FROM json_each(?)) ORDER BY mm.added_at DESC LIMIT 1) COLLATE NOCASE"
                ordering_params.append(visibility)
            elif sort == "added":
                ordering = "m.created_at"
            else:
                ordering = metric_expression(sort, ordering_params)
            rows = connection.execute("SELECT m.* FROM molecules m WHERE " + clause + " ORDER BY " + ordering +
                                      (" DESC" if descending else " ASC") + " NULLS LAST,m.id LIMIT ? OFFSET ?",
                                      [*parameters, *ordering_params, int(limit), int(offset)]).fetchall()
            ids = _json([row["id"] for row in rows])
            members = connection.execute("SELECT mm.*,g.name AS group_name,g.origin,g.schema_json FROM molecule_members mm JOIN molecule_groups g ON g.id=mm.group_id "
                                         "WHERE mm.molecule_id IN (SELECT value FROM json_each(?)) AND mm.group_id IN (SELECT value FROM json_each(?)) ORDER BY mm.added_at DESC", (ids, visibility)).fetchall()
            # Accumulate only observations and representations accessible to this user,
            # including other groups when viewing a particular collection.
            structures = connection.execute("SELECT * FROM molecule_structures WHERE molecule_id IN (SELECT value FROM json_each(?)) AND group_id IN (SELECT value FROM json_each(?)) ORDER BY created_at DESC", (ids, accessible)).fetchall()
            from mn_molecular_design_studio.structure_labels import ranked_bindcraft2_labels
            labels = ranked_bindcraft2_labels(connection, [row["id"] for row in structures if row["label"] == "Complex Pdb"])
            observations = connection.execute("SELECT * FROM molecule_observations WHERE molecule_id IN (SELECT value FROM json_each(?)) AND group_id IN (SELECT value FROM json_each(?)) ORDER BY created_at DESC,id DESC", (ids, accessible)).fetchall()
            sources = connection.execute("SELECT * FROM molecule_sources WHERE molecule_id IN (SELECT value FROM json_each(?)) AND group_id IN (SELECT value FROM json_each(?))", (ids, accessible)).fetchall()
            selection_parameters = []
            selection_sql = selected_evaluation(selection_parameters)
            selected = dict(connection.execute("SELECT m.id," + selection_sql + " FROM molecules m WHERE m.id IN (SELECT value FROM json_each(?))",
                                               [*selection_parameters, ids]).fetchall())
            evaluations = {row["observation_id"]: json.loads(row["descriptor"]) for row in connection.execute(
                "SELECT * FROM molecule_evaluations WHERE observation_id IN (SELECT value FROM json_each(?))", (_json(list(selected.values())),)).fetchall()}
        result = {row["id"]: {**dict(row), "components": json.loads(row["components"]), "groups": [], "structures": [], "observations": [], "sources": [], "scores": {}} for row in rows}
        for member in members:
            record = result[member["molecule_id"]]
            record["groups"].append({"id": member["group_id"], "name": member["group_name"]})
            if "name" not in record:
                record.update(name=member["name"], metadata=json.loads(member["metadata"]), components=json.loads(member["components"]), origin=name_groups[member["group_id"]]["origin"], schema=json.loads(member["schema_json"]))
        for row in structures:
            result[row["molecule_id"]]["structures"].append({**dict(row), "context": json.loads(row["context"]),
                "label": labels.get(row["id"], row["label"])})
        for row in observations:
            record = result[row["molecule_id"]]
            observation = {**dict(row), "metrics": json.loads(row["metrics"]), "context": json.loads(row["context"])}
            observation["normalized_output"] = normalize_metrics(observation["metrics"], row["namespace"], observation["context"])
            record["observations"].append(observation)
            if selected.get(row["molecule_id"]) == row["id"]:
                record["scores"], record["score_sources"], _ = project_observation(observation)
                record["selected_evaluation"] = evaluations.get(row["id"])
        for row in sources:
            result[row["molecule_id"]]["sources"].append({"source_key": row["source_key"], **json.loads(row["provenance"])})
        from mn_molecular_design_studio.molecule_schema import evaluate
        for record in result.values():
            resolve_record(record, canonical_names, name_groups)
            record["evaluation_count"] = len(record["observations"])
            record["representations"] = list(record["structures"])
            evaluation = record.get("selected_evaluation")
            if evaluation:
                if evaluation["representation_id"]:
                    record["structures"] = [s for s in record["structures"] if s["id"] == evaluation["representation_id"]]
                else:
                    matched = [s for s in record["structures"] if s["context"].get("run_id") == evaluation["run_id"]
                               and (not evaluation["candidate_id"] or s["context"].get("candidate_id") == evaluation["candidate_id"])]
                    record["structures"] = matched[:1]
            for field in record.get("schema", {}).get("fields", []):
                if field.get("formula"):
                    record["metadata"][field["name"]] = evaluate(field["formula"], {**record["metadata"], **record["scores"]})
        return {"items": list(result.values()), "total": total, "next_offset": offset + len(rows) if offset + len(rows) < total else None}

    def evaluation_options(self, user, *, group_id="", project_id="", collection="all", scope="organization",
                           hide_smoke_test=False):
        from mn_molecular_design_studio.evaluations import rebuild_missing
        visible = self._visible_ids(user, group_id=group_id, project_id=project_id, scope=scope, collection=collection,
                                    hide_smoke_test=hide_smoke_test)
        accessible = self._visible_ids(user, project_id=project_id, hide_smoke_test=hide_smoke_test)
        with self.connection() as connection:
            _finish_projection_upgrade(connection, rebuild_missing)
            rows = connection.execute("SELECT DISTINCT e.target_id,e.evaluator,e.run_id FROM molecule_evaluations e "
                "WHERE e.group_id IN (SELECT value FROM json_each(?)) AND e.molecule_id IN "
                "(SELECT molecule_id FROM molecule_members WHERE group_id IN (SELECT value FROM json_each(?))) ORDER BY 1,2,3",
                (_json(accessible), _json(visible))).fetchall()
        return {key: sorted({row[key] for row in rows if row[key]}) for key in ("target_id", "evaluator", "run_id")}

    def evaluation_rows(self, user, *, evaluation_filters=None, **filters):
        from mn_molecular_design_studio.evaluations import evaluation_descriptor, project_observation
        if filters.get("group_id") and evaluation_filters is None:
            saved = self.group(filters["group_id"], user)["origin"].get("comparison_spec") or {}
            evaluation_filters = saved.get("evaluation_filters")
        records = self.list_molecules(user, limit=100000, evaluation_filters=evaluation_filters, **filters)["items"]
        result = []
        for record in records:
            for observation in record["observations"]:
                evaluation = evaluation_descriptor(observation)
                if any(value and (evaluation["id"] not in value if key == "evaluation_ids" else evaluation.get("id" if key == "evaluation_id" else key) != value)
                       for key, value in (evaluation_filters or {}).items()):
                    continue
                scores, sources, _ = project_observation(observation)
                result.append({"molecule_id": record["id"], "name": record["name"], "metadata": record.get("metadata", {}),
                               "components": record["components"], "evaluation": evaluation, "scores": scores, "score_sources": sources})
        return result

    def save_comparison(self, user, name, molecule_ids, *, project_id="", evaluation_filters=None, settings=None):
        from mn_molecular_design_studio.comparisons import compare, prepare_rows
        if not isinstance(molecule_ids, list) or not molecule_ids or len(molecule_ids) > 100000:
            raise ValueError("Select between 1 and 100,000 molecules.")
        if not isinstance(settings or {}, dict) or set(settings or {}) - {"fields", "directions", "weights", "thresholds", "method", "combine_same_subject", "evaluator_runs"}:
            raise ValueError("Unsupported comparison settings.")
        rows = self.list_molecules(user, molecule_ids=molecule_ids, project_id=project_id,
                                  evaluation_filters=evaluation_filters, limit=100000)["items"]
        if set(molecule_ids) != {row["id"] for row in rows}:
            raise ValueError("Some selected molecules have no accessible matching evaluation.")
        evaluations = self.evaluation_rows(user, molecule_ids=molecule_ids, project_id=project_id, evaluation_filters=evaluation_filters)
        ranking = dict(settings or {})
        prepared = prepare_rows(evaluations, combine_same_subject=ranking.pop("combine_same_subject", False),
                                evaluator_runs=ranking.pop("evaluator_runs", None))
        frame = compare(prepared, **ranking)
        warnings = frame.attrs.get("compatibility_warnings", [])
        if warnings:
            raise ValueError("; ".join(warnings))
        frozen = sorted({evaluation_id for row in prepared for evaluation_id in (row["evaluation"].get("source_evaluation_ids") or [row["evaluation"]["id"]])})
        if not frozen:
            raise ValueError("Select at least one completed evaluation to save a comparison.")
        if set(molecule_ids) != {row["molecule_id"] for row in prepared}:
            raise ValueError("Some selected molecules have no evaluation in the contributing runs.")
        specification = {"version": "studio.comparison.v1", "evaluation_filters": {"evaluation_ids": frozen},
                         "settings": settings or {}, "selection_policy": "frozen evaluations"}
        group = self.create_group_with_members(user, name, molecule_ids, project_id=project_id,
            origin={"type": "comparison", "collection_kind": "curated", "comparison_spec": specification})
        return {"group_id": group, "molecule_count": len(rows), "comparison_spec": specification}

    def molecules_by_ids(self, user, ids: list[str]) -> list[dict]:
        if not ids:
            raise ValueError("Select at least one molecule.")
        visible = self._visible_ids(user)
        with self.connection() as connection:
            rows = connection.execute("SELECT m.id,mm.name,mm.components,mm.metadata,mm.group_id FROM molecules m JOIN molecule_members mm ON mm.molecule_id=m.id "
                                      "WHERE m.id IN (SELECT value FROM json_each(?)) AND mm.group_id IN (SELECT value FROM json_each(?)) ORDER BY mm.added_at DESC", (_json(ids), _json(visible))).fetchall()
        result = {}
        for row in rows:
            result.setdefault(row["id"], {**dict(row), "components": json.loads(row["components"]), "metadata": json.loads(row["metadata"])})
        if set(ids) != set(result):
            raise PermissionError("Some selected molecules are missing or inaccessible.")
        return [result[value] for value in dict.fromkeys(ids)]

    def add_to_group(self, user, group_id, ids):
        group = self.group(group_id, user, write=True)
        rows = self.molecules_by_ids(user, ids)
        from mn_molecular_design_studio.molecule_schema import validate_record
        for row in rows:
            validate_record({"components": row["components"], "metadata": row["metadata"]}, group["schema"])
        with self.connection() as connection:
            for row in rows:
                # Reuse identity exactly, including unsequenced backbone identity.
                connection.execute("INSERT OR IGNORE INTO molecule_members VALUES (?,?,?,?,?,?)", (
                    group_id, row["id"], row["name"], _json(row["components"]), _json(row["metadata"]), _now()))
            connection.execute("UPDATE molecule_groups SET updated_at=? WHERE id=?", (_now(), group_id))
        return len(rows)

    def remove_from_group(self, user, group_id, ids):
        """Remove selected molecule rows and their group-scoped data only."""
        group = self.group(group_id, user)
        if user.get("role") != "admin" and group["owner_id"] != user["id"]:
            raise PermissionError("Only the group owner or an administrator can change this group.")
        selected = list(dict.fromkeys(str(value) for value in ids or []))
        if not selected:
            raise ValueError("Select at least one molecule.")
        if group["origin"].get("preparation_release"):
            raise PermissionError("Review snapshots are immutable.")
        if group["origin"].get("_replica_node"):
            from mn_molecular_design_studio.molecular_database_peer import remove_remote_members
            return remove_remote_members(self, user, group, selected)
        self.group(group_id, user, write=True)
        with self.connection() as connection:
            present = {row[0] for row in connection.execute(
                "SELECT molecule_id FROM molecule_members WHERE group_id=? AND molecule_id IN (SELECT value FROM json_each(?))",
                (group_id, _json(selected)),
            ).fetchall()}
            if present != set(selected):
                raise PermissionError("Some selected molecules are not in this group or are inaccessible.")
            for table in ("molecule_sources", "molecule_structures", "molecule_observations"):
                connection.execute(
                    f"DELETE FROM {table} WHERE group_id=? AND molecule_id IN (SELECT value FROM json_each(?))",
                    (group_id, _json(selected)),
                )
            connection.execute(
                "DELETE FROM molecule_members WHERE group_id=? AND molecule_id IN (SELECT value FROM json_each(?))",
                (group_id, _json(selected)),
            )
            # Automatic job indexing must not resurrect an explicit collection
            # removal. This is membership policy, not a Results rejection.
            origin = json.loads(connection.execute(
                "SELECT origin FROM molecule_groups WHERE id=?", (group_id,)
            ).fetchone()[0])
            origin["removed_molecule_ids"] = sorted(set(origin.get("removed_molecule_ids") or []) | present)
            connection.execute("UPDATE molecule_groups SET updated_at=?,origin=? WHERE id=?", (_now(), _json(origin), group_id))
        from mn_molecular_design_studio.cluster import config
        if config.is_peer():
            from mn_molecular_design_studio.molecular_database_peer import publish_member_removal
            publish_member_removal(self, user, group_id, selected)
        return len(selected)

    def update_metadata(self, user, group_id, molecule_id, metadata, *, name=None):
        group = self.group(group_id, user, write=True)
        with self.connection() as connection:
            row = connection.execute("SELECT metadata FROM molecule_members WHERE group_id=? AND molecule_id=?", (group_id, molecule_id)).fetchone()
            if not row:
                raise ValueError("The molecule is not in this group.")
            values = {**json.loads(row[0]), **metadata}
            from mn_molecular_design_studio.molecule_schema import validate_record
            components = json.loads(connection.execute("SELECT components FROM molecule_members WHERE group_id=? AND molecule_id=?", (group_id, molecule_id)).fetchone()[0])
            validate_record({"metadata": values, "components": components}, group["schema"])
            connection.execute("UPDATE molecule_members SET metadata=? WHERE group_id=? AND molecule_id=?", (_json(values), group_id, molecule_id))
            if name is not None:
                if not name.strip():
                    raise ValueError("A molecule name cannot be empty.")
                connection.execute("UPDATE molecule_members SET name=? WHERE group_id=? AND molecule_id=?", (name.strip(), group_id, molecule_id))

    def set_schema(self, user, group_id, schema):
        self.group(group_id, user, write=True)
        from mn_molecular_design_studio.molecule_schema import validate_schema, validate_record
        validate_schema(schema)
        with self.connection() as connection:
            members = connection.execute("SELECT components,metadata FROM molecule_members WHERE group_id=?", (group_id,)).fetchall()
            for member in members:
                validate_record({"components": json.loads(member[0]), "metadata": json.loads(member[1])}, schema)
            connection.execute("UPDATE molecule_groups SET schema_json=?,updated_at=? WHERE id=?", (_json(schema), _now(), group_id))

    def set_chain_role(self, user, group_id, molecule_id, chain, role):
        self.group(group_id, user, write=True)
        if role not in {"", "lead", "target", "cofactor", "heavy", "light"}:
            raise ValueError("Unknown chain role.")
        with self.connection() as connection:
            row = connection.execute("SELECT components FROM molecule_members WHERE group_id=? AND molecule_id=?", (group_id, molecule_id)).fetchone()
            if not row:
                raise ValueError("The molecule is not in this group.")
            components = json.loads(row[0])
            if chain not in {component["chain"] for component in components}:
                raise ValueError("This chain is not part of the molecule.")
            for component in components:
                if role == "lead" and component.get("role") == "lead":
                    component["role"] = ""
                if component["chain"] == chain:
                    component["role"] = role
            connection.execute("UPDATE molecule_members SET components=? WHERE group_id=? AND molecule_id=?", (_json(components), group_id, molecule_id))

    def compound_snapshot(self, user, ids, *, name="Selected compounds", project_id="") -> dict:
        from mn_molecular_design_studio.auth import require_project_access
        require_project_access(user, project_id or None)
        rows = self.molecules_by_ids(user, ids)
        return self._write_compound_snapshot(user, rows, name=name, project_id=project_id)

    def _write_compound_snapshot(self, user, rows, *, name, project_id, group_id=""):
        from mn_molecular_design_studio import ligand_compounds

        compounds, seen = [], set()
        for row in rows:
            components = row["components"]
            if len(components) != 1 or components[0]["type"] != "small_molecule" or not components[0].get("smiles"):
                raise ValueError("This selection must contain only compounds with known SMILES.")
            metadata = row.get("metadata") or {}
            compound_id = re_safe(metadata.get("compound_id") or metadata.get("pubchem_cid")
                                  or metadata.get("catalog_id") or row["name"])[:80] or row["id"]
            if compound_id.casefold() in seen:
                base = compound_id + "-" + row["id"][-8:]
                compound_id = base
                suffix = 2
                while compound_id.casefold() in seen:
                    compound_id = f"{base}-{suffix}"
                    suffix += 1
            seen.add(compound_id.casefold())
            compounds.append({"compound_id": compound_id, "compound_name": row["name"], "smiles": components[0]["smiles"],
                              "properties": {**row["metadata"], "studio_molecule_id": row["id"]}})
        digest = hashlib.sha256(_json([user["id"], project_id, group_id, name, compounds]).encode()).hexdigest()
        from mn_molecular_design_studio.auth import user_input_root
        path = user_input_root(user["id"]) / "database_selections" / (digest + ".json")
        if not path.is_file():
            ligand_compounds.write_compound_set(path, name=name, compounds=compounds, owner_id=user["id"],
                project_id=project_id, created_at=_now(), compound_set_id="selection-" + digest[:24])
        return {"path": str(path), "name": name, "compound_count": len(compounds), "molecule_ids": [row["id"] for row in rows]}

    def compound_groups(self, user, *, collection="library"):
        """List eligible sets without serializing every accessible compound."""
        groups = [group for group in self.groups(user, collection=collection) if group["molecule_count"]]
        if not groups:
            return []
        with self.connection() as connection:
            eligible = {row[0] for row in connection.execute(
                "SELECT value FROM json_each(?) g WHERE NOT EXISTS ("
                "SELECT 1 FROM molecule_members m WHERE m.group_id=g.value AND ("
                "json_array_length(m.components) IS NOT 1 OR json_extract(m.components,'$[0].type') IS NOT 'small_molecule' "
                "OR coalesce(json_extract(m.components,'$[0].smiles'),'')=''))",
                (_json([group["id"] for group in groups]),),
            )}
        return [group for group in groups if group["id"] in eligible]

    def compound_member_snapshot(self, user, members, *, project_id):
        """Freeze the selected memberships in order, preserving dataset-specific identifiers."""
        from mn_molecular_design_studio.auth import require_project_access

        require_project_access(user, project_id)
        if not 1 <= len(members) <= 100_000:
            raise ValueError("Choose between 1 and 100,000 compounds.")
        requested = {group for group, _ in members}
        with self.connection() as connection:
            connection.execute("BEGIN")
            if requested.difference(dataset_access.available_inputs(connection, user, requested, project_id)):
                raise PermissionError("A compound dataset is no longer available.")
            rows = connection.execute("""
                SELECT mm.molecule_id AS id, mm.name, mm.components, mm.metadata
                FROM json_each(?) selected JOIN molecule_members mm
                  ON mm.group_id=json_extract(selected.value,'$[0]')
                  AND mm.molecule_id=json_extract(selected.value,'$[1]')
                ORDER BY selected.key
            """, (_json(members),)).fetchall()
        if len(rows) != len(members):
            raise ValueError("A selected compound is no longer in its dataset.")
        records = [{**dict(row), "components": json.loads(row["components"]), "metadata": json.loads(row["metadata"])}
                   for row in rows]
        return self._write_compound_snapshot(user, records, name="Selected compounds", project_id=project_id)

    def compound_group_snapshot(self, user, group_id, *, project_id=None):
        """Use names, source identifiers and properties from this membership only."""
        from mn_molecular_design_studio.auth import require_project_access
        from mn_molecular_design_studio.datasets import in_scope

        with self.connection() as connection:
            connection.execute("BEGIN")
            group = self._named_group(connection, group_id, user)
            destination = group["project_id"] if project_id is None else project_id
            require_project_access(user, destination or None)
            if group["shared_reader"] and destination and not in_scope(group, user, destination):
                raise PermissionError("This compound dataset is not shared with the selected project.")
            rows = connection.execute(
                "SELECT molecule_id AS id,name,components,metadata FROM molecule_members "
                "WHERE group_id=? ORDER BY added_at,molecule_id LIMIT 100001", (group_id,),
            ).fetchall()
        if not 1 <= len(rows) <= 100_000:
            raise ValueError("Choose a compound dataset containing between 1 and 100,000 molecules.")
        members = [{**dict(row), "components": json.loads(row["components"]), "metadata": json.loads(row["metadata"])}
                   for row in rows]
        return self._write_compound_snapshot(user, members, name=group["name"], project_id=destination, group_id=group_id)

    def compound_options(self, user, *, collection="library"):
        return [{**self.compound_group_snapshot(user, group["id"]), "group_id": "library:" + group["id"]}
                for group in self.compound_groups(user, collection=collection)]

    def _verified_structure_content(self, row, path):
        """Verify one read against retained identity, never current-byte identity."""
        context = json.loads(row["context"] or "{}")
        expected = context.get("portable_sha256") or context.get("sha256") or context.get("content_sha256")
        if not expected:
            # Older uploads already encode their immutable digest in our CAS
            # layout. This is evidence, not a new digest inferred from bytes.
            try:
                relative = path.absolute().relative_to((self.root / "molecular_files").absolute())
            except ValueError:
                relative = None
            if (relative is not None and len(relative.parts) == 2
                    and re.fullmatch(r"[0-9a-f]{64}", path.stem)
                    and relative.parts[0] == path.stem[:2]):
                expected = path.stem
            else:
                raise ValueError("Legacy structure has no recorded content digest; verified access requires an explicitly retained representation.")
        if not re.fullmatch(r"[0-9a-f]{64}", str(expected)):
            raise ValueError("The recorded structure content digest is invalid.")
        content = path.read_bytes()
        if hashlib.sha256(content).hexdigest() != expected:
            raise ValueError("Structure content digest mismatch: the saved representation is not the current source bytes.")
        return content

    def structure_file(self, user, structure_id, *, materialize=False):
        """Authorize and snapshot verified bytes for download or analysis.

        Both modes return a private immutable input copy: returning the mutable
        source path would let FileResponse or a later reader reopen other bytes
        after validation. ``materialize`` remains accepted for existing callers.
        No scientific record or original source file is changed.
        """
        with self.connection() as connection:
            row = connection.execute("SELECT * FROM molecule_structures WHERE id=?", (structure_id,)).fetchone()
        if not row:
            raise FileNotFoundError("Structure not found.")
        self.group(row["group_id"], user)
        content, suffix = self._read_authorized_structure(row, user)
        return self.materialize_structure_input(user, content, suffix)

    def _read_authorized_structure(self, row, user):
        if str(row["path"]).startswith("cluster-library://"):
            from mn_molecular_design_studio.molecular_database_peer import fetch_structure
            path = fetch_structure(row, user)
        else:
            path = Path(row["path"])
        if not path.is_file():
            raise FileNotFoundError("The source structure is unavailable on this workstation.")
        content = self._verified_structure_content(row, path)
        return content, path.suffix

    @staticmethod
    def materialize_structure_input(user, content, suffix):
        """Stage coordinate bytes as a private job input without creating a Dataset entry."""
        from mn_molecular_design_studio.auth import user_input_root

        destination = user_input_root(user["id"]) / "database_structures" / (hashlib.sha256(content).hexdigest() + suffix)
        destination.parent.mkdir(parents=True, exist_ok=True)
        # Replace atomically with only the validated bytes. Concurrent readers
        # of this content-addressed path therefore see the same exact payload;
        # an old corrupt input cache is never trusted by filename alone.
        temporary_path = None
        try:
            with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as temporary:
                temporary_path = Path(temporary.name)
                temporary.write(content)
                temporary.flush()
                os.fchmod(temporary.fileno(), 0o400)
            os.replace(temporary_path, destination)
        finally:
            if temporary_path is not None:
                temporary_path.unlink(missing_ok=True)
        return destination

    def _complex_reference_structure(self, user, molecule_id, structure_id):
        """Resolve a Database representation only after rechecking its ACL."""
        molecule_id, structure_id = str(molecule_id or ""), str(structure_id or "")
        if not molecule_id or not structure_id:
            raise ValueError("Choose both a Database record and one of its saved structures.")
        rows = self.list_molecules(user, molecule_ids=[molecule_id], collection="all", limit=1)["items"]
        if not rows:
            raise PermissionError("The selected Database record is unavailable or inaccessible.")
        record = rows[0]
        structure = next((item for item in record.get("representations", [])
                          if str(item.get("id") or "") == structure_id), None)
        if structure is None:
            raise PermissionError("The selected structure is not attached to this accessible Database record.")
        group_id = str(structure.get("group_id") or "")
        group = self.group(group_id, user)
        path = self.structure_file(user, structure_id, materialize=True).resolve()
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        context = structure.get("context") if isinstance(structure.get("context"), dict) else {}
        model_id = str(context.get("model_id") or context.get("model_index") or context.get("model")
                       or structure.get("model_index") or structure_id)
        return {
            "record": record,
            "structure": structure,
            "group": group,
            "path": path,
            "digest": digest,
            "model_id": model_id,
        }

    def accessible_structure_molecule_id(self, user, structure_id):
        """Resolve an exact structure ID to its molecule only after checking access."""
        structure_id = str(structure_id or "")
        if not structure_id:
            raise ValueError("A saved Database structure ID is required.")
        with self.connection() as connection:
            row = connection.execute(
                "SELECT molecule_id FROM molecule_structures WHERE id=?", (structure_id,),
            ).fetchone()
        if not row:
            raise FileNotFoundError("The referenced Database structure is unavailable.")
        molecule_id = str(row["molecule_id"])
        self._complex_reference_structure(user, molecule_id, structure_id)
        return molecule_id

    def get_complex_reference_context(self, user, *, source_molecule_id, source_structure_id, source_chain):
        """Return this user's optional component reference after ACL and digest checks."""
        if not str(user.get("id") or ""):
            raise PermissionError("A signed-in user is required to access reference context.")
        source_molecule_id = str(source_molecule_id or "")
        source_structure_id = str(source_structure_id or "")
        source_chain = str(source_chain or "").strip()
        if not source_chain:
            raise ValueError("Choose a source protein component.")
        with self.connection() as connection:
            row = connection.execute(
                "SELECT * FROM complex_reference_contexts WHERE user_id=? AND source_molecule_id=? "
                "AND source_structure_id=? AND source_component_chain=?",
                (str(user["id"]), source_molecule_id, source_structure_id, source_chain),
            ).fetchone()
        if not row:
            return None
        saved = dict(row)
        try:
            source = self._complex_reference_structure(user, source_molecule_id, source_structure_id)
        except (OSError, PermissionError, ValueError, FileNotFoundError):
            return {"configured": True, "status": "source_unavailable"}
        if (str(source["structure"].get("group_id") or "") != saved["source_group_id"]
                or source["digest"] != saved["source_structure_digest"]
                or source["model_id"] != saved["source_model_id"]):
            return {"configured": True, "status": "stale"}
        try:
            reference = self._complex_reference_structure(
                user, saved["reference_molecule_id"], saved["reference_structure_id"]
            )
        except (OSError, PermissionError, ValueError, FileNotFoundError):
            return {"configured": True, "status": "reference_unavailable"}
        if (str(reference["structure"].get("group_id") or "") != saved["reference_group_id"]
                or reference["digest"] != saved["reference_structure_digest"]
                or reference["model_id"] != saved["reference_model_id"]):
            return {"configured": True, "status": "stale"}
        try:
            mapping = json.loads(saved["mapping_json"])
        except (TypeError, ValueError):
            return {"configured": True, "status": "stale"}
        return {
            **saved,
            "configured": True,
            "status": str(mapping.get("mapping_status") or "unavailable"),
            "mapping": mapping,
            "source_record_name": str(source["record"].get("name") or source_molecule_id),
            "source_structure_label": str(source["structure"].get("label") or source_structure_id),
            "reference_record_name": str(reference["record"].get("name") or saved["reference_molecule_id"]),
            "reference_structure_label": str(reference["structure"].get("label") or saved["reference_structure_id"]),
        }

    def save_complex_reference_context(
        self, user, *, source_molecule_id, source_structure_id, source_chain,
        reference_molecule_id, reference_structure_id, reference_chain,
        association_source="user_selected",
    ):
        """Save an explicit, user-scoped reference association outside core records."""
        if not str(user.get("id") or ""):
            raise PermissionError("A signed-in user is required to save reference context.")
        source_chain = str(source_chain or "").strip()
        reference_chain = str(reference_chain or "").strip()
        association_source = str(association_source or "user_selected").strip()
        known_relationships = {
            f"structure.context.{molecule_key}/{structure_key}"
            for molecule_key, structure_key in (
                ("design_target_molecule_id", "design_target_structure_id"),
                ("target_molecule_id", "target_structure_id"),
                ("reference_molecule_id", "reference_structure_id"),
            )
        }
        if association_source != "user_selected" and association_source not in known_relationships:
            raise ValueError("Reference association provenance is not supported.")
        if not source_chain or not reference_chain:
            raise ValueError("Choose a protein chain in both the source and reference structures.")
        source = self._complex_reference_structure(user, source_molecule_id, source_structure_id)
        reference = self._complex_reference_structure(user, reference_molecule_id, reference_structure_id)
        from mn_molecular_design_studio.complex_analysis_reference import component_reference_mapping

        mapping = component_reference_mapping(
            source["path"], source_chain, reference["path"], reference_chain,
        )
        mapping["association_source"] = association_source
        stamp = _now()
        identifier = _id("reference-context-", _json([
            user["id"], source_molecule_id, source_structure_id, source_chain,
        ]))
        with self.connection() as connection:
            connection.execute(
                "INSERT INTO complex_reference_contexts "
                "(id,user_id,source_molecule_id,source_structure_id,source_group_id,source_structure_digest,source_model_id,source_component_chain,"
                "reference_molecule_id,reference_structure_id,reference_group_id,reference_structure_digest,reference_model_id,reference_component_chain,mapping_json,created_at,updated_at) "
                "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?) "
                "ON CONFLICT(user_id,source_molecule_id,source_structure_id,source_component_chain) DO UPDATE SET "
                "source_group_id=excluded.source_group_id,source_structure_digest=excluded.source_structure_digest,source_model_id=excluded.source_model_id,"
                "reference_molecule_id=excluded.reference_molecule_id,reference_structure_id=excluded.reference_structure_id,"
                "reference_group_id=excluded.reference_group_id,reference_structure_digest=excluded.reference_structure_digest,"
                "reference_model_id=excluded.reference_model_id,reference_component_chain=excluded.reference_component_chain,"
                "mapping_json=excluded.mapping_json,updated_at=excluded.updated_at",
                (
                    identifier, str(user["id"]), str(source_molecule_id), str(source_structure_id),
                    str(source["structure"].get("group_id") or ""), source["digest"], source["model_id"], source_chain,
                    str(reference_molecule_id), str(reference_structure_id),
                    str(reference["structure"].get("group_id") or ""), reference["digest"], reference["model_id"],
                    reference_chain, _json(mapping), stamp, stamp,
                ),
            )
        return self.get_complex_reference_context(
            user, source_molecule_id=source_molecule_id,
            source_structure_id=source_structure_id, source_chain=source_chain,
        )

    def clear_complex_reference_context(self, user, *, source_molecule_id, source_structure_id, source_chain):
        """Remove only this user's optional association for an accessible source component."""
        if not str(user.get("id") or ""):
            raise PermissionError("A signed-in user is required to clear reference context.")
        self._complex_reference_structure(user, source_molecule_id, source_structure_id)
        with self.connection() as connection:
            connection.execute(
                "DELETE FROM complex_reference_contexts WHERE user_id=? AND source_molecule_id=? "
                "AND source_structure_id=? AND source_component_chain=?",
                (str(user["id"]), str(source_molecule_id), str(source_structure_id), str(source_chain or "").strip()),
            )
        return {"configured": False, "status": "not_configured"}

    def _validate_complex_review_subject(self, user, source_kind, subject_id, structure_ref, evaluation_id=""):
        if not str(user.get("id") or ""):
            raise PermissionError("A signed-in user is required to access review annotations.")
        source_kind = str(source_kind or "").casefold()
        subject_id = str(subject_id or "")
        structure_ref = str(structure_ref or "")
        evaluation_id = str(evaluation_id or "")
        if source_kind == "database":
            records = self.list_molecules(user, molecule_ids=[subject_id], collection="all", limit=1)["items"]
            if not records:
                raise PermissionError("This Database record is not accessible.")
            record = records[0]
            if structure_ref not in {str(item.get("id") or "") for item in record.get("representations", [])}:
                raise PermissionError("This Database structure is not accessible for review.")
            if evaluation_id:
                from mn_molecular_design_studio.evaluations import evaluation_descriptor
                known = set()
                for observation in record.get("observations", []):
                    try:
                        known.add(evaluation_descriptor(observation)["id"])
                    except (KeyError, TypeError, ValueError):
                        continue
                if evaluation_id not in known:
                    raise PermissionError("This Database evaluation is not accessible for review.")
            return
        if source_kind != "results":
            raise ValueError("Review source must be Database or Results.")
        task_group, separator, run_id = subject_id.partition("/")
        if not separator or not task_group or not run_id or "/" in run_id:
            raise ValueError("Results review requires a task-group/run identifier.")
        relative = Path(structure_ref)
        if not structure_ref or relative.is_absolute() or ".." in relative.parts:
            raise ValueError("Results review requires a job-relative structure path.")
        from mn_molecular_design_studio.auth import can_access_job
        from mn_molecular_design_studio.job_catalog import get_job_access_record
        from mn_molecular_design_studio.runtime import runs_root
        job = get_job_access_record(task_group, run_id)
        if not job or not can_access_job(user, job):
            raise PermissionError("This Results job is not accessible.")
        root = Path(runs_root()).expanduser().resolve()
        run_relative = Path(str(job.get("run_relative_path") or task_group + "/" + run_id))
        run_dir = (root / run_relative).resolve(strict=True)
        selected = (run_dir / relative).resolve(strict=True)
        try:
            run_dir.relative_to(root)
            selected.relative_to(run_dir)
        except ValueError as exc:
            raise PermissionError("This Results structure is outside the authorized job.") from exc
        if not selected.is_file():
            raise FileNotFoundError("The Results structure is no longer available.")

    @staticmethod
    def _review_identity(user, source_kind, subject_id, structure_ref, evaluation_id=""):
        return (str(source_kind or "").casefold(), str(subject_id or ""),
                str(structure_ref or ""), str(evaluation_id or ""), str(user.get("id") or ""))

    @staticmethod
    def _review_state(connection, identity):
        identifier = _id("review-", _json(list(identity)))
        # One statement reads content and generation from the same SQLite snapshot.
        row = connection.execute(
            "SELECT a.status,a.note,a.created_at,a.updated_at,COALESCE(v.revision,0) AS generation "
            "FROM (SELECT ? AS id) k LEFT JOIN complex_review_annotations a "
            "ON a.source_kind=? AND a.subject_id=? AND a.structure_ref=? AND a.evaluation_id=? AND a.user_id=? "
            "LEFT JOIN complex_review_versions v ON v.id=COALESCE(a.id,k.id)",
            (identifier, *identity),
        ).fetchone()
        saved = {key: row[key] or default for key, default in
                 (("status", "Unreviewed"), ("note", ""), ("created_at", ""), ("updated_at", ""))}
        saved["revision"] = hashlib.sha256(_json([identifier, row["generation"], saved]).encode()).hexdigest()
        return saved, int(row["generation"])

    def get_complex_review(self, user, *, source_kind, subject_id, structure_ref, evaluation_id=""):
        """Read an authorized review and its opaque, local compare-and-set revision."""
        identity = self._review_identity(user, source_kind, subject_id, structure_ref, evaluation_id)
        self._validate_complex_review_subject(user, *identity[:4])
        with self.connection() as connection:
            return self._review_state(connection, identity)[0]

    def save_complex_reviews(self, user, decisions):
        """Atomically save intentional review changes against their displayed revisions.

        Review content and peer conflict semantics are unchanged. Local generations
        also invalidate stale forms after writes from older clients or peer apply.
        """
        prepared, seen = [], set()
        for decision in decisions:
            identity = self._review_identity(user, decision.get("source_kind"), decision.get("subject_id"),
                                            decision.get("structure_ref"), decision.get("evaluation_id", ""))
            status, note = str(decision.get("status") or "Unreviewed").strip(), str(decision.get("note") or "")
            if status not in {"Unreviewed", "Needs review", "Reviewed", "Shortlisted for experimental testing",
                              "Not shortlisted for experimental testing", "Not applicable"}:
                raise ValueError("Choose a supported review status.")
            if len(note) > 10_000:
                raise ValueError("Review notes are limited to 10,000 characters.")
            if identity in seen:
                raise ValueError("A review may occur only once in a batch save.")
            seen.add(identity)
            self._validate_complex_review_subject(user, *identity[:4])
            prepared.append((identity, status, note, decision.get("expected_revision")))
        with self.connection() as connection:
            connection.execute("BEGIN IMMEDIATE")
            states = [self._review_state(connection, identity) for identity, *_ in prepared]
            for (identity, status, note, expected), (current, generation) in zip(prepared, states):
                # Legacy callers may create a genuinely new review. Updating or
                # resurrecting a review always requires a displayed base revision.
                first_create = expected is None and not current["created_at"] and generation == 0
                if not first_create and expected != current["revision"]:
                    raise ReviewConflictError("Review changed since it was loaded. Load the latest saved review and reconcile your draft before saving.")
            saved = []
            for (identity, status, note, _), (current, _) in zip(prepared, states):
                if (status, note) != (current["status"], current["note"]):
                    stamp = _now()
                    identifier = _id("review-", _json(list(identity)))
                    connection.execute(
                        "INSERT INTO complex_review_annotations "
                        "(id,source_kind,subject_id,structure_ref,evaluation_id,user_id,status,note,created_at,updated_at) "
                        "VALUES (?,?,?,?,?,?,?,?,?,?) ON CONFLICT(source_kind,subject_id,structure_ref,evaluation_id,user_id) "
                        "DO UPDATE SET status=excluded.status,note=excluded.note,updated_at=excluded.updated_at",
                        (identifier, *identity, status, note, stamp, stamp),
                    )
                saved.append(self._review_state(connection, identity)[0])
            return saved

    def save_complex_review(self, user, *, source_kind, subject_id, structure_ref, evaluation_id="",
                            status="Unreviewed", note="", expected_revision=None):
        """Save one review using the same atomic compare-and-set boundary as batches."""
        return self.save_complex_reviews(user, [{"source_kind": source_kind, "subject_id": subject_id,
            "structure_ref": structure_ref, "evaluation_id": evaluation_id, "status": status, "note": note,
            "expected_revision": expected_revision}])[0]


def save_legacy_groups(path: Path, groups: list[dict], user: dict):
    """Compatibility writes preserve other owners and concurrent additions."""
    import fcntl
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.with_suffix(".lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            existing = json.loads(path.read_text())
        except (OSError, ValueError):
            existing = []
        by_id = {row["id"]: row for row in existing if isinstance(row, dict) and row.get("id")}
        for group in groups:
            previous = by_id.get(group["id"], {})
            if user.get("role") != "admin" and (group.get("owner_id") != user["id"] or (previous and previous.get("owner_id") != user["id"])):
                raise PermissionError("Cannot update another user's molecule group.")
            members = {_json(row): row for row in [*(previous.get("members") or []), *(group.get("members") or [])]}
            by_id[group["id"]] = {**previous, **group, "members": list(members.values())}
        with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as temporary:
            json.dump(list(by_id.values()), temporary, indent=2)
            temporary_path = Path(temporary.name)
        os.replace(temporary_path, path)


def re_safe(value):
    import re
    return re.sub(r"[^A-Za-z0-9._-]+", "-", str(value)).strip("-._")
