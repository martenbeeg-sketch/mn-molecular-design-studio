"""Choose coordinate files from the reusable input catalogue."""
from __future__ import annotations

from contextvars import ContextVar
from dataclasses import dataclass
from functools import wraps
import hashlib
import json
import os
from pathlib import Path
import sqlite3

import streamlit as st

from mn_molecular_design_studio import datasets
from mn_molecular_design_studio.molecular_database import MolecularDatabase

COORDINATE_FORMATS = ("pdb", "ent", "cif", "mmcif")


@dataclass(frozen=True)
class DatasetFile:
    name: str
    path: Path
    molecule_id: str
    structure_id: str

    def getvalue(self) -> bytes:
        return self.path.read_bytes()


def readable_input_path(value, formats=COORDINATE_FORMATS):
    """Resolve a saved input the current Studio account can read."""
    from mn_molecular_design_studio.auth import accessible_project_ids, user_input_root
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
    from mn_molecular_design_studio.job_catalog import path_is_within_accessible_job
    from mn_molecular_design_studio.runtime import reference_root

    user = st.session_state.get("_molecular_database_user")
    if not value or not user:
        return None
    try:
        path = resolve_stored_path(value, must_exist=True)
        if path is None or path.suffix.lower().lstrip(".") not in formats or not path.is_file():
            return None
        path = path.resolve()
        owner_id = str(user["id"])
        if ((user.get("role") == "admin" and not user.get("mcp_session"))
                or path.is_relative_to(user_input_root(owner_id))
                or path.is_relative_to(reference_root().resolve())
                or path_is_within_accessible_job(
                    path, access_owner_id=owner_id, accessible_project_ids=accessible_project_ids(user))):
            return path
    except (OSError, ValueError):
        return None
    return None


def options(database, user, *, project_id="", formats=COORDINATE_FORMATS, search=""):
    from mn_molecular_design_studio.dataset_inventory import (
        ACCESSION_SEARCH, INPUT_COORDINATES, PROJECT_REPRESENTATION, structure_accession, structure_title,
    )

    groups = {group["id"]: group for group in datasets.catalog(database, user, source="imported")
              if not group["project_id"] or not project_id or project_id in group["project_references"]}
    captured = [identifier for identifier, group in groups.items() if group.get("source_kind") == "project_inputs"
                and group.get("import_method") in {"tool_inputs", "agent_inputs"}]
    formats = sorted({str(value).lower().lstrip(".") for value in formats})
    if not groups or not formats:
        return []
    needle = "%" + search.strip().casefold() + "%"
    with database.connection() as connection:
        rows = connection.execute(f"""
            SELECT s.id, s.molecule_id, s.group_id, s.format, s.context, s.label, mm.name, mm.metadata
            FROM molecule_structures s JOIN molecule_members mm ON mm.molecule_id=s.molecule_id AND mm.group_id=s.group_id
            JOIN molecule_groups g ON g.id=s.group_id
            WHERE s.group_id IN (SELECT value FROM json_each(?))
              AND lower(s.format) IN (SELECT value FROM json_each(?))
              AND ({INPUT_COORDINATES})
              AND (s.group_id NOT IN (SELECT value FROM json_each(?)) OR ({PROJECT_REPRESENTATION}))
              AND lower(mm.name || ' ' || g.name || ' ' || s.label || ' ' ||
                  coalesce(json_extract(s.context,'$.source_filename'), '') || ' ' || {ACCESSION_SEARCH}) LIKE ?
            ORDER BY mm.name COLLATE NOCASE, g.name, s.label, s.id LIMIT 200
            """, (json.dumps(list(groups)), json.dumps(formats), json.dumps(captured), needle)).fetchall()
    answer = []
    for row in rows:
        context = json.loads(row["context"] or "{}")
        name = Path(context.get("source_filename") or (row["name"] + "." + row["format"])).name
        if Path(name).suffix.lower().lstrip(".") != row["format"]:
            name = Path(name).stem + "." + row["format"]
        version = (context.get("input_version") or {}).get("label") or row["label"]
        title = structure_title(row["name"], version, context, structure_accession(context, json.loads(row["metadata"])))
        answer.append({"id": row["id"], "molecule_id": row["molecule_id"], "name": name,
                       "content_sha256": context.get("content_sha256"),
                       "label": " · ".join(dict.fromkeys((title, version, groups[row['group_id']]['name'], row["format"].upper())))})
    return sorted(answer, key=lambda row: row["label"].casefold())


_pipeline_project = ContextVar("pipeline_dataset_project", default=None)


def pipeline_project():
    return _pipeline_project.get()


def pipeline_dataset_picker(render):
    """Use the same popup in shared tile forms without changing standalone navigation."""
    @wraps(render)
    def wrapped(*args, **kwargs):
        token = _pipeline_project.set(kwargs.get("project_id") or "")
        try:
            return render(*args, **kwargs)
        finally:
            _pipeline_project.reset(token)
    return wrapped


def select_dataset_files(label, *, key, formats=COORDINATE_FORMATS, multiple=False, project_id="", help=None,
                         initial_path=None, initial_paths=()):
    if _pipeline_project.get() is not None:
        from mn_molecular_design_studio.pipeline_saved_inputs import choose

        files = choose("structure", label, key=key, project_id=_pipeline_project.get(), formats=formats,
                       multiple=multiple, help=help)
        if multiple and not files and initial_paths:
            if st.checkbox(f"Clear saved {label.lower()}", key=key+"-clear-saved"):
                return []
            files = [DatasetFile(path.name, path, "", "") for value in initial_paths
                     if (path := readable_input_path(value)) is not None]
            st.caption(f"Keeping {len(files)} saved structures.")
        return files if multiple else next(iter(files), None)

    from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
    from mn_molecular_design_studio.database_actions_ui import read_only_workspace
    from mn_molecular_design_studio.navigation import request_dataset_import

    formats = tuple(formats)
    ligand = formats == ("sdf",)
    import_label = "Import ligand coordinates in Datasets" if ligand else "Import coordinates in Datasets"
    if st.button(import_label, key=key + "-datasets", disabled=read_only_workspace()):
        request_dataset_import(st.session_state, "structure", project_id=project_id or "",
                               return_to=st.session_state.get("page", ""))
        st.rerun(scope="app")
    user = st.session_state.get("_molecular_database_user")
    if not user:
        return [] if multiple else None
    search = st.text_input("Find a saved ligand" if ligand else "Find a saved structure",
                           placeholder="PDB ID, name or dataset", key=key + "-find",
                           persist_state="session")
    try:
        root = os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip()
        database = ReadOnlyLibrary(Path(root) if root else None)
        available = {row["id"]: row for row in options(database, user, project_id=project_id, formats=formats, search=search)
                     } if database.path.is_file() else {}
        scope = (project_id or "", search, tuple(formats))
        choice_key = key + "-selection-" + hashlib.sha256(repr(scope).encode()).hexdigest()[:10]
        saved = {}
        if multiple:
            for value in initial_paths:
                path = readable_input_path(value)
                if path is None:
                    continue
                digest = hashlib.sha256(str(path).encode()).hexdigest()
                identifier = "saved-file-" + digest
                saved[identifier] = path
                available[identifier] = {"id": identifier, "name": path.name, "label": f"{path.name} · Selected for this step"}
            remembered = st.session_state.get(choice_key, list(saved))
            visible = [identifier for identifier in remembered if identifier in available]
            if choice_key not in st.session_state or visible != remembered:
                st.session_state[choice_key] = visible
            selected = st.multiselect(label, list(available), format_func=lambda value: available[value]["label"],
                                      key=choice_key, help=help, persist_state="session")
        else:
            if st.session_state.get(choice_key) is not None and st.session_state[choice_key] not in available:
                st.session_state.pop(choice_key, None)
            initial = None
            if initial_path and Path(initial_path).parent.name == "database_structures":
                previous_path = Path(initial_path)
                initial = next((index for index, row in enumerate(available.values())
                                if row["content_sha256"] == previous_path.stem
                                and Path(row["name"]).suffix.lower() == previous_path.suffix.lower()), None)
            selected = st.selectbox(label, list(available), index=initial, format_func=lambda value: available[value]["label"],
                                    key=choice_key, help=help, persist_state="session")
            selected = [selected] if selected else []
        files = []
        for identifier in selected:
            row = available[identifier]
            path = saved.get(identifier) or database.structure_file(user, identifier)
            files.append(DatasetFile(row["name"], path, row.get("molecule_id", ""), identifier))
        if not available:
            st.caption("No saved ligand SDF files match." if ligand else "No saved structures match.")
        return files if multiple else next(iter(files), None)
    except (OSError, ValueError, PermissionError, sqlite3.Error) as exc:
        st.error(f"Could not read saved structures: {exc}")
        return [] if multiple else None


def register_example(path, owner_id):
    """Register an explicitly loaded example once, retaining its exact coordinate bytes."""
    from mn_molecular_design_studio.database_actions_ui import read_only_workspace
    from mn_molecular_design_studio.molecule_imports import parse_structure

    source = Path(path)
    user = st.session_state.get("_molecular_database_user")
    if not user or str(user["id"]) != str(owner_id) or read_only_workspace():
        return source
    content = source.read_bytes()
    database = MolecularDatabase()
    group_id = "inputs-example-" + hashlib.sha256(str(owner_id).encode()).hexdigest()[:24]
    source_key = group_id + ":" + source.name + ":" + hashlib.sha256(content).hexdigest()
    with database.connection() as connection:
        exists = connection.execute("SELECT 1 FROM molecule_sources WHERE source_key=?", (source_key,)).fetchone()
    if exists:
        return source
    origin = datasets.input_origin(user)
    origin["bundled_examples"] = True
    records = parse_structure(content, source.name)
    records[0]["source_key"] = source_key
    group_id = database.create_group(user, "Bundled structure examples", group_id=group_id, origin=origin)
    registered = database.group(group_id, user)
    database.import_records(user, datasets.input_records(records), group_id=group_id, origin=registered["origin"])
    return source
