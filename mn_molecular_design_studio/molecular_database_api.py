"""The same molecular library and import contracts for API clients and UI."""
from __future__ import annotations
import base64
from pathlib import Path
from typing import Any

from fastapi import APIRouter, Body, Depends, HTTPException, Query
from fastapi.responses import FileResponse
from pydantic import BaseModel, Field, StrictInt

from mn_molecular_design_studio import molecule_imports as imports, dataset_imports
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from mn_molecular_design_studio.molecular_database_ingest import sync_workspace_async


class GroupRequest(BaseModel):
    model_config = {"extra": "forbid"}
    name: str
    project_id: str = ""
    molecule_ids: list[str] = Field(default_factory=list)


class ImportRequest(BaseModel):
    model_config = {"extra": "forbid"}
    name: str = "Imported molecules"
    project_id: str = ""
    group_id: str | None = None
    method: str = "smiles"
    text: str = ""
    filename: str = "molecules.csv"
    content_base64: str = ""
    file_id: str | None = None
    sequence_type: str = "protein"
    chain_columns: dict[str, dict] = Field(default_factory=dict)
    name_column: str = ""
    id_column: str = ""
    sheet_name: str = ""
    review_small_molecules: bool = False
    include_ligands: bool = True
    model_number: StrictInt | None = Field(default=None, ge=1, description="One-based model position in the file")
    archive_model_numbers: dict[str, StrictInt] = Field(default_factory=dict, description="ZIP member path to one-based model position")
    records: list[dict] = Field(default_factory=list)
    identifier_source: str = "PDB"
    reusable_dataset: bool = False
    project_references: list[str] = Field(default_factory=list)


class DatasetRequest(BaseModel):
    model_config = {"extra": "forbid"}
    name: str
    project_references: list[str] = Field(default_factory=list)
    molecule_ids: list[str] = Field(default_factory=list)


class DatasetProjectsRequest(BaseModel):
    model_config = {"extra": "forbid"}
    project_references: list[str] = Field(default_factory=list)
    expected_revision: str = Field(min_length=64, max_length=64)


class DatasetSharingRequest(BaseModel):
    model_config = {"extra": "forbid"}
    visibility: str
    projects: list[str] = Field(default_factory=list)
    expected_revision: str = Field(min_length=64, max_length=64)


class SelectionRequest(BaseModel):
    model_config = {"extra": "forbid"}
    molecule_ids: list[str]
    name: str = "Database selection"
    project_id: str = ""


class RunSelectionRequest(BaseModel):
    model_config = {"extra": "forbid"}
    molecule_ids: list[str]
    group_id: str | None = None
    name: str = "Saved results"
    project_id: str | None = None


class ComparisonRequest(SelectionRequest):
    evaluation_filters: dict = Field(default_factory=dict)
    settings: dict = Field(default_factory=dict)


class ComparisonPreviewRequest(BaseModel):
    model_config = {"extra": "forbid"}
    selection: dict = Field(default_factory=dict)
    settings: dict = Field(default_factory=dict)


def install(app, current_user):
    router = APIRouter(prefix="/api/v1/molecules", tags=["molecular database"])

    def call(function, *args, **kwargs):
        from mn_molecular_design_studio.datasets import DatasetConflictError
        try:
            return function(*args, **kwargs)
        except DatasetConflictError as exc:
            raise HTTPException(409, str(exc)) from exc
        except (PermissionError, FileNotFoundError) as exc:
            raise HTTPException(404, "Molecular record not found or inaccessible.") from exc
        except (ValueError, TypeError, OSError) as exc:
            raise HTTPException(422, str(exc)) from exc

    @router.get("/groups")
    def groups(project_id: str = "", scope: str = "organization", collection: str = "all", user=Depends(current_user)):
        return {"items": call(MolecularDatabase().groups, user, project_id=project_id, scope=scope, collection=collection)}

    @router.get("/datasets")
    def datasets(project_id: str = "", query: str = "", kind: str = "", source: str = "imported", user=Depends(current_user)):
        from mn_molecular_design_studio.datasets import catalog
        items = call(catalog, MolecularDatabase(), user, project_id=project_id, query=query, kind=kind, source=source)
        return {"items": items, "total": len(items)}

    @router.post("/datasets", status_code=201)
    def create_dataset(payload: DatasetRequest, user=Depends(current_user)):
        from mn_molecular_design_studio.datasets import create_dataset as create
        return call(create, MolecularDatabase(), user, payload.name, molecule_ids=payload.molecule_ids,
            project_ids=payload.project_references)

    @router.get("/datasets/{group_id}/members")
    def dataset_members(group_id: str, query: str = "", limit: int = Query(100, ge=1, le=1000),
                        offset: int = Query(0, ge=0), user=Depends(current_user)):
        from mn_molecular_design_studio.dataset_inventory import recorded_project_inputs
        from mn_molecular_design_studio.datasets import DatasetView, is_dataset
        database = MolecularDatabase()
        group = call(database.group, group_id, user)
        if not is_dataset(group) and not recorded_project_inputs({**group, "collection_kind": database._collection_kind(group)}):
            raise HTTPException(404, "Dataset not found or inaccessible.")
        return call(DatasetView(database, group_id).list_molecules, user, query=query, limit=limit, offset=offset)

    @router.get("/datasets/{group_id}/structures/{structure_id}/surface-predictions")
    def dataset_surface_predictions(group_id: str, structure_id: str, user=Depends(current_user)):
        from mn_molecular_design_studio.dataset_surface_analysis import links_for_structure

        return {"items": call(links_for_structure, MolecularDatabase(), user, group_id, structure_id)}

    @router.patch("/datasets/{group_id}/projects")
    def dataset_projects(group_id: str, payload: DatasetProjectsRequest, user=Depends(current_user)):
        from mn_molecular_design_studio.datasets import save_project_references
        return call(save_project_references, MolecularDatabase(), user, group_id, payload.project_references,
            expected_revision=payload.expected_revision)

    @router.patch("/datasets/{group_id}/sharing")
    def dataset_sharing(group_id: str, payload: DatasetSharingRequest, user=Depends(current_user)):
        from mn_molecular_design_studio.dataset_access import save_sharing
        from mn_molecular_design_studio.datasets import source_revision
        group = call(save_sharing, MolecularDatabase(), user, group_id, payload.visibility,
                     payload.projects, expected_revision=payload.expected_revision)
        return {**group, "reference_revision": source_revision(group)}

    @router.get("/output-vocabulary")
    def output_vocabulary(user=Depends(current_user)):
        from mn_molecular_design_studio.output_vocabulary import vocabulary
        return vocabulary()

    @router.get("/scientific/campaigns")
    def scientific_campaigns(kind: str = "", project_id: str = "", target: str = "", query: str = "",
                             limit: int = Query(25, ge=1, le=100), offset: int = Query(0, ge=0), user=Depends(current_user)):
        from mn_molecular_design_studio.scientific_lineage import campaigns
        return call(campaigns, MolecularDatabase(), user, kind=kind, project_id=project_id, target=target,
                    query=query, limit=limit, offset=offset)

    @router.get("/scientific/campaigns/{campaign_ref}")
    def scientific_campaign(campaign_ref: str, limit: int = Query(100, ge=1, le=500),
                            offset: int = Query(0, ge=0), job_limit: int = Query(100, ge=1, le=500),
                            job_offset: int = Query(0, ge=0), dependency_limit: int = Query(100, ge=1, le=500),
                            dependency_offset: int = Query(0, ge=0), user=Depends(current_user)):
        from mn_molecular_design_studio.scientific_lineage import campaign_detail
        return call(campaign_detail, MolecularDatabase(), user, campaign_ref, limit=limit, offset=offset,
                    job_limit=job_limit, job_offset=job_offset,
                    dependency_limit=dependency_limit, dependency_offset=dependency_offset)

    @router.get("/scientific/campaigns/{campaign_ref}/models")
    def scientific_models(campaign_ref: str, stage: str = "final", limit: int = Query(100, ge=1, le=500),
                          offset: int = Query(0, ge=0), include_execution_refs: bool = False, user=Depends(current_user)):
        from mn_molecular_design_studio.scientific_lineage import retained_models
        return call(retained_models, MolecularDatabase(), user, campaign_ref, stage=stage, limit=limit, offset=offset,
                    include_execution_refs=include_execution_refs)

    @router.get("/metrics")
    def metrics(group_id: str = "", project_id: str = "", scope: str = "organization", collection: str = "all", user=Depends(current_user)):
        return {"items": call(MolecularDatabase().metric_fields, user, group_id=group_id,
                              project_id=project_id, scope=scope, collection=collection)}

    @router.post("/refresh", status_code=202)
    def refresh(user=Depends(current_user)):
        """Explicitly request an idempotent Results index refresh."""
        return {"status": "started", "errors": call(sync_workspace_async, user, force=True)}

    @router.post("/groups", status_code=201)
    def create_group(payload: GroupRequest, user=Depends(current_user)):
        database = MolecularDatabase()
        if payload.molecule_ids:
            call(database.molecules_by_ids, user, payload.molecule_ids)
        identifier = call(database.create_group, user, payload.name, project_id=payload.project_id)
        if payload.molecule_ids:
            call(database.add_to_group, user, identifier, payload.molecule_ids)
        return call(database.group, identifier, user)

    @router.get("/groups/{group_id}")
    def group(group_id: str, user=Depends(current_user)):
        return call(MolecularDatabase().group, group_id, user)

    @router.put("/groups/{group_id}/schema")
    def group_schema(group_id: str, payload: dict = Body(...), user=Depends(current_user)):
        """Update collection metadata fields with the same owner checks and record validation as the UI."""
        database = MolecularDatabase()
        call(database.set_schema, user, group_id, payload)
        return call(database.group, group_id, user)

    @router.post("/groups/{group_id}/members")
    def add_members(group_id: str, payload: SelectionRequest, user=Depends(current_user)):
        return {"added_count": call(MolecularDatabase().add_to_group, user, group_id, payload.molecule_ids)}

    @router.post("/imports", status_code=201)
    def import_molecules(payload: ImportRequest, user=Depends(current_user)):
        def operation():
            from mn_molecular_design_studio import api_files
            if payload.reusable_dataset and payload.group_id and (payload.project_id or payload.project_references):
                raise ValueError("Appending to a dataset keeps its current project references. Edit them through PATCH /molecules/datasets/{group_id}/projects with the current revision.")
            if not payload.reusable_dataset and payload.project_references:
                raise ValueError("Project references require a reusable dataset import.")
            if len(payload.content_base64) > imports.MAX_BYTES * 4 // 3 + 8:
                raise ValueError("The import exceeds 100 MB.")
            if payload.file_id and payload.content_base64:
                raise ValueError("Supply either file_id or content_base64.")
            data = base64.b64decode(payload.content_base64, validate=True) if payload.content_base64 else b""
            filename = payload.filename
            if payload.file_id:
                descriptor = api_files.describe(user, payload.file_id)
                if descriptor["size_bytes"] > imports.MAX_BYTES:
                    raise ValueError("Use external library preparation for files over 100 MB.")
                data = api_files.resolve(user, payload.file_id).read_bytes()
                filename = descriptor["name"]
            audit = None
            if payload.method in {"fasta", "sequences"}:
                records = imports.parse_sequences(payload.text or data.decode("utf-8-sig"), kind=payload.sequence_type,
                                                  source_name="Pasted sequences" if payload.text else filename)
            elif payload.method == "smiles":
                records = imports.parse_smiles(payload.text or data.decode("utf-8-sig"),
                                               source_name="Pasted SMILES" if payload.text else filename)
            elif payload.method == "table":
                if payload.review_small_molecules:
                    mapped = payload.chain_columns
                    if len(mapped) != 1 or next(iter(mapped.values())).get("type") != "small_molecule":
                        raise ValueError("Reviewed tables require one mapped small-molecule SMILES column.")
                    audit = imports.analyze_small_molecule_table(data, filename, smiles_column=next(iter(mapped)),
                        name_column=payload.name_column, id_column=payload.id_column, sheet_name=payload.sheet_name)
                    if payload.reusable_dataset and user.get("role") == "admin":
                        from mn_molecular_design_studio.compound_import_history import apply_reviews, archived_reviews
                        from mn_molecular_design_studio.legacy_preparation_history import archive_roots

                        audit = apply_reviews(data, audit, archived_reviews(data, audit, archive_roots())) or audit
                    records = audit.pop("records")
                else:
                    records = imports.parse_table(data, filename, chain_columns=payload.chain_columns,
                        name_column=payload.name_column, id_column=payload.id_column, sheet_name=payload.sheet_name)
            elif payload.method in {"sdf", "structure"}:
                records = dataset_imports.structure_records(data, filename, include_ligands=payload.include_ligands,
                                                           model_number=payload.model_number)
            elif payload.method == "zip":
                records = imports.parse_archive(data, include_ligands=payload.include_ligands,
                                                model_numbers=payload.archive_model_numbers, filename=filename)
            elif payload.method == "identifier":
                filename, content = imports.fetch_identifier(payload.text, payload.identifier_source)
                records = imports.parse_sequences(content.decode(), source_name=filename) if payload.identifier_source == "UniProt" else (
                    dataset_imports.structure_records(content, filename, include_ligands=payload.include_ligands,
                                                     model_number=payload.model_number))
            elif payload.method == "records":
                records = [{"name": row.get("name"), "components": row["components"], "metadata": row.get("metadata") or {}} for row in payload.records]
            else:
                raise ValueError("Supported methods: table, fasta, sequences, smiles, sdf, structure, zip, identifier, records.")
            database = MolecularDatabase()
            origin = None
            if payload.reusable_dataset:
                from mn_molecular_design_studio.datasets import input_origin, input_records, is_dataset
                if payload.group_id and not is_dataset(database.group(payload.group_id, user, write=True)):
                    raise ValueError("Import reusable inputs into a dataset, not an automatic result collection.")
                references = [*payload.project_references, *([payload.project_id] if payload.project_id else [])]
                origin = input_origin(user, references)
                records = input_records(records)
            return database.import_records(user, records, name=payload.name, project_id="" if payload.reusable_dataset else payload.project_id,
                group_id=payload.group_id, origin=origin, import_audit=audit, source_content=data if audit else None)
        return call(operation)

    @router.post("/selections")
    def freeze_compounds(payload: SelectionRequest, user=Depends(current_user)):
        return call(MolecularDatabase().compound_snapshot, user, payload.molecule_ids, name=payload.name, project_id=payload.project_id)

    @router.get("/evaluations/options")
    def evaluation_options(group_id: str = "", project_id: str = "", collection: str = "all", user=Depends(current_user)):
        return call(MolecularDatabase().evaluation_options, user, group_id=group_id, project_id=project_id, collection=collection)

    @router.post("/evaluations/search")
    def evaluation_search(payload: dict = Body(...), user=Depends(current_user)):
        allowed = {"group_id", "project_id", "scope", "collection", "query", "molecule_type", "molecule_ids", "evaluation_filters"}
        if set(payload) - allowed:
            raise HTTPException(422, "Unsupported evaluation search fields.")
        rows = call(MolecularDatabase().evaluation_rows, user, **payload)
        return {"items": rows, "total": len(rows)}

    @router.post("/comparisons", status_code=201)
    def save_comparison(payload: ComparisonRequest, user=Depends(current_user)):
        return call(MolecularDatabase().save_comparison, user, payload.name, payload.molecule_ids,
                    project_id=payload.project_id, evaluation_filters=payload.evaluation_filters, settings=payload.settings)

    @router.post("/comparisons/preview")
    def compare_evaluations(payload: ComparisonPreviewRequest, user=Depends(current_user)):
        from mn_molecular_design_studio.comparisons import compare
        selection = payload.selection
        if set(selection) - {"group_id", "project_id", "molecule_ids", "evaluation_filters"}:
            raise HTTPException(422, "Unsupported comparison selection.")
        settings = payload.settings
        if set(settings) - {"fields", "directions", "weights", "thresholds", "method", "combine_same_subject", "evaluator_runs"}:
            raise HTTPException(422, "Unsupported comparison settings.")
        rows = call(MolecularDatabase().evaluation_rows, user, **selection)
        frame = call(compare, rows, **settings)
        warnings = frame.attrs.get("compatibility_warnings", [])
        if warnings:
            raise HTTPException(422, "; ".join(warnings))
        import json
        return {"items": json.loads(frame.to_json(orient="records")), "total": len(frame), "warnings": warnings}

    @router.post("/selections/proteins")
    def freeze_proteins(payload: SelectionRequest, user=Depends(current_user)):
        from mn_molecular_design_studio.database_selections import freeze_protein_selection
        if not payload.project_id:
            raise HTTPException(422, "A pipeline selection must belong to a project.")
        return {"source_run_dir": str(call(freeze_protein_selection, MolecularDatabase(), user, payload.molecule_ids, payload.project_id, name=payload.name))}

    @router.patch("/groups/{group_id}/schema")
    def update_schema(group_id: str, payload: dict = Body(...), user=Depends(current_user)):
        call(MolecularDatabase().set_schema, user, group_id, payload)
        return {"status": "updated"}

    @router.get("/jobs/{task_group}/{run_id}")
    def run_molecules(task_group: str, run_id: str, user=Depends(current_user)):
        from mn_molecular_design_studio.runtime import runs_root
        from mn_molecular_design_studio.molecular_database_results import list_run_molecules, list_saved_run_collections
        if Path(task_group).name != task_group or Path(run_id).name != run_id or task_group in {".", ".."} or run_id in {".", ".."}:
            raise HTTPException(404, "Studio run not found.")
        items = call(list_run_molecules, Path(runs_root()) / task_group / run_id, user)
        saved = call(list_saved_run_collections, Path(runs_root()) / task_group / run_id, user)
        return {"items": items, "total": len(items), "saved_collections": saved}

    @router.post("/jobs/{task_group}/{run_id}/selections")
    def save_run_molecules(task_group: str, run_id: str, payload: RunSelectionRequest, user=Depends(current_user)):
        from mn_molecular_design_studio.runtime import runs_root
        from mn_molecular_design_studio.molecular_database_results import save_run_selection
        if Path(task_group).name != task_group or Path(run_id).name != run_id or task_group in {".", ".."} or run_id in {".", ".."}:
            raise HTTPException(404, "Studio run not found.")
        return call(save_run_selection, Path(runs_root()) / task_group / run_id, user, payload.molecule_ids,
                    group_id=payload.group_id, name=payload.name, project_id=payload.project_id)

    @router.get("/structures/{structure_id}/file")
    def structure_file(structure_id: str, user=Depends(current_user)):
        path = call(MolecularDatabase().structure_file, user, structure_id)
        return FileResponse(path, filename=path.name)

    @router.post("/structures/{structure_id}/materialize")
    def materialize(structure_id: str, user=Depends(current_user)):
        return {"path": str(call(MolecularDatabase().structure_file, user, structure_id, materialize=True))}

    @router.get("")
    def molecules(group_id: str = "", project_id: str = "", collection: str = "all", query: str = "", molecule_type: str = "",
                  sort: str = "added", descending: bool = True, limit: int = Query(100, ge=1, le=1000), offset: int = Query(0, ge=0), user=Depends(current_user)):
        return call(MolecularDatabase().list_molecules, user, group_id=group_id, project_id=project_id, collection=collection, query=query,
                    molecule_type=molecule_type, sort=sort, descending=descending, limit=limit, offset=offset)

    @router.post("/search")
    def search(payload: dict = Body(...), user=Depends(current_user)):
        allowed = {"group_id", "project_id", "collection", "query", "molecule_type", "sort", "descending", "limit", "offset", "metric_filters", "molecule_ids", "evaluation_filters"}
        if set(payload) - allowed:
            raise HTTPException(422, "Unsupported molecular search fields.")
        return call(MolecularDatabase().list_molecules, user, **payload)

    @router.get("/{molecule_id}")
    def molecule(molecule_id: str, user=Depends(current_user)):
        result = call(MolecularDatabase().list_molecules, user, molecule_ids=[molecule_id])
        if not result["items"]:
            raise HTTPException(404, "Molecular record not found or inaccessible.")
        return result["items"][0]

    @router.patch("/groups/{group_id}/molecules/{molecule_id}")
    def annotate(group_id: str, molecule_id: str, payload: dict = Body(...), user=Depends(current_user)):
        if set(payload) - {"name", "metadata"}:
            raise HTTPException(422, "Only the name and metadata can be changed. Molecular sequences are immutable.")
        call(MolecularDatabase().update_metadata, user, group_id, molecule_id, payload.get("metadata") or {}, name=payload.get("name"))
        return {"status": "updated"}

    app.include_router(router)
