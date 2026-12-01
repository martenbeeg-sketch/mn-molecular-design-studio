"""REST projection of Projects and the saved Data browser."""
from __future__ import annotations

from contextlib import contextmanager
from typing import Literal

from fastapi import APIRouter, Depends, HTTPException, Query, Response
from pydantic import BaseModel, Field, StrictBool


class ProjectRequest(BaseModel):
    model_config = {"extra": "forbid"}
    name: str
    description: str = ""
    color: str = "#ef5350"


class ProjectArchive(BaseModel):
    model_config = {"extra": "forbid"}
    archived: StrictBool


class CleanupReview(BaseModel):
    model_config = {"extra": "forbid"}
    mode: Literal["clean", "delete"]
    selected_runs: list[str] = Field(default_factory=list, max_length=10000)
    include_collections: StrictBool = False


def visible_projects(user, *, include_archived=True):
    from mn_molecular_design_studio.auth import accessible_project_ids
    from mn_molecular_design_studio.workspace import load_organization

    allowed = set(accessible_project_ids(user))
    return sorted((project for project in load_organization().get("projects", [])
                   if isinstance(project, dict) and project.get("id") in allowed and not project.get("deleted_at")
                   and (include_archived or not project.get("archived_at"))),
                  key=lambda row: (row["name"].casefold(), row["id"]))


@contextmanager
def _browser_snapshot(database, user, projects, ancestors, *, historical, expand_projects=True):
    from mn_molecular_design_studio.data_browser import expand_scope
    from mn_molecular_design_studio.database_browser_cache import BrowserCache
    from mn_molecular_design_studio.scientific_browser_tree import scientific_scopes

    cache = BrowserCache(database.path)
    try:
        index = cache.get_index(database, user, scope="all", collection="all" if historical else "library",
                                hide_smoke_test=False, include_related=True, hide_pipeline_batches=True)
        index["project_names"] = {project["id"]: project["name"] for project in projects}
        scopes = scientific_scopes(index, projects, expand_projects=expand_projects)
        for parent in ancestors:
            if parent not in scopes:
                raise FileNotFoundError("Data browser folder not found.")
            expand_scope(scopes, index, parent)
        yield cache, index, scopes
    finally:
        cache.close()


def _folder_outcomes(database, cache, index, scopes, scope, path):
    outcomes = cache.get_saved_results(database, index, scope["subject"], run_view=scope["run_view"],
        include_references=any(scopes[parent].get("route") == "collection" for parent in path),
        fallback_references=(scope.get("entity") or {}).get("kind") == "target" or scope.get("route") == "scientific-project")
    return [row for row in outcomes if row["outcome_kind"] not in {"Imported molecule", "Reference molecule"}]


def browse(user, *, folder, ancestors, branch, query, historical, structures, offset, limit, folders_only=False):
    from mn_molecular_design_studio.data_browser import ReadOnlyLibrary, expand_scope, listed_results, project_folder_metadata, scope_path
    from mn_molecular_design_studio.scientific_browser_tree import SCIENTIFIC_ROOT_LABELS, scientific_branches

    database = ReadOnlyLibrary()
    empty_page = {"folders": [], "branches": [], "items": [], "total": 0, "next_offset": None}
    if not database.path.is_file():
        return empty_page
    if not folder and not ancestors:
        return {**empty_page, "folders": [{"id": key, "label": label} for key, label in SCIENTIFIC_ROOT_LABELS.items()]}
    projects = visible_projects(user)
    if folders_only and folder == "projects" and not ancestors:
        groups = database.groups(user, scope="all", collection="all", hide_smoke_test=False)
        return {
            **empty_page, "path": [{"id": folder, "label": SCIENTIFIC_ROOT_LABELS[folder]}],
            "folders": [{"id": row["id"], "label": row["label"]} for row in project_folder_metadata(groups, projects)],
        }
    with _browser_snapshot(database, user, projects, ancestors, historical=historical,
                           expand_projects=not folders_only) as (cache, index, scopes):
        if not folder:
            return {**empty_page, "folders": [{"id": row["id"], "label": row["label"]} for row in scopes.values() if not row["parent"]]}
        if folder not in scopes:
            raise FileNotFoundError("Data browser folder not found or inaccessible. Include its ancestor IDs when opening a nested folder.")
        scope = scopes[folder]
        expand_scope(scopes, index, folder)
        path = scope_path(scopes, folder)
        navigation = {
            "path": [{"id": item, "label": scopes[item]["label"]} for item in path],
            "folders": [{"id": row["id"], "label": row["label"]} for row in scopes.values() if row["parent"] == folder],
        }
        if folders_only:
            return {**empty_page, **navigation}

        from mn_molecular_design_studio.candidate_sets import json_safe
        from mn_molecular_design_studio.data_browser_table import accessible_entries, result_table

        outcomes = _folder_outcomes(database, cache, index, scopes, scope, path)
        branches, selections = scientific_branches(index, scope, outcomes)
        if branch and branch not in selections:
            raise FileNotFoundError("Data browser result branch not found or inaccessible.")
        entries = accessible_entries(index, listed_results(outcomes, selection=selections.get(branch), query=query, structures=structures))
        page = entries[offset:offset + limit]
        table = result_table(database, index, page, cache=cache)
        items = [{"id": entry["id"], "label": entry["label"], "structure_id": entry["structure_id"],
                  **{key: entry["result"].get(key) for key in ("molecule_id", "group_id", "evaluation_id")},
                  "row": json_safe(row)} for entry, row in zip(page, table)]
        return {**navigation, "branches": branches,
                "items": items, "total": len(entries), "next_offset": offset + limit if offset + limit < len(entries) else None}


def saved_md_experiment(user, experiment_id, *, molecule_id, folder, ancestors, historical=False):
    from mn_molecular_design_studio.candidate_sets import json_safe
    from mn_molecular_design_studio.data_browser import ReadOnlyLibrary, concise_result_label, scope_path
    from mn_molecular_design_studio.md_browser import experiment_overview, study_observations

    database = ReadOnlyLibrary()
    unavailable = "Saved MD experiment not found or inaccessible."
    if not database.path.is_file():
        raise FileNotFoundError(unavailable)
    with _browser_snapshot(database, user, visible_projects(user), ancestors,
                           historical=historical, expand_projects=False) as (cache, index, scopes):
        scope = scopes.get(folder)
        if scope is None or molecule_id not in scope["subject"]["molecule_ids"]:
            raise FileNotFoundError(unavailable)
        selected = {**scope, "subject": {**scope["subject"], "molecule_ids": {molecule_id}}}
        outcomes = _folder_outcomes(database, cache, index, scopes, selected, scope_path(scopes, folder))
        outcome = next((row for row in outcomes if row["id"] == experiment_id and row["outcome_kind"] == "Dynamics"), None)
        if outcome is None:
            raise FileNotFoundError(unavailable)
        observations = study_observations(database, user, outcome)
        if not observations:
            raise FileNotFoundError(unavailable)
        overview = experiment_overview(observations)
        preparation_fields = ("run_id", "protocol", "coordinates_sha256", "status")
        overview["preparations"] = [{key: row[key] for key in preparation_fields if key in row}
                                    for row in overview["preparations"]]
        return json_safe({"id": outcome["id"], "label": concise_result_label(outcome), **overview})


def install(app, current_user, admin_user, call):
    router = APIRouter(prefix="/api/v1", tags=["workspace"])

    @router.get("/projects")
    def projects(include_archived: bool = True, user=Depends(current_user)):
        return {"items": call(visible_projects, user, include_archived=include_archived)}

    @router.get("/projects/{project_id}")
    def project(project_id: str, user=Depends(current_user)):
        selected = next((row for row in call(visible_projects, user) if row["id"] == project_id), None)
        if selected is None:
            raise HTTPException(404, "Project not found or inaccessible.")
        return selected

    @router.post("/projects", status_code=201)
    def create_project(payload: ProjectRequest, user=Depends(current_user)):
        from mn_molecular_design_studio.workspace import create_project_for_user
        return call(create_project_for_user, user, payload.name, payload.description, payload.color)

    @router.patch("/projects/{project_id}/archive")
    def project_archive(project_id: str, payload: ProjectArchive, user=Depends(current_user)):
        from mn_molecular_design_studio.project_lifecycle import archive_project
        project(project_id, user)
        return call(archive_project, user, project_id, payload.archived)

    @router.post("/admin/projects/{project_id}/cleanup/reviews", status_code=201)
    def cleanup_review(project_id: str, payload: CleanupReview, user=Depends(admin_user)):
        from mn_molecular_design_studio.project_lifecycle import ProjectCoordinator
        return call(ProjectCoordinator().prepare, user, project_id, **payload.model_dump())

    @router.get("/admin/project-cleanup/{operation_id}")
    def cleanup_status(operation_id: str, user=Depends(admin_user)):
        from mn_molecular_design_studio.project_lifecycle import ProjectNode
        try:
            return ProjectNode().read("operations", operation_id, user)
        except FileNotFoundError as exc:
            raise HTTPException(404, "Project cleanup not found or inaccessible.") from exc
        except PermissionError as exc:
            raise HTTPException(404, "Project cleanup not found or inaccessible.") from exc

    @router.get("/molecules/browser/results")
    def browse_results(folder: str = "", ancestor: list[str] | None = Query(None, max_length=12), branch: str = "",
                       query: str = "", historical: bool = False, structures: bool = False,
                       offset: int = Query(0, ge=0), limit: int = Query(25, ge=1, le=250),
                       folders_only: bool = Query(False, description="Return navigation without loading saved results."),
                       export: Literal["csv"] | None = None, user=Depends(current_user)):
        try:
            result = browse(user, folder=folder, ancestors=ancestor or [], branch=branch, query=query,
                            historical=historical, structures=structures, offset=offset, limit=limit,
                            folders_only=folders_only and export is None)
        except FileNotFoundError as exc:
            raise HTTPException(404, str(exc)) from exc
        if export == "csv":
            from mn_molecular_design_studio.data_browser_table import table_csv
            return Response(table_csv([item["row"] for item in result["items"]]), media_type="text/csv",
                            headers={"Content-Disposition": 'attachment; filename="data-browser-page.csv"'})
        return result

    @router.get("/molecules/browser/md-experiments/{experiment_id}")
    def md_experiment(experiment_id: str, molecule_id: str, folder: str, ancestor: list[str] | None = Query(None, max_length=12),
                      historical: bool = False, user=Depends(current_user)):
        """Read a Dynamics result using its Result ID, molecule ID and browser folder."""
        try:
            return saved_md_experiment(user, experiment_id, molecule_id=molecule_id, folder=folder,
                                       ancestors=ancestor or [], historical=historical)
        except FileNotFoundError as exc:
            raise HTTPException(404, "Saved MD experiment not found or inaccessible.") from exc

    app.include_router(router)
