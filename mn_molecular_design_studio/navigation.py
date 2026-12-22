"""Shared workspace navigation and project-scoped handoffs."""

import streamlit as st


WORKSPACE_PAGES = (
    ("Tools", ":material/apps:", "All tools"),
    ("Projects", ":material/folder_open:", "Projects"),
    ("Datasets", ":material/library_books:", "Datasets"),
    ("Pipelines", ":material/account_tree:", "Pipelines"),
    ("My results", ":material/query_stats:", "My runs"),
    ("Data browser", ":material/folder_copy:", "Data Browser"),
)


def render_workspace_navigation(user, *, development=False):
    if st.session_state.get("page") == "Database":
        st.session_state["page"] = "Data Browser"
    if st.session_state.get("page") == "Pipeline Builder":
        st.session_state["page"] = "Pipelines"
    st.markdown("""<style>
        [data-testid="stSidebar"] [class*="st-key-nav-"] button {
            min-height: 2.65rem; justify-content: flex-start; border: 0;
            border-radius: 0.65rem; padding: 0.4rem 0.65rem;
            text-align: left; box-shadow: none;
        }
        [data-testid="stSidebar"] [class*="st-key-nav-"] button > div {
            justify-content: flex-start;
        }
        [data-testid="stSidebar"] [class*="st-key-nav-"] button p { text-align: left; }
        [data-testid="stSidebar"] [class*="st-key-nav-"] [data-testid="stBaseButton-tertiary"] {
            background: transparent; color: #46514b;
        }
        [data-testid="stSidebar"] [class*="st-key-nav-"] [data-testid="stBaseButton-tertiary"]:hover {
            background: #edf1ee; color: #1f5d41;
        }
        [data-testid="stSidebar"] [class*="st-key-nav-"] [data-testid="stBaseButton-primary"] {
            background: #e5ece7; color: #1c6342; font-weight: 600;
        }
        [data-testid="stSidebar"] [class*="st-key-nav-"] [data-testid="stBaseButton-primary"]:hover {
            background: #dce7df; color: #174f35;
        }
    </style>""", unsafe_allow_html=True)
    pages = list(WORKSPACE_PAGES)
    if user.get("role") == "admin" and not development:
        pages.append(("Users & access", ":material/manage_accounts:", "Users & access"))
    pages.append(("Account", ":material/person:", "Account"))
    for label, icon, page in pages:
        current = st.session_state.get("page", "Projects")
        active = current == page or (page == "My runs" and current == "Job details") or (
            page == "All tools" and current == "Workflow setup"
        )
        # Retain the existing route and widget ID across the shorter sidebar label.
        key = "nav-all-tools" if page == "All tools" else "nav-" + label.lower().replace(" ", "-")
        if st.button(label, key=key, icon=icon,
                     type="primary" if active else "tertiary", use_container_width=True):
            if current == "Datasets" and page != current:
                st.session_state.pop("dataset-import-return", None)
                discard_import(st.session_state)
            st.session_state.pop("project-origin", None)
            st.session_state.pop("tools-project", None)
            st.session_state.pop("tool-project-default", None)
            st.session_state["page"] = page
            if page == "My runs":
                st.session_state["cluster-results-force-refresh"] = True
            st.session_state.pop("tools-compare", None)
            if page != "All tools":
                st.session_state.pop("tools-return", None)
            else:
                open_tools(st.session_state)
            st.rerun()
        if page == "Pipelines":
            st.divider()


def render_project_return(user, projects):
    """Show the origin only while this account can still open that project."""
    origin = st.session_state.get("project-origin")
    if not origin:
        return
    viewer, pid, *source = origin
    project = next((p for p in projects if p["id"] == pid and not p.get("deleted_at")), None)
    if viewer != user["id"] or not project:
        st.session_state.pop("project-origin", None)
        return
    directory = source == ["directory"]
    label = "Back to projects" if directory else "Back to " + project["name"]
    if st.button(label, icon=":material/arrow_back:", type="tertiary", key="project-return"):
        if st.session_state.get("page") == "Pipelines":
            _clear_pipeline_link(st.session_state, st.query_params)
        st.session_state["page"] = "Projects"
        if directory:
            st.session_state.pop("projects-detail", None)
        else:
            st.session_state["projects-detail"] = pid
        for key in ("project-origin", "projects-inventory", "tools-project", "tool-project-default"):
            st.session_state.pop(key, None)
        st.rerun()


def open_tools(state):
    state["page"] = "All tools"
    for key in ("selected_workflow", "selected_workflow_group", "selected_workflow_engine"):
        state.pop(key, None)


def open_workflow_tool(state, workflow):
    state.pop("selected_workflow_group", None)
    state.pop("selected_workflow_engine", None)
    state.pop("dataset-import-return", None)
    state.update({"page": "Workflow setup", "selected_workflow": workflow})


def _clear_pipeline_link(state, query):
    for field in ("pipeline", "pipeline_project"):
        query.pop(field, None)
    state.pop("pipeline-link-entry", None)


def open_project_pipelines(state, project_id, query):
    """Open this project's library, keeping other drafts intact."""
    _clear_pipeline_link(state, query)
    state.pop("visual-pipeline-shared-template-open", None)
    state.setdefault("project-pending-selection", {})["visual-pipeline-project-id"] = project_id
    prefix = f"visual-pipeline-{project_id}"
    state.update({"page": "Pipelines", prefix + "-view": "library",
                  prefix + "-library-next-section": "Saved pipelines"})


def open_project_results(state, project_id):
    state.update({
        "page": "My runs", "results-project-filter": project_id,
        "cluster-results-project": project_id, "results-search": "",
        "results-status-filter": [], "results-tool-filter": [],
        "cluster-results-query": "", "cluster-results-machine": "",
        "results-group": "All", "cluster-results-group": "All", "cluster-results-records": "Current",
        "results-family": "", "cluster-results-family": "", "cluster-results-overview-page": 1,
        "cluster-results-tool-filter": [], "cluster-results-status-filter": [], "results-page": 0,
        "cluster-results-show-removed": False,
        "cluster-results-page": 1, "cluster-results-force-refresh": True, "results-selected-jobs": {},
        "cluster-results-selected": {}, "cluster-results-reset-selection": True,
    })
    for key in list(state):
        if str(key).startswith("results-row-select-") or key in {
            "cluster-results-pending-remove-and-purge", "results-pending-remove-and-purge", "cluster-results-filter-state",
            "results-filter-state", "results-export-data", "results-export-count",
        }:
            state.pop(key, None)


def open_project_job(state, project_id, row):
    """Use the same job reference and access checks as My Results."""
    from .logical_runs import is_visual_pipeline, source_reference

    if row.get("project_id") != project_id:
        raise ValueError("This job does not belong to the selected project.")
    reference = source_reference(row)
    open_project_results(state, project_id)
    state.pop("pipeline-step-return", None)
    state.update({"page": "Job details", "selected-job-reference": reference,
                  "pipeline-final-results-reference": reference if is_visual_pipeline(row) else None})


def open_project_database(state, project_id):
    for key in ("open-screening-run", "data-browser-show-saved-selections", "data-browser-entry-v2"):
        state.pop(key, None)
    for key in list(state):
        if str(key).startswith(("molecular-preselect-", "database-results-", "database-outcomes-")) or (
            str(key).startswith("database-browser-") and key != "database-browser-cache"
        ):
            state.pop(key, None)
        elif str(key).startswith("molecular-method-"):
            state[key] = True
    state.update({"page": "Data Browser", "molecular-project-filter": project_id,
                  "database-browser-view": "Molecules", "molecular-scope": "All",
                  "molecular-collection-view": "Library", "data-browser-open": {"project_id": project_id}})


def open_datasets(state, *, project_id="", group_id="", molecule_id=""):
    for key in ("datasets-open-project", "datasets-request-version", "datasets-project-model"):
        state.pop(key, None)
    state.update({"page": "Datasets", "datasets-next-view": "Imported data",
        "datasets-project": project_id, "datasets-open-group": group_id,
        "datasets-focus-molecule": molecule_id, "datasets-member-query": ""})
    state.pop("datasets-page-selection", None)


def open_project_datasets(state, project_id, *, group_id="", structure=None):
    open_datasets(state, project_id=project_id, group_id=group_id)
    if structure and group_id and structure["group_id"] == group_id:
        state["datasets-request-version"] = (group_id, structure["molecule_id"], structure["structure_id"])
    state["datasets-open-project"] = project_id
    state.pop("saved-selection-open", None)
    state.pop("saved-selection-reset-project", None)


def discard_import(state):
    """Release staged uploads, selections and corrections, preserving the return route."""
    for key in list(state):
        if str(key).startswith(("molecular-import-", "compound-import-", "import-structure-")):
            state.pop(key, None)


def request_dataset_import(state, kind="", *, project_id="", return_to=""):
    if state.get("page") != "Datasets":
        open_datasets(state, project_id=project_id)
    discard_import(state)
    state.update({"molecular-import-open": True, "molecular-import-step": 0,
                  "molecular-import-kind": kind})
    if return_to:
        state["dataset-import-return"] = return_to


def open_dataset_results(state, group_id, molecule_id="", *, structure_id=""):
    state.update({"page": "Data Browser", "molecular-preselect-group": group_id,
        "molecular-preselect-molecule": molecule_id, "molecular-preselect-collection": "library",
        "dataset-results-request": {"group_id": group_id, "molecule_id": molecule_id, "structure_id": structure_id}})


def database_destination(state):
    destination = state.pop("data-browser-open", None)
    group_id = state.pop("molecular-preselect-group", None)
    molecule_id = state.pop("molecular-preselect-molecule", None)
    collection = state.pop("molecular-preselect-collection", None)
    if group_id or molecule_id:
        destination = {"group_id": group_id, "molecule_id": molecule_id, "collection": collection or "library"}
    if destination is not None:
        for key in list(state):
            if str(key).startswith(("data-browser-activity-", "data-browser-construct-")) or key in {
                "data-browser-page-selection", "data-browser-scope-path", "data-browser-expanded",
                "data-browser-source-group", "binderscope-browser-preflight",
                "data-browser-dataset-context", "data-browser-foldseek-selection",
            }:
                state.pop(key, None)
        state.update({"data-browser-result-query": "", "data-browser-folder-query": "",
                      "data-browser-type": "", "data-browser-coordinates": False,
                      "data-browser-indexed-history": destination.get("collection") == "all"})
    return destination
