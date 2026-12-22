"""Show what happened to this calculation separately from the execution status."""
import os
from pathlib import Path
import sqlite3

import streamlit as st

from . import database_browser, result_evaluation_store, result_links
from .data_browser import ReadOnlyLibrary
from .result_registration_ui import _count, _open, _summary
from .runtime import app_home


def _choose(options, label, key):
    if len(options) == 1:
        gid = next(iter(options))
        st.text(options[gid])
        return gid
    from collections import Counter

    counts = Counter(options.values())
    labels = {gid: name if counts[name] == 1 else f"{name} · {gid[-6:]}" for gid, name in options.items()}
    return st.selectbox(label, list(labels), format_func=labels.get, key=key)


def _destinations(database, user, reference, links):
    from . import dataset_handoff_ui, navigation
    from .result_continuation_ui import _projects

    if links.collections:
        with st.container(horizontal=True, vertical_alignment="center"):
            labels = {gid: name + (" · " + _summary(receipt) if receipt else "")
                      for gid, (name, receipt) in links.collections.items()}
            selected = _choose(labels, "Saved results", "job-saved-results-" + reference)
            if st.button("Open in Data Browser", icon=":material/database:", key="job-collection-" + reference,
                         help="Select rows, then choose Use selected data for tools, analyses or pipelines."):
                _open(selected)
            if links.collections[selected][1]:
                from .result_registration_ui import _check_files

                with st.popover("Saved result details", icon=":material/receipt_long:"):
                    _check_files(database, user, selected, "job-check-" + reference + selected)
    if links.inputs:
        with st.container(horizontal=True, vertical_alignment="center"):
            selected = _choose(links.inputs, "Reusable dataset", "job-datasets-" + reference)
            if st.button("View dataset", icon=":material/folder_open:", key="job-dataset-" + reference):
                navigation.open_datasets(st.session_state, group_id=selected)
                st.rerun(scope="app")
            if dataset_handoff_ui.writable(database):
                dataset_handoff_ui.buttons(database, user, _projects(user), selected, whole_dataset=True)


def storage(reference, job, user, *, root=None, peer=False, owner=None, project=None):
    """Called after job authorization. No library creation, ingestion or remote requests here."""
    st.session_state.pop("result-review-job", None)
    if job.get("status") not in {"completed", "succeeded"} or not user.get("id"):
        return
    online = not peer or job.get("availability") == "online"
    owner = job.get("owner_id") or owner
    project = job.get("project_id") or project or ""
    if peer:
        parts = (job.get("local_reference") or "").split("/")
        task, run_id = parts if len(parts) == 2 else (job.get("task_group"), job.get("run_id"))
    else:
        task, run_id = root.parent.name, root.name
    node = job.get("node_id") if peer else None
    if not task or not run_id or not owner or (peer and not node):
        st.caption("Completed · The linked results could not be identified on this workstation.")
        return
    directory = Path(os.getenv("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip() or app_home() / "database")
    try:
        # ReadOnlyLibrary normally creates its root. Do not initialize a new library just to show status.
        links = result_links.Links()
        if directory.is_dir():
            database = ReadOnlyLibrary(directory)
            node = node or database_browser.library_node(database)
            links = result_links.inspect(database, user, task, run_id, owner, project, node=node)
        key = result_links.job_key(node or "local", task, run_id, owner, project)
        st.session_state["result-review-job"] = {"reference": reference, "key": key, "user": user["id"]}
        private = result_evaluation_store.has_evaluation(user["id"], key)
    except (OSError, sqlite3.Error, TypeError, ValueError, KeyError):
        st.caption("Completed · Unable to check saved results and datasets on this workstation.")
        return

    review = "Evaluated privately" if private else "Evaluation saved" if links.evaluated else "No linked evaluation"
    if links.analysis:
        review += " · Linked analyses"
    saved = "Saved in Data Browser" if links.collections else (
        "Indexed only" if links.indexed else "No saved collection found")
    inputs = _count(len(links.inputs), "dataset") if links.inputs else "No linked dataset"
    with st.container(border=True, gap="small"):
        with st.container(horizontal=True, vertical_alignment="center", horizontal_alignment="distribute"):
            st.write("**" + ("In My Results" if online else "Source offline") +
                     "**  ·  " + review + "  ·  " + saved + "  ·  " + inputs)
            with st.popover("Saving & reuse", icon=":material/help:"):
                st.write("A completed calculation stays in My Results. Choose records in Results to continue.")
                st.markdown(
                    "- **Evaluate** lets you filter records and save a private review on this workstation.\n"
                    "- **Save to Data Browser** keeps selected outputs, scores and verified analyses.\n"
                    "- **Use selected data** opens compatible tools and pipelines. Save a **shortlist** to "
                    "remember records, or a **dataset** for reusable inputs."
                )
                if peer:
                    st.caption("Save results in Data Browser on the source workstation. Linked copies appear after sync.")
                if links.indexed:
                    st.caption("Automatic history can contain measurements without a saved collection.")
                st.caption("Only linked records visible here are counted. Older reviews or datasets may lack a link.")
        if links.collections or links.inputs:
            _destinations(database, user, reference, links)
