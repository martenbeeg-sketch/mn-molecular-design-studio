"""One explicit Data Browser save action for a record, a shortlist or a saved comparison."""
from __future__ import annotations

from dataclasses import asdict
import os
import sqlite3

import streamlit as st

from . import result_registration as registration
from .database_actions_ui import read_only_workspace


def _open(group_id):
    for key in ("molecular-preselect-molecule", "molecular-preselect-group", "molecular-preselect-collection"):
        st.session_state.pop(key, None)
    st.session_state.update({"page": "Data Browser", "data-browser-open": {"group_id": group_id}})
    st.rerun(scope="app")


def _message(exc):
    if isinstance(exc, (ValueError, PermissionError)) and not getattr(exc, "filename", None):
        st.warning(str(exc))
    else:
        st.warning("The saved data could not be verified. Check the original files and your access, then try again.")


@st.dialog("Save to Data Browser", width="large")
def _dialog(plan, title, labels, evaluation):
    user = st.session_state.get("_molecular_database_user") or {}
    n = len(plan.entries)
    unique = len({entry.molecule for entry in plan.entries})
    st.subheader(title)
    cards = st.columns(4)
    for col, label, value in zip(cards, ("Selected records", "Molecules", "Structures", "New molecules"),
                                 (n, unique, plan.structures, unique - plan.known)):
        col.metric(label, f"{value:,}")
    st.caption(f"{plan.known:,} existing molecular identities will be reused. "
               "Each selected record keeps its own measurements and source.")
    if plan.receptor:
        st.caption("Includes one shared receptor in the original docking frame.")
    if plan.source.kind == "ranking":
        st.caption(f"{n - plan.structures:,} score-only records. The full ranking stays in Results.")
    with st.expander("Review selected records"):
        st.dataframe([{"Record": label, "Tool": e.tool, "Structures": len(e.record.get("files", [])),
                       "Measurements": len(e.metrics)}
                      for label, e in zip(labels, plan.entries, strict=True)], hide_index=True, width="stretch")
    if plan.exists:
        st.info("This exact selection is already in the Data Browser.")
        if st.button("Open in Data Browser", type="primary"):
            _open(plan.group_id)
        return
    if plan.project:
        st.caption("The new collection belongs to the source project. Project members can see it.")
    else:
        st.caption("The new collection is personal. Administrators can also access it.")
    st.caption("Structure files are copied into Data Browser storage. No trajectories or private review notes are copied.")
    name = st.text_input("Collection name", value=f"{title} · {plan.source.run_dir.name}"[:160],
                         max_chars=160, key=plan.group_id + "-name")
    include = False
    if evaluation:
        include = st.checkbox("Include evaluation criteria and date", key=plan.group_id + "-rules")
        if include:
            for item in evaluation["versions"]:
                st.text(item["criteria"])
    save, cancel = st.columns(2)
    if cancel.button("Cancel", width="stretch"):
        st.rerun(scope="app")
    if save.button("Save selection", type="primary", width="stretch"):
        try:
            with st.spinner("Verifying and saving the selected records…"):
                group = registration.save(plan, user, name, evaluation=evaluation if include else None)
        except (ValueError, OSError, sqlite3.Error) as exc:
            _message(exc)
            return
        st.session_state["latest-result-collection"] = group
        st.rerun(scope="app")


def _details(snapshots, choice):
    from .result_evaluation_ui import _describe

    return {"selection": choice, "versions": [
        {"created": item.created, "choice": item.choice, "criteria": _describe(item),
         "rules": [asdict(r) for r in item.rules], "match_any": item.match_any}
        for item in snapshots
    ]} if snapshots else None


def action(panel, source, order, labels, key, *, title="Selected record", snapshots=()):
    if not source or not order:
        return
    user = st.session_state.get("_molecular_database_user") or {}
    if not user.get("id"):
        return
    if panel.button("Save to Data Browser", key=key + "-collect", icon=":material/database:",
                    disabled=read_only_workspace() or bool(os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT")),
                    help=f"{title} · Review before saving."):
        try:
            with st.spinner("Checking identities, files and existing records…"):
                plan = registration.preview(source.subset(order), user)
        except (ValueError, OSError, sqlite3.Error) as exc:
            _message(exc)
        else:
            _dialog(plan, title, [labels[i] for i in order], _details(snapshots, title))
    group = st.session_state.get("latest-result-collection")
    if group:
        from .molecular_database import MolecularDatabase

        try:
            saved = MolecularDatabase().group(group, user)
        except (OSError, sqlite3.Error, ValueError):
            return
        origin = saved["origin"]
        if (origin.get("run_id"), origin.get("task_group")) == (source.run_dir.name, source.run_dir.parent.name):
            if panel.button("Open saved collection", key=key + "-open-saved", help=saved["name"]):
                _open(group)
