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
    st.caption(f"Existing molecules reused · {plan.known:,}. "
               "Each selected record keeps its own measurements and source.")
    if plan.receptor:
        st.caption("Includes one shared receptor in the original docking frame.")
    if plan.source.kind == "ranking":
        st.caption(f"{n - plan.structures:,} score-only records. The full ranking stays in Results.")
    with st.expander("Review selected records"):
        st.dataframe([{"Record": label, "Tool": e.tool, "Structures": len(e.record.get("files", [])),
                       "Measurements": len(e.metrics)}
                      for label, e in zip(labels, plan.entries, strict=True)], hide_index=True, width="stretch")
    if plan.attached:
        st.caption(f"Analyses already attached · {plan.attached:,}")
    if plan.unverified:
        st.warning("Some analysis files could not be verified. Only the data listed below can be included.")
    add = False
    if plan.analyses:
        from collections import Counter
        from .database_browser_labels import tool_label

        counts = Counter(tool_label(a.tool) for a in plan.analyses)
        add = st.checkbox("Include linked analyses", value=True,
                          key=plan.group_id + "-include-analysis")
        st.caption(" · ".join(f"{tool} × {count}" for tool, count in counts.items()))
        names = {entry.identity: label for entry, label in zip(plan.entries, labels, strict=True)}
        with st.expander("Review linked analyses"):
            st.dataframe([{"Record": names[a.source], "Analysis": tool_label(a.tool), "Run": a.root.name,
                           "Included": "Measurements and contact map" if a.report else "Measurements"}
                          for a in plan.analyses], hide_index=True, width="stretch")
    if plan.exists:
        st.info("This exact selection is already in the Data Browser.")
        if add and st.button("Add analyses to saved collection", type="primary"):
            try:
                registration.save(plan, user, "", include_analyses=True)
            except (ValueError, OSError, sqlite3.Error) as exc:
                _message(exc)
                return
            _open(plan.group_id)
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
                group = registration.save(plan, user, name, evaluation=evaluation if include else None,
                                          include_analyses=add)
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


def saved_contacts(database, user, analysis):
    key = "result-report-" + analysis["observation_id"]
    if st.button("Inspect saved contacts", key=key):
        _contacts_dialog(database, user, analysis, key)


@st.dialog("Saved ligand interactions", width="large")
def _contacts_dialog(database, user, analysis, key):
    from .result_registration_analysis import contact_report
    from .ligand_pose_interactions_ui import render_pose_interactions

    try:
        report = contact_report(database, user, analysis["observation_id"])
        if not report:
            st.caption("No contact map was retained with these scores.")
            return
        pdb, pairs, info = report
        numbering = {"residues": info["labels"], "reference_label": info["label"]} if info["labels"] else None
        from .ligand_pose_contacts import native_display_coordinates

        displayed = native_display_coordinates(pdb, pairs)
        if displayed != pdb:
            st.caption("Duplicate atom numbers in the source file. The viewer uses the recorded atom order.")
        render_pose_interactions(analysis["tool"], displayed, pairs, smiles=info.get("smiles", ""),
                                 numbering=numbering, key=key + "-view", link_viewer=True)
        st.download_button("Download analyzed complex", pdb, "analyzed_complex.pdb", key=key + "-pdb")
    except (OSError, KeyError, ValueError, TypeError):
        st.warning("The saved contact map is unavailable or incomplete on this workstation.")
