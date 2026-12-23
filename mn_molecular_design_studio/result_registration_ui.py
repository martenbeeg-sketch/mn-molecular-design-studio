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
def _dialog(plan, title, labels, evaluation, estimate):
    user = st.session_state.get("_molecular_database_user") or {}
    n = len(plan.entries)
    unique = len({entry.molecule for entry in plan.entries})
    st.subheader(title)
    st.caption("Source · " + plan.source.run_dir.name)
    st.write(" · ".join((_count(n, "record"), _count(unique, "molecule"), _count(plan.structures, "structure"))))
    st.caption(f"New molecules · {unique - plan.known:,}   |   Reused · {plan.known:,}. "
               "Each record keeps its own measurements and source.")
    if not plan.exists and plan.previously_saved:
        st.info(f"{plan.previously_saved:,} of {n:,} selected records already appear in saved collections. "
                "This collection will keep exactly the set under review.")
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
    if not plan.exists or add:
        from . import import_size
        import_size.show(estimate, analyses=add)
    if plan.exists:
        st.info("This exact selection is already in the Data Browser.")
        if add and st.button("Add analyses to saved collection", type="primary"):
            try:
                registration.save(plan, user, "", include_analyses=True)
            except (ValueError, OSError, sqlite3.Error) as exc:
                _message(exc)
                return
            _open(plan.group_id)
        if st.button("Open in Data Browser", type="secondary" if add else "primary"):
            _open(plan.group_id)
        from .molecular_database import MolecularDatabase
        _check_files(MolecularDatabase(), user, plan.group_id, "result-existing-check")
        return
    if plan.project:
        st.caption("The new collection belongs to the source project. Project members can see it.")
    else:
        st.caption("The new collection is personal. Administrators can also access it.")
    st.caption("Structure files are copied. Trajectories and private notes stay out of Data Browser.")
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
    if save.button("Save to Data Browser", type="primary", width="stretch"):
        try:
            with st.spinner("Verifying and saving the selected records…"):
                group = registration.save(plan, user, name, evaluation=evaluation if include else None,
                                          include_analyses=add)
        except (ValueError, OSError, sqlite3.Error) as exc:
            _message(exc)
            return
        _open(group)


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
    if panel is st:
        panel = st.container(horizontal=True)
    locked = read_only_workspace() or bool(os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT"))
    if panel.button("Use selected data", icon=":material/arrow_forward:", key=key + "-continue",
                    disabled=locked, help=f"{title} · {len(order):,} selected. Review the inputs before continuing."):
        from .result_continuation_ui import dialog

        try:
            with st.spinner("Checking the selected records…"):
                if source.peer:
                    from .result_peer import review

                    plan = review(source.subset(order), user, st.session_state.get("studio-session-token"))
                else:
                    plan = registration.review(source.subset(order), user)
        except (ValueError, OSError, sqlite3.Error) as exc:
            _message(exc)
        else:
            dialog(plan, title, [labels[i] for i in order])
    if source.peer:
        return
    if panel.button("Save to Data Browser", key=key + "-collect", icon=":material/database:",
                    disabled=locked,
                    help=f"{title} · Review before saving."):
        try:
            with st.spinner("Checking identities, files and existing records…"):
                plan = registration.preview(source.subset(order), user)
                from . import import_size
                estimate = import_size.selection(plan)
        except (ValueError, OSError, sqlite3.Error) as exc:
            _message(exc)
        else:
            _dialog(plan, title, [labels[i] for i in order], _details(snapshots, title), estimate)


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


def _count(number, noun, plural=""):
    return f"{number:,} {noun if number == 1 else plural or noun + 's'}"


def _summary(receipt):
    return _count(receipt["count"], "record") + " · " + _count(receipt["structures"], "structure")


def _check_files(database, user, group_id, key):
    from .result_registration_status import verify

    if not st.button("Check saved files", icon=":material/fact_check:", key=key,
                     help="Verify saved records, structure checksums and retained reports on this workstation."):
        return
    try:
        with st.spinner("Checking saved records and files…"):
            status = verify(database, user, group_id)
    except (OSError, sqlite3.Error, ValueError) as exc:
        _message(exc)
        return
    st.caption("On this workstation · " + " · ".join([
        _count(status.records, "record"), _count(status.structures, "verified structure"),
        _count(status.analyses, "analysis", "analyses"), _count(status.reports, "contact map")]))
    if status.pending:
        st.info("Sync incomplete · Waiting for " + _count(status.pending, "structure"))
    if status.missing:
        st.warning(_count(status.missing, "missing or unverifiable item") + ". Check the owning workstation.")
    if not status.pending and not status.missing:
        st.success("Verified on this workstation.")


def collection_origin(database, user, group_id):
    from .result_registration_status import source_reference

    try:
        group = database.group(group_id, user)
    except (OSError, ValueError):
        return
    origin = group["origin"]
    receipt = origin.get("result_registration")
    if not receipt:
        return
    st.caption("Saved in Data Browser · " + _summary(receipt) + " · " +
               _count(receipt.get("analyses", 0), "linked analysis", "linked analyses") +
               ". Select rows and choose Use selected data to start another calculation.")
    with st.container(horizontal=True, vertical_alignment="center"):
        if st.button("Back to source result", icon=":material/arrow_back:", key="result-origin-back"):
            from .cluster.ui import _navigate_to_job_details
            try:
                reference = source_reference(group, user)
            except (OSError, ValueError):
                st.warning("The original run is unavailable to this account. The saved copy remains accessible.")
            else:
                _navigate_to_job_details(reference)
        with st.popover("Saved result details", icon=":material/receipt_long:"):
            st.write(_summary(receipt))
            st.text(origin["run_id"])
            st.caption("Source workstation · " + origin["source_workstation"])
            for item in (receipt.get("evaluation") or {}).get("versions", []):
                st.text(f'{item["created"]} · {item["criteria"]}')
            _check_files(database, user, group_id, "result-origin-check")
