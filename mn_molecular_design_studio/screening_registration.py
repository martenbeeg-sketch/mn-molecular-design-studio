"""Explicit registration from a finished screening pipeline on its owning workstation."""
from __future__ import annotations

import logging
from pathlib import Path
import sqlite3

from . import screening_index as index
from .cluster import config
from .ligand_compounds import load_compound_set

_LOG = logging.getLogger(__name__)


def _local(user, run):
    job = next(index._catalog(user, {}, ("campaign", run)), None)
    if not job:
        return None
    return index.source(index.runs_root() / job["run_relative_path"], index.app_home() / "database", job)


def _set_id(item):
    if item.kind == "redocking" and len(item.files[6:]) == 1:
        saved = load_compound_set(item.files[6])
        return saved["compound_set_id"], saved["content_sha256"]


def choices(user, current):
    """Offer identical compound sets together. Prior analysis runs require explicit selection."""
    cohort = _set_id(current)
    registered = index.summary(current) or {}
    siblings, earlier = [], []
    if current.kind != "redocking":
        return siblings, earlier
    for job in index._catalog(user, {"project_id": current.project}):
        if (job["run_id"] == current.run or job["owner_id"] != current.owner
                or (job["project_id"] or "") != current.project):
            continue
        try:
            item = index.source(index.runs_root() / job["run_relative_path"], index.app_home() / "database", job)
            if not item:
                continue
            existing = index.summary(item)
            if existing and ("source_rows" not in existing or existing["cohort"] == registered.get("cohort")):
                continue
            if cohort and _set_id(item) == cohort:
                siblings.append(item)
            elif item.kind != "redocking" and item.run < current.run:
                earlier.append(item)
        except (ValueError, KeyError, OSError):
            _LOG.warning("Could not verify related screening run %s", job["run_id"])
    return siblings, earlier


def register(user, current, related):
    from .database_actions_ui import read_only_workspace

    if read_only_workspace() or (user.get("role") != "admin" and user["id"] != current.owner):
        raise PermissionError("Only the owner or an administrator can register these results.")
    selected = [*related, current]
    for item in selected:
        if ((item.owner, item.project) != (current.owner, current.project)
                or item != _local(user, item.run)):
            raise PermissionError("The selection or its access changed. Reopen Results.")
    index.register_selection(selected)


def _open(run):
    import streamlit as st

    st.session_state.update({"page": "Data Browser", "open-screening-run": run})
    st.rerun()


def render_registration(run, user, *, node=""):
    import streamlit as st
    from .database_actions_ui import read_only_workspace

    if not run or Path(run).name != run:
        return
    try:
        if node and node != config.identity():
            from .screening_sync import visible_replicas
            if any(item.peer == node and item.run == run and item.kind == "redocking"
                   for item, _ in visible_replicas(index.app_home() / "database", user, {})):
                if st.button("Open in Small Molecule Scope", key="open-peer-screen-" + run):
                    _open(run)
            return
        current = _local(user, run)
        if not current:
            return
        info = index.summary(current)
        if info and current.kind == "redocking":
            if st.button("Open in Small Molecule Scope", key="open-screen-" + run):
                _open(run)
        if info:
            st.caption(f"Data Browser · {info['compounds']:,} compounds · {info['expected']:,} registered rows")
            if index.pending_poses(index.app_home() / "database", current, info):
                st.warning("Some pose files still need to be verified and copied. Keep the source results until syncing finishes.")
                if ((user.get("role") == "admin" or user["id"] == current.owner)
                        and st.button("Retry saving poses", key="retry-screen-poses", disabled=read_only_workspace())):
                    index.register_campaign(current.path)
                    st.rerun()
        if user.get("role") != "admin" and user["id"] != current.owner:
            return
        if info and current.kind != "redocking":
            return
        label = "Link additional analyses" if info else "Add to Data Browser"
        with st.expander(label):
            siblings, earlier = choices(user, current)
            if info and not siblings and not earlier:
                st.caption("All matching runs are already registered.")
                return
            if current.kind == "redocking":
                st.caption("Only compounds in these final runs are imported from earlier analyses. "
                           "Matches require the same compound ID and SMILES. All other rows stay in Results.")
            else:
                st.caption("Register this entire analysis. To import only a redocked subset, "
                           "open the final redocking run and link this analysis there.")
            selected = []
            for item in [current, *siblings, *earlier]:
                facts = index._graph_info(item)
                suffix = " in source · matching compounds only" if item in earlier else ""
                if st.checkbox(f"{item.title}  ·  {facts['expected']:,} rows{suffix}", value=item not in earlier,
                               help=item.run, disabled=item == current, key=f"register-{run}-{item.run}"):
                    if item != current:
                        selected.append(item)
            from . import import_size
            disabled = read_only_workspace() or bool(info and not selected)
            items = [current, *selected]
            reviewed = import_size.review("screen-" + run, (user["id"], [i.signature for i in items]),
                                          lambda: import_size.campaigns(items), screening=True, disabled=disabled)
            if reviewed and st.button("Register selected results", type="primary", key="confirm-screen-" + run,
                                      disabled=disabled):
                with st.spinner("Checking candidates and saved measurements…"):
                    register(user, current, selected)
                st.rerun()
    except (OSError, sqlite3.Error, ValueError, KeyError, TypeError):
        _LOG.exception("Cannot register screening run %s", run)
        st.warning("Could not verify all selected results. Check the original files and project access, then retry.")
