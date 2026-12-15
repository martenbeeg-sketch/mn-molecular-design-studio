"""Open the exact interaction evaluation attached to a saved structure."""

import json
from pathlib import Path
import re

import streamlit as st

from mn_molecular_design_studio.ligand_pose_contacts import POSE_METHODS


def saved_interaction_links(database, user, group_id, molecule_id, structure_id):
    from mn_molecular_design_studio.cluster import config

    with database.connection() as connection:
        rows = connection.execute(
            "SELECT id,namespace,group_id,run_id,context FROM molecule_observations "
            "WHERE molecule_id=? AND namespace IN ('native_ligand_interactions','plip','pandamap') "
            "AND json_extract(context,'$.source_group_id')=? "
            "AND json_extract(context,'$.representation_id')=? "
            "AND json_extract(context,'$.task_group')='analysis' ORDER BY created_at DESC,id",
            (molecule_id, group_id, structure_id),
        ).fetchall()
    links = []
    for row in rows:
        run_id = row["run_id"]
        if not isinstance(run_id, str) or not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]{0,127}", run_id):
            continue
        try:
            database.group(row["group_id"], user)
            context = json.loads(row["context"])
            reference = f"analysis/{run_id}"
            if node := context.get("_replica_node"):
                reference = "cluster:" + config.job_id(node, reference)
        except (PermissionError, ValueError):
            continue
        parents = context.get("parents")
        method = row["namespace"]
        candidate = str(context.get("candidate_id") or "")
        suffix = "_" + method
        candidate_id = candidate.removesuffix(suffix) if candidate.endswith(suffix) else None
        if isinstance(parents, list) and len(parents) == 1 and isinstance(parents[0], str):
            candidate_id = parents[0]
        links.append({
            "id": row["id"], "method": method, "run_id": run_id, "reference": reference,
            "candidate_id": candidate_id, "source_digest": context.get("source_structure_digest"),
        })
    return links


@st.dialog("Ligand interactions", width="large")
def _inspect_saved_interactions(links, user, key):
    from mn_molecular_design_studio.auth import require_job_access
    from mn_molecular_design_studio.cluster.ui import _navigate_to_job_details
    from mn_molecular_design_studio.job_catalog import get_job_access_record
    from mn_molecular_design_studio.quality_ui import remote_pose_artifact_loader, render_ligand_pose_results
    from mn_molecular_design_studio.runtime import runs_root

    by_id = {link["id"]: link for link in links}
    chosen = next(iter(by_id)) if len(by_id) == 1 else st.selectbox(
        "Saved evaluation", list(by_id),
        format_func=lambda value: f"{POSE_METHODS[by_id[value]['method']]} · {by_id[value]['run_id']}",
        key=key + "-evaluation")
    link = by_id[chosen]
    reference = link["reference"]
    display_key = key + "-" + chosen
    if st.button("Open analysis run", key=display_key + "-run"):
        _navigate_to_job_details(reference)
    if not link["candidate_id"]:
        st.caption("The saved evaluation lacks the exact analyzed pose reference.")
        return
    if reference.startswith("cluster:"):
        token = st.session_state.get("studio-session-token")
        if not token:
            st.info("Sign in to load this evaluation from its workstation.")
            return
        loaded = render_ligand_pose_results(None, link["method"], display_key, candidate_id=link["candidate_id"],
            source_digest=link["source_digest"], artifact_loader=remote_pose_artifact_loader(reference[8:], token),
            user=user)
        if not loaded:
            st.button("Refresh interaction files", key=display_key + "-refresh")
        return
    try:
        access = get_job_access_record("analysis", link["run_id"])
        require_job_access(user, access)
        root = runs_root().resolve()
        directory = (root / Path(access["run_relative_path"])).resolve()
        directory.relative_to(root)
    except (OSError, PermissionError, ValueError):
        st.info("The original analysis files are unavailable to this account.")
        return
    if not render_ligand_pose_results(directory, link["method"], display_key, candidate_id=link["candidate_id"],
                                     source_digest=link["source_digest"], user=user):
        st.info("Interaction files for this saved pose are unavailable.")


def render_saved_interactions(database, user, group_id, molecule_id, structure_id, *, key, read_only=False):
    links = saved_interaction_links(database, user, group_id, molecule_id, structure_id)
    if links and st.button("View ligand interactions", disabled=read_only,
                           key=f"{key}-ligand-results-{links[0]['id']}"):
        _inspect_saved_interactions(links, user, key)
