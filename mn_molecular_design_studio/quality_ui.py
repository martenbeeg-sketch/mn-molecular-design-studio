"""Progress and compact artifact views for every QC batch."""
from pathlib import Path
import json
import streamlit as st


def _read(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return {}


def render_progress(run_dir, status, key):
    terminal = {"completed", "succeeded", "failed", "cancelled"}
    @st.fragment(run_every=5 if status not in terminal else None)
    def progress():
        data = _read(Path(run_dir) / "artifacts/analysis/batch_status.json")
        if data:
            total, finished = int(data.get("total", 0)), int(data.get("finished", 0))
            failed = sum(item.get("status") == "failed" for item in data.get("items", []))
            st.progress(min(1., finished / max(1, total)), text=f"{finished:,} / {total:,} evaluated · {failed:,} failed")
            if data.get("phase"):
                st.caption(data["phase"])
            if failed:
                with st.expander("Per-item failures"):
                    st.dataframe([{ "Candidate": item["id"], "Reason": item.get("error", "")} for item in data.get("items", []) if item.get("status") == "failed"], hide_index=True)
        elif status not in terminal:
            st.caption("Batch counters appear when the analysis container starts.")
        if status not in terminal and _read(Path(run_dir) / "metadata.json").get("status") in terminal:
            st.rerun(scope="app")
    progress()


def _read_pose_artifact(root, relative, label, max_bytes):
    from mn_molecular_design_studio.md_artifacts import safe_artifact_path

    try:
        path = safe_artifact_path(root, relative)
        if path.stat().st_size <= max_bytes:
            return path.read_text(encoding="utf-8")
    except (OSError, ValueError):
        pass
    return None


def remote_pose_artifact_loader(job_id, token):
    from mn_molecular_design_studio.cluster.ui import _fetch_remote_artifact_bytes

    def load(relative, label, max_bytes):
        content = _fetch_remote_artifact_bytes(job_id, relative, token,
            f"ligand-analysis-artifact-{job_id}-{relative}", label, max_bytes=max_bytes)
        return content.decode("utf-8", errors="replace") if content is not None else None
    return load


def render_ligand_pose_results(run_dir, method, key, *, candidate_id=None, source_digest=None, artifact_loader=None):
    from mn_molecular_design_studio.ligand_pose_contacts import POSE_METHODS
    from mn_molecular_design_studio.ligand_pose_interactions_ui import render_pose_interactions

    if method not in POSE_METHODS:
        return False
    root = Path(run_dir).resolve() if run_dir else None
    read = artifact_loader or (lambda path, label, limit: _read_pose_artifact(root, path, label, limit))
    payload = read("artifacts/analysis/batch_manifest.json", "interaction analysis manifest", 16 * 1024 * 1024)
    if payload is None:
        return False
    try:
        batch = json.loads(payload)
    except ValueError:
        return False
    if not isinstance(batch, dict) or (batch.get("tool") or "native_ligand_interactions") != method:
        return False
    items = {}
    for item in batch.get("items", []):
        item_id = str(item.get("id") or "")
        if not item_id.startswith("item_") or not item_id[5:].isdigit():
            continue
        if candidate_id is not None and str(item.get("candidate_id")) != str(candidate_id):
            continue
        if source_digest and item.get("source_structure_digest") != source_digest:
            continue
        items[item_id] = item
    if not items:
        return False
    item_id = next(iter(items)) if len(items) == 1 else st.selectbox(
        "Analyzed pose", list(items), format_func=lambda value: str(items[value].get("candidate_id") or value),
        key=key + "-ligand-pose")
    directory = "artifacts/analysis/" + item_id
    native = method == "native_ligand_interactions"
    pair_path = directory + ("/ligand_atom_pairs.csv" if native else "/interactions.csv")
    pdb_path = (f"artifacts/input/{item_id}/analyzed_complex.pdb" if native
                else f"{directory}/prepared/{item_id}.complex.pdb")
    pairs = read(pair_path, "reported ligand contacts", 8 * 1024 * 1024)
    pdb = read(pdb_path, "analyzed complex coordinates", 8 * 1024 * 1024)
    if native and (pairs is None or pdb is None):
        legacy_report = read(directory + "/ligand_interactions.json", "historical ligand analysis", 8 * 1024 * 1024)
        if legacy_report:
            from mn_molecular_design_studio.md_results_ui import render_classified_interactions

            try:
                report = json.loads(legacy_report)
            except ValueError:
                return False
            if isinstance(report, dict) and report:
                ligand_pdb = read(f"artifacts/input/{item_id}/selected_ligand.pdb", "selected ligand", 256 * 1024)
                render_classified_interactions(st, report, pairs_csv=pairs or "", ligand_pdb=ligand_pdb or "",
                                               key_prefix=f"{key}-native-ligand-{item_id}")
                return True
    if pairs is None or (pdb is None and artifact_loader):
        return False
    ligand_pdb = read(f"artifacts/input/{item_id}/selected_ligand.pdb", "selected ligand", 256 * 1024) if native and not pdb else None
    item = items[item_id]
    smiles = item.get("smiles") or (item.get("ligand_identity") or {}).get("smiles") or ""
    render_pose_interactions(method, pdb or "", pairs, smiles=smiles,
                             ligand_pdb=ligand_pdb or "", key=f"{key}-{method}-{item_id}")
    return True


def render_contact_maps(run_dir, key):
    import pandas as pd
    paths = sorted((Path(run_dir) / "artifacts/analysis").glob("item_*/contacts.json"))
    if not paths:
        return
    with st.expander("Interface residue maps"):
        manifest = _read(Path(run_dir) / "artifacts/analysis/batch_manifest.json")
        labels = {row["id"]: row["candidate_id"] for row in manifest.get("items", [])}
        path = st.selectbox("Complex", paths, format_func=lambda p: labels.get(p.parent.name, p.parent.name), key=key + "-contacts")
        data = _read(path)
        rows = data.get("residue_pairs", [])
        st.caption(f"{len(rows):,} residue pairs within {data.get('distance_angstrom')} Å; source chain and residue numbering is retained.")
        if rows:
            import plotly.express as px
            st.plotly_chart(px.scatter(pd.DataFrame(rows), x="target_residue", y="binder_residue"), key=key + "-contact-map", use_container_width=True)
        st.download_button("Download contact map JSON", path.read_bytes(), file_name=labels.get(path.parent.name, path.parent.name) + "_contacts.json", key=key + "-contacts-download")
