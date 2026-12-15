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
            return path.read_bytes().decode("utf-8")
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


def _pose_numbering(batch, item, read, pdb, user, key):
    import hashlib
    import sqlite3

    from mn_molecular_design_studio.database_actions_ui import read_only_workspace
    from mn_molecular_design_studio.target_residue_numbering import rebind_target_residue_numbering

    digest = item.get("receptor_digest")
    if not digest or not pdb:
        return None
    frozen = (batch.get("target_numbering_by_digest") or {}).get(digest)
    if not frozen and item.get("target_numbering_issue"):
        st.caption(item["target_numbering_issue"])
    try:
        database = None
        mapping = frozen
        if not mapping and user:
            from mn_molecular_design_studio.molecular_database import MolecularDatabase
            from mn_molecular_design_studio.target_residue_numbering_database import saved_target_residue_numbering

            database = MolecularDatabase()
            mapping = saved_target_residue_numbering(database, user, digest)
        if not mapping and (not database or read_only_workspace() or
                            not st.toggle("Link original target numbering", key=key + "-link-numbering")):
            return None
        receptor = read(f"artifacts/input/{item['id']}/receptor.pdb", "analyzed receptor", 8 * 1024 * 1024)
        if receptor is None or hashlib.sha256(receptor.encode()).hexdigest() != digest:
            st.caption("Author numbering requires the verified receptor coordinates for this analysis.")
            return None
        if not mapping:
            from mn_molecular_design_studio.target_residue_numbering_ui import render_numbering_reference

            mapping = render_numbering_reference(database, user, receptor.encode(), key)
        if mapping:
            return rebind_target_residue_numbering(mapping, receptor.encode(), "receptor.pdb",
                                                  pdb.encode(), "analyzed_complex.pdb")
    except (OSError, RuntimeError, ValueError, sqlite3.Error) as exc:
        st.caption(str(exc))
    return None


def render_ligand_pose_results(run_dir, method, key, *, candidate_id=None, source_digest=None, artifact_loader=None,
                               user=None, receptor_digests=(), reference_query=None, query_receptor=None,
                               add_contact_rule=None):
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
        if receptor_digests and item.get("receptor_digest") not in receptor_digests:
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
    if method == "plip" and pdb:
        from mn_molecular_design_studio.engine.workflow_engine.tools.plip_report import restore_plip_salt_bridges

        pairs = restore_plip_salt_bridges(pairs, lambda: read(
            f"{directory}/native/{item_id}/{item_id}.complex_report.xml", "PLIP report", 8 * 1024 * 1024))
    ligand_pdb = read(f"artifacts/input/{item_id}/selected_ligand.pdb", "selected ligand", 256 * 1024) if native and not pdb else None
    item = items[item_id]
    smiles = item.get("smiles") or (item.get("ligand_identity") or {}).get("smiles") or ""
    item_key = f"{key}-{method}-{item_id}"
    numbering = _pose_numbering(batch, item, read, pdb, user, item_key)
    features = ()
    if reference_query:
        from mn_molecular_design_studio.ligand_reference_overlay import feature_overlay

        receptor = read(f"artifacts/input/{item_id}/receptor.pdb", "analyzed receptor", 8 * 1024 * 1024)
        if receptor is not None:
            try:
                features = feature_overlay(reference_query, receptor, query_receptor)
            except ValueError as exc:
                st.caption(str(exc))
    render_pose_interactions(method, pdb or "", pairs, smiles=smiles, numbering=numbering,
                             ligand_pdb=ligand_pdb or "", key=item_key, features=features,
                             add_contact_rule=add_contact_rule)
    return True


def _historical_contact_numbering(run_dir, item, user):
    from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
    from mn_molecular_design_studio.evaluations import file_digest
    from mn_molecular_design_studio.md_artifacts import safe_artifact_path
    from mn_molecular_design_studio.target_residue_numbering_database import saved_target_residue_numbering

    digest = item.get("structure_digest")
    location = str(item.get("structure") or "")
    if not user or not digest or not location.startswith("/work/"):
        return None
    try:
        path = safe_artifact_path(Path(run_dir), location.removeprefix("/work/"))
        if file_digest(path) != digest:
            return None
        database = ReadOnlyLibrary()
        return saved_target_residue_numbering(database, user, digest) if database.path.is_file() else None
    except (OSError, RuntimeError, ValueError):
        return None


def render_contact_maps(run_dir, key, *, user=None):
    import pandas as pd
    paths = sorted((Path(run_dir) / "artifacts/analysis").glob("item_*/contacts.json"))
    if not paths:
        return
    with st.expander("Interface residue maps"):
        manifest = _read(Path(run_dir) / "artifacts/analysis/batch_manifest.json")
        items = {row["id"]: row for row in manifest.get("items", [])}
        labels = {key: row["candidate_id"] for key, row in items.items()}
        path = st.selectbox("Complex", paths, format_func=lambda p: labels.get(p.parent.name, p.parent.name), key=key + "-contacts")
        data = _read(path)
        rows = data.get("residue_pairs", [])
        reference = data.get("author_reference")
        if rows and not reference:
            numbering = _historical_contact_numbering(run_dir, items.get(path.parent.name, {}), user)
            if numbering:
                from mn_molecular_design_studio.target_residue_numbering import coordinate_to_author_ids

                labels_by_residue = {":".join(key): value for key, value in coordinate_to_author_ids(numbering).items()}
                reference = numbering["reference_label"]
                rows = [{**row, "target_author_residue": labels_by_residue.get(row["target_residue"])} for row in rows]
        scheme = f"Target author numbering · {reference}" if reference else "Analyzed structure numbering"
        st.caption(f"{len(rows):,} residue pairs within {data.get('distance_angstrom')} Å · {scheme}")
        if rows:
            import plotly.express as px

            frame = pd.DataFrame(rows)
            x_column = "target_residue"
            if reference and "target_author_residue" in frame.columns:
                x_column = "Target residue"
                frame[x_column] = frame["target_author_residue"].fillna(frame["target_residue"] + " (analyzed)")
            st.plotly_chart(px.scatter(frame, x=x_column, y="binder_residue"), key=key + "-contact-map", use_container_width=True)
            if reference:
                st.download_button("Download contacts with author numbering", frame.to_csv(index=False),
                    file_name=path.parent.name + "_author_contacts.csv", mime="text/csv", key=key + "-author-contact-map")
        st.download_button("Download contact map JSON", path.read_bytes(), file_name=labels.get(path.parent.name, path.parent.name) + "_contacts.json", key=key + "-contacts-download")
