"""Prepare one inspected pose as a verified, reusable Database analysis input."""
from __future__ import annotations

import json
from pathlib import Path
from tempfile import TemporaryDirectory

from . import analysis_files
from .auth import require_project_access
from .small_molecule_scope import digest

METHODS = {
    "analysis.native_ligand_interactions": ("Interactions", "Interactions"),
    "analysis.posebusters": ("PoseBusters", "PoseBusters"),
    "analysis.pharmit_pose_match": ("Pharmit", "Pharmit (%)"),
    "analysis.rosetta_fastrelax": ("Rosetta FastRelax & rescoring", "Interface (REU)"),
}


def source_ref(row, data):
    return source_digest(row, analysis_files.sha(data))


def source_digest(row, checksum):
    return digest([row["owner"], row["project"], row["run"], row.get("original_id") or row["candidate"], row["engine"],
                   row["identity"], checksum])


def source_digests(row, checksum):
    """Include the pre-recovery key only for this exact observation and coordinate digest."""
    yield source_digest(row, checksum)
    if row.get("compound_form") and row.get("registered_smiles") and row["registered_smiles"] != row["identity"][1]:
        previous = dict(row, identity=(row["identity"][0], row["registered_smiles"]))
        yield source_digest(previous, checksum)


def prepared_pose(data, name, receptor, smiles):
    """Use Studio's exact ligand matcher. Never guess a receptor or substitute a different pose."""
    from .engine.workflow_engine.workflows.quality_ligands import prepare, prepared_pdbqt_smiles, _selected_model_pdb
    from .docking_results import pdbqt_to_pdb
    from .molecule_imports import parse_structure

    with TemporaryDirectory(prefix="studio-scope-") as directory:
        root = Path(directory)
        pose = root / ("pose" + Path(name).suffix.lower())
        pose.write_bytes(data)
        candidate = {"complex_pdb": str(pose)}
        if pose.suffix == ".pdbqt":
            if not receptor:
                raise ValueError("The original receptor is required for a ligand-only file.")
            smiles = prepared_pdbqt_smiles(pose, smiles)
        if receptor:
            path = root / "target.pdb"
            text = (pdbqt_to_pdb(receptor.read_text()) if receptor.suffix.lower() == ".pdbqt"
                    else _selected_model_pdb(receptor, ""))
            path.write_text(text)
            candidate["target_pdb"] = str(path)
        item = {"id": "pose", "candidate_id": "selected"}
        prepare(item, candidate, root, ligand_selection={"smiles": smiles},
                keep_interaction_context=True, verify_ligand_identity=True)
        content = Path(candidate["complex_pdb"]).read_bytes()
        parsed = parse_structure(content, "pose.pdb", include_ligands=True, require_model_selection=True)[0]
        components = parsed["components"]
        ligands = [c for c in components if c["type"] == "small_molecule"]
        if len(ligands) != 1 or not any(c["type"] == "protein" for c in components):
            raise ValueError("A single, verified protein-bound ligand is required.")
        ligand = ligands[0]
        ligand["smiles"] = item["smiles"]
        selection = {k: ligand.get(k, "") for k in ("residue_key", "ccd", "smiles")}
        selection["chain"] = selection["residue_key"].split(":")[0]
        if not selection["chain"] or not selection["residue_key"]:
            raise ValueError("No unique ligand chain and residue could be verified.")
        # Pharmit checks the receptor extracted from the stored analysis input.
        normalized = root / "normalized.pdb"
        normalized.write_bytes(content)
        second = {"id": "check", "candidate_id": "check"}
        prepare(second, {"complex_pdb": str(normalized)}, root, ligand_selection=selection,
                keep_interaction_context=True, verify_ligand_identity=True)
        return content, components, selection, second["receptor_digest"]


def save_input(database, user, project, row, data, prepared):
    from .molecular_database import MolecularDatabase, _id
    from .molecular_database_ingest import _ensure_group
    from .runtime import app_home

    if database.root.resolve() != (app_home() / "database").resolve():
        raise PermissionError("An external library snapshot cannot create analysis inputs.")
    require_project_access(user, project or None)
    if row.get("project") != (project or "") or (not project and row.get("owner") != user["id"]):
        raise PermissionError("Keep the analysis in the original project or personal library.")
    db = MolecularDatabase()
    content, components, selection, frame = prepared
    key = source_ref(row, data)
    context = {"scope_pose": key, "candidate_id": key, "run_id": row["run"], "tool": row["engine"],
               "source_candidate_id": row.get("original_id") or row["candidate"],
               "source_pose_sha256": analysis_files.sha(data), "compound_id": row["identity"][0],
               "ligand_selection": selection, "target_structure_digest": frame}
    group = _ensure_group(db, user, _id("evaluation-", f"{user['id']}:{project or ''}"),
                          "Evaluated structures", project, "tool_output", {"type": "job"}, "evaluation")
    with db.connection() as conn:
        molecule = db._put(conn, group, {"name": row["identity"][0], "components": components},
                           preserve_existing=True)
    sid = db.attach_structure(group, molecule, {"content": content, "name": "pose.pdb",
                              "label": "Analysis input · " + row["target"]}, context=context)
    return dict(molecule_id=molecule, structure_id=sid, group_id=group, ligand_selection=selection)


def followups(database, user, project, ref=None):
    """Link only visible observations of the retained analysis input, including peer ID remaps."""
    ids = database._visible_ids(user, scope="all" if project else "mine", project_id=project, collection="all")
    if not ids:
        return []
    visible = json.dumps(ids)
    with database.connection() as db:
        return [dict(method=r[0], run=r[1], metrics=json.loads(r[2]), refined=r[3], refined_digest=r[4],
                     ref=r[5], report=r[6], node=r[7], observation=r[8], date=r[9], status=r[10], coordinate=r[11])
                for r in db.execute("""
            SELECT o.namespace,o.run_id,o.metrics,f.id,json_extract(o.context,'$.refined_structure_digest'),
                   json_extract(s.context,'$.scope_pose'), json_extract(o.context,'$.native_report'),
                   json_extract(o.context,'$._replica_node'), o.id, o.created_at, json_extract(o.context,'$.status'), s.path
            FROM molecule_structures s
            JOIN molecule_observations o ON o.molecule_id=s.molecule_id
              AND json_extract(o.context,'$.representation_id')=s.id
              AND json_extract(o.context,'$.source_structure_digest')=json_extract(s.context,'$.portable_sha256')
            LEFT JOIN molecule_structures f ON f.group_id=o.group_id AND f.molecule_id=o.molecule_id
              AND json_extract(f.context,'$.run_id')=o.run_id
              AND json_extract(f.context,'$.source_file_field')='refined_complex_pdb'
              AND json_extract(f.context,'$.portable_sha256')=json_extract(o.context,'$.refined_structure_digest')
            WHERE s.group_id IN (SELECT value FROM json_each(?))
              AND o.group_id IN (SELECT value FROM json_each(?))
              AND json_extract(s.context,'$.scope_pose') IS NOT NULL
              AND (? IS NULL OR json_extract(s.context,'$.scope_pose')=?)
            ORDER BY o.created_at DESC""", (visible, visible, ref, ref))]


def verified_query(user, value):
    from .auth import user_input_root
    from .engine.workflow_engine.workflows.pharmit_pose import load_reference

    folder = user_input_root(user["id"]) / "ligand_tools" / "pharmacophores"
    path = Path(str(value or ""))
    if (path.parent != folder or path.is_symlink() or not path.is_file()
            or path.stat().st_size > 2_000_000 or path.name != f"pharmit-{analysis_files.checksum(path)}.json"):
        raise ValueError("Select your saved Pharmit query.")
    load_reference(path)
    return path
