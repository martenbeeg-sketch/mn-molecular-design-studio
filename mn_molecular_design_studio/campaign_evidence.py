"""Authorized, per-observation access to retained MN-Ligand reports."""
import json
from pathlib import Path

from . import analysis_files as files, auth


def load(database, user, observation):
    with database.connection() as conn:
        row = conn.execute("""
            SELECT o.context,o.run_id,o.group_id,o.molecule_id,g.project_id,g.owner_id
            FROM molecule_observations o JOIN molecule_groups g ON o.group_id=g.id WHERE o.id=?
        """, (observation,)).fetchone()
    if not row or row["group_id"] not in database._visible_ids(user, scope="all", collection="all"):
        raise PermissionError("Result is no longer available")
    ctx = json.loads(row["context"])
    ref = ctx["campaign_evidence"]
    source = ctx.get("_replica_observation") or observation
    path = files.location(database.root, ref["node"], ref["bundle"])
    receipt = files.receipt(path)
    if not receipt:
        raise ValueError("Waiting for report files")
    access = dict(project_id=row["project_id"], owner_id=row["owner_id"])
    if (not access["owner_id"] or receipt.get("access") != access
            or ctx.get("_replica_node", ref["node"]) != ref["node"]):
        raise PermissionError("Report ownership mismatch")
    auth.require_job_access(user, access)
    data = files.read(path, source + ".json")
    if not data or files.sha(data) != ref["sha256"]:
        raise ValueError("Invalid report digest")
    payload = json.loads(data)
    if payload["observation"] != source or payload["run"] != row["run_id"] or len(payload["reports"]) != ref["count"]:
        raise ValueError("Conflicting report identity")
    for report in payload["reports"]:
        if report["matched"] and Path(report["coordinate"]).stem != ctx["structure_digest"]:
            raise ValueError("Conflicting pose identity")
    with database.connection() as conn:
        stored = files.representation(conn, row["group_id"], row["molecule_id"], ctx.get("representation_id"))
    return path, [files.Report(report, database.root, stored if report["matched"] else None)
                  for report in payload["reports"]]


def coordinate(path, report):
    name = report["coordinate"]
    if Path(name).suffix not in (".sdf", ".pdb", ".cif") or not files.SHA.fullmatch(Path(name).stem):
        raise ValueError("Invalid coordinate name")
    data = report.coordinates(path, name, Path(name).stem) if isinstance(report, files.Report) else files.read(path, name)
    if not data or files.sha(data) != Path(name).stem:
        raise ValueError("Unverified coordinates")
    return data
