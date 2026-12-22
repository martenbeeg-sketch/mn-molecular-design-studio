"""On-demand, read-only accounting for project folders and local recovery receipts."""

from collections import Counter
import json
import os
from pathlib import Path
import stat

from .project_lifecycle import _admin, file_digest, identifier, stamp


def _bytes(folder):
    total = 0
    with os.scandir(folder) as entries:
        for entry in entries:
            info = entry.stat(follow_symlinks=False)
            if stat.S_ISDIR(info.st_mode):
                total += _bytes(entry.path)
            elif stat.S_ISREG(info.st_mode):
                total += info.st_size
    return total


def _belongs_to(folder, pid):
    projects = set()
    for name in ("molecular_design_studio.json", "metadata.json"):
        marker = folder / name
        if marker.is_symlink():
            return False
        if marker.is_file():
            data = json.loads(marker.read_text())
            if not isinstance(data, dict):
                return False
            if data.get("project_id"):
                projects.add(data["project_id"])
    return projects == {pid}


def measure(node, item):
    """Use only the authorized catalog. Never reconcile, traverse peers or follow run links."""
    pid = item["project"]["id"]
    seen = set()
    sizes = []
    skipped = Counter()
    for job in item["jobs"]:
        if not pid or job.get("project_id") != pid:
            continue
        if job.get("node_id") != node.node_id:
            skipped["Other or unknown workstation"] += 1
            continue
        if not job.get("task_group") or not job.get("run_id"):
            skipped["No folder reference"] += 1
            continue
        ref = job["task_group"] + "/" + job["run_id"]
        if ref in seen:
            continue
        seen.add(ref)
        try:
            path = node.run_path(ref)
            if not path.is_dir():
                skipped["Folder unavailable"] += 1
            elif not _belongs_to(path, pid):
                skipped["Unverified project"] += 1
            else:
                sizes.append({"label": job.get("campaign_name") or job.get("tool") or job["run_id"],
                              "code": job.get("job_code") or job["run_id"], "size": _bytes(path)})
        except (ValueError, TypeError, OSError, RecursionError):
            skipped["Could not inspect"] += 1
    return {"sizes": sorted(sizes, key=lambda row: row["size"], reverse=True),
            "skipped": dict(skipped), "measured": stamp()}


def receipts(node, user, pid=None):
    """Use the locally recorded operation as authority, even after project deletion."""
    _admin(user)
    summaries, unreadable = [], 0
    for path in (node.root / "nodes").glob("*.json"):
        try:
            if path.is_symlink():
                raise ValueError
            row = json.loads(path.read_text())
            if row["actor_id"] != user["id"] or (pid and row["project_id"] != pid):
                continue
            receipt = row.get("backup")
            if not receipt:
                continue
            if identifier(row["id"]) != path.stem or receipt["project_id"] != row["project_id"]:
                raise ValueError
            summaries.append({"id": row["id"], "pid": row["project_id"], "name": receipt["project"]["name"],
                              "status": row["status"], "when": receipt["verified_at"],
                              "runs": len(receipt["runs"]), "structures": len(receipt["structures"]),
                              "databases": 1 + len(receipt.get("auxiliary_databases", ()))})
        except (ValueError, OSError, KeyError, TypeError, AttributeError):
            unreadable += 1
    return sorted(summaries, key=lambda row: row["when"], reverse=True), unreadable


def verify(node, user, pid, operation_id):
    """Compare every recorded local file with the operation journal, without writing anything."""
    _admin(user)
    key = identifier(operation_id)
    row = node.read("nodes", key, user)
    receipt = row.get("backup")
    if (row["project_id"] != pid or not receipt or receipt["project_id"] != pid
            or receipt["operation_id"] != key or row["status"] not in {"data_removed", "completed"}):
        raise ValueError("No complete recovery receipt for this operation and project.")
    root = node.runs.parent / ".project-recovery" / key
    if root.is_symlink() or root.parent.is_symlink() or (root / "receipt.json").is_symlink():
        raise ValueError("Recovery storage must be a managed local folder.")
    if json.loads((root / "receipt.json").read_text()) != receipt:
        raise ValueError("The recovery receipt differs from the recorded operation.")
    files = {Path(receipt["database"]): receipt["database_sha256"]}
    for entry in receipt.get("auxiliary_databases", []):
        files[Path(entry["path"])] = entry["sha256"]
    for entry in receipt["structures"]:
        files[Path(entry["backup"])] = entry["sha256"]
    for reference, entries in receipt["runs"].items():
        for entry in entries:
            files[root / "runs" / reference / entry["path"]] = entry["sha256"]
    total = 0
    for path, expected in files.items():
        if not path.is_relative_to(root) or path.resolve() != path or not path.is_file():
            raise ValueError("A required file is missing or outside managed recovery storage.")
        if file_digest(path) != expected:
            raise ValueError("A file checksum differs from the recovery record.")
        total += path.stat().st_size
    return {"files": len(files), "size": total, "verified": stamp()}
