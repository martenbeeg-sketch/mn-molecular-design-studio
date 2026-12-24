"""Bounded local storage checks. Never reconcile, repair or publish from a report."""

from collections import Counter
from contextlib import closing
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import sqlite3
import time

from . import job_catalog, workspace
from .cluster import config, result_history


FOLDERS = {"results_directory": "Results", "reference_directory": "Model references"}
DATABASES = {
    "job_catalog": ("Results catalog", "storage_roots"),
    "molecular_library": ("Molecular library", "molecule_structures"),
    "user_access": ("Accounts", "project_memberships"),
    "coordinator": ("Shared catalog", "nodes"),
    "replication": ("Synchronisation", "records"),
}


def _reader(path, *, snapshot=False):
    uri = path.as_uri() + "?mode=ro" + ("&immutable=1" if snapshot else "")
    return closing(sqlite3.connect(uri, uri=True, timeout=.25))


def disk(path):
    parent = path
    while not parent.exists() and parent.parent != parent:
        parent = parent.parent
    if not parent.is_dir():
        raise ValueError("A path component is a file. Choose a directory.")
    usage = shutil.disk_usage(parent)
    return parent, usage.free, usage.total


def volume_report(home, results, *, system=Path("/")):
    """Report available space once per filesystem, without scanning directories."""
    volumes = {}
    for label, path in (("System", system), ("Studio", home), ("Results", results)):
        try:
            if not path.is_dir():
                raise OSError
            device = path.stat().st_dev
            if device in volumes:
                volumes[device]["locations"].append(label)
                continue
            usage = shutil.disk_usage(path)
            usable = usage.used + usage.free
            if usable <= 0:
                raise OSError
            volumes[device] = {"locations": [label], "free": usage.free,
                               "available_percent": round(100 * usage.free / usable, 1),
                               "low": usage.free * 20 <= usable or usage.free < 20 * 2**30}
        except (ValueError, OSError):
            volumes[label] = {"locations": [label], "free": None}
    return list(volumes.values())


def free_space(size):
    if type(size) is not int or size < 0:
        return "Unavailable"
    return f"{size / 2**40:,.1f} TiB" if size >= 2**40 else f"{size / 2**30:,.1f} GiB"


def catalog_roots(path):
    with _reader(path) as db:
        return {name: {"records": records, "busy": busy, "last": last, "unassigned": unassigned}
                for name, records, busy, last, unassigned in db.execute("""
                    SELECT r.path, count(j.id),
                      count(CASE WHEN j.status IN ('queued','running','starting','preparing','cancelling','paused')
                                 THEN 1 END), r.last_scanned_at,
                      count(CASE WHEN j.id IS NOT NULL AND coalesce(j.owner_id,'')='' THEN 1 END)
                    FROM storage_roots r LEFT JOIN jobs j ON j.storage_root_id=r.id
                    GROUP BY r.id ORDER BY r.path
                """)}


def check_runs(catalog, root, offset=0, limit=200):
    """Check one page of indexed paths, never follow a run link beyond the root."""
    with _reader(catalog) as db:
        rows = db.execute("""
            SELECT run_relative_path FROM jobs j JOIN storage_roots r ON r.id=j.storage_root_id
            WHERE r.path=? ORDER BY j.id LIMIT ? OFFSET ?
        """, (str(root), limit, offset)).fetchall()
    problems = []
    for (name,) in rows:
        try:
            path = root / name
            if (Path(name).is_absolute() or len(Path(name).parts) != 2 or ".." in Path(name).parts
                    or path.resolve() != path or (path / "metadata.json").is_symlink()):
                reason = "Unexpected path or link"
            elif not path.is_dir():
                reason = "Folder missing or inaccessible"
            elif not (path / "metadata.json").is_file():
                reason = "Missing metadata"
            else:
                continue
        except (ValueError, OSError, RuntimeError):
            reason = "Cannot inspect"
        problems.append({"Run path": name, "Finding": reason})
    return len(rows), problems


def local_activity(catalog, root, *, cluster=None):
    """Compare local references with this node's shared index, without opening job folders."""
    with _reader(catalog) as db:
        match = "NULL"
        params = []
        if cluster is not None:
            try:
                # Reading a report must never enroll or create a node.
                node = (cluster / "node-id").read_text().strip()
                if node:
                    uri = (cluster / "coordinator.sqlite3").as_uri() + "?mode=ro"
                    db.execute("ATTACH DATABASE ? AS shared", (uri,))
                    db.execute("SELECT node_id,local_ref FROM shared.jobs LIMIT 0")
                    match = """EXISTS (SELECT 1 FROM shared.jobs s WHERE s.node_id=?
                               AND s.local_ref=j.task_group || '/' || j.run_id)"""
                    params.append(node)
            except (OSError, sqlite3.Error, ValueError):
                pass  # Still report local counts when the comparison is unavailable.
        rows = db.execute(f"""
            SELECT j.status, {match}, count(*), sum(j.hidden), sum(coalesce(j.owner_id,'')=''), max(j.created_at)
            FROM jobs j JOIN storage_roots r ON r.id=j.storage_root_id
            WHERE r.path=? AND j.status IN ('queued','running','starting','preparing','cancelling','paused')
            GROUP BY 1,2 ORDER BY 1,2
        """, (*params, str(root)))
        return [{"Last status": state.title(), "Shared record": {1: "Found", 0: "No match"}.get(link, "Unchecked"),
                 "Records": count, "Hidden": hidden, "No owner ID": unassigned,
                 "Newest submission": str(newest or "")[:10] or "—"}
                for state, link, count, hidden, unassigned, newest in rows]


def recorded_activity(shared):
    """Count catalog labels, not live queue entries, without parsing result payloads."""
    with _reader(shared) as db:
        return [{"Last status": state.title(), "Folder": "Missing" if files == "not_found" else
                 "Present" if files == "present" else "Unknown", "Records": count,
                 "Hidden": hidden, "Newest submission": str(newest or "")[:10] or "—"}
                for state, files, count, hidden, newest in db.execute("""
                    SELECT i.status, j.data_state, count(*), sum(i.hidden), max(i.created_at)
                    FROM job_search_index i JOIN jobs j ON i.job_id=j.id
                    WHERE i.status IN ('paused','running','queued')
                    GROUP BY i.status,j.data_state ORDER BY i.status,j.data_state
                """)]


def history_counts(shared, replica):
    """Apply the same historical labels as My Results without migrating legacy records."""
    labels = {}
    try:
        with _reader(replica) as db:
            for key, value in db.execute("SELECT key,value FROM records WHERE key GLOB 'result_label:*' AND value!='null'"):
                labels[key.partition(":")[2]] = json.loads(value)["label"]
    except (sqlite3.Error, ValueError, TypeError, KeyError):
        labels = None
    with _reader(shared) as db:
        db.execute("BEGIN")
        total = db.execute("SELECT count(*) FROM jobs").fetchone()[0]
        indexed = db.execute("SELECT count(*) FROM job_search_index i JOIN jobs j ON j.id=i.job_id").fetchone()[0]
        counts = Counter()
        for node, ref, target, status in db.execute("""
            SELECT j.node_id,j.local_ref,j.migration_target,i.status FROM jobs j
            LEFT JOIN job_search_index i ON i.job_id=j.id WHERE j.data_state='not_found'
        """):
            group, _, run = (ref or "").partition("/")
            row = dict(node_id=node, task_group=group, run_id=run, status=status,
                       migration_target=target, data_state="not_found")
            label = result_history.category(row, labels)
            if label == "Unavailable" and labels is None:
                label = "Labels unavailable"
            counts["Other missing" if label == "Current" else label] += 1
        return total, indexed, counts


def _folder(value):
    path = Path(value.strip()).expanduser()
    if not path.is_absolute():
        raise ValueError("Enter an absolute folder path.")
    path = path.resolve()
    if path == path.parent:
        raise ValueError("Select a dedicated folder below the filesystem root.")
    return path


def _overlap(first, second):
    return first.is_relative_to(second) or second.is_relative_to(first)


def review_folders(home, saved, proposed):
    """Resolve the actual targets before asking for confirmation. No test writes."""
    paths = {k: _folder(proposed[k]) for k in FOLDERS}
    old = {k: _folder(saved[k]) for k in FOLDERS}
    changed = {k: path for k, path in paths.items() if old[k] != path}
    if not changed:
        return {}, []
    if _overlap(paths["results_directory"], paths["reference_directory"]):
        raise ValueError("Results and model references need separate, non-nested folders.")
    notices = []
    for key, path in changed.items():
        protected = [home / sub for sub in ("database", "organization", "backups", "recovery", "tmp", "workdir/targets")]
        if home.is_relative_to(path) or any(_overlap(path, p) for p in [*protected, config.home()]):
            raise ValueError("Choose a folder separate from Studio data, configuration and backups.")
        if any(_overlap(path, p) for p in old.values()):
            raise ValueError("Choose a location outside the existing Results and reference folders.")
        parent, free, _ = disk(path)
        if not os.access(parent, os.R_OK | os.X_OK):
            raise ValueError(f"{FOLDERS[key]} must be readable by the Studio process.")
        if key == "results_directory" or parent != path:
            if not os.access(parent, os.W_OK):
                raise ValueError(f"Studio needs write access to {parent}.")
        if parent != path:
            notices.append(f"Studio will create the {FOLDERS[key]} folder on save.")
        if key == "reference_directory":
            if parent != path or not any(path.iterdir()):
                notices.append("This folder is empty. Tools needing local model files may be unavailable.")
            continue
        if free == 0:
            raise ValueError("The Results volume has no space available.")
        catalog = job_catalog._catalog_for_results(path)
        roots = catalog_roots(catalog) if catalog.exists() else {}
        previous = roots.get(str(old[key]), {})
        if previous.get("busy"):
            raise ValueError("The catalog lists unfinished jobs here. Review running, waiting and paused jobs first.")
        if parent == path and any(path.iterdir()):
            if str(path) not in roots:
                raise ValueError("This nonempty folder is not registered in this Studio catalog. Choose an empty "
                                 "folder or a known Results location to avoid mixing runs from different installations.")
            count, problems = check_runs(catalog, path)
            if count == len(problems):
                raise ValueError("The previous location no longer matches any checked runs in this Studio catalog.")
            notices.append(f"Recognised {count - len(problems)} of {count} checked paths at the previous location.")
        if parent.stat().st_uid != os.geteuid():
            notices.append("Another system user owns this location. Studio has write access through shared permissions.")
        count = previous.get("records")
        if count is not None:
            notices.append(f"{count:,} indexed runs will stay in the previous folder. Local searches will use the new folder.")
        else:
            notices.append("No index for the previous location. Check for active jobs and existing files before switching.")
    return changed, notices


def update_settings(home, updates, *, saved=None, reviewed=None):
    """Apply validated fields together. The UI also checks the exact review the admin saw."""
    from .service_address import service_address

    if updates.keys() - {*FOLDERS, "catalog_highlight_days", "api_base_url"}:
        raise ValueError("Unsupported Studio settings.")
    edits = dict(updates)
    if "api_base_url" in edits:
        edits["api_base_url"] = service_address(edits["api_base_url"])
    if "catalog_highlight_days" in edits:
        days = edits["catalog_highlight_days"]
        if type(days) is not int or not 1 <= days <= 365:
            raise ValueError("Choose a catalog highlight duration between 1 and 365 days.")
    with workspace.edit_settings(home) as payload:
        latest = workspace.load_settings(home)
        if saved and any(latest[key] != value for key, value in saved.items()):
            raise ValueError("Local settings changed. Reload and review the current values.")
        if edits.keys() & FOLDERS.keys():
            try:
                changed, notices = review_folders(home, latest, latest | edits)
            except (sqlite3.Error, RuntimeError) as exc:
                raise ValueError("Cannot verify the Results catalog or folder paths.") from exc
            if saved and (not changed or (changed, notices) != reviewed):
                raise ValueError("The folder check changed. Review the paths again.")
            for key in FOLDERS:
                edits.pop(key, None)
            for key, path in changed.items():
                path.mkdir(mode=0o700, parents=True, exist_ok=True)
                edits[key] = str(path)
        payload.update(edits)
    return workspace.load_settings(home)


def save_folders(home, saved, proposed, reviewed):
    update_settings(home, proposed, saved=saved, reviewed=reviewed)


def backup_sets(directory):
    """Group only recognized database snapshots by exact release prefix."""
    sets = {}
    if directory.is_symlink():
        raise ValueError("The backups location is a link. Inspect it on the owning workstation.")
    if not directory.exists():
        return {}
    for path in directory.iterdir():
        if path.suffix != ".sqlite3" or path.is_symlink() or not path.is_file():
            continue
        for key in DATABASES:
            prefix = path.stem.removesuffix("-" + key)
            if prefix and prefix != path.stem:
                sets.setdefault(prefix, {})[key] = path
                break
    return dict(sorted(sets.items(), key=lambda pair: max(f.stat().st_mtime for f in pair[1].values()), reverse=True))


def modified(path):
    return datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).strftime("%Y-%m-%d %H:%M UTC")


def check_backup(path, key):
    """Check a standalone SQLite snapshot with no sidecars, writes or recovery."""
    if path.is_symlink() or not path.is_file() or path.parent.is_symlink():
        return "Not a regular snapshot"
    if any(Path(str(path) + suffix).exists() for suffix in ("-wal", "-shm", "-journal")):
        return "Sidecar present · review separately"
    try:
        before = path.stat()
        if before.st_size < 100:
            return "Empty or incomplete"
        with _reader(path, snapshot=True) as db:
            deadline = time.monotonic() + 10
            db.set_progress_handler(lambda: int(time.monotonic() > deadline), 5000)
            if not db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
                              (DATABASES[key][1],)).fetchone():
                return "Unexpected database"
            if db.execute("PRAGMA quick_check(1)").fetchone() != ("ok",):
                return "Check failed"
        after = path.stat()
        if (before.st_ino, before.st_size, before.st_mtime_ns) != (after.st_ino, after.st_size, after.st_mtime_ns):
            return "Changed during check"
        return "Quick check passed"
    except (sqlite3.Error, OSError) as exc:
        return "Check timed out" if "interrupted" in str(exc) else "Cannot verify"
