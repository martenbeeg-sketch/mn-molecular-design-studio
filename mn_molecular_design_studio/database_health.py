"""On-demand local storage checks. Never open a writer or follow a Results path."""
from collections import Counter, defaultdict
from dataclasses import dataclass, field
import json
from pathlib import Path
import sqlite3
import zipfile

from . import analysis_files as files, screening_index, screening_sync
from .settings_storage import _reader


@dataclass
class Health:
    counts: Counter = field(default_factory=Counter)
    issues: Counter = field(default_factory=Counter)
    examples: list = field(default_factory=list)

    def issue(self, reason, identifier):
        self.issues[reason] += 1
        if len(self.examples) < 20:
            self.examples.append({"Check": reason, "Reference": str(identifier)[:96]})


def _registered(root, node, result):
    required = defaultdict(dict)
    paths = {}
    with _reader(root / "molecular_library.sqlite3") as db:
        db.execute("PRAGMA query_only=ON")
        db.execute("BEGIN")
        for identifier, path, sha, portable in db.execute("""
            SELECT id,path,json_extract(context,'$.portable_sha256'),json_extract(context,'$.portable')
            FROM molecule_structures"""):
            result.counts["records"] += 1
            if str(path).startswith("cluster-library://"):
                result.issue("Structure awaiting sync", identifier)
            elif not portable:
                result.issue("Structure outside portable storage", identifier)
            elif not _valid(root, path, "molecular_files", sha):
                result.issue("Invalid structure reference", identifier)
            elif path in paths:
                result.counts["shared"] += 1
            else:
                paths[path] = sha, identifier
        for batch, path, sha in db.execute("""
            SELECT id,source_path,source_sha256 FROM molecule_import_batches WHERE source_path!=''"""):
            if not _valid(root, path, "molecular_import_sources", sha):
                result.issue("Invalid upload reference", batch)
            else:
                paths[path] = sha, batch
        for batch, in db.execute("""
            SELECT history.key FROM molecule_groups g JOIN json_each(g.origin,'$._replica_imports') history
            LEFT JOIN molecule_import_batches b ON b.group_id=g.id AND b.id=history.key
            WHERE b.id IS NULL AND NOT coalesce(json_extract(g.origin,'$.project_deleted'),0)"""):
            result.issue("Import history awaiting sync", batch)
        for oid, method, raw, group, molecule in db.execute("""
            SELECT id, namespace, context, group_id, molecule_id FROM molecule_observations
            WHERE namespace LIKE 'md.%' OR json_type(context,'$.campaign_evidence')='object'
               OR json_type(context,'$.native_report')='text'"""):
            ctx = json.loads(raw)
            owner = ctx.get("_replica_node") or node
            if ref := ctx.get("campaign_evidence"):
                source = ctx.get("_replica_observation") or oid
                if owner != ref.get("node"):
                    result.issue("Conflicting report owner", oid)
                if ref.get("coordinate_storage") == "representation":
                    path = files.representation(db, group, molecule, ctx.get("representation_id"))
                    if not path or Path(path).stem != ctx.get("structure_digest"):
                        result.issue("Missing shared report structure", oid)
                required[ref.get("node"), ref.get("bundle")][source + ".json"] = ref.get("sha256")
            if native := ctx.get("native_report"):
                required[owner, native]["report.json"] = None
            if method.startswith("md.") and ctx.get("source_task_group") and ctx.get("source_run_id"):
                revision = ctx.get("analysis_revision") or ctx.get("study_manifest_sha256")
                bundle = files.md_key(ctx["source_task_group"], ctx["source_run_id"], revision)
                if ctx.get("source_summary_relative_path"):
                    required[owner, bundle][ctx["source_summary_relative_path"]] = ctx.get("source_summary_sha256")
    return paths, required


def _valid(root, value, folder, digest):
    if not value or not isinstance(digest, str) or not files.SHA.fullmatch(digest):
        return False
    path = Path(value)
    return (path.stem == digest and path.parent == root / folder / digest[:2]
            and path.resolve() == path)


def _screens(root, required, result):
    folder = root / "screening"
    for marker in [*folder.glob("registered/*.json"), *folder.glob("peers/*/inventory.json")]:
        try:
            if marker.resolve() != marker:
                raise ValueError
            meta = json.loads(marker.read_text())
            if marker.name == "inventory.json":
                if meta["node"] != marker.parent.name:
                    raise ValueError
                items = [(screening_sync._item(root, meta["node"], e), e["facts"]) for e in meta["items"]]
            else:
                item = screening_index.Campaign(Path(meta["run"]), folder / (marker.stem + ".sqlite3"),
                    meta["owner"], meta["project"], meta["title"], (), meta["signature"], meta["kind"])
                items = [(item, None)]
            for item, expected in items:
                if item.index.resolve() != item.index or not item.index.is_file():
                    result.issue("Missing screening index", item.index.stem)
                    continue
                facts = screening_index.summary(item)
                if not facts or (expected and facts != expected):
                    result.issue("Inconsistent screening index", item.index.stem)
                    continue
                with _reader(item.index, snapshot=True) as db:
                    if screening_sync.page_hashes(db) != facts["pages"]:
                        result.issue("Screening row checksum mismatch", item.index.stem)
                        continue
                    key = files.screen_key(item, facts)
                    for raw, in db.execute("SELECT pose FROM candidates WHERE pose!='{}'"):
                        locator = json.loads(raw)
                        owner, *_ = files.pose_info(locator)
                        required[owner, key][locator["sha256"]] = locator["sha256"]
                result.counts["screens"] += 1
        except (ValueError, KeyError, TypeError, OSError, sqlite3.Error):
            result.issue("Unreadable screening registration", marker.stem)


def _archive(path, members, structures, result):
    try:
        if path.resolve() != path or path.with_suffix(".json").is_symlink():
            raise ValueError
        facts = files.receipt(path)
        if not facts or files.checksum(path) != facts["sha256"]:
            raise ValueError
        with zipfile.ZipFile(path) as archive:
            if len(archive.NameToInfo) != facts["count"] or len(archive.infolist()) != facts["count"]:
                raise ValueError
            for name, sha in members.items():
                if sha is not None and archive.getinfo(name).comment != sha.encode():
                    raise ValueError
                if name not in archive.NameToInfo:
                    raise ValueError
            for entry in archive.infolist():
                if entry.comment in structures:
                    result.counts["copies"] += 1
                    result.counts["copy_bytes"] += entry.compress_size
        result.counts["archives"] += 1
        result.counts["archive_bytes"] += facts["size"]
    except (OSError, KeyError, ValueError, TypeError, zipfile.BadZipFile):
        result.issue("Invalid or incomplete analysis archive", path.stem)


def scan(actor, root, cluster, *, progress=None):
    if actor.get("role") != "admin" or actor.get("disabled") or actor.get("mcp_session"):
        raise PermissionError("Administrator access required.")
    root, cluster = Path(root).resolve(), Path(cluster).resolve()
    node_file = cluster / "node-id"
    node = node_file.read_text().strip() if node_file.is_file() else None
    result = Health()
    paths, required = _registered(root, node, result)
    _screens(root, required, result)
    structures = set()
    for i, (name, (digest, identifier)) in enumerate(paths.items()):
        if progress and i % 500 == 0:
            progress(i / len(paths) * .5, "Verifying structures and uploads")
        path = Path(name)
        try:
            if not path.is_file():
                result.issue("Missing file", identifier)
            elif files.checksum(path) != digest:
                result.issue("File checksum mismatch", identifier)
            elif path.parent.parent.name == "molecular_files":
                if digest.encode() in structures:
                    result.counts["duplicates"] += 1
                structures.add(digest.encode())
                result.counts["structures"] += 1
                result.counts["structure_bytes"] += path.stat().st_size
            else:
                result.counts["uploads"] += 1
        except OSError:
            result.issue("Unreadable file", identifier)
    unlinked = Counter()
    for path in (root / "molecular_files").glob("*/*"):
        if (str(path) not in paths and files.SHA.fullmatch(path.stem)
                and path.resolve() == path and path.is_file()):
            unlinked[path.stem] += 1
            result.counts["unlinked"] += 1
            result.counts["unlinked_bytes"] += path.stat().st_size
    if unlinked:
        with _reader(root / "molecular_library.sqlite3") as db:
            for digest, in db.execute("SELECT DISTINCT json_extract(context, '$.structure_digest') "
                                      "FROM molecule_observations"):
                result.counts["observation_matches"] += unlinked[digest]
    archives = {p: {} for p in (root / "analysis_files").glob("*/*.zip")}
    for (owner, key), members in required.items():
        try:
            path = files.location(root, owner, key)
            if path in archives:
                archives[path] = members
            else:
                result.issue("Missing analysis archive", key)
        except (TypeError, ValueError):
            result.issue("Invalid analysis reference", key)
    for i, (path, members) in enumerate(archives.items()):
        if progress:
            progress(.5 + .5 * i / len(archives), "Verifying analysis archives")
        _archive(path, members, structures, result)
    for directory in ("analysis_files", "screening"):
        result.counts["partial"] += sum(1 for _ in (root / directory).rglob("*.partial"))
    replica = cluster / "replication.sqlite3"
    if replica.is_file():
        try:
            with _reader(replica) as conn:
                result.counts["conflicts"] = conn.execute("SELECT count(*) FROM conflicts").fetchone()[0]
        except sqlite3.Error:
            result.issue("Sync conflict count unavailable", "Local replication database")
    return result
