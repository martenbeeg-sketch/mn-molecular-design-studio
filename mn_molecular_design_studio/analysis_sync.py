"""Resumable authenticated exchange of verified, producer-owned analysis bundles."""
from __future__ import annotations

from contextlib import closing
import json
import logging
import os
import shutil
import sqlite3
import time

from . import analysis_files as files
from .cluster import config, transport
from .runtime import app_home
from .screening_sync import _allowed

FEATURE = "library-analysis-files.v1"
CHUNK = 8 * 1024**2
_LOG = logging.getLogger(__name__)


def inventory(actor):
    node = config.identity()
    items = []
    if _allowed(actor):
        folder = app_home() / "database/analysis_files" / files.key(node)
        for path in sorted(folder.glob("*.zip")):
            if files.SHA.fullmatch(path.stem) and not path.is_symlink():
                info = files.receipt(path)
                if info:
                    items.append(info)
    return {"node": node, "items": items}


def chunk(actor, identifier, digest, offset):
    if not _allowed(actor):
        raise PermissionError("Database sharing is disabled")
    path = files.location(app_home() / "database", config.identity(), identifier)
    info = files.receipt(path)
    if (path.is_symlink() or not info or digest != info["sha256"]
            or not 0 <= offset < info["size"] or offset % CHUNK):
        raise ValueError("Invalid analysis file request")
    with path.open("rb") as stream:
        stream.seek(offset)
        return stream.read(CHUNK)


def pull(root, node, info, fetch, deadline):
    identifier, size, digest = info["id"], info["size"], info["sha256"]
    path = files.location(root, node, identifier)
    if (not files.SHA.fullmatch(digest) or type(size) is not int or not 0 < size <= 64 * 1024**3
            or type(info["count"]) is not int or not 0 < info["count"] <= 10_000_000):
        raise ValueError("Invalid analysis file inventory")
    if files.receipt(path) == info:
        return True
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    partial = path.with_suffix("." + digest + ".partial")
    offset = partial.stat().st_size if partial.exists() else 0
    if offset > size or (offset != size and offset % CHUNK):
        partial.unlink()
        offset = 0
    if shutil.disk_usage(path.parent).free < size - offset + CHUNK:
        raise OSError("Insufficient space for retained analysis")
    with partial.open("ab") as stream:
        os.chmod(partial, 0o600)
        while offset < size:
            if time.monotonic() >= deadline:
                return False
            data = fetch(f"/peer/analysis-files/{identifier}/{digest}/{offset}")
            if not isinstance(data, bytes) or len(data) != min(CHUNK, size - offset):
                raise ValueError("Incomplete analysis file transfer")
            stream.write(data)
            offset += len(data)
    if files.checksum(partial) != digest:
        partial.unlink()
        raise ValueError("Analysis file digest mismatch")
    files.install(path, partial, info)
    return True


def _registered(root, node, campaigns):
    """Do not accept unrelated files just because a peer advertises them."""
    from . import scope_reports

    keys = {files.screen_key(item, facts) for item, facts in campaigns}
    for item, facts in campaigns:
        source_key, reports_key = scope_reports.keys(item, facts)
        if item.peer == node:
            keys.add(source_key)
        keys.add(reports_key)
    library = root / "molecular_library.sqlite3"
    if library.is_file():
        with closing(sqlite3.connect(library.resolve().as_uri() + "?mode=ro", uri=True)) as db:
            keys.update(r[0] for r in db.execute("""
                SELECT json_extract(context, '$.native_report')
                FROM molecule_observations WHERE namespace='native_ligand_interactions'
                AND json_extract(context, '$._replica_node')=?
                AND json_type(context, '$.native_report')='text'""", (node,)))
            keys.update(r[0] for r in db.execute("""
                SELECT DISTINCT json_extract(context, '$.campaign_evidence.bundle')
                FROM molecule_observations WHERE run_id GLOB 'mnligand-*'
                AND json_extract(context,'$._replica_node')=?
                AND json_extract(context,'$.campaign_evidence.node')=?
                AND json_type(context,'$.campaign_evidence.bundle')='text'""", (node, node)))
            rows = db.execute("SELECT context FROM molecule_observations WHERE namespace LIKE 'md.%' "
                              "AND json_extract(context, '$._replica_node')=?", (node,))
            for row in rows:
                ctx = json.loads(row[0])
                if ctx.get("source_task_group") and ctx.get("source_run_id"):
                    revision = ctx.get("analysis_revision") or ctx.get("study_manifest_sha256")
                    keys.add(files.md_key(ctx["source_task_group"], ctx["source_run_id"], revision))
    return keys


def sync_peer(peer, seconds=5):
    node = peer["id"]
    if not _allowed(node):
        return
    root = app_home() / "database"
    # Each workstation may have produced part of another node's screen.
    # Retry only registered rows that passed this machine's catalog checks.
    from . import screening_index
    ready, _, evidence = screening_index.campaigns(root, {"role": "admin"}, {})
    for item, facts in ready + evidence:
        screening_index._retain(item, facts)
    response = transport.node_request("/peer/analysis-files", base_url=peer["url"], timeout=12)
    if response["node"] != node or not isinstance(response["items"], list):
        raise ValueError("Analysis file source mismatch")

    def fetch(path):
        return transport.node_request(path, base_url=peer["url"], raw=True, timeout=30)

    deadline = time.monotonic() + seconds
    authorized = None
    for info in response["items"]:
        try:
            if files.receipt(files.location(root, node, info["id"])) == info:
                continue
            if authorized is None:
                authorized = _registered(root, node, ready + evidence)
            if info["id"] not in authorized:
                continue
            if not pull(root, node, info, fetch, deadline):
                break
        except (ValueError, KeyError, TypeError, OSError):
            _LOG.exception("Cannot retain analysis bundle from %s", node)
