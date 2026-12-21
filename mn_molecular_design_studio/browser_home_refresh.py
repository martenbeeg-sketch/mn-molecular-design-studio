"""Refresh the private Home index off the UI thread while Studio is open."""
from __future__ import annotations

from collections import OrderedDict
from contextlib import closing
import logging
import os
from pathlib import Path
import sqlite3
import threading

from . import browser_revision

_LOG = logging.getLogger(__name__)
_GUARD = threading.Lock()
_READY = OrderedDict()


def _refresh(root, user, projects, key, revision):
    from . import browser_home_index
    from .data_browser import ReadOnlyLibrary
    from .database_browser_cache import BrowserCache

    database = ReadOnlyLibrary(root)
    cache = BrowserCache(database.path)
    try:
        browser_home_index.open_home(cache, database, user, projects)
        if browser_home_index._path(database, user).is_file():
            _READY[key] = revision
            _READY.move_to_end(key)
            while len(_READY) > 16:
                _READY.popitem(last=False)
    finally:
        cache.close()


def schedule(user, projects):
    """One bounded worker per UI process. A busy tick can wait for the next one."""
    from .runtime import app_home

    if not user.get("id") or user.get("disabled"):
        return
    configured = os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip()
    root = Path(configured) if configured else app_home() / "database"
    path = root / "molecular_library.sqlite3"
    if not path.is_file():
        return
    # Never carry a session token, request or Streamlit state into the worker.
    viewer = {k: user[k] for k in ("id", "role", "_cluster_project_ids") if k in user}
    labels = [{k: p[k] for k in ("id", "name", "name_aliases") if k in p} for p in projects]
    if not _GUARD.acquire(blocking=False):
        return

    def check():
        try:
            from .database_browser_cache import project_labels

            stat = path.stat()
            key = (root, viewer["id"], viewer.get("role"), tuple(sorted(viewer.get("_cluster_project_ids", ()))),
                   project_labels(labels))
            with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True, timeout=1)) as db:
                current = browser_revision.revision(db)
            stamp = (stat.st_dev, stat.st_ino, current)
            if current is not None and _READY.get(key) != stamp:
                _refresh(root, viewer, labels, key, stamp)
        except (OSError, sqlite3.Error, ValueError, KeyError, TypeError):
            _LOG.warning("Home index refresh deferred. The next visit will recheck the library.")
        finally:
            _GUARD.release()

    worker = threading.Thread(target=check, name="studio-home-index", daemon=True)
    try:
        worker.start()
    except RuntimeError:
        _GUARD.release()
        return
    return worker
