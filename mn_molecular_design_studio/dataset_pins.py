"""Local dataset shortcuts. Only the current authorized catalog supplies labels and IDs."""
from __future__ import annotations

import hashlib
import json

from mn_molecular_design_studio.cluster import config


def _directory(database, user):
    scope = json.dumps([user["id"], str(database.path.resolve())]).encode()
    return config.home() / "dataset-pins" / hashlib.sha256(scope).hexdigest()


def _marker(group_id):
    return hashlib.sha256(group_id.encode()).hexdigest()


def with_pins(database, user, groups):
    """Decorate existing rows without retrieving inaccessible or removed datasets."""
    try:
        markers = {path.name for path in _directory(database, user).iterdir()}
    except OSError:
        markers = set()
    return [{**group, "pinned": bool(markers) and _marker(group["id"]) in markers} for group in groups]


def set_pinned(database, user, group_id, pinned):
    database.group(group_id, user)
    path = _directory(database, user) / _marker(group_id)
    # Independent empty markers keep concurrent edits to other pins intact.
    if pinned:
        path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        path.touch(mode=0o600)
    else:
        path.unlink(missing_ok=True)
