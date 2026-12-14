"""Refresh editable Studio modules only when their Python source changes."""
from __future__ import annotations

import importlib
from pathlib import Path
from threading import RLock
from types import ModuleType
from weakref import WeakKeyDictionary


_versions = WeakKeyDictionary()
_lock = RLock()


def reload_on_change(module: ModuleType) -> ModuleType:
    """Avoid recreating classes, registries and caches on every Streamlit interaction."""
    path = getattr(module, "__file__", None)
    if not path:
        return module
    with _lock:
        try:
            stat = Path(path).stat()
        except OSError:
            return module
        version = (stat.st_ino, stat.st_mtime_ns, stat.st_size)
        if _versions.get(module, version) != version:
            module = importlib.reload(module)
        _versions[module] = version
    return module
