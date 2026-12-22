"""Identify the loaded Studio code across the UI, API and Workshop bridge."""
from functools import cache
from pathlib import Path
import re

from .cluster.capabilities import code_revision


def _release_id(source: Path) -> str:
    if source.name != "source":
        return ""
    try:
        value = (source.parent / "REVISION").read_text().strip()
    except OSError:
        return ""
    return value if re.fullmatch("[0-9a-f]{40}", value) else ""


@cache
def release_info() -> dict[str, str]:
    # Hash the actual package once per process, independently of its release label.
    return {"studio_revision": _release_id(Path(__file__).resolve().parents[1]),
            "code_revision": code_revision()}


def release_label() -> str:
    info = release_info()
    revision = info["studio_revision"]
    return f"Release {revision[:12]}" if revision else f"Workspace build {info['code_revision'][:12]}"
