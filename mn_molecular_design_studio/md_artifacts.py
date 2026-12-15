"""Resolve and read MD result artifacts within their owning Results run."""
from __future__ import annotations

import json
from pathlib import Path, PurePosixPath
from typing import Any, Callable


OPENGBSA_SUMMARY_PATH = "artifacts/opengbsa/summary.json"
OPENGBSA_VIEW_PATH = "artifacts/opengbsa/structure_3d.html"


def run_root(run_dir: str | Path) -> Path:
    root = Path(run_dir).expanduser().resolve(strict=True)
    if not root.is_dir():
        raise ValueError("Results run path is not a directory.")
    return root


def safe_artifact_path(run_root: Path, relative_path: Any) -> Path:
    """Resolve a manifest path only when its target remains inside this run."""
    logical = safe_relative_parts(relative_path)
    path = (run_root / Path(*logical)).resolve(strict=True)
    try:
        path.relative_to(run_root)
    except ValueError as exc:
        raise ValueError("Artifact path resolves outside this Results run.") from exc
    if not path.is_file():
        raise ValueError("Artifact path does not name a file.")
    return path


def safe_relative_parts(relative_path: Any) -> tuple[str, ...]:
    value = str(relative_path or "")
    if not value or "\\" in value or "\x00" in value:
        raise ValueError("Artifact path is empty or malformed.")
    logical = PurePosixPath(value)
    if logical.is_absolute() or any(part in {"", ".", ".."} for part in logical.parts):
        raise ValueError("Artifact path must be a safe relative path.")
    return logical.parts


def read_json_artifact(run_root: Path, relative_path: Any, *, json_loader: Callable[[str, str], dict[str, Any] | None] | None = None, description: str = "JSON result") -> dict[str, Any]:
    safe_relative_parts(relative_path)
    if json_loader is not None:
        payload = json_loader(str(relative_path), description)
        if payload is None:
            raise ValueError(f"{description} is still loading or unavailable.")
        if not isinstance(payload, dict):
            raise ValueError(f"{description} JSON is not an object.")
        return payload
    path = safe_artifact_path(run_root, relative_path)
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, ValueError) as exc:
        raise ValueError(f"Could not read JSON result artifact: {relative_path}") from exc
    if not isinstance(payload, dict):
        raise ValueError(f"JSON result artifact is not an object: {relative_path}")
    return payload


def load_md_study_manifest(run_dir: str | Path | None = None, *, preloaded: dict[str, Any] | None = None, json_loader: Callable[[str, str], dict[str, Any] | None] | None = None) -> dict[str, Any] | None:
    """Read the normalized study manifest; missing manifests mean legacy mode."""
    if preloaded is not None:
        payload = preloaded
        if not isinstance(payload, dict) or payload.get("schema_version") != 1 or not isinstance(payload.get("studies"), list) or any(not isinstance(item, dict) for item in payload["studies"]):
            raise ValueError("Unsupported MD study manifest schema.")
        return payload
    if json_loader is not None:
        payload = json_loader("artifacts/md/study.json", "MD study manifest")
        if payload is None:
            return None
        if not isinstance(payload, dict) or payload.get("schema_version") != 1:
            raise ValueError("Unsupported MD study manifest schema.")
        if not isinstance(payload.get("studies"), list) or any(not isinstance(item, dict) for item in payload["studies"]):
            raise ValueError("MD study manifest must contain a list of study records.")
        return payload
    if run_dir is None:
        raise ValueError("A local Results path is required without preloaded manifest data.")
    root = run_root(run_dir)
    path = root / "artifacts" / "md" / "study.json"
    try:
        resolved = path.resolve(strict=True)
    except FileNotFoundError:
        return None
    try:
        resolved.relative_to(root)
    except ValueError as exc:
        raise ValueError("MD study manifest resolves outside this Results run.") from exc
    if not resolved.is_file():
        raise ValueError("MD study manifest is not a file.")
    try:
        payload = json.loads(resolved.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, ValueError) as exc:
        raise ValueError("Could not read MD study manifest JSON.") from exc
    if not isinstance(payload, dict) or payload.get("schema_version") != 1:
        raise ValueError("Unsupported MD study manifest schema.")
    studies = payload.get("studies")
    if not isinstance(studies, list) or any(not isinstance(item, dict) for item in studies):
        raise ValueError("MD study manifest must contain a list of study records.")
    return payload
