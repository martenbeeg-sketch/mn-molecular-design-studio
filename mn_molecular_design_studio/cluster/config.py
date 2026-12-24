from __future__ import annotations

import json
import os
import re
import socket
import uuid
from pathlib import Path

from ..service_address import service_address


_DISPLAY_NAME_ALIASES = {
    "4032": "pc004032",
    "4033": "pc004033",
}


def display_name(value: object) -> str:
    """Return the consistent human-facing label for a workstation name."""
    name = str(value or "").strip()
    return _DISPLAY_NAME_ALIASES.get(name.casefold(), name)


def display_text(value: object) -> str:
    """Expand legacy workstation labels when they appear in human-facing text."""
    text = str(value or "")
    for old, new in _DISPLAY_NAME_ALIASES.items():
        text = re.sub(rf"(?<!\w){re.escape(old)}(?!\w)", new, text)
    return text


def home() -> Path:
    from mn_molecular_design_studio.workspace import _studio_home
    path = Path(os.environ.get("MDS_CLUSTER_HOME") or _studio_home() / "cluster").expanduser().resolve()
    path.mkdir(parents=True, exist_ok=True, mode=0o700)
    return path


def atomic_json(path: Path, payload: dict, *, compact=False) -> None:
    temporary = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
    try:
        with temporary.open("x", encoding="utf-8") as handle:
            os.chmod(temporary, 0o600)
            if compact:
                # Large, machine-read caches benefit from the single-pass JSON encoder.
                handle.write(json.dumps(payload, separators=(",", ":")))
            else:
                json.dump(payload, handle, indent=2)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def load(*, strict=False) -> dict:
    path = home() / "config.json"
    try:
        payload = json.loads(path.read_text())
        if not isinstance(payload, dict):
            raise ValueError()
    except FileNotFoundError:
        payload = {}
    except ValueError:
        if strict:
            raise ValueError("Check the workstation configuration file before saving.") from None
        payload = {}
    return {"mode": "disabled", "name": socket.gethostname(), "coordinator_url": "",
            "node_token": "", "default_placement": "local", "heartbeat_seconds": 15,
            "accept_jobs": True, "share_molecular_database": True, "peers": [], **payload}


def identity() -> str:
    path = home() / "node-id"
    try:
        return str(uuid.UUID(path.read_text().strip()))
    except FileNotFoundError:
        value = str(uuid.uuid4())
        try:
            fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        except FileExistsError:
            return identity()
        with os.fdopen(fd, "w") as handle:
            handle.write(value + "\n")
        return value


def validated(config: dict) -> dict:
    """Check a proposed connection before writing settings or issuing enrollment credentials."""
    config = dict(config)
    if config["mode"] not in {"disabled", "coordinator", "worker", "peer"}:
        raise ValueError("Choose standalone, peer, coordinator, or worker mode.")
    name = config["name"]
    if not isinstance(name, str) or not name.strip() or len(name) > 120 or not name.isprintable():
        raise ValueError("Enter a workstation name of up to 120 characters.")
    address = config.get("coordinator_url")
    if config["mode"] != "disabled" or address:
        address = service_address(address)
    if type(config["heartbeat_seconds"]) is not int or not 5 <= config["heartbeat_seconds"] <= 300:
        raise ValueError("The workstation heartbeat must be between 5 and 300 seconds.")
    if type(config["accept_jobs"]) is not bool:
        raise ValueError("Accept jobs must be enabled or disabled.")
    if type(config["share_molecular_database"]) is not bool:
        raise ValueError("Molecular Database sharing must be enabled or disabled.")
    if config["default_placement"] not in {"local", "auto"}:
        raise ValueError("Default placement must be local or auto.")
    peers = config.get("peers", [])
    if not isinstance(peers, list) or len(peers) > 100:
        raise ValueError("Enter at most 100 trusted peer addresses.")
    seen = set()
    addresses = set()
    normalized = []
    for peer in peers:
        try:
            identity = str(uuid.UUID(peer["id"]))
            url = service_address(peer["url"])
        except (ValueError, KeyError, TypeError, AttributeError):
            raise ValueError("Each peer needs a workstation ID and a valid HTTP API address.") from None
        if identity in seen or url in addresses:
            raise ValueError("Use each workstation ID and peer address only once.")
        seen.add(identity)
        addresses.add(url)
        normalized.append(dict(peer, id=identity, url=url))
    config["peers"] = normalized
    config["coordinator_url"] = address or ""
    return config


def save(changes: dict) -> dict:
    config = validated(load(strict=True) | changes)
    atomic_json(home() / "config.json", config)
    return config


def enabled() -> bool:
    return load()["mode"] != "disabled"


def is_worker() -> bool:
    return load()["mode"] == "worker"


def job_id(node_id: str, local_reference: str) -> str:
    return str(uuid.uuid5(uuid.UUID(node_id), local_reference))


def catalog_job_id(node_id, reference, metadata, marker):
    """Use the same job identity for publication and local selection lookup."""
    return (metadata.get("cluster_job_id") or marker.get("cluster_job_id")
            or metadata.get("cluster_submission_id") or marker.get("cluster_submission_id")
            or job_id(node_id, reference))


def artifact_uri(node_id: str, group: str, run_id: str, relative: str = "") -> str:
    return f"cluster://{node_id}/{group}/{run_id}" + ("/" + relative.lstrip("/") if relative else "")


def is_peer() -> bool:
    return load()["mode"] == "peer"
