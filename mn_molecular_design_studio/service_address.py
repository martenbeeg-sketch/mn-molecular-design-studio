"""One origin format for workflow APIs and workstation connections."""

import re
from urllib.parse import urlsplit


def service_address(value):
    """Accept an HTTP(S) origin with an optional port, never a path or credentials."""
    invalid = ("Enter an HTTP API address such as http://127.0.0.1:8766 or https://studio.example.org. "
               "Use a host and an optional port from 1 to 65535. Leave out paths, credentials and query strings.")
    if not isinstance(value, str) or not value.isascii() or any(
            c.isspace() or not c.isprintable() or c in "@?#\\%" for c in value):
        raise ValueError(invalid)
    try:
        parts = urlsplit(value)
        port = parts.port
        host = parts.hostname
    except ValueError:
        raise ValueError(invalid) from None
    if (parts.scheme not in ("http", "https") or not host or parts.path not in ("", "/")
            or parts.netloc.endswith(":") or port == 0):
        raise ValueError(invalid)
    if ":" in host:
        if not re.fullmatch(r"\[[0-9a-fA-F:._]+\](?::[0-9]+)?", parts.netloc):
            raise ValueError(invalid)
        host = f"[{host}]"
    elif "[" in parts.netloc or len(host) > 254 or not all(
            re.fullmatch(r"[a-z0-9_](?:[a-z0-9_-]{0,61}[a-z0-9_])?", label)
            for label in host.removesuffix(".").split(".")):
        raise ValueError(invalid)
    return f"{parts.scheme}://{host}" + (f":{port}" if port is not None else "")
