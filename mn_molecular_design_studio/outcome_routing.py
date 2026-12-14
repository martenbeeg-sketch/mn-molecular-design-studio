"""Private, read-only reporting branches attached to a pipeline's stable ID.

These nodes consume recorded step statuses. They are never submitted to a worker.
"""
from __future__ import annotations

import fcntl
import hashlib
import json
import math
import re
import uuid
from collections import defaultdict

from mn_molecular_design_studio.cluster.config import atomic_json
from mn_molecular_design_studio.runtime import app_home

PORTS = {"all": ("out",), "step": ("out",), "if": ("then", "else"),
         "while": ("matched", "remaining"), "report": ()}
PREDICATES = {
    "attention": "Needs review",
    "success": "Completed or cached",
    "failed": "Failed",
    "blocked": "Blocked",
    "waiting": "Waiting or running",
    "unknown": "No recorded status",
}
MAX_NODES = 40


def _identifier(value):
    return isinstance(value, str) and re.fullmatch(r"[a-zA-Z0-9_-]{1,100}", value)


def validate(flow, step_ids=None):
    if not isinstance(flow, dict) or set(flow) != {"nodes", "edges"}:
        raise ValueError("Invalid decision graph.")
    nodes, edges = flow["nodes"], flow["edges"]
    if (not isinstance(nodes, list) or not isinstance(edges, list)
            or len(nodes) > MAX_NODES or len(edges) > MAX_NODES * 2):
        raise ValueError(f"Use at most {MAX_NODES} reporting nodes.")
    seen, inputs, outputs = {}, set(), {}
    for node in nodes:
        if not isinstance(node, dict) or not _identifier(node.get("id")) or node["id"] in seen:
            raise ValueError("Each reporting node needs its own ID.")
        kind = node.get("kind")
        if not isinstance(kind, str) or kind not in PORTS:
            raise ValueError("Unknown reporting node.")
        fields = {"id", "kind", "x", "y"}
        for axis in ("x", "y"):
            coordinate = node.get(axis)
            if type(coordinate) not in (int, float) or not -1e6 <= coordinate <= 1e6 or not math.isfinite(coordinate):
                raise ValueError("Invalid decision position.")
        if kind == "step":
            fields.add("step")
            if not _identifier(node.get("step")) or (step_ids is not None and node["step"] not in step_ids):
                raise ValueError("Select an existing pipeline step as the outcome source.")
        if kind in {"if", "while"}:
            fields.add("test")
            if not isinstance(node.get("test"), str) or node["test"] not in PREDICATES:
                raise ValueError("Select an outcome test.")
        if kind == "while":
            fields.add("limit")
            if type(node.get("limit")) is not int or not 1 <= node["limit"] <= 100:
                raise ValueError("While needs a limit between 1 and 100 steps.")
        if kind == "report":
            fields.add("label")
            if not isinstance(node.get("label"), str) or not node["label"].strip() or len(node["label"]) > 60:
                raise ValueError("Name each report using up to 60 characters.")
        if set(node) != fields:
            raise ValueError("Unknown reporting settings.")
        seen[node["id"]] = node
    for edge in edges:
        if (not isinstance(edge, dict) or set(edge) != {"source", "port", "target"}
                or not all(_identifier(value) for value in edge.values())):
            raise ValueError("Invalid decision connection.")
        source, port, target = edge["source"], edge["port"], edge["target"]
        if (source not in seen or target not in seen or port not in PORTS[seen[source]["kind"]]
                or seen[target]["kind"] in {"all", "step"}):
            raise ValueError("Connect an outcome to a decision or a report.")
        if (source, port) in outputs:
            raise ValueError("Use one connection per output.")
        inputs.add(target)
        outputs[source, port] = target
    active, visited = set(), set()

    def visit(identifier):
        if identifier in active:
            raise ValueError("Circular wires are unsupported. Use a bounded While node.")
        if identifier in visited:
            return
        active.add(identifier)
        for port in PORTS[seen[identifier]["kind"]]:
            if (identifier, port) not in outputs:
                raise ValueError(f"Connect the {port.title()} output to a decision or report.")
            visit(outputs[identifier, port])
        visited.add(identifier)
        active.remove(identifier)

    for identifier, node in seen.items():
        visit(identifier)
        if node["kind"] not in {"all", "step"} and identifier not in inputs:
            raise ValueError("Connect each decision and report to an outcome source.")
    if nodes and sum(node["kind"] in {"step", "all"} for node in nodes) != 1:
        raise ValueError("Use one source per pipeline. Choose All outcomes to review every step.")
    return seen, outputs


def _matches(test, row):
    status = str(row.get("status") or "unknown").lower()
    return {
        "attention": row["attention"],
        "success": status in {"completed", "cached", "succeeded"} and not row["attention"],
        "failed": status in {"failed", "error"},
        "blocked": status == "blocked",
        "waiting": status in {"queued", "pending", "running", "waiting"},
        "unknown": status in {"unknown", "not_run", "not_started"},
    }[test]


def evaluate(flow, rows):
    """Stable partition for If. While consumes the leading matching rows once, in recorded order."""
    nodes, wires = validate(flow)
    if not nodes:
        return []
    source = next(node for node in nodes.values() if node["kind"] in {"step", "all"})
    if source["kind"] == "step":
        rows = [row for row in rows if row["id"] == source["step"]]
        if not rows:
            raise ValueError("The chosen source step is missing from this run.")
    counts = defaultdict(int)
    routed = []
    for row in rows:
        path = []
        current = source
        while current["kind"] != "report":
            kind, identifier = current["kind"], current["id"]
            port = "out"
            if kind == "if":
                port = "then" if _matches(current["test"], row) else "else"
            if kind == "while":
                count = counts[identifier]
                if count < current["limit"] and _matches(current["test"], row):
                    counts[identifier] += 1
                    port = "matched"
                else:
                    counts[identifier] = current["limit"]
                    port = "remaining"
            if kind in {"if", "while"}:
                path.append(f"{kind.title()} {PREDICATES[current['test']]} → {port.title()}")
            current = nodes[wires[identifier, port]]
        routed.append({"Report": current["label"], "Step": row["label"], "Status": row["status"],
                       "Route": " · ".join(path), "Step ID": row["id"]})
    return routed


def _path(owner, pipeline_id):
    if not owner or not _identifier(pipeline_id):
        raise ValueError("Choose a saved pipeline.")
    scope = hashlib.sha256(json.dumps([str(owner), pipeline_id]).encode()).hexdigest()
    return app_home() / "outcome-routing" / (scope + ".json")


def load(owner, pipeline_id):
    path = _path(owner, pipeline_id)
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return {"schema": 1, "revision": None, "flow": {"nodes": [], "edges": []}}
    if not isinstance(data, dict) or data.get("schema") != 1 or not _identifier(data.get("revision")):
        raise ValueError("Unsupported or damaged decision graph.")
    validate(data.get("flow"))
    return data


def save(owner, pipeline_id, flow, step_ids, expected_revision):
    path = _path(owner, pipeline_id)
    validate(flow, step_ids)
    path.parent.mkdir(parents=True, mode=0o700, exist_ok=True)
    with path.with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if load(owner, pipeline_id)["revision"] != expected_revision:
            raise ValueError("Decisions changed in another tab. Reopen this pipeline before saving.")
        saved = {"schema": 1, "flow": flow, "revision": uuid.uuid4().hex}
        atomic_json(path, saved)
        return saved
