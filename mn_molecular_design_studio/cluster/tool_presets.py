"""Shared discovery preferences. These settings are never execution permissions."""
from __future__ import annotations

import fcntl
import json
import logging
import re

from . import config

log = logging.getLogger(__name__)
BUILTINS = {
    "design": "Protein design",
    "prediction": "Structure prediction",
    "docking": "Docking",
    "screening": "Virtual screening",
    "dynamics": "Molecular dynamics",
    "ligands": "Ligand generation",
    "analysis": "Analysis & review",
}
ALL = "All tools"
LEVELS = ("Beginner", "Intermediate", "Advanced")
HIDDEN = "Hidden"
DECISIONS = {"report": "Beginner", "if": "Intermediate", "while": "Advanced"}


def minimums(entry):
    """Preserve selections saved before levels were introduced."""
    if "levels" in entry:
        return entry["levels"]
    return {**{field: dict.fromkeys(entry[field], LEVELS[0]) for field in ("tiles", "nodes")},
            "decisions": dict(DECISIONS)}


def _validate_levels(entry):
    levels = entry["levels"]
    if not isinstance(levels, dict) or set(levels) != {"tiles", "nodes", "decisions"}:
        raise ValueError("Choose minimum levels for tiles, nodes and decisions.")
    for field in ("tiles", "nodes"):
        values = levels[field]
        if (not isinstance(values, dict) or values.keys() != set(entry[field])
                or any(level not in LEVELS for level in values.values())):
            raise ValueError("Every selected tool and node needs a valid minimum level.")
    decisions = levels["decisions"]
    order = (*LEVELS, HIDDEN)
    if (not isinstance(decisions, dict) or decisions.keys() != DECISIONS.keys()
            or any(level not in order for level in decisions.values())):
        raise ValueError("Choose a minimum level for each decision control.")
    if any(order.index(decisions[k]) < order.index(decisions["report"]) for k in ("if", "while")):
        raise ValueError("Report must be available at the same or an earlier level than If / Else and While.")


def initial():
    return {"version": 0, "author": "", "default": "all", "overrides": {}}


def revision(doc):
    return f"{doc['version']}@{doc['author']}"


def choices(doc, *, include_hidden=False):
    names = {"all": ALL, **BUILTINS}
    for key, entry in doc["overrides"].items():
        if entry["enabled"] or include_hidden:
            names[key] = entry["name"]
        else:
            names.pop(key, None)
    return names


def _check_categories(values):
    if (not isinstance(values, dict) or len(values) > 2048
            or any(not isinstance(key, str) or not re.fullmatch(r"(?:tile|node):[a-zA-Z0-9_.-]{1,160}", key)
                   or not isinstance(name, str) or name.strip() != name
                   or not re.fullmatch(r"[\w &/()·.,+’'–-]{1,64}", name) or not any(c.isalnum() for c in name)
                   for key, name in values.items())):
        raise ValueError("Choose a valid category. Use a short name with letters or numbers, up to 64 characters.")


def _validate_tools(entry):
    for field in ("tiles", "nodes"):
        items = entry[field]
        if (not isinstance(items, list) or len(items) > 1024
                or any(not isinstance(i, str) or not re.fullmatch(r"[a-zA-Z0-9_.-]{1,160}", i) for i in items)
                or len(set(items)) != len(items)):
            raise ValueError("Invalid tool or node selection.")


def validate(doc):
    if (not isinstance(doc, dict) or set(doc) - {"assignments", "categories"} != set(initial())
            or type(doc["version"]) is not int or not 1 <= doc["version"] < 2**62
            or not isinstance(doc["author"], str) or not 1 <= len(doc["author"]) <= 128
            or not isinstance(doc["default"], str) or not isinstance(doc["overrides"], dict)
            or len(doc["overrides"]) > 64):
        raise ValueError("Invalid tool preset settings.")
    _check_categories(doc.get("categories", {}))
    for key, entry in doc["overrides"].items():
        if (not isinstance(key, str) or (key not in BUILTINS and not re.fullmatch(r"custom-[0-9a-f]{32}", key))
                or not isinstance(entry, dict) or set(entry) - {"levels", "assigned_only", "node_fallbacks"} != {"name", "enabled", "tiles", "nodes"}
                or type(entry.get("assigned_only", False)) is not bool
                or type(entry["enabled"]) is not bool):
            raise ValueError("Invalid tool preset.")
        name = entry["name"]
        if not isinstance(name, str) or not 1 <= len(name) <= 48 or name.strip() != name or not name.isprintable():
            raise ValueError("Use a preset name of 1 to 48 characters.")
        _validate_tools(entry)
        if "levels" in entry:
            _validate_levels(entry)
        fallbacks = entry.get("node_fallbacks", {})
        if (not isinstance(fallbacks, dict) or not fallbacks.keys() <= set(entry["nodes"])
                or any(level not in (*LEVELS, HIDDEN) for level in fallbacks.values())):
            raise ValueError("Check the independent levels for linked nodes.")
        if not entry["tiles"] and not entry["nodes"]:
            raise ValueError("Choose at least one tool or pipeline node.")
    names = choices(doc, include_hidden=True)
    if len(set(name.casefold() for name in names.values())) != len(names):
        raise ValueError("That name is already in use. Choose another preset name.")
    if doc["default"] not in choices(doc) or doc["overrides"].get(doc["default"], {}).get("assigned_only"):
        raise ValueError("The Studio default must be a public, visible preset.")
    assignments = doc.get("assignments", {})
    if not isinstance(assignments, dict):
        raise ValueError("Invalid user levels.")
    known = names.keys() - {"all"}
    for uid, assignment in assignments.items():
        if (not isinstance(uid, str) or not 1 <= len(uid) <= 128 or not uid.isprintable()
                or not isinstance(assignment, dict) or set(assignment) - {"tools"} != {"level", "overrides", "presets", "start"}
                or assignment["level"] not in LEVELS or not isinstance(assignment["overrides"], dict)
                or (assignment["start"] is not None and not isinstance(assignment["start"], str))
                or not assignment["overrides"].keys() <= known
                or any(level not in LEVELS for level in assignment["overrides"].values())):
            raise ValueError("Check the user, experience level and preset overrides.")
        if "tools" in assignment:
            tools = assignment["tools"]
            if not isinstance(tools, dict) or set(tools) != {"tiles", "nodes"}:
                raise ValueError("Check the student tool selection.")
            _validate_tools(tools)
        selected = assignment["presets"]
        if selected is not None and (not isinstance(selected, list)
                or any(not isinstance(key, str) or key not in known for key in selected)
                or len(set(selected)) != len(selected)
                or not assignment["overrides"].keys() <= set(selected)):
            raise ValueError("Choose valid presets for this account.")
        if assignment["start"] not in (None, "all") and assignment["start"] not in (
                selected if selected is not None else known):
            raise ValueError("The starting preset must be assigned to this account.")
    if len(json.dumps(doc)) > 512_000:
        raise ValueError("The tool preset list is too large.")
    return doc


def _path():
    return config.home() / "tool-presets.json"


def read():
    path = _path()
    try:
        raw = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        return initial()
    return validate(json.loads(raw))


def assignment_for(doc, actor):
    admin = actor.get("role") == "admin"
    if not admin and str(actor.get("id")) in doc.get("assignments", {}):
        return doc["assignments"][str(actor.get("id"))]
    return {"level": "Advanced" if admin else "Beginner", "overrides": {}, "presets": None, "start": None}


def choices_for(doc, actor):
    names = choices(doc)
    if actor.get("role") == "admin":
        return names
    selected = assignment_for(doc, actor)["presets"]
    if selected is None:
        return {key: name for key, name in names.items()
                if not doc["overrides"].get(key, {}).get("assigned_only")}
    return {key: name for key, name in names.items() if key == "all" or key in selected}


def _require_admin(actor):
    if (actor.get("role") != "admin" or not actor.get("id") or actor.get("disabled")
            or actor.get("mcp_session") or config.is_worker()):
        raise PermissionError("Only a Studio administrator on a peer or coordinator can edit shared presets.")


def assign(actor, expected_revision, user_id, assignment):
    """Update an existing user's display levels. No account or project grants change."""
    from mn_molecular_design_studio.auth import list_users

    _require_admin(actor)
    with _path().with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        doc = read()
        if expected_revision != revision(doc):
            raise ValueError("Another administrator changed the settings. Reload before saving.")
        if not any(str(u["id"]) == user_id and u["role"] == "user" for u in list_users()):
            raise ValueError("Select an existing non-admin account.")
        if assignment == assignment_for(initial(), {"id": user_id}):
            doc.get("assignments", {}).pop(user_id, None)
        else:
            doc.setdefault("assignments", {})[user_id] = assignment
        doc.update(version=doc["version"] + 1, author=config.identity())
        config.atomic_json(_path(), validate(doc))
    log.info("Administrator %s updated tool levels for account %s at %s", actor["id"], user_id, revision(doc))
    return doc


def save(actor, expected_revision, key, entry, *, make_default=False):
    """Update a single preset or restore its factory definition under the writer lock."""
    _require_admin(actor)
    with _path().with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        doc = read()
        if expected_revision != revision(doc):
            raise ValueError("Another administrator changed the presets. Reload before saving.")
        if entry is None:
            if key not in doc["overrides"]:
                raise ValueError("No saved changes to remove.")
            del doc["overrides"][key]
            if key not in BUILTINS:
                for assignment in doc.get("assignments", {}).values():
                    assignment["overrides"].pop(key, None)
                    if key in (assignment["presets"] or []):
                        assignment["presets"].remove(key)
                    if assignment["start"] == key:
                        assignment["start"] = None
        else:
            doc["overrides"][key] = entry
        if make_default:
            doc["default"] = key
        elif doc["default"] == key:
            doc["default"] = "all"
        doc.update(version=doc["version"] + 1, author=config.identity())
        config.atomic_json(_path(), validate(doc))
    log.info("Administrator %s updated tool preset %s at %s", actor["id"], key, revision(doc))
    return doc


def save_categories(actor, expected_revision, members, category):
    """Move a selection or restore its default labels in a single shared revision."""
    _require_admin(actor)
    if not members:
        raise ValueError("Tick at least one group to move.")
    _check_categories(dict.fromkeys(members, "Restore" if category is None else category))
    with _path().with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        doc = read()
        if expected_revision != revision(doc):
            raise ValueError("Another administrator changed the settings. Reload before saving.")
        values = doc.setdefault("categories", {})
        for key in members:
            if category is None:
                values.pop(key, None)
            else:
                values[key] = category
        if not values:
            doc.pop("categories")
        doc.update(version=doc["version"] + 1, author=config.identity())
        config.atomic_json(_path(), validate(doc))
    log.info("Administrator %s updated %d catalog labels at %s", actor["id"], len(members), revision(doc))
    return doc


def advertised_revision():
    try:
        return revision(read())
    except (OSError, ValueError, RecursionError):
        return "unavailable"


def sync_response(snapshot):
    """Only send settings to upgraded workstations with a different revision."""
    if "preset_revision" not in snapshot:
        return {}
    try:
        doc = read()
        if doc["version"] and revision(doc) != snapshot["preset_revision"]:
            return {"tool_presets": doc}
    except (OSError, ValueError, RecursionError):
        log.warning("Tool preset settings are unreadable. Skipping preset sync.")
    return {}


def receive(response):
    """Pull over the authenticated heartbeat. Bad UI preferences cannot stall a pulse."""
    if "tool_presets" not in response:
        return False
    try:
        doc = validate(response["tool_presets"])
        settings = config.load()
        if settings["mode"] == "peer":
            peers = {p["id"] for p in settings["peers"]}
            if response.get("node_id") not in peers or doc["author"] not in peers | {config.identity()}:
                raise PermissionError("Unknown tool preset authority.")
        elif settings["mode"] != "worker" or response.get("server_node_id") != doc["author"]:
            raise PermissionError("Unexpected tool preset authority.")
        with _path().with_suffix(".lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            current = read()
            if (doc["version"], doc["author"]) <= (current["version"], current["author"]):
                return False
            config.atomic_json(_path(), doc)
        log.info("Received tool preset revision %s", revision(doc))
        return True
    except (OSError, ValueError, TypeError, RecursionError, KeyError) as exc:
        log.warning("Could not sync tool presets: %s", exc)
        return False
