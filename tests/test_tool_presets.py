"""Inert tests of Studio's admin preferences and authenticated heartbeat exchange."""
from __future__ import annotations

import pytest

from mn_molecular_design_studio.cluster import config, tool_presets as prefs


ADMIN = {"id": "test-admin", "role": "admin"}
KEY = "custom-" + "a" * 32
ENTRY = {"name": "Intro course", "enabled": True, "tiles": ["tile.one"], "nodes": ["node-two"]}


@pytest.fixture(autouse=True)
def workspace(tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))


@pytest.mark.parametrize("actor", [
    {}, {"id": "s", "role": "user"}, dict(ADMIN, disabled=True), dict(ADMIN, mcp_session=True),
])
def test_admin_only(actor):
    with pytest.raises(PermissionError):
        prefs.save(actor, "0@", KEY, ENTRY)
    assert prefs.read() == prefs.initial()


def test_save_default_rename_hide_restore_and_delete():
    first = prefs.save(ADMIN, "0@", KEY, ENTRY, make_default=True)
    assert prefs.read() == first and first["default"] == KEY
    assert (config.home() / "tool-presets.json").stat().st_mode & 0o777 == 0o600
    with pytest.raises(ValueError, match="administrator"):
        prefs.save(ADMIN, "0@", KEY, None)
    assert first == prefs.read()
    second = prefs.save(ADMIN, prefs.revision(first), "analysis", dict(ENTRY, name="Review"))
    assert second["default"] == KEY
    assert prefs.choices(second)["analysis"] == "Review"
    third = prefs.save(ADMIN, prefs.revision(second), KEY, dict(ENTRY, enabled=False))
    assert third["default"] == "all" and KEY not in prefs.choices(third)
    assert prefs.choices(third, include_hidden=True)[KEY] == ENTRY["name"]
    fourth = prefs.save(ADMIN, prefs.revision(third), "analysis", None)
    assert prefs.choices(fourth)["analysis"] == prefs.BUILTINS["analysis"]
    final = prefs.save(ADMIN, prefs.revision(fourth), KEY, None)
    assert not final["overrides"] and final["version"] == 5


@pytest.mark.parametrize("change", [
    {"name": ""}, {"name": "test\nname"}, {"name": "all Tools"}, {"name": "ANALYSIS & REVIEW"},
    {"enabled": "true"}, {"nodes": [], "tiles": []}, {"nodes": ["x", "x"]},
    {"nodes": ["../path"]}, {"tiles": [None]}, {"name": "x" * 49}, {"role": "admin"},
])
def test_invalid_edits_never_reach_disk(change):
    with pytest.raises(ValueError):
        prefs.save(ADMIN, "0@", KEY, ENTRY | change)
    assert prefs.read() == prefs.initial()


def test_admin_cannot_redefine_all_tools_or_set_hidden_default():
    for key, entry in (("all", ENTRY), (KEY, dict(ENTRY, enabled=False))):
        with pytest.raises(ValueError):
            prefs.save(ADMIN, "0@", key, entry, make_default=True)
    assert prefs.read() == prefs.initial()


def test_presets_move_only_between_configured_peers_and_live_outside_access_policy(tmp_path, monkeypatch):
    author = config.identity()
    doc = prefs.save(ADMIN, "0@", KEY, ENTRY, make_default=True)
    assert prefs.sync_response({}) == {}
    assert prefs.sync_response({"preset_revision": prefs.advertised_revision()}) == {}
    payload = {"node_id": author, **prefs.sync_response({"preset_revision": "0@"})}
    assert payload["tool_presets"] == doc
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "peer"))
    assert not prefs.receive(payload)
    monkeypatch.setattr(config, "load", lambda: {"mode": "peer", "peers": [{"id": author}]})
    assert not prefs.receive(dict(payload, node_id="unknown"))
    assert not prefs.receive(dict(payload, tool_presets=dict(doc, author="unknown")))
    assert not prefs.receive(dict(payload, tool_presets=dict(doc, default="missing")))
    assert prefs.receive(payload) and prefs.read() == doc
    assert not prefs.receive(payload)
    next_doc = prefs.save(ADMIN, prefs.revision(doc), KEY, None)
    assert not prefs.receive(payload) and prefs.read() == next_doc
    assert not (config.home() / "workstation-access.json").exists()


def test_worker_pulls_from_coordinator_only(monkeypatch):
    monkeypatch.setattr(config, "load", lambda: {"mode": "worker"})
    doc = dict(prefs.initial(), version=1, author="server", overrides={KEY: ENTRY})
    with pytest.raises(PermissionError):
        prefs.save(ADMIN, "0@", KEY, ENTRY)
    assert not prefs.receive({"tool_presets": doc, "server_node_id": "other"})
    assert prefs.receive({"tool_presets": doc, "server_node_id": "server"})


def test_unreadable_preferences_never_break_heartbeat_or_overwrite_admin_file():
    path = config.home() / "tool-presets.json"
    path.write_text("not JSON")
    assert prefs.advertised_revision() == "unavailable"
    assert prefs.sync_response({"preset_revision": "0@"}) == {}
    with pytest.raises(ValueError):
        prefs.save(ADMIN, "0@", KEY, ENTRY)
    assert path.read_text() == "not JSON"


def student(level="Beginner", selected=None, start=None, **overrides):
    return {"level": level, "presets": selected, "overrides": overrides, "start": start}


@pytest.fixture
def accounts(monkeypatch):
    from mn_molecular_design_studio import auth
    rows = [ADMIN, {"id": "a", "role": "user"}, {"id": "b", "role": "user"}]
    monkeypatch.setattr(auth, "list_users", lambda: rows)
    return rows


def test_individual_assignments_require_an_admin_and_current_settings(accounts):
    _, a, b = accounts
    selected = student("Intermediate", ["analysis"], "analysis", analysis="Advanced")
    with pytest.raises(PermissionError):
        prefs.assign(b, "0@", "a", selected)
    for invalid in ("unknown", ADMIN["id"]):
        with pytest.raises(ValueError):
            prefs.assign(ADMIN, "0@", invalid, selected)
    doc = prefs.assign(ADMIN, "0@", "a", selected)
    assert prefs.assignment_for(doc, a) == selected
    assert prefs.assignment_for(doc, b) == student()
    assert prefs.choices_for(doc, a).keys() == {"all", "analysis"}
    assert "prediction" in prefs.choices_for(doc, b)
    with pytest.raises(ValueError, match="Reload"):
        prefs.assign(ADMIN, "0@", "b", selected)
    doc = prefs.assign(ADMIN, prefs.revision(doc), "b", student(selected=[]))
    assert prefs.choices_for(doc, b) == {"all": prefs.ALL}
    assert prefs.assignment_for(doc, a) == selected
    doc = prefs.assign(ADMIN, prefs.revision(doc), "b", student())
    assert "b" not in doc["assignments"]


@pytest.mark.parametrize("assignment", [
    student("Senior"), student(selected=["missing"]), student(selected=["analysis", "analysis"]),
    student(selected=[], start="prediction"), student(selected=[], prediction="Advanced"),
    student(analysis="Expert"), student(start={}), student(start="unknown"),
    student() | {"role": "admin"}, student(selected="all"),
    student() | {"tools": None}, student() | {"tools": {"tiles": []}},
    student() | {"tools": {"tiles": ["bad choice"], "nodes": []}},
    student() | {"tools": {"tiles": [], "nodes": ["target", "target"]}},
])
def test_invalid_assignments_rejected_atomically(accounts, assignment):
    with pytest.raises(ValueError):
        prefs.assign(ADMIN, "0@", "a", assignment)
    assert prefs.read() == prefs.initial()


def test_deleting_a_custom_preset_does_not_expand_a_students_menu(accounts):
    doc = prefs.save(ADMIN, "0@", KEY, ENTRY)
    doc = prefs.assign(ADMIN, prefs.revision(doc), "a", student(selected=[KEY], start=KEY, **{KEY:"Advanced"}))
    doc = prefs.save(ADMIN, prefs.revision(doc), KEY, dict(ENTRY, enabled=False))
    assert prefs.choices_for(doc, accounts[1]).keys() == {"all"}
    assert prefs.assignment_for(doc, accounts[1])["presets"] == [KEY]
    doc = prefs.save(ADMIN, prefs.revision(doc), KEY, None)
    assert prefs.assignment_for(doc, accounts[1]) == student(selected=[])


@pytest.mark.parametrize("field, bad", [
    ("tiles", {}), ("tiles", {"tile.one":"Hidden"}), ("nodes", {"node-two":"Unknown"}),
    ("nodes", {"node-two":"Beginner","extra":"Advanced"}), ("decisions", {}),
    ("decisions", dict(prefs.DECISIONS, report="Advanced")),
])
def test_minimum_level_contract(field, bad):
    limits = prefs.minimums(ENTRY)
    limits[field] = bad
    with pytest.raises(ValueError):
        prefs.save(ADMIN, "0@", KEY, dict(ENTRY, levels=limits))
    assert prefs.read() == prefs.initial()
