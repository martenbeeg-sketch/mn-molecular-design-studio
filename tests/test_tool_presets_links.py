"""Exercise catalog visibility and labels with inert test data and registry metadata only."""
from __future__ import annotations

from copy import deepcopy

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import tool_levels, tool_links, tool_presets_ui as ui
from mn_molecular_design_studio.cluster import config, tool_presets as prefs

ADMIN = {"role": "admin", "id": "test-admin"}
MEMBERS = ["tile:first", "node:shared"]


@pytest.fixture(autouse=True)
def workspace(tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(tmp_path / "app"))


@pytest.fixture
def library():
    tiles = {k: {"title": "Sample", "tags": {"functions": ["Basics"]}, "workflow_ids": [], "key": k}
             for k in ("first", "second", "single")}
    nodes = {k: {"label": k.title(), "category": "Misc"} for k in ("pair", "shared", "solo")}
    modes = {"first": ["pair", "shared", "pair", "invisible"], "second": ["shared"], "single": []}
    return tool_links.catalog(tiles, nodes, lambda row: [{"pipeline_operations": modes[row["key"]]}])


def test_groups_are_bidirectional_but_never_turn_other_tiles_on(library):
    tiles, nodes = library
    assert tiles["first"]["node_ids"] == ["pair", "shared"]
    assert nodes["shared"]["tile_ids"] == ["first", "second"]
    assert tiles["first"]["display_title"] != tiles["second"]["display_title"]
    groups = list(tool_links.category_rows(tiles, nodes, {}))
    assert len(groups) == 3
    assert set(groups[0]["members"]) == {"tile:first", "tile:second", "node:pair", "node:shared"}
    assert groups[1]["members"] == ["tile:single"] and groups[2]["members"] == ["node:solo"]
    old = {"tiles": ["second"], "nodes": [], "name": "Menu", "enabled": True}
    doc = dict(prefs.initial(), overrides={"analysis": old})
    view = tool_levels.view(doc, "analysis", "Beginner", ADMIN, (tiles, nodes, {}))
    assert view["nodes"] == ["shared"] and view["tiles"] == ["second"]
    assert old["nodes"] == []


def test_removing_a_tile_restores_independent_choices_and_preserves_a_shared_node(library):
    tiles, nodes = library
    required = tool_links.required(tiles, {"first": "Intermediate", "second": "Beginner"})
    assert required == {"pair": "Intermediate", "shared": "Beginner"}
    independent = {"pair": "Advanced", "solo": "Beginner"}
    chosen, fallbacks = tool_links.merge_nodes(independent, required)
    assert chosen == {**required, "solo": "Beginner"}
    assert fallbacks == {"shared": "Hidden", "pair": "Advanced"}
    entry = {"tiles": ["first", "second"], "nodes": list(chosen), "name": "Sample", "enabled": True,
             "levels": {"tiles": {"first": "Intermediate", "second": "Beginner"},
                        "nodes": chosen, "decisions": prefs.DECISIONS}, "node_fallbacks": fallbacks}
    prefs.save(ADMIN, "0@", "analysis", entry)
    saved = prefs.read()["overrides"]["analysis"]
    manual = tool_links.independent(saved, nodes)
    assert manual == independent
    remaining, _ = tool_links.merge_nodes(manual, tool_links.required(tiles, {"first": "Intermediate"}))
    assert remaining == {"pair": "Intermediate", "shared": "Intermediate", "solo": "Beginner"}
    assert tool_links.merge_nodes(manual, {}) == (independent, {})
    assert tool_links.independent(saved, {}) == chosen


def test_move_restore_and_remove_when_the_same_tile_has_different_nodes_on_a_peer():
    def inventory(ops):
        tiles = {"tile": {"title": "Title", "tags": {"functions": ["Basics"]}, "workflow_ids": []}}
        nodes = {op: {"label": op, "category": "Misc"} for op in ops}
        return tool_links.catalog(tiles, nodes, lambda row: [{"pipeline_operations": ops}])

    here = inventory(["one", "two"])
    peer = inventory(["other"])
    group = next(tool_links.category_rows(*here, {}))
    doc = prefs.save_categories(ADMIN, "0@", group["anchors"], "Review")
    assert doc["categories"] == {"tile:tile": "Review"}
    assert tool_links.categories(*peer, doc["categories"])["node:other"] == "Review"
    remote_group = next(tool_links.category_rows(*peer, doc["categories"]))
    doc = prefs.save_categories(ADMIN, prefs.revision(doc), remote_group["anchors"], None)
    assert set(tool_links.categories(*here, doc.get("categories", {})).values()) == {"Basics"}

    entry = {"tiles": ["tile"], "nodes": ["one", "two"], "enabled": True, "name": "Sample",
             "node_fallbacks": {"one": "Hidden", "two": "Advanced"}}
    doc = prefs.save(ADMIN, prefs.revision(doc), "analysis", entry)
    assert tool_levels.view(doc, "analysis", "Beginner", ADMIN, (*peer, {}))["nodes"] == ["other"]
    # A peer keeps unknown IDs in storage after removing the tile. The local view
    # should show only the independent tick at its original level.
    doc = prefs.save(ADMIN, prefs.revision(doc), "analysis", dict(entry, tiles=[]))
    assert not tool_levels.view(doc, "analysis", "Beginner", ADMIN, (*here, {}))["nodes"]
    assert tool_levels.view(doc, "analysis", "Advanced", ADMIN, (*here, {}))["nodes"] == ["two"]


def test_every_registered_tile_is_covered_and_no_internal_node_promoted():
    tiles, nodes, defaults = ui._inventory()
    for key, row in tiles.items():
        assert row["node_ids"], key
        for op in row["node_ids"]:
            assert not nodes[op].get("hidden") and key in nodes[op]["tile_ids"]
    labels = tool_links.categories(tiles, nodes, {})
    for key in defaults:
        for level in prefs.LEVELS:
            view = tool_levels.view(prefs.initial(), key, level, ADMIN, (tiles, nodes, defaults))
            for tile in view["tiles"]:
                for op in tiles[tile]["node_ids"]:
                    assert op in view["nodes"]
                    assert labels["node:" + op] == labels["tile:" + tile]


def test_category_changes_are_atomic_and_do_not_leak_hidden_tiles(library, monkeypatch):
    tiles, nodes = library
    monkeypatch.setattr(ui, "_inventory", lambda: (tiles, nodes, {}))
    raw = deepcopy((tiles, nodes))
    group = next(tool_links.category_rows(tiles, nodes, {}))
    doc = prefs.save_categories(ADMIN, "0@", group["anchors"], "Studio review")
    assert prefs.read()["overrides"] == {}
    preset = {"tiles": ["second"], "nodes": ["shared"]}
    shown, _ = ui.tile_rows(preset)
    display = ui.canvas_rows(nodes, preset)
    assert len(shown) == 1 and shown[0]["node_labels"] == ["Shared"]
    assert shown[0]["category"] == display["shared"]["category"] == "Studio review"
    assert display["shared"]["tile_labels"] == [tiles["second"]["display_title"]]
    assert not display["pair"]["tile_labels"] and display["solo"]["category"] == "Misc"
    assert raw == (tiles, nodes)
    with pytest.raises(ValueError, match="administrator"):
        prefs.save_categories(ADMIN, "0@", group["anchors"], None)
    prefs.save_categories(ADMIN, prefs.revision(doc), group["anchors"], None)
    assert "categories" not in prefs.read()
    assert ui.canvas_rows(nodes, None)["shared"]["category"] == "Basics"


@pytest.mark.parametrize("value", ["", " ", "a" * 65, "bad\nname", "<html>", {}, False, "[link](x)"])
def test_categories_reject_invalid_names_and_ids(value):
    with pytest.raises(ValueError):
        prefs.save_categories(ADMIN, "0@", MEMBERS, value)
    with pytest.raises(ValueError):
        prefs.save_categories(ADMIN, "0@", ["unknown:object"], "Sample")
    assert prefs.read() == prefs.initial()


def test_only_admins_can_move_and_receive_is_revision_checked(monkeypatch, tmp_path):
    for actor in (dict(ADMIN, role="user"), dict(ADMIN, disabled=True), dict(ADMIN, mcp_session=True)):
        with pytest.raises(PermissionError):
            prefs.save_categories(actor, "0@", MEMBERS, "Sample")
    author = config.identity()
    doc = prefs.save_categories(ADMIN, "0@", MEMBERS, "Sample")
    payload = {"node_id": author, **prefs.sync_response({"preset_revision": "0@"})}
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "second"))
    monkeypatch.setattr(config, "load", lambda: {"mode": "peer", "peers": [{"id": author}]})
    assert prefs.receive(payload) and prefs.read() == doc
    assert not prefs.receive(payload)
    invalid = dict(doc, version=doc["version"] + 1, categories={"node:shared": "<bad>"})
    assert not prefs.receive(dict(payload, tool_presets=invalid)) and prefs.read() == doc


def test_category_settings_admin_guard_and_stale_edit():
    script = """
import streamlit as st
from mn_molecular_design_studio import tool_presets_ui as ui
ui.category_settings({"id": "tester", "role": st.session_state.get("role", "user")})
"""
    app = AppTest.from_string(script, default_timeout=10).run()
    assert not app.exception and not app.get("bidi_component") and not app.button
    app.session_state["role"] = "admin"
    app.run()
    assert not app.exception and app.get("bidi_component") and app.button[0].disabled
    prefs.save_categories(ADMIN, "0@", MEMBERS, "Sample")
    app.run()
    assert app.warning and not app.get("bidi_component")
    app.button[0].click().run()
    assert not app.exception and app.get("bidi_component")
