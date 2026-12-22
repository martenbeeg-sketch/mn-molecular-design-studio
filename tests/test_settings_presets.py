"""Settings shows the menus backed by Studio's real catalog and assignment rules."""

from copy import deepcopy

from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import preset_manager_ui as manager, tool_levels, tool_presets_ui as ui
from mn_molecular_design_studio.cluster import tool_presets as presets
from test_api_integrations import api_data


def test_directory_counts_follow_tile_and_node_visibility_in_each_view():
    inventory = ui._inventory()
    doc = presets.initial()
    before = deepcopy(doc)
    rows = list(manager.directory(doc, inventory, "unidock"))
    assert any(key == "docking" for key, *_ in rows)
    for key, title, audience, counts in manager.directory(doc, inventory):
        assert audience == "Public"
        for level in tool_levels.VIEWS:
            menu = tool_levels.view(doc, key, level, {"role": "user", "id": "test"}, inventory)
            assert counts[tool_levels.view_name(level)] == (len(menu["tiles"]), len(menu["nodes"]))
    assert before == doc


def test_preview_respects_personal_tiles_and_linked_nodes_without_exposing_other_presets(api_data):
    user, other, admin = api_data["student"], api_data["other"], api_data["admin"]
    inventory = ui._inventory()
    key = "custom-" + "7" * 32
    tile = "ligand.docking.unidock_pro"
    entry = dict(name="Course", tiles=[tile], nodes=[], enabled=True, assigned_only=True)
    doc = presets.save(admin, "0@", key, entry)
    doc = presets.assign(admin, presets.revision(doc), user["id"], dict(
        presets=[key], start=key, overrides={}, level="Beginner", tools=dict(tiles=[tile], nodes=[])))
    doc = presets.save_categories(admin, presets.revision(doc), ["tile:" + tile], "Teaching")
    assert key not in presets.choices_for(doc, other)
    assert list(manager.directory(doc, inventory, "Course"))[-1][2:] == (
        "Assignment only", {"Compact": (1, 1), "Full": (1, 1)})
    menu = tool_levels.view(doc, key, tool_levels.BASIC, user, inventory)
    rows = list(manager.preview_rows(inventory, doc, menu))
    assert {row["Type"] for row in rows} == {"Tool", "Node"}
    assert all(row["Linked items"] == "Uni-Dock Pro" and row["Category"] == "Teaching" for row in rows)
    assert presets.read() == doc


def test_preset_manager_admin_guard_preview_and_draft_switching(api_data):
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio import preset_manager_ui as m
m.render(st.session_state["actor"], catalog=lambda: st.write("Local catalog"))
""", default_timeout=20)
    app.session_state["actor"] = api_data["student"]
    app.run()
    assert not app.exception and not app.selectbox and not app.button
    app.session_state["actor"] = api_data["admin"]
    app.run()
    app.button(key="preset-directory-copy-docking").click().run()
    assert app.selectbox(key="preset-settings-source").value == "docking"
    assert next(x for x in app.selectbox if x.label == "Visibility").value == "Assignment only"
    app.text_input[0].set_value("My new menu").run()
    assert app.selectbox(key="preset-settings-edit").disabled
    next(b for b in app.button if b.label == "Discard edits").click().run()
    next(b for b in app.button if b.label == "All presets").click().run()
    assert not app.exception and app.button(key="preset-directory-new")
    assert presets.read() == presets.initial()
