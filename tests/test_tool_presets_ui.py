"""Exercise views as ordinary users and admins without launching any workflow."""
from __future__ import annotations

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import tool_presets_ui as ui
from mn_molecular_design_studio.cluster import tool_presets as prefs

ADMIN = {"role": "admin", "id": "test-admin"}
CUSTOM = "custom-" + "c" * 32

SELECTOR = """
import streamlit as st
from mn_molecular_design_studio import tool_presets_ui as ui
st.session_state.setdefault("_molecular_database_user", {"id": "test-admin", "role": "admin"})
if st.toggle("Browse", value=True):
    st.session_state["selected"] = ui.selector()
    st.text_input("Search tools", key=ui.filter_key("query"))
    st.button("Clear filters", on_click=ui.clear_filters)
"""

SETTINGS = """
import streamlit as st
from mn_molecular_design_studio import tool_presets_ui as ui
ui.settings({"id": "test-admin", "role": st.session_state.get("role", "admin")})
"""


@pytest.fixture(autouse=True)
def workspace(tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(tmp_path / "app"))


def test_builtin_views_only_use_registered_tiles_and_visible_steps():
    tiles, nodes, defaults = ui._inventory()
    assert defaults.keys() == prefs.BUILTINS.keys()
    for entry in defaults.values():
        assert set() < set(entry["tiles"]) < tiles.keys()
        assert {"molecule_source", "run_source", "results"} <= set(entry["nodes"]) < nodes.keys()
        assert all(not nodes[key].get("hidden") for key in entry["nodes"])
    assert len({frozenset(e["tiles"]) for e in defaults.values()}) == len(defaults)
    prefs.validate(dict(prefs.initial(), overrides=defaults, version=1, author="test"))


def test_select_change_view_reset_search_and_keep_choice_when_navigating():
    app = AppTest.from_string(SELECTOR, default_timeout=10).run()
    assert not app.exception and app.session_state["selected"] is None
    app.text_input[0].set_value("unmatched").run()
    app.selectbox[0].set_value("analysis").run()
    assert not app.exception and app.session_state["selected"]["id"] == "analysis"
    assert app.text_input[0].value == ""
    app.text_input[0].set_value("search").run()
    app.button[0].click().run()
    assert app.text_input[0].value == ""
    app.toggle[0].set_value(False).run()
    app.toggle[0].set_value(True).run()
    assert app.selectbox[0].value == "analysis"
    app.selectbox[0].set_value("all").run()
    assert app.session_state["selected"] is None


def test_default_and_live_updates_keep_unavailable_ids_out_of_the_ui():
    entry = {"name": "Intro course", "enabled": True, "tiles": ["remote-only"],
             "nodes": ["results", "retired-kind"]}
    first = prefs.save(ADMIN, "0@", CUSTOM, entry, make_default=True)
    app = AppTest.from_string(SELECTOR, default_timeout=10).run()
    assert not app.exception and app.selectbox[0].value == CUSTOM
    view = app.session_state["selected"]
    assert view["nodes"] == ["results"] and not view["tiles"] and not view["workflows"]
    second = prefs.save(ADMIN, prefs.revision(first), CUSTOM,
                        dict(entry, name="New title", nodes=["filter"]), make_default=True)
    app.run()
    assert "New title" in app.selectbox[0].options
    assert app.session_state["selected"]["nodes"] == ["filter"]
    prefs.save(ADMIN, prefs.revision(second), CUSTOM, dict(entry, enabled=False))
    app.run()
    assert not app.exception and "Intro course" not in app.selectbox[0].options
    assert app.session_state["selected"] is None


def test_non_admin_has_no_edit_controls():
    app = AppTest.from_string(SETTINGS)
    app.session_state["role"] = "user"
    app.run()
    assert not app.exception and not app.selectbox and not app.button and not app.get("bidi_component")


def test_admin_create_copy_discard_and_remove():
    app = AppTest.from_string(SETTINGS, default_timeout=10).run()
    assert not app.exception
    assert [tab.label for tab in app.tabs] == ["Tool tiles", "Pipeline nodes", "Decision controls"]
    assert [widget.key.rsplit("-", 1)[-1] for widget in app.get("bidi_component")] == ["tiles", "nodes", "decisions"]
    app.selectbox(key="preset-settings-edit").set_value("new").run()
    app.selectbox(key="preset-settings-source").set_value("analysis").run()
    app.text_input[0].set_value("Draft").run()
    next(b for b in app.button if b.label == "Discard edits").click().run()
    assert app.text_input[0].value == "" and not prefs.read()["overrides"]
    app.text_input[0].set_value("Class B").run()
    next(b for b in app.button if b.label == "Save preset").click().run()
    assert not app.exception and app.success
    key, entry = next(iter(prefs.read()["overrides"].items()))
    assert entry["name"] == "Class B" and key.startswith("custom-")
    assert set(entry["nodes"]) == set(ui._inventory()[2]["analysis"]["nodes"])
    assert app.selectbox(key="preset-settings-edit").value == key
    next(b for b in app.button if b.label == "Confirm").click().run()
    assert not app.exception and not prefs.read()["overrides"]


def test_checklist_keeps_peer_choices_and_rejects_unknown_rows_and_invalid_indices():
    from mn_molecular_design_studio.preset_checklist import _apply_ticks

    options = {"one", "two", "three", "four", "five"}
    original = {"one": "Beginner", "two": "Advanced", "peer": "Intermediate"}
    edits = {"one": 3, "two": 0, "three": 1, "four": -1, "five": True, "other": 1, "peer": 3}
    assert _apply_ticks(options, original, edits) == {"two": "Beginner", "three": "Intermediate",
                                                       "peer": "Intermediate"}
    assert _apply_ticks(options, original, None) == original
    assert original["one"] == "Beginner"
    assert _apply_ticks(prefs.DECISIONS, prefs.DECISIONS, {"while": 3}, decisions=True) == {
        "report": "Beginner", "if": "Intermediate", "while": "Hidden"}


def test_unknown_peer_choices_retained_on_edit():
    entry = {"name": "Peer view", "enabled": True, "tiles": ["remote-only"], "nodes": ["results", "other"]}
    prefs.save(ADMIN, "0@", CUSTOM, entry)
    app = AppTest.from_string(SETTINGS, default_timeout=10).run()
    app.selectbox(key="preset-settings-edit").set_value(CUSTOM).run()
    assert any("unavailable here" in c.value for c in app.caption)
    next(b for b in app.button if b.label == "Save preset").click().run()
    assert not app.exception and prefs.read()["overrides"][CUSTOM] == dict(entry, levels=prefs.minimums(entry))


def test_studio_still_opens_when_preferences_are_damaged():
    prefs.config.home().joinpath("tool-presets.json").write_text("bad")
    app = AppTest.from_string(SELECTOR).run()
    assert app.warning and not app.exception and app.selectbox[0].value == "all"
    app = AppTest.from_string(SETTINGS).run()
    assert app.error and not app.button


def test_stale_admin_form_shows_unsaved_changes_until_explicit_reload():
    app = AppTest.from_string(SETTINGS, default_timeout=10).run()
    app.text_input[0].set_value("My unsaved draft").run()
    entry = {"name": "Peer view", "enabled": True, "tiles": [], "nodes": ["results"]}
    prefs.save(ADMIN, "0@", "design", entry)
    app.run()
    assert not app.exception and app.warning and app.text_input[0].value == "My unsaved draft"
    assert not any(b.label == "Save preset" for b in app.button)
    next(b for b in app.button if b.label == "Reload shared presets").click().run()
    assert not app.exception and app.text_input[0].value == "Peer view"


def test_tile_filter_does_not_mutate_shared_cache():
    all_rows, total = ui.tile_rows(None)
    row = all_rows[0]
    subset, same_total = ui.tile_rows({"tiles": [row["key"], "other-machine"]})
    assert total == same_total and subset == [row]
    row["discovery_category"] = "New"
    assert "discovery_category" not in ui.tile_rows(None)[0][0]


def test_every_preset_has_three_cumulative_levels_and_independent_decisions():
    from mn_molecular_design_studio import tool_levels

    inventory = ui._inventory()
    for key, entry in inventory[2].items():
        views = [tool_levels.view(prefs.initial(), key, level, ADMIN, inventory) for level in prefs.LEVELS]
        for field in ("tiles", "nodes"):
            assert set() < set(views[0][field]) < set(views[1][field]) < set(views[2][field]) == set(entry[field])
        assert [set(v["decisions"]) for v in views] == [{"report"}, {"report", "if"}, set(prefs.DECISIONS)]
        assert all({"results", "molecule_source", "run_source"} <= set(v["nodes"]) for v in views)


def test_user_scope_holds_at_advanced_and_all_tools_and_refreshes_open_sessions(monkeypatch):
    from mn_molecular_design_studio import auth, tool_levels

    user = {"role": "user", "id": "test"}
    monkeypatch.setattr(auth, "list_users", lambda: [user])
    assignment = {"presets": ["analysis"], "start": "analysis", "level": "Beginner",
                  "overrides": {"analysis": "Intermediate"}}
    first = prefs.assign(ADMIN, "0@", user["id"], assignment)
    with pytest.raises(ValueError):
        tool_levels.view(first, "design", "Advanced", user, ui._inventory())
    app = AppTest.from_string(SELECTOR, default_timeout=10)
    app.session_state["_molecular_database_user"] = user
    app.run()
    assert not app.exception and app.selectbox[0].options == ["All tools", "Analysis & review"]
    assert app.selectbox[0].value == "analysis" and app.selectbox[1].value == "Beginner"
    assert app.selectbox[1].options == ["Compact", "Full"]
    app.text_input[0].set_value("unmatched").run()
    app.selectbox[1].set_value("Advanced").run()
    assert app.text_input[0].value == ""
    advanced = app.session_state["selected"]
    app.selectbox[0].set_value("all").run()
    assert app.selectbox[1].value == "Beginner"
    app.selectbox[1].set_value("Advanced").run()
    for field in ("tiles", "nodes", "decisions"):
        assert app.session_state["selected"][field] == advanced[field]
    second = prefs.assign(ADMIN, prefs.revision(first), user["id"], dict(assignment, presets=[], start=None, overrides={}))
    app.run()
    assert not app.exception and app.selectbox[0].options == ["All tools"]
    assert all(not app.session_state["selected"][field] for field in ("tiles", "nodes", "decisions"))
    prefs.assign(ADMIN, prefs.revision(second), user["id"], dict(assignment, overrides={}))
    app.run()
    assert app.selectbox[0].value == "analysis" and app.selectbox[1].value == "Beginner"


def test_personal_level_is_local_and_isolated_across_users_and_presets():
    for uid, key, expected in (("x", "analysis", "Beginner"), ("x", "design", "Beginner"),
                               ("y", "analysis", "Beginner"), ("x", "analysis", "Advanced")):
        app = AppTest.from_string(SELECTOR, default_timeout=10)
        app.session_state["_molecular_database_user"] = {"role": "user", "id": uid}
        app.run()
        app.selectbox[0].set_value(key).run()
        assert not app.exception and app.selectbox[1].value == expected
        app.selectbox[1].set_value("Advanced").run()
    assert prefs.read() == prefs.initial()


def test_copy_student_menus_without_linking_accounts(monkeypatch):
    from mn_molecular_design_studio import auth

    rows = [{"id": uid, "username": uid, "role": "user", "display_name": uid.title()} for uid in ("a", "b")]
    monkeypatch.setattr(auth, "list_users", lambda: rows)
    menu = {"presets": ["analysis"], "level": "Beginner", "overrides": {}, "start": "analysis"}
    prefs.assign(ADMIN, "0@", "a", menu)
    script = """
import streamlit as st
from mn_molecular_design_studio import tool_presets_ui as ui, auth
ui.account_settings({"role": st.session_state.get("role", "admin"), "id": "test-admin"}, auth.list_users())
"""
    app = AppTest.from_string(script, default_timeout=10).run()
    app.selectbox(key="assignment-user").set_value("b").run()
    next(b for b in app.selectbox if b.label == "Copy settings from").set_value("a").run()
    assert [box.label for box in app.checkbox if box.value] == ["Analysis & review"]
    next(b for b in app.button if b.label == "Save student presets").click().run()
    assert not app.exception and app.success and prefs.read()["assignments"] == {"a": menu, "b": menu}
    next(b for b in app.radio if b.label == "Starting view").set_value("Advanced").run()
    next(b for b in app.button if b.label == "Save student presets").click().run()
    assert prefs.read()["assignments"] == {"a": menu, "b": dict(menu, level="Advanced")}
    app.session_state["role"] = "user"
    app.run()
    assert not app.selectbox and not app.button


def test_student_checklist_moves_between_public_custom_empty_and_private(monkeypatch):
    from mn_molecular_design_studio import auth

    rows = [{"id": uid, "username": uid, "role": "user", "display_name": uid.title()} for uid in ("a", "b")]
    monkeypatch.setattr(auth, "list_users", lambda: rows)
    prefs.save(ADMIN, "0@", CUSTOM, {"name": "Private", "enabled": True, "assigned_only": True,
                                    "tiles": [], "nodes": ["results"]})
    app = AppTest.from_string("""
from mn_molecular_design_studio import tool_presets_ui as ui, auth
ui.account_settings({"role": "admin", "id": "test-admin"}, auth.list_users())
""", default_timeout=10).run()

    def box(suffix):
        return next(b for b in app.checkbox if b.key.endswith("-" + suffix))

    def click(label):
        next(b for b in app.button if b.label == label).click().run()
        assert not app.exception

    assert box("all").value and box("item-analysis").value and not box("item-" + CUSTOM).value
    box("item-analysis").uncheck().run()
    assert not box("all").value and box("item-design").value
    box("item-" + CUSTOM).check().run()
    box("all").check().run()
    assert box("item-analysis").value and not box("item-" + CUSTOM).value
    click("Clear all")
    assert not any(b.value for b in app.checkbox)
    assert app.warning
    box("item-" + CUSTOM).check().run()
    next(b for b in app.selectbox if b.label == "Starting preset").set_value(CUSTOM).run()
    next(b for b in app.radio if b.key.endswith("override-" + CUSTOM)).set_value("Advanced").run()
    click("Save student presets")
    saved = prefs.read()
    assert saved["assignments"]["a"]["presets"] == [CUSTOM]
    assert saved["assignments"]["a"]["start"] == CUSTOM
    assert saved["assignments"]["a"]["overrides"] == {CUSTOM: "Advanced"}
    app.selectbox(key="assignment-user").set_value("b").run()
    assert box("all").value and not box("item-" + CUSTOM).value
    app.selectbox(key="assignment-user").set_value("a").run()
    assert not box("all").value and box("item-" + CUSTOM).value
    box("item-" + CUSTOM).uncheck().run()
    click("Save student presets")
    saved = prefs.read()
    assert saved["assignments"]["a"]["presets"] == [] and saved["assignments"]["a"]["start"] is None
    assert saved["assignments"]["a"]["overrides"] == {}
    assert "b" not in saved["assignments"]


def test_assignment_only_custom_menu_does_not_appear_in_public_aggregate(monkeypatch):
    from mn_molecular_design_studio import auth, tool_levels

    student = {"role": "user", "id": "student-1"}
    peer = dict(student, id="student-2")
    monkeypatch.setattr(auth, "list_users", lambda: [student, peer])
    entry = {"name": "Private review", "enabled": True, "assigned_only": True, "tiles": [], "nodes": ["results"]}
    base = prefs.save(ADMIN, "0@", CUSTOM, entry)
    assert CUSTOM in prefs.choices_for(base, ADMIN)
    assert CUSTOM not in prefs.choices_for(base, student)
    with pytest.raises(ValueError):
        prefs.save(ADMIN, prefs.revision(base), CUSTOM, entry, make_default=True)
    doc = prefs.assign(ADMIN, prefs.revision(base), student["id"], {
        "level": "Intermediate", "overrides": {}, "presets": [CUSTOM], "start": CUSTOM})
    assert CUSTOM in prefs.choices_for(doc, student) and CUSTOM not in prefs.choices_for(doc, peer)
    for level in prefs.LEVELS:
        assert tool_levels.view(doc, "all", level, student, ui._inventory())["nodes"] == ["results"]
        with pytest.raises(ValueError):
            tool_levels.view(doc, CUSTOM, level, peer, ui._inventory())


def test_two_visible_columns_keep_old_preset_and_preference_formats():
    from mn_molecular_design_studio import preset_checklist as ticks, tool_levels as levels

    assert [levels.view_name(level) for level in levels.VIEWS] == ["Compact", "Full"]
    assert levels.starting_view("Intermediate") == levels.BASIC
    assert [ticks._column(level) for level in (*prefs.LEVELS, prefs.HIDDEN)] == [0, 1, 1, 2]
    selected = {"a": "Advanced", "b": "Beginner", "c": "Intermediate", "other": "Intermediate"}
    edits = ticks._storage_edits({"a": 0, "b": 1, "c": 2, "other": 9})
    assert ticks._apply_ticks(selected, selected, edits) == {
        "a": "Beginner", "b": "Advanced", "other": "Intermediate"}


def test_personal_menu_starts_compact_and_tracks_linked_nodes_for_one_student(monkeypatch):
    from mn_molecular_design_studio import auth

    rows = [{"id": uid, "username": uid, "role": "user", "display_name": uid.title()} for uid in ("a", "b")]
    monkeypatch.setattr(auth, "list_users", lambda: rows)
    inv = ui._inventory()
    tiles, nodes, _ = inv
    compact, full = [ui.levels.view(prefs.initial(), "all", level, rows[0], inv) for level in ui.levels.VIEWS]
    account = AppTest.from_string("""
from mn_molecular_design_studio import tool_presets_ui as ui, auth
ui.account_settings({"role": "admin", "id": "test-admin"}, auth.list_users())
""", default_timeout=10).run()
    student = AppTest.from_string(SELECTOR, default_timeout=10)
    student.session_state["_molecular_database_user"] = rows[0]
    student.run()
    assert student.session_state["selected"] == compact
    next(t for t in account.toggle if t.label == "Customize tools for this student").set_value(True).run()
    assert not account.exception
    next(b for b in account.button if b.label == "Save student presets").click().run()
    assert not account.exception
    doc = prefs.read()
    assert "tools" in doc["assignments"]["a"]
    assert ui.levels.view(doc, "all", ui.levels.ADVANCED, rows[0], inv)["nodes"] == compact["nodes"]
    assert ui.levels.view(doc, "all", ui.levels.ADVANCED, rows[1], inv) == full
    extra = next(k for k in full["tiles"] if k not in compact["tiles"] and tiles[k]["node_ids"])
    def customize(label, options, selected, key):
        if label == "Student tiles":
            assert extra in options
            return {extra}
        assert "target" in options
        return {"target"}
    monkeypatch.setattr(ui, "student_selection", customize)
    next(b for b in account.button if b.label == "Save student presets").click().run()
    assert not account.exception
    assert prefs.read()["assignments"]["a"]["tools"] == {"tiles": [extra], "nodes": ["target"]}
    student.run()
    for level in ui.levels.VIEWS:
        student.selectbox[1].set_value(level).run()
        view = student.session_state["selected"]
        assert view["tiles"] == [extra]
        assert set(view["nodes"]) == {"target", *tiles[extra]["node_ids"]}
        assert [row["key"] for row in ui.tile_rows(view)[0]] == [extra]
        assert ui.canvas_rows(nodes, view).keys() == nodes.keys()
    next(t for t in account.toggle if t.label == "Customize tools for this student").set_value(False).run()
    next(b for b in account.button if b.label == "Save student presets").click().run()
    assert not account.exception
    assert "tools" not in prefs.assignment_for(prefs.read(), rows[0])


def test_custom_menu_cannot_restore_an_unassigned_preset():
    doc = prefs.initial()
    doc["assignments"] = {"student": {"presets": [], "overrides": {}, "level": "Beginner", "start": None,
        "tools": {"tiles": ["sequence.abmpnn"], "nodes": ["target"]}}}
    for level in ui.levels.VIEWS:
        result = ui.levels.view(doc, "all", level, {"id": "student", "role": "user"}, ui._inventory())
        assert not result["tiles"] and not result["nodes"]
