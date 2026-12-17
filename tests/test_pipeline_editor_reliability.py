"""Integration tests with the same component events used by the browser editor."""
import pytest
import streamlit as st
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import pipeline_graph as graph, pipeline_graph_ui as ui


def test_autosave_outage_keeps_edits_and_retries_with_same_revision(monkeypatch, tmp_path):
    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    monkeypatch.setattr(ui, "_component", lambda: lambda **_: st.session_state.get("event"))
    saved = graph.save_definition(graph.new_graph(), "user", "project")
    prefix = "visual-pipeline-project"
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.api_client import StudioAPIError
from mn_molecular_design_studio.pipeline_graph import save_definition
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder

def submit(endpoint, payload):
    assert endpoint == '/api/v1/pipelines/save'
    st.session_state.setdefault("attempts", []).append(payload.get("expected_revision"))
    if not st.session_state.get("online"):
        raise StudioAPIError("Disconnected")
    return save_definition(payload["graph"], "user", "project", expected_revision=payload.get("expected_revision"))

render_pipeline_builder(owner_id="user", project_selector=lambda _: "project",
                        submit_api=submit, search_jobs=lambda **_: {"items": []})
""").run()
    app.button(key=prefix + "-open-" + saved["graph"]["id"]).click().run()
    edited = dict(saved["graph"], name="Updated locally")
    app.session_state["event"] = {"graph": edited, "sync_id": "a" * 32}
    app.run()
    assert not app.exception
    assert "Disconnected" in app.error[0].value
    assert prefix + "-save-ack" not in app.session_state
    assert app.get("download_button")[0].label == "Download unsaved pipeline"
    assert app.session_state[prefix + "-graph"]["name"] == edited["name"]
    assert graph.list_definitions("user", "project")[0]["revision"] == saved["revision"]
    app.session_state["online"] = True
    app.run()
    assert app.session_state["attempts"] == [saved["revision"]]
    app.session_state["event"] = {"graph": edited, "sync_id": "b" * 32, "action": {"type": "save", "id": "retry"}}
    app.run()
    assert not app.exception and not app.error
    assert any("Updated locally" in item.value for item in app.success)
    assert app.session_state["attempts"] == [saved["revision"]] * 2
    latest = graph.list_definitions("user", "project")[0]
    assert latest["graph"]["name"] == edited["name"]
    assert app.session_state[prefix + "-draft-base"] == (edited["id"], latest["revision"])
    assert app.session_state[prefix + "-save-ack"] == "b" * 32
    assert app.query_params["pipeline"] == edited["id"]
    app.session_state["event"] = {"graph": edited, "action": {"type": "save_as", "id": "copy"}}
    app.run()
    app.button(key=prefix + "-save-as-submit").click().run()
    assert not app.exception
    new_id = app.session_state[prefix + "-graph"]["id"]
    assert new_id != edited["id"] and app.query_params["pipeline"] == new_id


def test_draft_search_includes_identifiers_and_renamed_steps():
    sample = {"name": "First review", "id": "abc456", "nodes": [
        {"data": {"kind": "compound_set_input", "label": "Samples"}},
        {"data": {"kind": "results", "label": "Compare"}},
    ]}
    assert ui._matches_draft(sample, "ABC4 samples")
    assert ui._matches_draft(sample, "first Compound set")
    assert ui._matches_draft(sample, "compound_set_input comparison")
    assert not ui._matches_draft(sample, "first missing")


@pytest.mark.parametrize("state", ["archived", "trashed"])
def test_open_editor_checks_one_draft_and_detects_remote_status(state, monkeypatch, tmp_path):
    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    monkeypatch.setattr(ui, "_component", lambda: lambda **_: None)
    saved = graph.save_definition(graph.new_graph(), "user", "project")
    prefix = "visual-pipeline-project"
    app = AppTest.from_string("""
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder

def no_write(*args):
    raise AssertionError("This editor is read-only")

render_pipeline_builder(owner_id="user", project_selector=lambda _: "project",
                        submit_api=no_write, search_jobs=lambda **_: {"items": []})
""").run()
    identifier = saved["graph"]["id"]
    app.button(key=prefix + "-open-" + identifier).click().run()
    assert not app.exception
    original = ui.list_definitions
    monkeypatch.setattr(ui, "list_definitions", lambda *a, **k: pytest.fail("Scanned entire library"))
    app.run()
    assert not app.exception and not app.warning
    change = graph.set_draft_archived if state == "archived" else graph.set_draft_trashed
    change("user", "project", identifier, **{state: True}, expected_revision=saved["revision"])
    app.run()
    assert not app.exception
    assert "Restore it" in app.warning[0].value
    assert app.get("download_button")[0].label == "Download pipeline graph"
    monkeypatch.setattr(ui, "list_definitions", original)
    app.button(key=prefix + "-trashed-run-back").click().run()
    assert not app.exception and app.session_state[prefix + "-view"] == "library"
    assert any(item.label == "Restore pipeline" for item in app.button)


def test_invalid_preset_shows_validation_error_without_opening_a_draft(monkeypatch):
    from mn_molecular_design_studio import design_capabilities_ui as capabilities

    def invalid(*args, **kwargs):
        raise ValueError("An input is missing.")

    monkeypatch.setattr(capabilities, "build_capability_graph", invalid)
    app = AppTest.from_string("""
from mn_molecular_design_studio.design_capabilities_ui import _operation_setup
def unexpected(graph):
    raise AssertionError("Unexpected draft")
_operation_setup("results", "example", unexpected)
""").run()
    assert not app.exception
    assert "An input is missing." in app.warning[0].value
    assert not app.button


def test_undo_redo_only_restores_verified_settings_for_this_draft_and_step(monkeypatch):
    from copy import deepcopy
    from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program

    state = {}
    monkeypatch.setattr(ui.st, "session_state", state)
    before, first = add_block(blank_program(), "compound_set_input")
    before, second = add_block(before, "compound_set_input")
    before = graph.clean_graph(before)
    after = deepcopy(before)
    field = "compound_set_file"
    after["nodes"][0]["data"]["params"][field] = "snapshot.json"
    ui._publish_node_edit("example", before, after, first)
    history = state["example-form-history"]
    assert ui._restore_component_parameters(before, after, form_history=history) == before
    assert ui._restore_component_parameters(after, before, form_history=history) == after
    assert ui._restore_component_parameters(before, after) == after
    moved = deepcopy(before)
    moved["nodes"][0]["position"]["x"] += 50
    assert ui._restore_component_parameters(moved, after, form_history=history) == moved
    changed = deepcopy(after)
    changed["nodes"][0]["data"]["params"][field] = "unapproved.json"
    changed["nodes"][1]["data"]["params"][field] = "snapshot.json"
    assert ui._restore_component_parameters(changed, before, form_history=history) == before
    other = deepcopy(after)
    other["id"] = blank_program()["id"]
    other_before = dict(before, id=other["id"])
    assert ui._restore_component_parameters(other, other_before, form_history=history) == other_before
    ui._activate_graph("example", before)
    assert "example-form-history" not in state and "example-settings-update" not in state


def test_student_library_hides_damaged_or_incompatible_drafts_and_keeps_partial_edits(monkeypatch, tmp_path):
    import json
    from mn_molecular_design_studio.pipeline_blocks import blank_program

    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    monkeypatch.setattr(ui, "_component", lambda: lambda **_: None)
    valid = graph.save_definition(dict(blank_program(), name="Work in progress"), "user", "project")
    broken = dict(blank_program(), name="Missing endpoints",
                  edges=[{"id": "wire", "source": "one", "target": "two"}])
    graph.save_definition(broken, "user", "project")
    tampered = graph.save_definition(dict(blank_program(), name="Broken"), "user", "project", version=True)
    root = graph.scope_root("user", "project") / tampered["graph"]["id"]
    tampered["graph"]["name"] = "Outdated checksum"
    (root / "draft.json").write_text(json.dumps(tampered))
    (root / "versions" / (tampered["revision"] + ".json")).write_text("[]")
    assert not graph.list_versions("user", "project", root.name)
    with pytest.raises(ValueError, match="revision"):
        graph.find_definition("user", "project", root.name)
    app = AppTest.from_string("""
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder

def no_write(*_):
    raise AssertionError("Opening a copy should leave the saved draft alone")

render_pipeline_builder(owner_id="user", project_selector=lambda _: "project",
                        submit_api=no_write, search_jobs=lambda **_: {"items": []})
""").run()
    assert not app.exception
    prefix = "visual-pipeline-project"
    assert [b.label for b in app.button if (b.key or "").startswith(prefix + "-open-")] == ["Work in progress"]
    app.button(key=prefix + "-fork-" + valid["graph"]["id"]).click().run()
    assert not app.exception
    duplicate = app.session_state[prefix + "-graph"]
    assert duplicate["id"] != valid["graph"]["id"] and duplicate["name"] == "Work in progress copy"
    assert graph.find_definition("user", "project", valid["graph"]["id"]) == valid
    assert (root / "draft.json").read_text() == json.dumps(tampered)


def test_canvas_uses_compact_catalog_without_losing_ports_or_field_defaults():
    import json
    from mn_molecular_design_studio.tool_connections import canvas_catalog, editor_tool_catalog
    full = editor_tool_catalog()
    current = canvas_catalog([])
    assert set(current) == {key for key, spec in full.items() if not spec.get("hidden")}
    assert len(json.dumps(current)) < len(json.dumps(full)) * .5
    for kind, spec in current.items():
        for key in ("molecule_tasks", "ligand_input_formats", "requires_target_structure"):
            assert spec.get(key) == full[kind].get(key)
        for side in ("inputs", "outputs"):
            assert spec["capabilities"][side] == [
                {key: value for key, value in port.items() if key != "metrics"}
                for port in full[kind]["capabilities"][side]
            ]
        assert {field["name"]: field["default"] for field in spec["fields"]} == {
            field["name"]: field["default"] for field in full[kind]["fields"]}
    hidden = next(key for key in full if key not in current)
    assert canvas_catalog([{"data": {"kind": hidden}}])[hidden]["hidden"]


def test_bulk_settings_undo_redo_is_bound_to_the_saved_graph_and_verified_values(monkeypatch):
    from copy import deepcopy
    from mn_molecular_design_studio import candidate_execution

    state = {}
    monkeypatch.setattr(ui.st, "session_state", state)
    before = graph.new_graph("cofold_protein_protein")
    before["candidate_execution"] = candidate_execution.policy({"cpu_cores": 4})
    before = graph.clean_graph(before)
    after = deepcopy(before)
    after["candidate_execution"]["cpu_cores"] = 8
    step = next(n for n in after["nodes"] if n["data"]["kind"] == "boltz2")
    step["data"]["execution"] = candidate_execution.policy({"cpu_cores": 6})
    ui._remember_bulk_edit("demo", before, after)
    history = set().union(*state["demo-schema-history"])
    assert ui._restore_component_parameters(before, after, form_history=history) == before
    assert ui._restore_component_parameters(after, before, form_history=history) == after
    assert ui._restore_component_parameters(after, before) == before
    after["candidate_execution"]["cpu_cores"] = 17
    step["data"]["execution"]["cpu_cores"] = 15
    assert ui._restore_component_parameters(after, before, form_history=history) == before
    ui._activate_graph("demo", before)
    assert "demo-schema-history" not in state
