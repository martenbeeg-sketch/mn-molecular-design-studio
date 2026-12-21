"""Exercise every registered launch path without inputs, submissions or lab services."""
from collections import Counter
from html import escape
from pathlib import Path
import re

from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import pipeline_node_ui, tool_levels, tool_presets_ui


def _tile_form(tile, mode):
    app = AppTest.from_file(str(Path(__file__).parents[1] / "mn_molecular_design_studio" / "run_app.py"),
                            default_timeout=20)
    state = app.session_state
    state["page"] = "Workflow setup"
    state["studio-current-level"] = tool_levels.ADVANCED
    state["selected_workflow"] = mode["workflow"]
    if tile.get("optimized_engine"):
        state["selected_workflow_engine"] = tile["optimized_engine"]
    if group := tile.get("group_id"):
        state["selected_workflow_group"] = group
        state["tool-group-mode-" + group] = mode["label"]
    app.run()
    assert not app.exception, (tile["key"], mode["label"], app.exception)
    assert state["selected_workflow"] == mode["workflow"]
    assert [b.key for b in app.main.button if b.label == "Back to Tools"] == ["back-to-all-tools"]
    headers = [h.proto.body for h in app.main.get("html") if "studio-setup-header" in h.proto.body]
    assert len(headers) == 1, (tile["key"], headers)
    assert f"<h1>{escape(tile['display_title'])}</h1>" in headers[0], (tile["key"], headers)
    assert "Possible outputs" in headers[0], (tile["key"], mode["label"])
    assert any("In My Results" in h.proto.body for h in app.main.get("html"))
    assert sum(p.proto.popover.label == "Tool guide" for p in app.main.get("popover")) == 1
    assert not any(e.label.startswith("About this") for e in app.main.expander)
    for field in app.main.text_input:
        if field.label.casefold() == "job name":
            assert field.label == "Job name"
    assert not any("structure structure" in e.value.lower() for e in app.main.markdown)
    assert not any("can start with its default settings" in e.value for e in app.main.caption)
    shortcuts = [button.label for button in app.main.button]
    shortcuts.extend(p.proto.popover.label for p in app.main.get("popover"))
    assert not any(re.search("show outputs|show settings|api docs", label, re.I) for label in shortcuts)
    return app


def _step_form(kind):
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_node_ui import node_form_defaults, render_node_form

kind = st.session_state.kind
step = {"id": "tool", "data": {"kind": kind, "label": NODE_CATALOG[kind]["label"], "params": node_form_defaults(kind)}}
render_node_form(step, {"nodes": [step], "edges": []}, key="qa-" + kind, owner_id="qa", render_input=dict)
""", default_timeout=20)
    app.session_state["_molecular_database_user"] = {"id": "qa", "role": "admin"}
    app.session_state["kind"] = kind
    app.run()
    assert not app.exception, (kind, app.exception)
    assert "Save step" in [b.label for b in app.button]
    assert "Back to Tools" not in [b.label for b in app.button]
    assert not any("studio-setup-header" in h.proto.body for h in app.main.get("html"))
    return app


def _settings(app):
    # Compare only unambiguous fields. Connected inputs, host actions and
    # conditional prediction settings have separate tests in test_pipeline_node_parity.
    controls = ("text_input", "selectbox", "number_input", "radio", "slider", "text_area",
                "multiselect", "checkbox", "toggle", "select_slider")
    pairs = []
    for group in controls:
        for widget in app.main.get(group):
            label = re.sub("[^a-z0-9]", "", widget.label.lower().replace("number of ", "").replace("num ", ""))
            if label and not widget.disabled:
                pairs.append((label, widget))
    counts = Counter(k for k, _ in pairs)
    return {k: (w.value, w.type, getattr(w, "min", None), getattr(w, "max", None), getattr(w, "options", None))
            for k, w in pairs if counts[k] == 1}


def test_every_registered_form_opens_and_shared_controls_agree(tmp_path, monkeypatch):
    for name in ("HOME", "MN_MOLECULAR_DESIGN_STUDIO_HOME", "MN_MOLECULAR_DESIGN_STUDIO_APP_HOME",
                 "MN_MOLECULAR_DESIGN_STUDIO_RESULTS_PARENT"):
        monkeypatch.setenv(name, str(tmp_path))
    for name, folder in (("MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", "Results"),
                         ("MN_MOLECULAR_DESIGN_STUDIO_REFERENCE_DIR", "References"),
                         ("MDS_CLUSTER_HOME", "cluster"), ("MN_COMPUTE_SCHEDULER_STATE_DIR", "state")):
        monkeypatch.setenv(name, str(tmp_path / folder))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_AUTH_MODE", "development")
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_SCHEDULER_MODE", "local")
    monkeypatch.setenv("MN_COMPUTE_SCHEDULER_API_URL", "http://127.0.0.1:1")
    monkeypatch.setenv("MDS_API_BASE_URL", "http://127.0.0.1:1")
    monkeypatch.setattr(pipeline_node_ui, "_available_docking_machines", lambda *args: [])
    tiles, nodes, _ = tool_presets_ui._inventory()
    differences = []
    for tile in tiles.values():
        for mode in tile["registered_modes"]:
            standalone = _settings(_tile_form(tile, mode))
            linked = nodes.keys() & set(mode["pipeline_operations"])
            assert linked, (tile["key"], mode["label"])
            for kind in sorted(linked):
                step = _settings(_step_form(kind))
                assert "jobname" not in step, kind
                for field in sorted(standalone.keys() & step.keys()):
                    if standalone[field] != step[field]:
                        differences.append((tile["key"], kind, field, standalone[field], step[field]))
    assert not differences


def test_custom_job_name_can_still_be_edited_and_is_kept_on_the_request():
    from mn_molecular_design_studio.pipeline_tile_workflows import TILES, workflow_request

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES
source = {"id": "source", "data": {"label": "Saved structures"}}
node = {"id": "tool", "data": {"label": "Sampling", "kind": "tile_bioemu2"}}
graph = {"nodes": [source, node], "edges": [{"source": "source", "target": "tool", "targetHandle": "structures"}]}
st.session_state["edited"], _ = _render_tile_workflow_settings(
    TILES["tile_bioemu2"], {"job_name": "Saved title"}, node, graph, "tool")
""").run()
    assert not app.exception
    assert app.text_input(key="tool-job_name").value == "Saved title"
    app.text_input(key="tool-job_name").set_value("Edited title").run()
    assert not app.exception
    inputs = {"structures": {"structure_paths": ["fixture.pdb"]}}
    request = workflow_request(TILES["tile_bioemu2"], app.session_state["edited"], inputs, "Step title")
    assert request["parameters"]["job_name"] == "Edited title"
    assert request["parameters"]["structure_paths"] == ["fixture.pdb"]
