"""Usability regressions use temporary drafts and no real submissions."""
import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio.pipeline_starters import starter_choices, start_pipeline


def test_starters_check_method_sources_adapter_and_results_in_current_view():
    required = ["sequence_set_input", "compound_set_input", "cofold_input", "boltz2", "results"]
    view = {"nodes": required}
    assert starter_choices(view)["pairs"] == ["boltz2"]
    for missing in required:
        other = {"nodes": [k for k in required if k != missing]}
        assert "pairs" not in starter_choices(other)
        with pytest.raises(ValueError, match="unavailable"):
            start_pipeline(other, "pairs", "boltz2")
    graph = start_pipeline(view, "pairs", "boltz2")
    assert [n["data"]["kind"] for n in graph["nodes"]] == required
    assert graph["nodes"][2]["data"]["params"]["task_type"] == "protein_ligand"
    assert [e["targetHandle"] for e in graph["edges"]] == ["sequences", "compounds", "in", "in"]
    assert graph["edges"][2]["source"] == graph["nodes"][2]["id"]


def test_starters_respect_fixed_target_and_docking_roles():
    view = {"nodes": ["target", "sequence_set_input", "compound_set_input", "cofold_input",
                      "af2", "tile_docking_rosetta_ligand", "results"]}
    choices = starter_choices(view)
    assert "partners" not in choices
    assert choices["partner"] == ["af2"]
    graph = start_pipeline(view, "docking", "tile_docking_rosetta_ligand")
    assert [e["targetHandle"] for e in graph["edges"]] == ["target", "compounds", "in"]


def test_compact_can_start_a_connected_draft_and_open_the_first_input():
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_blocks import blank_program
from mn_molecular_design_studio.pipeline_graph_ui import _show_guided_pipeline_setup
if "test-graph" not in st.session_state:
    st.session_state["test-graph"] = dict(blank_program(), id="blank")
    st.session_state["test-guided-open"] = "blank"
view = {"level": "Beginner", "nodes": ["structure_set_input", "tile_tmol", "results"]}
_show_guided_pipeline_setup("test", st.session_state["test-graph"], None, None, view)
""").run()
    assert not app.exception
    assert app.selectbox[0].options == ["Saved structures"]
    app.selectbox[0].select("structures").run()
    assert not app.exception
    assert "Results" in app.text[0].value
    app.button(key="test-guided-blank-start").click().run()
    assert not app.exception
    draft = app.session_state["test-graph"]
    assert draft["id"] == "blank" and len(draft["edges"]) == 2
    assert app.session_state["test-editor"]["node_id"] == draft["nodes"][0]["id"]


def test_full_batch_edit_keeps_resource_values_and_compact_only_reviews(tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    from mn_molecular_design_studio import candidate_execution as ce
    from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program, connect_blocks
    from mn_molecular_design_studio.pipeline_graph import clean_graph

    draft, source = add_block(blank_program(), "cofold_input")
    draft, tool = add_block(draft, "boltz2", source=source)
    draft, first = add_block(draft, "esm_if1", source=tool)
    draft, second = add_block(draft, "ligandmpnn", source=tool)
    draft, evaluation = add_block(draft, "ipsae", source=first)
    draft, results = add_block(draft, "results", source=evaluation)
    draft = connect_blocks(draft, second, "out", results, "in")
    draft["candidate_execution"] = {"cpu_cores": 11, "min_vram_gb": 23, "gpu_device": "1"}
    draft["nodes"][2]["data"]["execution"] = {"cpu_cores": 7, "mode": "sharded", "batch_size": 30}
    draft = clean_graph(draft)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _show_pipeline_resources
_show_pipeline_resources("test", "owner", None, None, level=st.session_state["level"])
""")
    key = "test-" + draft["id"]
    app.session_state["test-graph"] = draft
    app.session_state["test-resources-open"] = True
    app.session_state["level"] = "Advanced"
    app.run()
    assert not app.exception and app.text_input
    assert any("CPU cores" in field.label for field in app.number_input)
    app.number_input(key=f"{key}-{first}-scheduler-size").set_value(10000).run()
    app.number_input(key=f"{key}-{second}-scheduler-size").set_value(50).run()
    app.button(key=key + "-resources-apply").click().run()
    assert not app.exception
    saved = app.session_state["test-graph"]
    assert saved["candidate_execution"] == draft["candidate_execution"]
    assert saved["edges"] == draft["edges"]
    settings = {n["id"]: ce.node_policy(saved, n["data"]) for n in saved["nodes"]}
    assert settings[first]["cpu_cores"] == 7
    assert settings[second]["gpu_device"] == "1"
    assert settings[second]["batch_size"] == 50
    assert settings[first]["batch_size"] == settings[evaluation]["batch_size"] == 10000
    app.session_state["level"] = "Beginner"
    app.session_state["test-resources-open"] = True
    app.run()
    assert not app.exception and not app.number_input and not app.text_input
    assert not any(b.label.startswith("Apply") for b in app.button)
    assert any("10,000" in c.value and "Inherited" in c.value for c in app.caption)
    assert app.session_state["test-graph"] == saved
    assert any("GPU selection" in c.value for c in app.caption)
    assert any("native collection" in c.value for c in app.caption)


def test_pipeline_settings_save_fixed_design_and_time_budgets(tmp_path, monkeypatch):
    from mn_molecular_design_studio.pipeline_graph import get_shared_pipeline_template

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    draft = get_shared_pipeline_template("protein_design_rfd4_openbind_cuda")["graph"]
    generator = next(node for node in draft["nodes"] if node["data"]["kind"] == "rfd4_engine_cuda")
    original = generator["data"]["params"]
    resource_key = "test-" + draft["id"]
    count_key = f"{resource_key}-{generator['id']}-fixed-budget"
    app = AppTest.from_string('''
from mn_molecular_design_studio.pipeline_graph_ui import _show_pipeline_resources
_show_pipeline_resources("test", "owner", None, None)
''')
    app.session_state["test-graph"] = draft
    app.session_state["test-resources-open"] = True
    app.run()
    assert not app.exception
    assert not any(field.key == resource_key + "-resources-time-duration-minutes" for field in app.number_input)
    app.number_input(key=f"{count_key}-{original['num_designs']}-num_designs").set_value(3).run()
    app.checkbox(key=resource_key + "-resources-sharded").set_value(True).run()
    app.number_input(key=resource_key + "-resources-time-duration-minutes").set_value(1.5).run()
    assert app.session_state["test-graph"] == draft

    app.button(key=resource_key + "-resources-apply").click().run()
    assert not app.exception
    saved = app.session_state["test-graph"]
    assert saved["candidate_execution"]["max_runtime_seconds"] == 90
    saved_generator = next(node for node in saved["nodes"] if node["id"] == generator["id"])
    assert saved_generator["data"]["params"] == {**original, "num_designs": 3}
    assert saved["edges"] == draft["edges"]
    assert "shared_campaign" not in saved

    app.session_state["test-resources-open"] = True
    app.run()
    app.number_input(key=f"{count_key}-3-num_designs").set_value(2).run()
    app.button(key=resource_key + "-resources-cancel").click().run()
    assert not app.exception
    assert app.session_state["test-graph"] == saved


def test_compact_prediction_keeps_saved_values_and_required_terms(monkeypatch):
    from mn_molecular_design_studio import pipeline_prediction_ui as ui

    form = ({"fields": [{"key": "accept_terms", "required": True}, {"key": "step_scale"}]},
            {"samples": {"name": "samples", "label": "Samples", "type": "number", "default": 1},
             "accept_terms": {"name": "terms", "type": "boolean", "default": False},
             "step_scale": {"name": "step_scale", "type": "number", "default": 1.0}})

    def form_ui(config, settings, **kwargs):
        assert config["fields"][0] == {"key": "accept_terms", "required": True}
        assert config["fields"][1]["hidden"]
        return {**settings, "samples": 4}, False

    monkeypatch.setattr(ui, "render_prediction_settings_editor", form_ui)
    values, _ = ui.render_prediction_form(form, {"step_scale": 1.7}, key="demo", ready=True, basic=True)
    assert values == {"terms": False, "step_scale": 1.7, "samples": 4}
    assert "hidden" not in form[0]["fields"][1]


def test_lower_levels_ignore_a_stale_schema_dialog():
    from mn_molecular_design_studio.pipeline_graph_ui import _apply_canvas_schema
    for level in ("Beginner", "Intermediate"):
        response = _apply_canvas_schema("demo", {"id": "request", "pipeline_id": "id", "text": "{}"},
                                        {"id": "id"}, project_id=None, submit_api=None, read_only=False,
                                        preset={"level": level})
        assert "Switch to Full" in response["error"]
