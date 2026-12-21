"""Regression checks for standalone tool settings embedded in the pipeline editor."""

from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_node_ui import (
    SHARED_SCHEMA_NODE_KINDS, node_form_defaults, replacement_node_data,
)
from mn_molecular_design_studio.pipeline_tile_workflows import parameter_descriptors
from mn_molecular_design_studio.tool_connections import canvas_catalog
from mn_molecular_design_studio.tool_presets_ui import canvas_rows


def test_reset_uses_the_same_defaults_as_a_new_canvas_node():
    for kind, row in canvas_rows(canvas_catalog([]), None).items():
        expected = {field["name"]: field["default"] for field in row["fields"]}
        if kind == "boltz2":
            expected["prediction_config_version"] = 2
        assert node_form_defaults(kind) == expected, kind


def test_registered_parameter_forms_start_with_standalone_defaults():
    for kind in SHARED_SCHEMA_NODE_KINDS:
        workflow = NODE_CATALOG[kind]["workflow"]
        defaults = {p["name"]: p.get("default") for p in parameter_descriptors(workflow)}
        for name, value in node_form_defaults(kind).items():
            assert value == defaults[name], (kind, name)


def test_replace_keeps_compatible_fields_without_changing_later_defaults():
    before = node_form_defaults("bindcraft2")
    old = {"data": {"kind": "turbocraft2", "params": {"max_trajectories": 37}}}
    replacement = replacement_node_data(old, "bindcraft2")
    assert replacement["params"]["max_trajectories"] == 37
    assert node_form_defaults("bindcraft2") == before

    old = {"data": {"kind": "tile_docking_unidock_pro",
                    "params": {"workflow_parameters": {"search_mode": "balance"}}}}
    replacement = replacement_node_data(old, "tile_docking_rosetta_ligand")
    assert replacement["params"]["workflow_parameters"] == {}
    replacement["params"]["workflow_parameters"]["seed"] = 10
    assert node_form_defaults("tile_docking_rosetta_ligand")["workflow_parameters"] == {}


def test_wire_roles_follow_the_consuming_tool_and_sequence_source():
    from mn_molecular_design_studio.pipeline_run_preview import connected_input_rows

    source = {"id": "pdb", "data": {"kind": "target", "label": "Crambin", "params": {}}}
    compounds = {"id": "compounds", "data": {"kind": "compound_set_input", "label": "Library"}}
    sequences = {"id": "sequences", "data": {"kind": "sequence_set_input", "label": "Records"}}
    step = {"id": "step", "data": {"kind": "cofold_input"}}
    edges = [{"source": "pdb", "target": "step", "targetHandle": "target"},
             {"source": "compounds", "target": "step", "targetHandle": "compounds"}]
    graph = {"nodes": [source, sequences, compounds, step], "edges": edges}
    facts = {"compounds": {"selection": "103 compounds"},
             "pdb": {"name": "1CRN · Chains A", "selection": "1 structure"}}

    def rows(kind, **params):
        step["data"]["kind"] = kind
        return list(connected_input_rows(graph, step, params, facts))

    assert rows("cofold_input") == [
        ("Sequence source", "Crambin · 1CRN · Chains A · 1 structure", "Connected"),
        ("Compounds", "Library · 103 compounds", "Connected"),
    ]
    assert rows("tile_docking_rosetta_ligand")[0][0] == "Docking receptor"
    assert rows("prediction_af3_cuda", use_target_template=False)[0][2] == "Template off"
    assert rows("cofold_input", target_protein_sequences="ACDE")[0][0] == "Structural template"
    edges.append({"source": "sequences", "target": "step", "targetHandle": "sequences"})
    assert rows("cofold_input")[0][0] == "Structural template"
    sequences["data"]["enabled"] = False
    assert rows("cofold_input")[0][0] == "Sequence source"
    assert rows("cofold_input")[1][2] == "Disabled"
    edges[:] = [{"source": "pdb", "target": "step"}]
    assert rows("rfd4_full")[0][0] == "Design target"
    assert rows("esm_if1")[0][0] == "Structure for sequence design"
    assert rows("peptide_trap")[0][2] == "Needs IDR"


def test_localfold_profiles_start_with_standalone_model_controls():
    from mn_molecular_design_studio.cofolding_input import _localfold_editor_profiles
    from mn_molecular_design_studio.pipeline_graph import localfold_step_parameters
    from mn_molecular_design_studio.pipeline_prediction_ui import prediction_form

    spec = NODE_CATALOG["prediction_localfold"]
    config, sources = prediction_form("prediction_localfold", spec["fields"])
    assert sources["num_recycles"]["min"] == 0
    for model, tile in _localfold_editor_profiles().items():
        original = tile["prediction"]
        profile = config["localfold_profiles"][model]["prediction"]
        params = localfold_step_parameters({"model": model})
        assert params["samples"] == profile["samples"] == original["samples"]
        controls = {field["key"]: field for field in profile["fields"]}
        for field in original["fields"]:
            name = field["key"]
            if field.get("hidden") or name == "prioritize":
                continue
            assert controls[name]["default"] == field["default"], (model, name)
            if name in params:
                assert params[name] == field["default"], (model, name)
            if name in {"num_recycles", "num_sampling_steps"} and field.get("type") == "select":
                assert controls[name]["choices"] == field["choices"]
                assert controls[name]["type"] == "select"
    assert localfold_step_parameters({"model": "af2_ptm", "num_recycles": 17})["num_recycles"] == 17


def test_prediction_dialog_owns_save_and_checks_the_current_model(monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import cofolding_input

    edits = {}

    def editor(*, initial, **kwargs):
        return {**initial, "settings": {**initial["settings"], **edits}}

    monkeypatch.setattr(cofolding_input, "_get_editor", lambda: editor)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

node = {"id": "tool", "data": {"kind": "prediction_localfold", "label": "LocalFold", "params": {"model": "af2_ptm"}}}
st.session_state["form"] = render_node_form(node, {"nodes": [node], "edges": []},
                                            key="step", render_input=dict, owner_id="qa")
""").run()
    assert not app.exception
    assert app.session_state["form"][0]["samples"] == 1
    assert [button.label for button in app.button][-3:] == ["Reset to tool defaults", "Cancel", "Save step"]
    assert any(group.label == "Advanced step settings" for group in app.expander)
    edits.update(samples=2)
    app.run()
    assert app.error and app.button(key="step-apply").disabled
    edits.update(samples=1, num_recycles=0)
    app.run()
    app.button(key="step-apply").click().run()
    assert not app.exception and not app.error
    params, _, action, _ = app.session_state["form"]
    assert action == "apply" and params["num_recycles"] == 0


def test_active_docking_can_save_settings_with_no_workers_without_losing_wires(monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_node_ui

    monkeypatch.setattr(pipeline_node_ui, "_available_docking_machines", lambda *args: [])
    seen = []
    monkeypatch.setattr(pipeline_node_ui, "_input_coordinates", lambda path: path)
    monkeypatch.setattr(pipeline_node_ui, "_render_docking_receptor",
                        lambda coordinates, box, **kwargs: seen.append((coordinates, box["center_x"])))
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

node = {"id": "tool", "data": {"kind": "active_docking", "label": "Docking",
                                "params": {"worker_nodes": [{"node_id": "previous"}], "worker_batch_size": 10000}}}
target = {"id": "target", "data": {"kind": "active_target", "label": "Receptor",
                                     "params": {"target_pdb": "input.pdb", "center_x": 2.5}}}
edge = {"source": "target", "target": "tool", "targetHandle": "receptor"}
st.session_state["form"] = render_node_form(node, {"nodes": [target, node], "edges": [edge]},
                                            key="step", render_input=dict, owner_id="qa")
""").run()
    assert not app.exception
    assert seen == [("input.pdb", 2.5)]
    assert not app.button(key="step-apply").disabled
    app.number_input(key="step-worker_batch_size").set_value(50).run()
    app.button(key="step-apply").click().run()
    params, _, action, _ = app.session_state["form"]
    assert action == "apply" and params["worker_batch_size"] == 50
    assert params["worker_nodes"] == [{"node_id": "previous"}]
    assert "target_pdb" not in params
    assert any("Compounds per distributed batch · 50" in item.value for item in app.caption)


def test_docking_controls_match_standalone_with_connected_receptor_and_compounds():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio import docking_settings_ui as ui
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings, node_form_defaults
from mn_molecular_design_studio.pipeline_tile_workflows import TILES

for kind, tile in TILES.items():
    if tile.workflow not in ui.DOCKING_WORKFLOWS:
        continue
    initial = node_form_defaults(kind)["workflow_parameters"]
    nodes = [{"id": name, "data": {"kind": kind_id, "label": name, "params": {}}}
             for name, kind_id in [("target", "target"), ("compounds", "compound_set_input")]]
    node = {"id": "tool", "data": {"kind": kind, "label": tile.label}}
    graph = {"nodes": [*nodes, node], "edges": [
        {"source": name, "target": "tool", "targetHandle": name} for name in ("target", "compounds")
    ]}
    _render_tile_workflow_settings(tile, initial, node, graph, kind)
    ui.render_search_settings(tile.workflow, {}, key="standalone-" + kind, standalone=True,
                              max_compounds=ui.compound_limit_max(tile.workflow))
""").run()
    assert not app.exception
    for widgets in (app.selectbox, app.number_input, app.checkbox, app.text_input):
        for widget in widgets:
            if not widget.key.startswith("standalone-") or widget.label in {"CPU cores", "CPU workers"}:
                continue
            other = widgets(key=widget.key.removeprefix("standalone-"))
            assert (other.label, other.value) == (widget.label, widget.value)
            if widget.type == "number_input":
                assert (other.min, other.max) == (widget.min, widget.max)


def test_every_visible_step_opens_with_one_draft_action_and_connected_structure_preview(tmp_path, monkeypatch):
    """Exercise the real dialog body, including registered tools outside standard presets."""
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_node_ui
    from mn_molecular_design_studio.binder_pipeline import TEMPLATE_IDR_STEPS

    for name in ("MN_MOLECULAR_DESIGN_STUDIO_HOME", "MN_MOLECULAR_DESIGN_STUDIO_APP_HOME",
                 "MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR", "MDS_CLUSTER_HOME"):
        monkeypatch.setenv(name, str(tmp_path))
    monkeypatch.setattr(pipeline_node_ui, "_available_docking_machines", lambda *args: [])
    path = tmp_path / "input.pdb"
    path.write_text("ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\nEND\n")
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_input_previews import connected_inputs
from mn_molecular_design_studio.pipeline_node_ui import node_form_defaults, render_node_form

kind = st.session_state.kind
step = {"id": "tool", "data": {"kind": kind, "label": NODE_CATALOG[kind]["label"], "params": node_form_defaults(kind)}}
graph = {"nodes": [step], "edges": []}
if st.session_state.port:
    graph["nodes"].append({"id": "source", "data": {"kind": "target", "label": "Saved structure", "params": {
        "target_pdb": st.session_state.path, "target_chains": "A", "target_input": "structure",
    }}})
    graph["edges"].append({"id": "wire", "source": "source", "sourceHandle": "out",
                           "target": "tool", "targetHandle": st.session_state.port})
inputs = connected_inputs(step, graph, "", None)
render_node_form(step, graph, key="qa-" + kind, owner_id="qa", render_input=dict, preview_inputs=inputs)
""", default_timeout=10)
    app.session_state["_molecular_database_user"] = {"id": "qa", "role": "admin"}
    app.session_state["path"] = str(path)
    for kind in canvas_rows(canvas_catalog([]), None):
        ports = [port["id"] for port in NODE_CATALOG[kind]["inputs"] if "target" in port["accepts"]]
        for port in [None, *ports]:
            app.session_state["kind"] = kind
            app.session_state["port"] = port
            app.run()
            assert not app.exception, (kind, port, app.exception)
            labels = [button.label for button in app.button]
            assert labels.count("Save step") == 1 and labels.count("Cancel") == 1, (kind, port)
            assert not {"Submit", "Run workflow", "Run"} & set(labels), (kind, port)
            if port:
                assert sum(item.value == "**Connected inputs**" for item in app.markdown) == 1, kind
                if kind not in TEMPLATE_IDR_STEPS:
                    assert any("molstar" in item.proto.component_name for item in app.get("component_instance")), kind


def test_optimized_prediction_fields_keep_tile_defaults_choices_and_bounds():
    from mn_molecular_design_studio.cofolding_input import prediction_settings_for
    from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES
    from mn_molecular_design_studio.pipeline_graph import OPTIMIZED_PREDICTION_NODE_ENGINES
    from mn_molecular_design_studio.pipeline_prediction_ui import prediction_form

    profiles = {"af3": "alphafold3", "boltz2": "boltz2", "rf3": "rf3_foundry", **OPTIMIZED_PREDICTION_NODE_ENGINES}
    for kind, engine in profiles.items():
        if engine == "localfold":
            continue  # Checked per model above.
        tile = prediction_settings_for(ENGINE_PROFILES[engine])
        config, _ = prediction_form(kind, NODE_CATALOG[kind]["fields"], molecular_input=True)
        assert (config["samples"], config["sample_max"]) == (tile["samples"], tile["sample_max"]), kind
        controls = {item["key"]: item for item in config["fields"]}
        for field in tile["fields"]:
            if field.get("hidden") or field["key"] == "prioritize":
                continue  # Submission belongs to the pipeline.
            control = controls[field["key"]]
            for key in ("default", "min", "max"):
                assert field.get(key) == control.get(key), (kind, field["key"], key)
            if field.get("choices"):
                choices = [item[0] if isinstance(item, (list, tuple)) else item for item in field["choices"]]
                assert [value for value, _ in control["choices"]] == choices, (kind, field["key"])


def test_new_bioemu_batch_follows_tile_without_replacing_saved_choices():
    from streamlit.testing.v1 import AppTest

    params = node_form_defaults("tile_bioemu2")["workflow_parameters"]
    assert params == {"batch_size": 8}
    assert "batch_size" not in node_form_defaults("tile_bioemu2_cuda")["workflow_parameters"]
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.bioemu2_ui import render_sampling_settings
from mn_molecular_design_studio.tool_settings import initial_settings
for key, initial in (("new", initial_settings("simulation.bioemu2")), ("old", {}), ("custom", {"batch_size": 3})):
    render_sampling_settings(initial, mode="propagate", cuda=False, key=key)
""").run()
    assert not app.exception
    assert [app.number_input(key=f"{k}-batch-size").value for k in ("new", "old", "custom")] == [8, None, 3]


def test_empty_docking_box_never_shadows_a_later_connection(monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_node_ui, vina_ui
    from mn_molecular_design_studio.docking_settings_ui import EMPTY_BOX

    monkeypatch.setattr(pipeline_node_ui, "_render_docking_receptor", lambda *args, **kwargs: None)
    monkeypatch.setattr(pipeline_node_ui, "readable_input_path", lambda path: path)
    monkeypatch.setattr(pipeline_node_ui, "_input_coordinates", lambda path: path)
    monkeypatch.setattr(vina_ui, "default_docking_box", lambda *args: dict(EMPTY_BOX, center_x=12.5))
    form = """
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_docking_box
from mn_molecular_design_studio.pipeline_tile_workflows import parameter_descriptors
defaults = {p["name"]: p.get("default") for p in parameter_descriptors("ligand.docking.vina")}
values = dict(st.session_state.get("saved", {}))
_render_docking_box(values, defaults, st.session_state.get("path"), key="step")
st.session_state["edited"] = values
"""
    empty = AppTest.from_string(form).run()
    assert not empty.exception
    assert {name: empty.number_input(key="step-" + name).value for name in EMPTY_BOX} == EMPTY_BOX
    assert empty.session_state["edited"] == {}
    wired = AppTest.from_string(form)
    wired.session_state["saved"] = empty.session_state["edited"]
    wired.session_state["path"] = "connected.pdb"
    wired.run()
    assert not wired.exception
    assert wired.session_state["edited"]["center_x"] == 12.5
    assert wired.session_state["edited"]["size_x"] == 10.0
    empty.number_input(key="step-center_y").set_value(4.0).run()
    assert empty.session_state["edited"] == dict(EMPTY_BOX, center_y=4.0)


def test_step_edits_cannot_leak_into_another_graph_or_reset_defaults():
    from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program

    for kind in ("tile_md_openmm", "tile_bioemu2", "tile_design_boltzgen_mimosa"):
        before = node_form_defaults(kind)
        first, _ = add_block(blank_program(), kind)
        first["nodes"][0]["data"]["params"]["workflow_parameters"]["seed"] = 123
        second, _ = add_block(blank_program(), kind)
        assert second["nodes"][0]["data"]["params"] == node_form_defaults(kind) == before


def test_new_task_nodes_open_in_the_registered_mode_even_before_editing():
    from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program
    from mn_molecular_design_studio.pipeline_graph import clean_graph

    for kind, task in (("tile_design_rfd3_tasks", "ligand_binder"),
                       ("tile_design_boltzgen_tasks", "small_molecule"),
                       ("tile_design_boltzgen_mimosa", "nanobody"),
                       ("tile_design_rfantibody_mimosa", "nanobody")):
        graph, _ = add_block(blank_program(), kind)
        settings = graph["nodes"][0]["data"]["params"]["workflow_parameters"]
        assert settings["task"] == task
        if kind.endswith("_mimosa"):
            assert settings["mimosa_condition"] == "sequence_fixed"
            settings["mimosa_condition"] = "unconstrained"
            assert clean_graph(graph)["nodes"][0]["data"]["params"]["workflow_parameters"] == settings


def test_registered_parameter_bounds_are_shared_without_mutating_the_api():
    from mn_molecular_design_studio.tool_settings import registered_parameter

    for kind in SHARED_SCHEMA_NODE_KINDS:
        spec = NODE_CATALOG[kind]
        parameters = {p["name"]: p for p in parameter_descriptors(spec["workflow"])}
        for field in spec["fields"]:
            schema = parameters[field["name"]]
            original = schema.copy()
            widget = registered_parameter(spec["workflow"], schema)
            for prop in ("label", "min", "max"):
                if prop in field:
                    assert widget[prop] == field[prop], (kind, field)
            assert schema == original


def test_ligand_controls_match_each_registered_engine_and_preserve_saved_overrides():
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import ligand_generation_settings as generation
    from mn_molecular_design_studio.pipeline_tile_workflows import TILES

    for engine in generation.CONTROLS:
        kind = f"tile_generation_{engine}"
        settings = node_form_defaults(kind)["workflow_parameters"]
        if generation.nested(engine):
            assert settings == {"engine_settings": generation.defaults(engine)}
        else:
            fields = {p["name"]: p.get("default") for p in parameter_descriptors(TILES[kind].workflow)}
            for name, value in generation.defaults(engine).items():
                assert fields[name] == value
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.ligand_generation_settings import render
saved = {"engine_settings": {"integration_steps": 175, "extra": {"unchanged": 4}}}
st.session_state["edited"] = render("omtra", saved, key="engine")
""").run()
    assert not app.exception
    assert app.number_input(key="engine-integration_steps").value == 175
    app.number_input(key="engine-integration_steps").set_value(300).run()
    assert not app.exception
    assert app.session_state["edited"] == {"engine_settings": {"integration_steps": 300, "extra": {"unchanged": 4}}}


def test_rf3_switches_profiles_with_the_wire_and_keeps_saved_field_names(monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import cofolding_input
    from mn_molecular_design_studio.engine.workflow_engine.workflows import graph_pipeline

    edits = {"samples": 2, "num_recycles": 4, "use_msa": False, "max_msa_seqs": 256}

    def editor(*, initial, **kwargs):
        return {**initial, "settings": {**initial["settings"], **edits}}

    monkeypatch.setattr(cofolding_input, "_get_editor", lambda: editor)
    monkeypatch.setattr(graph_pipeline, "_optimized_prediction_tasks", lambda *args: [])
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import node_form_defaults, render_node_form

node = {"id": "tool", "data": {"kind": "rf3", "label": "RF3", "params": node_form_defaults("rf3")}}
source = {"id": "input", "data": {"kind": "cofold_input", "label": "Inputs", "params": {}}}
graph = {"nodes": [source, node], "edges": [{"source": "input", "target": "tool", "targetHandle": "in"}]}
st.session_state["form"] = render_node_form(node, graph, key="step", render_input=dict, owner_id="qa")
""").run()
    assert not app.exception and not app.error
    saved = app.session_state["form"][0]
    assert saved["diffusion_batch_size"] == 2 and saved["n_recycles"] == 4
    direct = graph_pipeline.node_request("rf3", saved, {"molecule_task": {}}, "Test")
    params = direct["parameters"]
    assert params["samples"] == 2 and params["num_recycles"] == 4
    assert params["engine_options"]["max_msa_seqs"] == 256
    assert params["target_use_msa"] is params["engine_options"]["use_msa"] is False
    source = {"run_dir": "fixture", "candidates_jsonl": "items"}
    candidates = graph_pipeline.node_request("rf3", saved, source, "Test")["parameters"]
    assert candidates["diffusion_batch_size"] == 2 and candidates["n_recycles"] == 4
    assert not {"max_msa_seqs", "cpu_cores", "optimization_mode", "num_recycles", "samples"} & candidates.keys()
