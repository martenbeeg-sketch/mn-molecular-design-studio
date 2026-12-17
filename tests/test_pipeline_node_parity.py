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
