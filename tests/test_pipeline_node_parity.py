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
