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
