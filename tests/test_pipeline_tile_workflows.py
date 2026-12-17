import json
from pathlib import Path

import pytest

from mn_molecular_design_studio import pipeline_tile_workflows as tiles
from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import (
    _cache_valid, _tile_output, node_request,
)
from mn_molecular_design_studio.pipeline_graph import connection_compatibility
from mn_molecular_design_studio.run_graph import source_request
from mn_molecular_design_studio.tool_connections import connection_catalog
from test_database_browser import USER, database


def test_visible_tiles_have_registered_canvas_operations():
    result = connection_catalog(view="tiles", query="", operation="", direction="both",
                                artifact_type="", offset=0, limit=200)
    assert result["total"] == len(result["items"]) > 0
    assert not [tile for tile in result["items"] if not tile["pipeline_operations"]]


def test_compound_and_receptor_ports_wire_exact_artifacts():
    compounds = {"tile_artifact": {"path": "/test/compounds.json"}}
    target = {"target": {"target_pdb": "/test/receptor.pdb", "target_chains": ["A"]}}
    specification = {"workflow_parameters": {"center_x": 0, "center_y": 0, "center_z": 0}}
    request = node_request("tile_docking_vina", specification, {
        "workflow_inputs": {"target": target, "compounds": compounds},
    }, "Vina")
    assert request["parameters"] == {
        "target_pdb": "/test/receptor.pdb", "compound_set_file": "/test/compounds.json",
        "center_x": 0, "center_y": 0, "center_z": 0, "job_name": "Vina",
    }
    assert connection_compatibility(
        "tile_generation_omtra", "tile_docking_vina", target_handle="compounds",
    )["compatible"]
    assert not connection_compatibility(
        "tile_generation_omtra", "tile_docking_vina", target_handle="target",
    )["compatible"]


@pytest.mark.parametrize(("kind", "source_kind", "source", "settings", "parameter"), [
    ("tile_complex_prepare", "target", {"target": {"target_pdb": "/test/input.pdb"}},
     {"source_pdb": "/test/manual.pdb"}, "source_pdb"),
    ("tile_complex_prepare", "tile_complex_prepare", {"tile_artifact": {"path": "/test/input.pdb"}},
     {"source_pdb": "/test/manual.pdb"}, "source_pdb"),
    ("tile_binderscope", "binder_context", {"target": {"target_pdb": "/test/input.pdb"}},
     {"native_run_dirs": ["/test/campaign"], "target_pdb": "/test/manual.pdb"}, "target_pdb"),
])
def test_structure_ports_override_manual_fallback_at_execution(kind, source_kind, source, settings, parameter):
    assert connection_compatibility(source_kind, kind, target_handle="target")["compatible"]
    tile = tiles.TILES[kind]
    tiles.validate_parameters(tile, {key: value for key, value in settings.items() if key != parameter},
                              {"target"}, runnable=True)
    assert tiles.workflow_request(tile, settings, {"target": source}, "Connected tool")["parameters"][parameter] == "/test/input.pdb"
    assert tiles.workflow_request(tile, settings, {}, "Disconnected tool")["parameters"][parameter] == "/test/manual.pdb"


def test_colabfold_uses_exact_connected_template_and_keeps_protein_input(tmp_path):
    import hashlib

    source = Path(__file__).resolve().parents[1] / "mn_molecular_design_studio/assets/inverse_folding/1CRN.pdb"
    structure = tmp_path / "template.pdb"
    structure.write_bytes(source.read_bytes())
    kind = "tile_af3_jax"
    assert connection_compatibility("target", kind, target_handle="target")["compatible"]
    tile = tiles.TILES[kind]
    with pytest.raises(ValueError, match="Enter protein sequences"):
        tiles.validate_parameters(tile, {}, {"target"}, runnable=True)
    inputs = {"target": {"target": {"target_pdb": str(structure), "target_chains": ["A"]}}}
    settings = {"protein_sequences": "TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN:AAAA",
                "structure_templates": [{"name": "manual.pdb"}]}
    request = tiles.workflow_request(tile, settings, inputs, "Preview")["parameters"]
    assert request["protein_sequences"] == settings["protein_sequences"]
    template, = request["structure_templates"]
    assert (template["query_chain_id"], template["template_chain_id"], template["template_path"]) == ("A", "A", str(structure))
    assert template["connected_target_reference"]["sha256"] == hashlib.sha256(structure.read_bytes()).hexdigest()
    assert settings["structure_templates"] == [{"name": "manual.pdb"}]


@pytest.mark.parametrize("kind", ["tile_docking_autodock_gpu", "tile_affinity_nesso"])
def test_connected_receptor_check_opens_a_private_copy_for_repair(kind, monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import ligand_tools_ui, docking_structure_check

    originals = tmp_path / "original"
    originals.mkdir()
    receptor = originals / "receptor.pdb"
    receptor.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C\nEND\n")
    uploads = tmp_path / "uploads"
    monkeypatch.setattr(ligand_tools_ui, "user_input_root", lambda user: uploads)
    monkeypatch.setattr(docking_structure_check, "user_input_root", lambda user: uploads)

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES

st.session_state['_molecular_database_user'] = {{'id': 'qa', 'role': 'admin'}}
target = {{'id': 'target', 'data': {{'kind': 'target', 'label': 'Receptor', 'params': {{'target_pdb': {str(receptor)!r}}}}}}}
node = {{'id': 'tool', 'data': {{'kind': {kind!r}, 'params': {{}}}}}}
graph = {{'nodes': [target, node], 'edges': [{{'source': 'target', 'target': 'tool', 'targetHandle': 'target'}}]}}
_render_tile_workflow_settings(TILES[{kind!r}], {{}}, node, graph, 'tool', owner_id='qa')
""").run()
    assert not app.exception
    assert any("Chain A, ALA 1 lacks" in item.value for item in app.markdown)
    app.button(key="tool-receptor-check").click().run()
    assert not app.exception
    assert app.session_state["selected_workflow"] == "ligand.complex.prepare"
    staged = Path(app.session_state["ligand-complex-prepare-pending-source"])
    assert staged.is_relative_to(uploads) and staged.read_bytes() == receptor.read_bytes()


def test_rfd3_native_task_receives_connected_structure_under_the_workflow_field():
    request = node_request("tile_design_rfd3_tasks", {"workflow_parameters": {"task": "nucleic_acid_binder"}}, {
        "workflow_inputs": {"target": {"target": {"target_pdb": "/test/target.cif", "target_chains": ["A"]}}},
    }, "Design task")
    assert request["workflow"] == "design.rfdiffusion3"
    assert request["parameters"] == {
        "target_structure": "/test/target.cif", "target_chains": ["A"], "task": "nucleic_acid_binder", "job_name": "Design task",
    }


@pytest.mark.parametrize("kind", ["bindcraft2", "turbocraft2"])
@pytest.mark.parametrize("target_input", ["structure", "idr"])
def test_bindcraft_campaign_forms_open_with_a_connected_target(kind, target_input):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string(f"""
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

target = {{"id": "target", "data": {{"kind": "target", "label": "Target", "params": {{
    "target_input": {target_input!r}, "target_pdb": "/test/target.pdb", "target_chains": "A",
}}}}}}
context = {{"id": "context", "data": {{"kind": "binder_context", "label": "Interface Constraints", "params": {{}}}}}}
node = {{"id": "tool", "data": {{"kind": {kind!r}, "label": NODE_CATALOG[{kind!r}]["label"], "params": {{}}}}}}
graph = {{"nodes": [target, context, node], "edges": [
    {{"source": "target", "target": "context"}}, {{"source": "context", "target": "tool"}},
]}}
render_node_form(node, graph, key="tool", render_input=dict, owner_id="qa")
""").run()
    assert not app.exception
    assert app.button(key="tool-apply").label == "Save step"
    assert any("takes the target sequence" in caption.value for caption in app.caption) == (target_input == "idr")


@pytest.mark.parametrize(("kind", "count_key", "sampling_key", "sampling_field", "parameters"), [
    ("rfd3", "tool-count", "tool-steps", "timesteps", {"binder_length": "74", "timesteps": 43}),
    ("tile_design_rfd3_tasks", "tool-count", "tool-steps", "timesteps",
     {"workflow_parameters": {"length_min": 65, "length_max": 90, "timesteps": 43}}),
    ("boltzgen", "tool-num_designs", "tool-sampling_steps", "sampling_steps",
     {"binder_length": "74", "budget": 3, "sampling_steps": 43}),
    ("boltzgen_generator", "tool-num_designs", "tool-sampling_steps", "sampling_steps",
     {"binder_length": "74", "sampling_steps": 43}),
    ("tile_design_boltzgen_tasks", "tool-num_designs", "tool-sampling_steps", "sampling_steps",
     {"workflow_parameters": {"binder_length": "74", "budget": 3, "sampling_steps": 43}}),
    ("tile_design_boltzgen_mimosa", "tool-num_designs", "tool-sampling_steps", "sampling_steps",
     {"workflow_parameters": {"binder_length": "74", "sampling_steps": 43}}),
])
def test_design_nodes_use_shared_controls_and_keep_connected_target(
    kind, count_key, sampling_key, sampling_field, parameters,
):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import node_request
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

kind = {kind!r}
target_parameters = {{"target_pdb": "/test/target.cif", "target_chains": ["A"]}}
target = {{"id": "target", "data": {{"kind": "target", "label": "Saved target", "params": target_parameters}}}}
node = {{"id": "tool", "data": {{"kind": kind, "label": NODE_CATALOG[kind]["label"], "params": {parameters!r}}}}}
handle = "target" if kind.startswith("tile_") else "in"
graph = {{"nodes": [target, node], "edges": [{{"source": "target", "target": "tool", "targetHandle": handle}}]}}
values, _, _, _ = render_node_form(node, graph, key="tool", render_input=None, owner_id="qa")
source = {{"target": target_parameters}}
if kind.startswith("tile_"):
    source = {{"workflow_inputs": {{"target": source}}}}
st.session_state["parameters"] = node_request(kind, values, source, "Design task")["parameters"]
""").run()
    assert not app.exception
    app.number_input(key=count_key).set_value(7).run()
    assert not app.exception
    assert app.number_input(key=sampling_key).value == 43
    assert not any(widget.key == "tool-input-structure" for widget in app.selectbox)
    current = app.session_state["parameters"]
    assert current["num_designs"] == 7
    assert current[sampling_field] == 43
    assert current.get("target_structure", current.get("target_pdb")) == "/test/target.cif"
    if kind == "rfd3":
        assert current["length_min"] == current["length_max"] == 74
    if "boltzgen" in kind:
        assert current["binder_length"] == "74"
    if kind in {"boltzgen", "tile_design_boltzgen_tasks"}:
        assert current["budget"] == 3
    if kind == "boltzgen_generator":
        assert "budget" not in current


@pytest.mark.parametrize(("kind", "saved", "widget_key", "setting"), [
    ("rfdiffusion_beta_pairing", {"timesteps": 43}, "tool-num-designs", "num_designs"),
    ("tile_design_rfpeptides", {"diffusion_steps": 43}, "tool-count", "number_of_designs"),
    ("tile_design_rfantibody", {"num_recycles": 2}, "tool-count", "number_of_designs"),
    ("tile_design_rfantibody_mimosa", {"mimosa_condition": "unconstrained", "num_recycles": 2}, "tool-count", "number_of_designs"),
])
def test_shared_tile_sampling_applies_with_connected_target(kind, saved, widget_key, setting):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import node_request
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

kind = {kind!r}
target_params = {{"target_pdb": "/test/example.pdb", "target_chains": ["A"]}}
target = {{"id": "target", "data": {{"kind": "target", "label": "Target", "params": target_params}}}}
settings = {saved!r}
is_tile = kind.startswith("tile_")
node = {{"id": "tool", "data": {{"kind": kind, "label": "Design",
                                  "params": {{"workflow_parameters": settings}} if is_tile else settings}}}}
edges = [{{"source": "target", "target": "tool", "targetHandle": "target" if is_tile else "in"}}]
values, _, action, _ = render_node_form(node, {{"nodes": [target, node], "edges": edges}},
                                       key="tool", render_input=None, owner_id="qa")
if action == "apply":
    source = {{"target": target_params}}
    if is_tile:
        source = {{"workflow_inputs": {{"target": source}}}}
    st.session_state["request"] = node_request(kind, values, source, "Design")["parameters"]
""").run()
    assert not app.exception
    app.number_input(key=widget_key).set_value(7)
    assert app.button(key="tool-apply").label == "Save step"
    app.button(key="tool-apply").click().run()
    assert not app.exception
    request = app.session_state["request"]
    assert request[setting] == 7
    assert request["target_pdb"] == "/test/example.pdb"
    assert all(request[name] == value for name, value in saved.items())


def test_abmpnn_shared_cdr_picker_preserves_saved_canvas_flags():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

node = {"id": "tool", "data": {"kind": "abmpnn", "label": "AbMPNN", "params": {
    "redesign_cdr1": False, "redesign_cdr2": True, "redesign_cdr3": False, "sequences": 2, "seed": 17,
}}}
values, _, action, _ = render_node_form(node, {"nodes": [node], "edges": []},
                                       key="tool", render_input=None, owner_id="qa")
if action == "apply":
    st.session_state["settings"] = values
""").run()
    assert not app.exception
    picker = app.multiselect(key="tool-field-cdr-regions")
    assert picker.value == ["CDR2"]
    picker.set_value(["CDR1", "CDR3"])
    app.button(key="tool-apply").click().run()
    assert not app.exception
    settings = app.session_state["settings"]
    assert (settings["redesign_cdr1"], settings["redesign_cdr2"], settings["redesign_cdr3"]) == (True, False, True)
    assert settings["sequences"] == 2
    assert settings["seed"] == 17


@pytest.mark.parametrize("mimosa", [False, True])
def test_rfantibody_framework_settings_match_on_canvas_and_tile(mimosa, monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import rfantibody_ui
    from mn_molecular_design_studio.dataset_structure_input import DatasetFile

    fixture_path = tmp_path / "framework.pdb"
    fixture_path.write_text("HEADER    FRAMEWORK FIXTURE\n")
    saved_file = DatasetFile(fixture_path.name, fixture_path, "test-molecule", "test-structure")
    select_dataset = rfantibody_ui.select_dataset_files

    def pick_file(label, *, key, **options):
        if label == "Framework PDB":
            selected = rfantibody_ui.st.selectbox(label, ["", saved_file.name], key=key)
            return saved_file if selected else None
        return select_dataset(label, key=key, **options)

    monkeypatch.setattr(rfantibody_ui, "select_dataset_files", pick_file)
    monkeypatch.setattr(rfantibody_ui, "user_input_root", lambda _: tmp_path / "inputs")

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import render_node_form
from mn_molecular_design_studio.rfantibody_ui import render_setup

mimosa = {mimosa!r}
kind = "tile_design_rfantibody_mimosa" if mimosa else "tile_design_rfantibody"
settings = ({{"mimosa_condition": "unconstrained", "gpu_device": "2,3"}} if mimosa
            else {{"framework": "hu-4D5-8_Fv", "mimosa_enabled": False, "mimosa_condition": "geometry_only"}})
node = {{"id": "tool", "data": {{"kind": kind, "label": "Design", "params": {{"workflow_parameters": settings}}}}}}
values, _, action, _ = render_node_form(node, {{"nodes": [node], "edges": []}},
                                       key="tool", render_input=None, owner_id="qa")
if action == "apply":
    st.session_state["applied"] = values["workflow_parameters"]
if mimosa:
    st.session_state.setdefault("rfab-mimosa-condition-only", "unconstrained")
render_setup({{}}, owner_id="qa", project_selector=lambda _: None, submit=lambda *args: None, mimosa_only=mimosa)
""").run()
    assert not app.exception
    expected = "h-NbBCII10" if mimosa else "hu-4D5-8_Fv"
    assert app.selectbox(key="tool-framework").value == app.selectbox(key="rfab-framework").value == expected
    assert app.number_input(key="tool-cpu_cores").value == app.number_input(key="rfab-cpus").value == 4
    tile_regions_key = "rfab-mimosa-regions" if mimosa else "rfab-regions"
    assert app.multiselect(key="tool-regions").value == app.multiselect(key=tile_regions_key).value
    assert app.text_input(key="tool-loop-length-H1").label == app.text_input(key="rfab-loop-length-H1").label
    assert not any(widget.key in {"tool-bias_aas", "rfab-bias-aas"} for widget in app.text_input)
    assert not any(widget.key in {"tool-bias_by_res_json", "rfab-bias-by-res"} for widget in app.text_area)
    assert app.selectbox(key="rfab-gpu").value == "0"
    assert app.selectbox(key="tool-gpu_device").value == ("2,3" if mimosa else "0")
    if mimosa:
        assert app.selectbox(key="tool-guidance").value == app.selectbox(key="rfab-mimosa-condition-only").value == "unconstrained"
    else:
        for key in ("tool-task", "rfab-task"):
            next(pill for pill in app.get("button_group") if pill.key == key).set_value("nanobody")
    app.button(key="tool-apply").click().run()
    assert not app.exception
    assert app.selectbox(key="tool-framework").value == app.selectbox(key="rfab-framework").value == "h-NbBCII10"
    assert app.session_state["applied"]["task"] == "nanobody"
    assert app.session_state["applied"]["framework"] == "h-NbBCII10"
    if mimosa:
        assert app.session_state["applied"]["gpu_device"] == "2,3"
    else:
        assert app.session_state["applied"]["mimosa_enabled"] is False
        assert app.session_state["applied"]["mimosa_condition"] == "geometry_only"
        assert not any(widget.key == "tool-mimosa-particles-v2" for widget in app.number_input)
        canvas_toggle = app.checkbox(key="tool-mimosa_enabled")
        tile_toggle = app.checkbox(key="rfab-mimosa-enabled")
        assert canvas_toggle.label == tile_toggle.label
        canvas_toggle.check()
        tile_toggle.check()
        app.button(key="tool-apply").click().run()
        assert not app.exception
        assert app.selectbox(key="tool-mimosa_condition").label == app.selectbox(key="rfab-mimosa-condition").label
        assert app.number_input(key="tool-mimosa-particles-v2").value == app.number_input(key="rfab-mimosa-particles-v2").value
        assert app.session_state["applied"]["mimosa_enabled"] is True
        assert app.session_state["applied"]["mimosa_condition"] == "geometry_only"
        app.checkbox(key="tool-mimosa_enabled").uncheck()
        app.button(key="tool-apply").click().run()
        assert not app.exception
        assert app.session_state["applied"]["mimosa_enabled"] is False
        assert app.session_state["applied"]["mimosa_condition"] == "geometry_only"
    app.selectbox(key="tool-framework").set_value("custom")
    app.selectbox(key="rfab-framework").set_value("custom").run()
    assert not app.exception
    assert app.text_input(key="tool-framework-heavy-chain").value == app.text_input(key="rfab-heavy-chain").value == "H"
    assert not any(widget.key in {"tool-framework-light-chain", "rfab-light-chain"} for widget in app.text_input)
    canvas_file = app.selectbox(key="tool-framework-file")
    tile_file = app.selectbox(key="rfab-framework-upload")
    assert canvas_file.label == tile_file.label == "Framework PDB"
    assert canvas_file.value == tile_file.value == ""
    canvas_file.set_value(saved_file.name)
    tile_file.set_value(saved_file.name).run()
    assert not app.button(key="tool-apply").disabled
    app.text_input(key="tool-framework-heavy-chain").set_value("B")
    app.number_input(key="tool-cpu_cores").set_value(6)
    app.number_input(key="tool-rf2-seed").set_value(123)
    app.text_input(key="tool-loop-length-H1").set_value("9")
    app.selectbox(key="tool-gpu_device").set_value("all")
    app.button(key="tool-apply").click().run()
    assert not app.exception
    assert app.session_state["applied"]["custom_heavy_chain"] == "B"
    assert Path(app.session_state["applied"]["framework_pdb"]).read_bytes() == fixture_path.read_bytes()
    assert app.session_state["applied"]["cpu_cores"] == 6
    assert app.session_state["applied"]["gpu_device"] == "all"
    assert app.session_state["applied"]["rf2_seed"] == 123
    assert app.session_state["applied"]["loop_lengths"] == {"H1": "9"}
    app.checkbox(key="tool-generation_only").check()
    app.button(key="tool-apply").click().run()
    assert not app.exception
    assert app.session_state["applied"]["generation_only"] is True
    assert "rf2_seed" not in app.session_state["applied"]
    assert all(widget.key not in {"tool-rf2-seed", "tool-recycles", "tool-sequences"} for widget in app.number_input)
    assert any(widget.key == "tool-trajectories" for widget in app.checkbox)


@pytest.mark.parametrize("kind", ["tile_design_rfantibody", "tile_design_rfantibody_mimosa"])
def test_shared_mimosa_widgets_preserve_canvas_settings_and_tile_reset(kind, monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import mimosa_ui, rfantibody_ui

    saved_source = tmp_path / "structures" / "example.cif"
    saved_source.parent.mkdir()
    saved_source.touch()
    previews = []
    monkeypatch.setattr(rfantibody_ui, "user_input_root", lambda _: tmp_path)
    monkeypatch.setattr(mimosa_ui, "render_source_motif_viewer",
                        lambda path, chain, labels, **_: previews.append((path, chain, labels)))

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import node_request
from mn_molecular_design_studio.pipeline_node_ui import render_node_form
from mn_molecular_design_studio.rfantibody_ui import render_setup

kind = st.session_state["node-kind"]
target_params = {"target_pdb": "/test/input.pdb", "target_chains": ["X"]}
target = {"id": "target", "data": {"kind": "target", "label": "Saved target", "params": target_params}}
node = {"id": "tool", "data": {"kind": kind, "label": "Design",
    "params": {"workflow_parameters": {"mimosa_complex": st.session_state["saved-source"], "mimosa_resampling_interval": 60,
                                       "mimosa_binder_chain": "A", "mimosa_source_positions": "1",
                                       "mimosa_enabled": True, "mimosa_condition": "sequence_fixed"}}}}
graph = {"nodes": [target, node], "edges": [{"source": "target", "target": "tool", "targetHandle": "target"}]}
values, _, action, _ = render_node_form(node, graph,
                                       key="tool", render_input=None, owner_id="qa")
if action == "apply":
    source = {"workflow_inputs": {"target": {"target": target_params}}}
    st.session_state["applied"] = node_request(kind, values, source, "Design")["parameters"]
render_setup({}, owner_id="qa", project_selector=lambda _: None, submit=lambda *args: None, mimosa_only=True)
""")
    app.session_state["node-kind"] = kind
    app.session_state["saved-source"] = str(saved_source)
    app.run()
    assert not app.exception
    assert previews == [(saved_source, "A", ["1"])]
    assert app.number_input(key="tool-mimosa-resampling-interval-v2").value == 60
    assert "tool-motif-datasets" in app.session_state
    assert app.button(key="rfab-mimosa-complex-datasets").label == "Import coordinates in Datasets"
    canvas_particles = app.number_input(key="tool-mimosa-particles-v2")
    tile_particles = app.number_input(key="rfab-mimosa-particles-v2")
    assert canvas_particles.label == tile_particles.label
    canvas_particles.set_value(7)
    tile_particles.set_value(8)
    app.text_input(key="tool-motif-residues").set_value("2")
    app.button(key="tool-apply").click().run()
    assert not app.exception
    assert app.session_state["applied"]["mimosa_num_particles"] == 7
    assert app.session_state["applied"]["mimosa_resampling_interval"] == 60
    assert app.session_state["applied"]["mimosa_complex"] == str(saved_source)
    assert app.session_state["applied"]["mimosa_source_positions"] == "2"
    assert app.session_state["applied"]["target_pdb"] == "/test/input.pdb"
    app.button(key="rfab-mimosa-restore-defaults").click().run()
    assert not app.exception
    assert app.number_input(key="rfab-mimosa-particles-v2").value == 4
    assert app.number_input(key="tool-mimosa-particles-v2").value == 7
    external_path = tmp_path / "external.cif"
    external_path.touch()
    blocked_source = saved_source.with_name("unowned.cif")
    blocked_source.symlink_to(external_path)
    previews.clear()
    app.session_state["saved-source"] = str(blocked_source)
    app.run()
    assert not app.exception
    assert previews == []


def test_rosetta_ligand_reference_is_a_separate_canvas_input():
    from mn_molecular_design_studio.pipeline_graph import capability_contract

    kind = "tile_docking_rosetta_ligand"
    assert [port["id"] for port in capability_contract(kind)["inputs"]] == [
        "target", "compounds", "reference_ligand",
    ]
    assert connection_compatibility("ligand_sdf_input", kind, target_handle="reference_ligand")["compatible"]
    assert not connection_compatibility("ligand_sdf_input", kind, target_handle="compounds")["compatible"]
    settings = {"center_x": 0, "center_y": 0, "center_z": 0}
    sources = {"target": {"target": {"target_pdb": "/test/receptor.pdb"}},
               "compounds": {"tile_artifact": {"path": "/test/compounds.json"}},
               "reference_ligand": {"tile_artifact": {"path": "/test/reference.sdf"}}}
    request = node_request(kind, {"workflow_parameters": settings}, {"workflow_inputs": sources}, "Dock")
    assert request["parameters"] == {
        **settings, "target_pdb": "/test/receptor.pdb", "compound_set_file": "/test/compounds.json",
        "reference_ligand_sdf": "/test/reference.sdf", "job_name": "Dock",
    }
    sources.pop("reference_ligand")
    request = node_request(kind, {"workflow_parameters": settings}, {"workflow_inputs": sources}, "Dock")
    assert "reference_ligand_sdf" not in request["parameters"]


def test_ligand_sdf_wires_use_the_workflows_registered_input_fields():
    from mn_molecular_design_studio.pipeline_graph import capability_contract

    ligand = {"tile_artifact": {"path": "/test/ligand.sdf"}}
    complex_ = {"tile_artifact": {"path": "/test/complex.pdb"}}
    for kind in ("tile_md_openmm", "tile_md_gromacs"):
        assert connection_compatibility("ligand_sdf_input", kind, target_handle="ligand")["compatible"]
        assert connection_compatibility("tile_md_amber_prepare", kind, target_handle="amber_system")["compatible"]
        assert [port["id"] for port in capability_contract(kind)["inputs"]] == ["complex", "ligand", "amber_system"]
        config = {"ligand_key": "LIG"}
        tiles.validate_parameters(tiles.TILES[kind], config, {"complex", "ligand"}, runnable=True)
        request = node_request(kind, {"workflow_parameters": config},
                               {"workflow_inputs": {"complex": complex_, "ligand": ligand}}, "MD")
        assert request["parameters"]["complex_pdb"] == "/test/complex.pdb"
        assert request["parameters"]["ligand_sdf"] == "/test/ligand.sdf"
        assert "prepared_amber_system_file" not in request["parameters"]
        if kind == "tile_md_gromacs":
            sources = {"complex": complex_, "ligand": ligand, "amber_system": {"tile_artifact": {"path": "/test/amber.zip"}}}
            request = node_request(kind, {"workflow_parameters": config}, {"workflow_inputs": sources}, "MD")
            assert request["parameters"]["prepared_amber_system_file"] == "/test/amber.zip"
    kind = "tile_generation_lddm"
    assert connection_compatibility("ligand_sdf_input", kind, target_handle="reference_ligand")["compatible"]
    assert tiles.connected_parameter_names(tiles.TILES[kind], "reference_ligand") == {"reference_ligand_sdf"}


def test_canvas_workflow_form_reads_the_registry_and_keeps_wired_fallbacks():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES
target = {"id": "target", "data": {"label": "Receptor"}}
node = {"id": "docking", "data": {"label": "Vina"}}
graph = {"nodes": [target, node], "edges": [{"source": "target", "target": "docking", "targetHandle": "target"}]}
settings = {"target_pdb": "/test/fallback.pdb", "center_x": 0.0}
st.session_state["values"], st.session_state["ready"] = _render_tile_workflow_settings(
    TILES["tile_docking_vina"], settings, node, graph, "tool")
""").run()
    assert not app.exception
    assert app.number_input(key="tool-center_x").value == 0.0
    assert app.number_input(key="tool-center_y").value is None
    assert not any(widget.key == "tool-target_pdb" for widget in app.text_input)
    assert app.session_state["values"] == {"target_pdb": "/test/fallback.pdb", "center_x": 0.0}
    app.number_input(key="tool-center_y").set_value(2.5).run()
    assert not app.exception
    assert app.session_state["values"]["center_y"] == 2.5


@pytest.mark.parametrize(("engine", "parameter", "widget", "initial"), [
    ("vina", "exhaustiveness", "exhaustiveness", 48),
    ("autodock_gpu", "nrun", "nrun", 22),
    ("gnina", "compound_workers", "compound-workers", 3),
    ("unidock_pro", "retained_pose_count", "retained-poses", 12),
    ("rosetta_ligand", "replicates", "replicates", 2),
])
def test_docking_nodes_use_shared_settings_with_connected_sources(engine, parameter, widget, initial):
    from streamlit.testing.v1 import AppTest

    kind = f"tile_docking_{engine}"
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES

nodes = [{{"id": "target", "data": {{"label": "Saved receptor"}}}},
         {{"id": "compounds", "data": {{"label": "Saved compounds"}}}}]
node = {{"id": "docking", "data": {{"kind": {kind!r}, "label": "Docking"}}}}
graph = {{"nodes": [*nodes, node], "edges": [
    {{"source": source, "target": "docking", "targetHandle": source}} for source in ("target", "compounds")
]}}
st.session_state["values"], st.session_state["ready"] = _render_tile_workflow_settings(
    TILES[{kind!r}], {{{parameter!r}: {initial}}}, node, graph, "tool",
)
""").run()
    assert not app.exception
    assert not any(field.key in {"tool-target_pdb", "tool-compound_set_file"} for field in app.text_input)
    assert app.number_input(key=f"tool-{widget}").value == initial
    app.number_input(key=f"tool-{widget}").set_value(initial + 1).run()
    assert not app.exception
    assert app.session_state["values"] == {parameter: initial + 1}
    assert app.session_state["ready"]


@pytest.mark.parametrize("kind", ["tile_bioemu2", "tile_bioemu2_cuda"])
def test_bioemu2_nodes_share_sampling_controls_for_connected_runs(kind):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES

source = {{"id": "source", "data": {{"label": "Saved structures"}}}}
node = {{"id": "tool", "data": {{"kind": {kind!r}, "label": "BioEmu-2"}}}}
graph = {{"nodes": [source, node], "edges": [{{"source": "source", "target": "tool", "targetHandle": "candidates"}}]}}
st.session_state["values"], st.session_state["ready"] = _render_tile_workflow_settings(
    TILES[{kind!r}], {{"num_samples": 3, "lag_time_ns": 1.5, "num_steps": 80}}, node, graph, "tool",
)
""").run()
    assert not app.exception
    assert app.session_state["ready"]
    assert app.number_input(key="tool-bioemu2-lag-time").value == 1.5
    steps = "tool-bioemu2-cuda-num-steps" if kind.endswith("_cuda") else "tool-bioemu2-num-steps"
    assert app.number_input(key=steps).value == 80
    app.number_input(key="tool-bioemu2-num-samples").set_value(7).run()
    assert not app.exception
    assert app.session_state["values"]["num_samples"] == 7
    assert "structure_paths" not in app.session_state["values"]
    assert "candidates_jsonl" not in app.session_state["values"]


@pytest.mark.parametrize(("kind", "saved", "widget_key", "setting", "value"), [
    ("tile_affinity_nesso", {"recycling_steps": 8, "gpu_device": "2"}, "tool-recycles", "recycling_steps", 12),
    ("tile_generation_omtra", {"requested_count": 24, "engine_settings": {"integration_steps": 150}},
     "tool-count", "requested_count", 32),
])
def test_ligand_canvas_controls_keep_saved_options_and_wired_inputs(kind, saved, widget_key, setting, value):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES

source = {{"id": "source", "data": {{"label": "Saved structure"}}}}
node = {{"id": "tool", "data": {{"kind": {kind!r}, "label": "Tool"}}}}
graph = {{"nodes": [source, node], "edges": [{{"source": "source", "target": "tool", "targetHandle": "target"}}]}}
st.session_state["values"], st.session_state["ready"] = _render_tile_workflow_settings(
    TILES[{kind!r}], {saved!r}, node, graph, "tool",
)
""").run()
    assert not app.exception
    assert app.number_input(key=widget_key).value == saved[setting]
    assert not any(widget.key == "tool-target_pdb" for widget in app.text_input)
    app.number_input(key=widget_key).set_value(value).run()
    assert not app.exception
    assert app.session_state["ready"]
    assert app.session_state["values"] == {**saved, setting: value}


def test_library_canvas_reuses_tile_sampling_and_clustering_controls():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES

source = {"id": "library", "data": {"kind": "tile_prepare_library", "label": "Fingerprint library"}}
centroids = {"id": "centroids", "data": {"kind": "tile_library_centroids", "label": "Centroids"}}
selected = st.session_state.get("step", "library")
node = source if selected == "library" else centroids
graph = {"nodes": [source, centroids], "edges": [{"source": "library", "target": "centroids", "targetHandle": "features"}]}
initial = {"source_files": ["/external/input.sdf"], "id_column": ""} if selected == "library" else {
    "clustering_method": "hierarchical", "chunk_count": 8, "source_sample_size": 24, "target_reduction_factor": 4,
}
st.session_state["values"], st.session_state["ready"] = _render_tile_workflow_settings(
    TILES[node["data"]["kind"]], initial, node, graph, selected,
)
""").run()
    assert not app.exception
    assert app.session_state["values"]["id_column"] == ""
    app.selectbox(key="library-selection-mode").select("random_sample").run()
    assert not app.session_state["ready"]
    app.text_input(key="library-max-records").set_value("24").run()
    assert app.session_state["ready"]
    assert app.session_state["values"]["max_records"] == 24

    app.session_state["step"] = "centroids"
    app.run()
    assert not app.exception
    assert not any(widget.key == "centroids-feature_manifest" for widget in app.text_input)
    assert app.number_input(key="centroids-chunk-count").value == 8
    assert app.number_input(key="centroids-source-sample-size").value == 24
    assert app.number_input(key="centroids-stop-factor").value == 4
    app.selectbox(key="centroids-method").select("exact").run()
    assert not app.exception
    assert app.session_state["values"]["source_sample_size"] == 0


def test_amber_canvas_selects_dataset_coordinates_and_the_bound_residue(database, monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest

    from mn_molecular_design_studio import datasets, molecule_imports
    from test_ligand_tools import _write_gromacs_inputs

    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    complex_path, ligand_path = _write_gromacs_inputs(tmp_path)
    complex_bytes = complex_path.read_bytes()
    extra = b"HETATM    5  C1  COF B 502       1.000   1.000   1.000  1.00 20.00           C\n"
    complex_bytes = complex_bytes.replace(b"END\n", extra + b"END\n")
    origin = datasets.input_origin(USER)
    for data, name, group in ((complex_bytes, "complex.pdb", "Saved complex"),
                              (ligand_path.read_bytes(), "ligand.sdf", "Saved ligand")):
        database.import_records(USER, datasets.input_records(molecule_imports.parse_structure(data, name)),
                                name=group, origin=origin)

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES
st.session_state["_molecular_database_user"] = {USER!r}
node = {{"id": "amber", "data": {{"label": "Prepare Amber system", "kind": "tile_md_amber_prepare"}}}}
st.session_state["values"], st.session_state["ready"] = _render_tile_workflow_settings(
    TILES["tile_md_amber_prepare"], st.session_state.get("saved", {{}}),
    node, {{"nodes": [node], "edges": []}}, st.session_state.get("editor", "amber"),
)
""").run()
    assert not app.exception
    complex_picker = next(field for field in app.selectbox if field.label == "Protein–ligand complex (PDB)")
    ligand_picker = next(field for field in app.selectbox if field.label == "Matching ligand (SDF)")
    complex_picker.select(complex_picker.options[0])
    ligand_picker.select(ligand_picker.options[0]).run()
    residues = next(field for field in app.selectbox if field.label == "Bound ligand residue")
    assert residues.options == ["LIG · chain A · residue 501 · 3 heavy atoms", "COF · chain B · residue 502 · 1 heavy atoms"]
    assert residues.value is None
    residues.set_value("COF|B|502|_").run()
    assert not app.session_state["ready"]
    assert any("does not match the selected PDB residue" in message.value for message in app.error)
    app.selectbox(key=residues.key).set_value("LIG|A|501|_").run()
    app.selectbox(key="amber-openmm-water_model").set_value("opc").run()
    app.selectbox(key="amber-openmm-charge_method").set_value("am1bcc").run()
    values = app.session_state["values"]
    assert app.session_state["ready"] and not app.exception
    assert values["ligand_key"] == "LIG|A|501|_"
    assert values["water_model"] == "opc" and values["charge_method"] == "am1bcc"
    assert {field.label for field in app.selectbox} >= {
        "Simulation engine", "Ligand force field", "Protein force field", "Solvent box",
    }
    tiles.validate_parameters(tiles.TILES["tile_md_amber_prepare"], values, set(), runnable=True)

    app.session_state["saved"] = values
    app.session_state["editor"] = "amber-reopened"
    app.run()
    assert not app.exception and app.session_state["values"] == values
    assert next(field for field in app.selectbox if field.label == "Protein–ligand complex (PDB)").value
    assert next(field for field in app.selectbox if field.label == "Matching ligand (SDF)").value


def test_openmm_template_selects_dataset_pdb_and_uses_the_prepared_complex(database, monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest

    from mn_molecular_design_studio import datasets, molecule_imports
    from mn_molecular_design_studio.pipeline_graph import new_graph, validate_graph
    from test_ligand_tools import _write_gromacs_inputs

    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    with pytest.raises(ValueError, match="Choose a source PDB from Datasets"):
        validate_graph(new_graph("md_simulation"), require_inputs=True, require_files=False)
    complex_path, ligand_path = _write_gromacs_inputs(tmp_path)
    origin = datasets.input_origin(USER)
    for path in (complex_path, ligand_path):
        database.import_records(USER, datasets.input_records(molecule_imports.parse_structure(path.read_bytes(), path.name)),
                                name=f"Saved {path.stem}", origin=origin)

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import new_graph
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

st.session_state["_molecular_database_user"] = {USER!r}
if "graph" not in st.session_state:
    st.session_state["graph"] = new_graph("md_simulation")
graph = st.session_state["graph"]
step = st.session_state.get("step", "tile_complex_prepare")
node = next(item for item in graph["nodes"] if item["id"] == step)
values, label, action, _ = render_node_form(node, graph, key=step, render_input=None, owner_id={USER["id"]!r})
if action == "apply":
    node["data"]["params"] = values
""").run()
    assert not app.exception
    assert not any(field.label == "Source pdb *" for field in app.text_input)
    assert not app.text_area
    from test_pipeline_saved_inputs import _open, _use
    from mn_molecular_design_studio.pipeline_saved_inputs import options
    source = "tile_complex_prepare-source_pdb"
    _open(app, source)
    complex_picker = next(field for field in app.selectbox if field.label == "Structure to prepare (PDB)")
    complex_picker.select(next(iter(options(database, USER, "", "structure"))))
    _open(app, source)
    _use(app, source)
    next(field for field in app.checkbox if field.label == "Keep selected residue ranges").set_value(True).run()
    assert not app.exception
    assert next(field for field in app.number_input if field.label == "First residue").value == 1
    app.button(key="tile_complex_prepare-apply").click().run()
    prep = app.session_state["graph"]["nodes"][0]["data"]["params"]["workflow_parameters"]
    assert Path(prep["source_pdb"]).read_bytes() == complex_path.read_bytes()
    assert json.loads(prep["trim_ranges_json"]) == {"A": [1, 1]}

    app.session_state["step"] = "tile_md_openmm"
    app.run()
    assert not app.exception
    assert not any(field.label == "Protein–ligand complex (PDB)" for field in app.selectbox)
    assert not any(field.label == "Bound ligand residue key" for field in app.text_input)
    residues = next(field for field in app.selectbox if field.label == "Bound ligand residue")
    assert residues.options == ["LIG · chain A · residue 501 · 3 heavy atoms"]
    assert residues.value == "LIG|A|501|_"
    ligand = "tile_md_openmm-ligand_sdf"
    _open(app, ligand)
    matching_ligand = next(field for field in app.selectbox if field.label == "Matching ligand (SDF)")
    matching_ligand.select(next(iter(options(database, USER, "", "structure", formats=("sdf",)))))
    _open(app, ligand)
    _use(app, ligand)
    app.selectbox(key="tile_md_openmm-preparation_protocol").set_value("roe_brooks_2020").run()
    app.number_input(key="tile_md_openmm-production_ns").set_value(10).run()
    app.selectbox(key="tile_md_openmm-timestep_fs").set_value(4.0).run()
    app.checkbox(key="tile_md_openmm-hydrogen_mass_repartitioning").uncheck().run()
    assert app.button(key="tile_md_openmm-apply").disabled
    app.checkbox(key="tile_md_openmm-hydrogen_mass_repartitioning").check().run()
    app.button(key="tile_md_openmm-apply").click().run()
    graph = app.session_state["graph"]
    settings = graph["nodes"][1]["data"]["params"]
    assert settings["workflow_parameters"]["production_ns"] == 10.0
    assert settings["workflow_parameters"]["timestep_fs"] == 4.0
    assert settings["workflow_parameters"]["preparation_protocol"] == "roe_brooks_2020"
    assert not any(field in settings["workflow_parameters"] for field in ("complex_pdb", "source_pdb"))
    validate_graph(graph, require_inputs=True, require_files=False)
    request = node_request("tile_md_openmm", settings, {
        "workflow_inputs": {"complex": {"tile_artifact": {"path": "/test/prepared_complex.pdb"}}},
    }, "MD")
    assert request["parameters"]["complex_pdb"] == "/test/prepared_complex.pdb"
    assert request["parameters"]["ligand_sdf"] == settings["workflow_parameters"]["ligand_sdf"]
    assert Path(request["parameters"]["ligand_sdf"]).is_file()

    app.session_state["step"] = "md_analysis"
    app.run()
    assert not app.exception
    assert app.text_input(key="md_analysis-ligand_selection").value == ""
    assert any(expander.label == "Optional settings" for expander in app.expander)
    app.text_input(key="md_analysis-end_ns").set_value("-1").run()
    assert app.button(key="md_analysis-apply").disabled
    app.session_state["step"] = "results"
    app.run()
    assert not app.exception
    assert any("Review each replica" in message.value for message in app.info)


def test_openmm_canvas_exposes_the_standalone_preparation_protocols():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES
node = {"id": "md", "data": {"label": "OpenMM"}}
amber = {"id": "amber", "data": {"label": "Amber preparation"}}
edges = [{"source": "amber", "target": "md", "targetHandle": "amber_system"}]
st.session_state["values"], _ = _render_tile_workflow_settings(
    TILES["tile_md_openmm"], {}, node,
    {"nodes": [node, amber], "edges": edges if st.session_state.get("connected") else []}, "md",
)
""").run()
    protocol = app.selectbox(key="md-preparation_protocol")
    assert protocol.options == ["Standard staged", "Roe–Brooks · density plateau"]
    app.toggle(key="md-preparation_protocol-details").set_value(True).run()
    assert any("250 steps at 1 fs per stage" in entry.value for entry in app.markdown)
    protocol = app.selectbox(key="md-preparation_protocol")
    protocol.set_value("roe_brooks_2020").run()
    assert not app.exception
    assert app.session_state["values"]["preparation_protocol"] == "roe_brooks_2020"
    assert any("10 · NPT density stabilization" in entry.value for entry in app.markdown)
    assert any("checks for a plateau every 1 ns" in entry.value for entry in app.caption)
    assert app.text_input(key="md-mmgbsa_backend").value == "openmm_gbsa"

    app.session_state["connected"] = True
    app.run()
    assert not app.exception
    assert any("Connected step · Amber preparation" == entry.value for entry in app.caption)
    assert not any(field.label == "Bound ligand residue" for field in app.selectbox)
    assert not {"md-mmgbsa_backend", "md-water_model"} & {field.key for field in app.text_input}
    assert app.session_state["values"]["preparation_protocol"] == "roe_brooks_2020"


def test_saved_openmm_protocol_versions_are_private_and_pipeline_pinned(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest

    from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.mn_ligand.openmm_protocols import (
        roe_brooks_recipe, validate_recipe_version,
    )
    from mn_molecular_design_studio.openmm_protocol_library import list_openmm_protocols, save_openmm_protocol

    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(tmp_path))
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    owner = USER["id"]
    recipe = roe_brooks_recipe()
    first = save_openmm_protocol(owner, "Test refinement", recipe)
    recipe["stages"][1]["steps"] = 20000
    second = save_openmm_protocol(owner, "Test refinement", recipe, previous=first)
    assert second["id"] == first["id"] and second["version"] == 2
    assert list_openmm_protocols(owner) == [second]
    assert not list_openmm_protocols("b" * 32)
    assert validate_recipe_version(first)["recipe"]["stages"][1]["steps"] == 15000
    with pytest.raises(ValueError, match="newer saved version"):
        save_openmm_protocol(owner, "Test refinement", recipe, previous=first)
    with pytest.raises(ValueError, match="differs from its saved version"):
        validate_recipe_version({**first, "recipe": recipe})

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES
node = {{"id": "md", "data": {{"label": "OpenMM"}}}}
st.session_state["values"], _ = _render_tile_workflow_settings(
    TILES["tile_md_openmm"], {{"preparation_protocol": "roe_brooks_2020", "preparation_recipe": {first!r}}},
    node, {{"nodes": [node], "edges": []}}, "md", owner_id={owner!r},
)
""").run()
    assert not app.exception
    picker = app.selectbox(key="md-preparation_protocol")
    assert picker.options[-2:] == ["Test refinement · v2", "Test refinement · v1"]
    assert app.session_state["values"]["preparation_recipe"] == first
    picker.set_value(second["revision"]).run()
    assert app.session_state["values"]["preparation_recipe"] == second


def test_shared_openmm_presets_can_only_be_revised_by_research_instructor(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest

    from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.mn_ligand.openmm_protocols import (
        STANDARD_STAGED, standard_staged_recipe,
    )
    from mn_molecular_design_studio.openmm_protocol_library import list_shared_openmm_protocols, publish_openmm_protocol

    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(tmp_path))
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    owner = {**USER, "role": "admin", "username": "research_instructor"}
    recipe = {**standard_staged_recipe(), "nvt_steps": 6000}
    with pytest.raises(PermissionError, match="Only Research Instructor"):
        publish_openmm_protocol({**owner, "username": "other_admin"}, "Shared staged", recipe, base=STANDARD_STAGED)
    record = publish_openmm_protocol(owner, "Shared staged", recipe, base=STANDARD_STAGED)
    assert list_shared_openmm_protocols() == [record]
    source = f"""
import streamlit as st
from mn_molecular_design_studio.openmm_protocol_ui import render_openmm_protocol
user = st.session_state["test_user"]
st.session_state["_molecular_database_user"] = user
st.session_state["output"] = render_openmm_protocol(
    "current_staged", key="test-protocol", owner_id=user["id"], saved_recipe={record!r},
)
"""
    app = AppTest.from_string(source)
    app.session_state["test_user"] = USER
    app.run()
    assert not app.exception
    assert app.session_state["output"] == (STANDARD_STAGED, record)
    assert app.button(key="test-protocol-edit").label == "Duplicate and edit"
    assert not any(field.key == "test-protocol-publish" for field in app.button)
    app.session_state["test_user"] = owner
    app.run()
    assert app.button(key="test-protocol-publish").label == "Edit shared preset"
    app.button(key="test-protocol-publish").click().run()
    assert not app.exception
    assert app.number_input(key=f"test-protocol-editing-{record['revision']}-shared-nvt_steps").value == 6000
    app.number_input(key=f"test-protocol-editing-{record['revision']}-shared-nvt_steps").set_value(8000)
    next(field for field in app.button if field.label == "Publish shared version").click().run()
    assert not app.exception
    version_two, = list_shared_openmm_protocols()
    assert version_two["version"] == 2 and version_two["recipe"]["nvt_steps"] == 8000
    assert app.session_state["output"] == (STANDARD_STAGED, version_two)


def test_connected_openmm_uses_verified_amber_inputs_at_submission(tmp_path, monkeypatch):
    from mn_molecular_design_studio.capability_pipeline import add_followup, build_capability_graph
    from mn_molecular_design_studio.cluster.service import schema_check
    from mn_molecular_design_studio.engine.workflow_engine.core import jobs
    from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import validate_workflow_request
    from mn_molecular_design_studio.engine.workflow_engine.workflows import ligand_tools
    from mn_molecular_design_studio.md_amber_system import AMBER_TOPOLOGIES, read_amber_system
    from mn_molecular_design_studio.md_repetition import expand
    from test_ligand_tools import _write_gromacs_inputs

    complex_path, ligand_path = _write_gromacs_inputs(tmp_path)
    options = dict(forcefield_method="gaff2", protein_forcefield_method="ff19SB", water_model="opc",
                   box_shape="cube", padding_nm=1.5, ionic_strength=0.1, charge_method="am1bcc")
    graph = add_followup(build_capability_graph("tile_md_amber_prepare"), "tile_md_openmm", handoff=True)
    amber = next(node for node in graph["nodes"] if node["data"]["kind"] == "tile_md_amber_prepare")
    amber["data"]["params"]["workflow_parameters"] = {
        "complex_pdb": str(complex_path), "ligand_sdf": str(ligand_path), "ligand_key": "LIG|A|501|_", **options,
    }
    md = next(node for node in graph["nodes"] if node["data"]["kind"] == "tile_md_openmm")
    md["data"]["params"]["workflow_parameters"] = {
        "preparation_protocol": "roe_brooks_2020", "production_ns": 10, "replica_count": 2,
    }
    planned = schema_check({"graph": graph}, "pipeline", tmp_path)["graph"]
    compiled = expand(planned)
    schema_check({"graph": compiled}, "pipeline", tmp_path)
    md["data"]["params"]["workflow_parameters"].update(
        ligand_key="stale", water_model="tip3p", mmgbsa_backend="openmm_gbsa", forcefield_method="openff-2.2.0",
    )
    schema_check({"graph": graph}, "pipeline", tmp_path)

    monkeypatch.setattr(jobs, "runs_root", lambda: tmp_path / "runs")
    monkeypatch.setattr(ligand_tools, "openmm_md_runner_readiness", lambda: {"ready": True, "source": str(tmp_path)})
    monkeypatch.setattr(ligand_tools, "load_manifest", lambda _: {"image": "fixture", "gpu": False})

    def fake_prepare(run_dir, *args, **kwargs):
        md_root = run_dir / "artifacts/md"
        topology = md_root / "ambertools_topology"
        topology.mkdir()
        for name in AMBER_TOPOLOGIES:
            (topology / name).write_text(f"%VERSION  DATE = test\n%FLAG TITLE\n{name}\n")
        for name in ("complex.inpcrd", "complex_solvated.pdb", "ligand.mol2", "ligand.frcmod"):
            (topology / name).write_text(name)
        (md_root / "result.json").write_text(json.dumps({
            "success": True, "ambertools_topology": {"status": "success", "solvation": {"fixture": True}},
        }))
        return 0

    monkeypatch.setattr(ligand_tools, "run_docker_job", fake_prepare)
    prep_request = node_request("tile_md_amber_prepare", amber["data"]["params"], {}, "Prepare Amber")
    request_path = tmp_path / "request.json"
    request_path.write_text(json.dumps(prep_request))
    assert validate_workflow_request(request_path)["valid"]
    child = ligand_tools.run_prepare_amber_md(complex_path, ligand_path, "LIG|A|501|_", **options)
    output = _tile_output("tile_md_amber_prepare", child, {}, owner_id="owner", project_id="project")
    assert _cache_valid(output)
    request = node_request("tile_md_openmm", md["data"]["params"], {"workflow_inputs": {
        "amber_system": output, "ligand": {"tile_artifact": {"path": "/old/wired/ligand.sdf"}},
    }}, "OpenMM")
    params = request["parameters"]
    assert params == {
        **options, "complex_pdb": str(child / "artifacts/input/complex.pdb"),
        "ligand_sdf": str(child / "artifacts/input/ligand.sdf"),
        "ligand_key": "LIG|A|501|_",
        "prepared_amber_system_file": str(child / "artifacts/prepared_amber_system.zip"),
        "mmgbsa_backend": "ambertools_mmpbsa", "preparation_protocol": "roe_brooks_2020",
        "production_ns": 10, "replica_count": 2,
    }
    request_path.write_text(json.dumps(request))
    assert validate_workflow_request(request_path)["valid"]
    _, provenance = read_amber_system(Path(params["prepared_amber_system_file"]), Path(params["complex_pdb"]),
                                      Path(params["ligand_sdf"]), params)
    assert provenance["source_run_id"] == child.name
    Path(params["ligand_sdf"]).write_text("modified")
    assert not _cache_valid(output)
    with pytest.raises(ValueError, match="does not match its saved complex and ligand"):
        node_request("tile_md_openmm", md["data"]["params"], {"workflow_inputs": {"amber_system": output}}, "OpenMM")


def test_manifest_handoff_requires_real_artifact_and_checks_its_digest(tmp_path):
    run = tmp_path / "ligand-generation" / "fixture"
    run.mkdir(parents=True)
    data = run / "compound_set.json"
    data.write_text('{"compounds": []}')
    (run / "metadata.json").write_text(json.dumps({"status": "completed"}))
    (run / "result.json").write_text(json.dumps({
        "success": True, "outputs": {"generated_compound_set": "compound_set.json"},
    }))
    output = _tile_output("tile_generation_omtra", run, {}, owner_id="user", project_id="project")
    assert output["tile_artifact"]["path"] == str(data)
    assert _cache_valid(output)
    data.write_text('{"compounds": ["changed"]}')
    assert not _cache_valid(output)
    data.unlink()
    with pytest.raises(ValueError, match="unavailable"):
        _tile_output("tile_generation_omtra", run, {}, owner_id="user", project_id="project")


def test_library_registration_feeds_the_recorded_manifest_and_id(tmp_path):
    output_file = tmp_path / "features.json"
    output_file.write_text('{"library_id": "fixture"}')
    adapter = tiles.TILES["tile_prepare_library"]
    source = tiles.artifact_output(adapter, tmp_path,
                                   {"outputs": {"feature_manifest": str(output_file), "library_id": "fixture"}})
    request = node_request("tile_library_centroids", {
        "workflow_parameters": {"output_directory": "/test/centroids", "library_id": "different"},
    }, {"workflow_inputs": {"features": source}}, "Centroids")
    assert request["parameters"]["library_id"] == "fixture"
    assert request["parameters"]["feature_manifest"] == str(output_file)


def test_pipeline_tools_reject_undeclared_parameters_and_missing_inputs():
    tile = tiles.TILES["tile_md_openmm"]
    with pytest.raises(ValueError, match="unknown_control"):
        tiles.validate_parameters(tile, {"unknown_control": False}, set(), runnable=False)
    with pytest.raises(ValueError, match="ligand_sdf"):
        tiles.validate_parameters(tile, {}, {"complex"}, runnable=True)


def test_omtra_pharmacophore_mode_requires_the_pharmit_input():
    tile = tiles.TILES["tile_generation_omtra"]
    params = {"target_pdb": "/work/target.pdb"}
    with pytest.raises(ValueError, match="pharmacophore_json"):
        tiles.workflow_request(tile, params, {}, "OMTRA", design_mode="pharmacophore")
    params["pharmacophore_json"] = "/work/pharmacophore.json"
    request = tiles.workflow_request(tile, params, {}, "OMTRA", design_mode="pharmacophore")
    assert request["parameters"] == params


@pytest.mark.parametrize("mode", ["sample-equilibrium", "predict-structure"])
def test_bioemu2_sequence_modes_require_sequences_and_reject_structure_connections(mode):
    tile = tiles.TILES["tile_bioemu2"]
    with pytest.raises(ValueError, match="protein chain sequence"):
        tiles.validate_parameters(tile, {"mode": mode, "protein_sequences": []}, set(), runnable=True)
    settings = {"mode": mode, "protein_sequences": ["ACDEFGHIK"]}
    with pytest.raises(ValueError, match="require protein sequences"):
        tiles.validate_parameters(tile, settings, {"candidates"}, runnable=True)
    request = tiles.workflow_request(tile, settings, {}, "BioEmu-2")
    assert request["parameters"]["mode"] == mode


def test_bioemu2_propagation_accepts_uploaded_structures_or_candidate_input():
    tile = tiles.TILES["tile_bioemu2"]
    with pytest.raises(ValueError, match="starting structure"):
        tiles.validate_parameters(tile, {}, set(), runnable=True)
    tiles.validate_parameters(tile, {}, {"candidates"}, runnable=True)
    settings = {"mode": "propagate", "structure_paths": ["/work/complex.cif"]}
    with pytest.raises(ValueError, match="one complete candidate collection"):
        tiles.validate_parameters(tile, settings, {"candidates"}, runnable=True)
    request = tiles.workflow_request(tile, settings, {}, "BioEmu-2")
    assert request["parameters"]["structure_paths"] == ["/work/complex.cif"]


@pytest.mark.parametrize("empty", [None, "", "  "])
def test_md_starter_requires_a_ligand_input_before_queuing(empty):
    from mn_molecular_design_studio.pipeline_graph import PipelineInputError, new_graph, validate_graph

    graph = new_graph("md_simulation")
    steps = {node["id"]: node["data"]["params"] for node in graph["nodes"]}
    steps["tile_complex_prepare"]["workflow_parameters"] = {"source_pdb": "complex.pdb"}
    steps["tile_md_openmm"]["workflow_parameters"] = {"ligand_sdf": empty, "ligand_key": "LIG"}

    validate_graph(graph)
    with pytest.raises(PipelineInputError, match="ligand_sdf") as exc:
        validate_graph(graph, require_inputs=True, require_files=False)
    assert exc.value.node_id == "tile_md_openmm"


def test_tool_input_digests_track_explicit_files_and_preserve_inline_values(tmp_path):
    inputs = tmp_path / "inputs.json"
    unrelated = tmp_path / "unrelated.txt"
    unrelated.write_text("unrelated")
    inputs.write_text(json.dumps({"text": str(unrelated)}))
    settings = {"source_files": [str(inputs)], "sequence": str(unrelated), "source_name": str(unrelated)}
    initial = tiles.input_digests(settings, tmp_path)
    assert set(initial) == {str(inputs)}
    inputs.write_text('{"updated": true}')
    assert tiles.input_digests(settings, tmp_path) != initial


def test_tool_input_digests_leave_peer_paths_for_the_owning_worker(tmp_path, monkeypatch):
    from mn_molecular_design_studio.cluster import config

    monkeypatch.setattr(config, "identity", lambda: "local-workstation")
    local = tmp_path / "explicit.cif"
    local.write_text("data_target\n")
    remote = "cluster://peer-workstation/refolding-validation/saved/artifacts/normalized_candidates/candidates.jsonl"
    assert set(tiles.input_digests({"candidates_jsonl": remote, "target_pdb": str(local)}, tmp_path)) == {str(local)}


def test_saved_run_uses_the_exact_candidate_manifest_for_acceptance():
    kind = "tile_validation_acceptance"
    settings = {"acceptance_policy": {"rules": []}}
    source = {"deferred_run_source": True, "run_dir": "/work/design/cohort",
              "candidates_jsonl": "/work/design/cohort/artifacts/normalized_candidates/candidates.jsonl"}
    request = source_request(kind, {"workflow_parameters": settings}, source, "Saved Run")
    assert request["workflow"] == tiles.TILES[kind].workflow
    assert request["parameters"]["source_run_dir"] == source["run_dir"]
    assert request["parameters"]["candidates_jsonl"] == source["candidates_jsonl"]
    assert all(request["parameters"][key] == value for key, value in settings.items())
    assert connection_compatibility("run_source", kind, target_handle="candidates")["compatible"]


def test_canvas_acceptance_controls_preserve_and_edit_a_legacy_policy():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

policy = {"rules": [{"field": "calibration_error", "operator": "<=", "value": 0.123456789}],
          "informational_scores": ["check_a"], "ranking_metric": "check_a", "note": "Inherited"}
source = {"id": "source", "data": {"kind": "run_source", "label": "Existing Run", "params": {}}}
node = {"id": "step", "data": {"kind": "tile_validation_acceptance", "label": "Acceptance", "params": {
    "workflow_parameters": {"acceptance_policy": policy},
}}}
graph = {"nodes": [source, node], "edges": [{"source": "source", "target": "step", "targetHandle": "candidates"}]}
values, _, action, _ = render_node_form(node, graph, key="test", render_input=None, owner_id="qa")
st.session_state.update(original=policy, policy=values["workflow_parameters"]["acceptance_policy"], action=action)
""").run()
    assert not app.exception
    assert app.session_state["policy"] == app.session_state["original"]
    threshold_key = next(widget.key for widget in app.text_input if widget.key.endswith("-threshold-calibration_error"))
    assert app.text_input(key=threshold_key).value == "0.123456789"
    app.text_input(key=threshold_key).set_value("0.15").run()
    app.button(key="test-apply").click().run()
    assert not app.exception
    assert app.session_state["action"] == "apply"
    policy = app.session_state["policy"]
    assert "rules" not in policy
    assert policy["mandatory_filters"] == [{"field": "calibration_error", "operator": "<=", "value": 0.15, "metric_id": ""}]
    assert policy["informational_scores"] == ["check_a"]
    assert policy["ranking_metric"] == "check_a"
    assert policy["note"] == "Inherited"


@pytest.mark.parametrize(("kind", "source_setting", "source_value", "option"), [
    ("peptide_trap", "scaffold_ids", ["C104.1"], "max_registers"),
    ("kejia_idr", "template_library", "walle2", "max_templates"),
])
def test_template_nodes_keep_connected_inputs_and_shared_settings(kind, source_setting, source_value, option):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

target = {{"id": "target", "data": {{"kind": "target", "label": "Target", "params": {{"target_input": "idr"}}}}}}
node = {{"id": "step", "data": {{"kind": {kind!r}, "label": "Template step", "params": {{
    {source_setting!r}: {source_value!r}, {option!r}: 7,
}}}}}}
graph = {{"nodes": [target, node], "edges": [{{"source": "target", "target": "step", "targetHandle": "in"}}]}}
st.session_state["params"] = render_node_form(node, graph, key="test", render_input=None, owner_id="qa")[0]
""").run()
    assert not app.exception
    assert not any(widget.key == "test-target_sequence" for widget in app.text_area)
    assert app.number_input(key=f"test-{option}").value == 7
    app.number_input(key=f"test-{option}").set_value(8).run()
    assert not app.exception
    assert app.session_state["params"][option] == 8
    assert app.session_state["params"][source_setting] == source_value


def test_saved_run_rejects_outputs_the_batch_collector_cannot_merge():
    assert not connection_compatibility("run_source", "candidate_merge")["compatible"]


def test_bioemu2_named_run_routes_only_to_propagation():
    kind = "tile_bioemu2"
    for source_kind in ("run_source", "project_design_source"):
        assert connection_compatibility(source_kind, kind, target_handle="candidates")["compatible"]
    source = {"deferred_run_source": True, "run_dir": "/work/design/cohort",
              "candidates_jsonl": "/work/design/cohort/artifacts/normalized_candidates/candidates.jsonl"}
    request = source_request(kind, {"workflow_parameters": {"mode": "propagate"}}, source, "Saved Run")
    assert request["workflow"] == "simulation.bioemu2"
    assert request["parameters"]["candidates_jsonl"] == source["candidates_jsonl"]
    with pytest.raises(ValueError, match="sequence|structures"):
        source_request(kind, {"workflow_parameters": {"mode": "sample-equilibrium", "protein_sequences": ["AAAA"]}},
                       source, "Saved Run")


def test_binderscope_requires_an_explicit_native_campaign_on_canvas():
    tile = tiles.TILES["tile_binderscope"]
    for kind in ("run_source", "project_design_source", "tile_validation_acceptance"):
        assert not connection_compatibility(kind, "tile_binderscope", target_handle="candidates")["compatible"]
    assert tile.output == "tool_result"
    with pytest.raises(ValueError, match="Analyze saved database designs from Data Browser"):
        tiles.validate_parameters(tile, {"source_run_dir": "/work/design", "candidates_jsonl": "/work/candidates.jsonl"},
                                  set(), runnable=True)
    settings = {"native_run_dirs": ["/work/bindcraft"], "target_pdb": "/work/target.pdb"}
    assert tiles.workflow_request(tile, settings, {}, "Native campaign")["parameters"] == settings


def test_binderscope_canvas_uses_the_native_campaign_form():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES

kind = "tile_binderscope"
node = {"id": "tool", "data": {"kind": kind, "label": "BinderScope"}}
settings = {"native_run_dirs": ["/saved/campaign"], "target_pdb": "/saved/target.pdb", "cpu_cores": 3}
st.session_state["values"], _ = _render_tile_workflow_settings(
    TILES[kind], settings, node, {"nodes": [node], "edges": []}, "tool",
)
""").run()
    assert not app.exception
    dirs = app.text_area(key="tool-binderscope-native-folders")
    assert dirs.value == "/saved/campaign"
    dirs.set_value("/saved/campaign\n\n/saved/other").run()
    assert not app.exception
    assert app.session_state["values"] == {
        "native_run_dirs": ["/saved/campaign", "/saved/other"], "target_pdb": "/saved/target.pdb", "cpu_cores": 3,
    }


def test_tmol_catalog_connects_saved_structures_and_ligands():
    kind = "tile_tmol"
    configuration = {"workflow_parameters": {"mode": "score"}}
    assert connection_compatibility("boltz2", kind, target_handle="candidates")["compatible"]
    assert connection_compatibility("ligand_sdf_input", kind, target_handle="ligand")["compatible"]
    assert not connection_compatibility("ligandmpnn", kind, target_handle="candidates")["compatible"]
    assert connection_compatibility(kind, "results")["compatible"]
    result = connection_catalog(view="tiles", query="TMol", operation="", direction="both",
                                artifact_type="", offset=0, limit=10)
    tmol_tiles = [tile for tile in result["items"] if tile["id"] == "structure.tmol"]
    assert [tile["pipeline_operations"] for tile in tmol_tiles] == [[kind]]
    request = node_request(kind, configuration, {"workflow_inputs": {
        "candidates": {"run_dir": "/test/source", "candidates_jsonl": "/test/source/candidates.jsonl"}
    }}, "Score collection")
    assert request["workflow"] == "structure.tmol"
    assert request["parameters"]["candidates_jsonl"] == "/test/source/candidates.jsonl"
    ligand = {"tile_artifact": {"path": "/test/ligand.sdf"}}
    request = node_request(kind, configuration, {"workflow_inputs": {"ligand": ligand}}, "Score ligand")
    assert request["parameters"]["structure_paths"] == ["/test/ligand.sdf"]
    with pytest.raises(ValueError, match="Connect a structure collection or one standalone ligand"):
        tiles.validate_parameters(tiles.TILES[kind], {}, {"candidates", "ligand"}, runnable=True)


def test_tmol_keeps_recorded_protein_chain_sequences(tmp_path, monkeypatch, design_source_factory):
    from types import SimpleNamespace

    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import read_candidates
    from mn_molecular_design_studio.engine.workflow_engine.workflows import tmol

    source, candidate = design_source_factory(missing_occupancy=False)
    candidate.update(binder_sequence=None, binder_chains=[], target_chains=[])
    protein_chains = [{"id": "A", "role": "unspecified", "sequence": "ACDEFG"}]
    candidate["raw_metadata"] = {"protein_chains": protein_chains, "pae_path": "before_refinement.npz"}
    candidate_path = source / "artifacts/normalized_candidates/candidates.jsonl"
    candidate_path.write_text(json.dumps(candidate) + "\n")
    run = tmp_path / "tmol"
    monkeypatch.setattr(tmol, "create_job", lambda *args: SimpleNamespace(run_dir=run, artifacts_dir=run / "artifacts"))
    monkeypatch.setattr(tmol, "finish_job", lambda *args: None)

    def finish_native(run_dir, *args, **kwargs):
        output = run_dir / "artifacts/tmol"
        (output / "structure_00001.cif").write_bytes((source / "designed.cif").read_bytes())
        (output / "summary.json").write_text(json.dumps({"records": [{
            "id": "structure_00001", "status": "completed", "tmol_energy_before": 1.0,
            "tmol_energy_after": 1.0, "tmol_energy_change": 0.0,
        }]}))
        return 0

    monkeypatch.setattr(tmol, "run_docker_job", finish_native)
    tmol.run_tmol(source_run_dir=source, candidates_jsonl=candidate_path, mode="score")
    row, = read_candidates(run / "artifacts/normalized_candidates/candidates.jsonl")
    assert row["raw_metadata"]["protein_chains"] == protein_chains
    assert row["parents"] == [candidate["candidate_id"]]
    assert "pae_path" not in row["raw_metadata"]


def test_tmol_mcp_schema_rejects_missing_inputs_and_requests_cuda(tmp_path):
    from mn_molecular_design_studio.cluster.capabilities import requirements
    from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import (
        AutomationError, validate_workflow_request, workflow_schema,
    )

    schema = workflow_schema("structure.tmol")
    assert "source_job" in schema["request_fields"]
    payload = {"schema_version": 1, "workflow": "structure.tmol", "parameters": {"mode": "minimize"}}
    request = tmp_path / "request.json"
    request.write_text(json.dumps(payload))
    with pytest.raises(AutomationError, match="Choose uploaded molecular structures or one saved structure collection"):
        validate_workflow_request(request)
    structure = tmp_path / "ligand.sdf"
    structure.touch()
    payload["parameters"]["structure_paths"] = [str(structure)]
    request.write_text(json.dumps(payload))
    assert validate_workflow_request(request)["valid"]
    resources = requirements(payload, installed_images={})
    assert resources["gpu_count"] == 1
    assert "mn-rfd4-proteina:0.0.3-cu130" in resources["images"]


def test_rfd3_nucleic_acid_task_uses_its_own_chain_selection():
    request = node_request("tile_design_rfd3_tasks", {
        "workflow_parameters": {"task": "nucleic_acid_binder", "target_chains": ["B"], "hotspots": "B3"},
    }, {"workflow_inputs": {"target": {"target": {
        "target_pdb": "/test/target.cif", "target_chains": ["A", "B"],
    }}}}, "Design task")
    assert request["parameters"]["target_structure"] == "/test/target.cif"
    assert request["parameters"]["target_chains"] == ["B"]
    assert request["parameters"]["hotspots"] == "B3"


@pytest.mark.parametrize("kind,port,field", [
    ("esm_if1", "in", "structure_paths"),
    ("caliby", "in", "structure_paths"),
    ("boltzgen_inverse", "in", "structure_paths"),
    ("rfd4_fold", "in", "input_files"),
    ("rfd4_fold_cuda", "in", "input_files"),
    ("tile_tmol", "structures", "structure_paths"),
    ("tile_bioemu2", "structures", "structure_paths"),
    ("tile_bioemu2_cuda", "structures", "structure_paths"),
])
def test_wired_saved_structures_use_each_tiles_native_batch(kind, port, field):
    from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program
    from mn_molecular_design_studio.pipeline_graph import validate_graph

    paths = [str(Path("mn_molecular_design_studio/assets/inverse_folding", name).resolve())
             for name in ("1CRN.pdb", "3HTN.pdb")]
    graph, structures = add_block(blank_program(), "structure_set_input")
    graph["nodes"][-1]["data"]["params"]["structure_paths"] = paths
    graph, tool = add_block(graph, kind, source=structures, target_port=port)
    graph["nodes"][-1]["data"]["params"].get("workflow_parameters", {}).update(
        {"mode": "score"} if kind == "tile_tmol" else {"mode": "propagate"} if kind.startswith("tile_bioemu") else {}
    )
    graph, _ = add_block(graph, "results", source=tool)
    plan = validate_graph(graph, require_inputs=True)
    source = {"structure_paths": paths}
    request = node_request(kind, plan["graph"]["nodes"][1]["data"]["params"],
                           source if port == "in" else {"workflow_inputs": {port: source}}, "Two structures")
    assert request["parameters"][field] == paths
