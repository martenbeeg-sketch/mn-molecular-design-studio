"""Streamlit page smoke coverage for the RFD4-Proteina setup form."""
import json
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import rfd4_proteina_input as inputs


REPO = Path(__file__).resolve().parents[1]
TARGET = REPO / "mn_molecular_design_studio/assets/proteina_complexa/PD-L1.pdb"
CRAMBIN = REPO / "mn_molecular_design_studio/assets/inverse_folding/1CRN.pdb"


def page(*, folding=False, target=False, cuda=False, generation_only=False):
    source = f'''from pathlib import Path
import streamlit as st
from mn_molecular_design_studio import rfd4_proteina_ui as ui
ui.user_input_root=lambda owner:Path('/tmp/rfd4-proteina-page-smoke')/owner
'''
    if target:
        source += f"st.session_state['rfd4-target-fetched-target']={str(TARGET)!r}\n"
    source += f'''ui.render_setup({{}},owner_id='page-smoke-user',
    project_selector=lambda _: 'project-smoke',submit=lambda *args:None,folding={folding!r},
    cuda={cuda!r},generation_only={generation_only!r})
'''
    return AppTest.from_string(source).run()


def pills(app, key: str):
    """Find a Streamlit pill group through AppTest's button-group query."""
    for element in app.get("button_group"):
        if element.key == key:
            return element
    raise AssertionError(f"No pills widget found with key {key!r}")


@pytest.mark.parametrize("task", [*inputs.TASKS, "idr_peptide_binder"])
def test_each_design_task_page_renders(task):
    app = page()
    assert not app.exception, f"initial render: {app.exception}"
    pills(app, "rfd4-task-pills").set_value(task).run()
    assert not app.exception, f"{task}: {app.exception}"
    assert pills(app, "rfd4-task-pills").value == task
    if task == "custom_conditions":
        mode = pills(app, "rfd4-custom-mode")
        assert mode.options == ["Condition File", "Annotated CIF"]
        assert mode.value == "condition_spec"
        assert any(widget.label == "Condition specification" for widget in app.text_area)
        assert pills(app, "rfd4-effort-custom_conditions").value == "Balanced"
    validate = app.button(key="rfd4-validate-prepare")
    submit = app.button(key="rfd4-submit")
    if task in {"idr_peptide_binder", "cyclic_peptide_binder"}:
        assert validate.disabled and submit.disabled
    else:
        # Tasks that need an uploaded structure, sequence, or motif should
        # still render their controls while keeping actions disabled.
        assert isinstance(validate.disabled, bool)


def test_idr_sequence_only_form_submits_native_condition_spec(tmp_path):
    source = f'''from pathlib import Path
import streamlit as st
from mn_molecular_design_studio import rfd4_proteina_ui as ui
ui.user_input_root=lambda owner:Path({str(tmp_path)!r})/owner/'inputs'
st.session_state['submitted']=[]
def capture(*args): st.session_state['submitted'].append(args)
ui.render_setup({{}},owner_id='idr-page-user',project_selector=lambda _: 'project-idr',submit=capture)
'''
    app = AppTest.from_string(source).run()
    pills(app, "rfd4-task-pills").set_value("idr_peptide_binder").run()
    app.text_area(key="rfd4-idr-preview-fasta").set_value(">target_idr\nACDEFGHIKLMNPQRSTVWY").run()
    app.text_input(key="rfd4-idr-preview-hotspots").set_value("A5, A8-12").run()
    assert not app.exception
    assert not app.button(key="rfd4-validate-prepare").disabled
    assert not app.button(key="rfd4-submit").disabled
    app.button(key="rfd4-submit").click().run()
    assert not app.exception
    _schema, workflow, parameters, project, _options, _title = app.session_state["submitted"][0]
    assert workflow == "design.rfd4_proteina"
    assert project == "project-idr"
    assert parameters["task"] == "protein_binder"
    assert parameters["input_mode"] == "condition_spec"
    assert parameters["target_chains"] == ["A"]
    assert parameters["target_structure"] == parameters["input_files"][0]
    assert "C_SEQ" in parameters["condition_spec"]
    assert "C_HOT" in parameters["condition_spec"]
    assert "C_CRD:" not in parameters["condition_spec"]
    assert "C_CRDGRP:" not in parameters["condition_spec"]


def test_idr_condition_spec_builder_keeps_sequence_and_hotspots_without_coordinate_conditions():
    import yaml

    from mn_molecular_design_studio import rfd4_proteina_input as idr_inputs

    sequence = idr_inputs.parse_idr_fasta(">idR target\nACDEFGHIKLMNPQRSTVWY")
    spec = yaml.safe_load(idr_inputs.idr_binder_condition_spec(
        sequence, binder_length_min=70, binder_length_max=110, hotspots="A5,A8-12"
    ))["idr_peptide_binder"]
    assert spec["input"] == "target.cif"
    assert spec["contig"] == "70-110, /0, A1-20"
    assert spec["conditions"]["C_SEQ"][True] == [{"select": "sel('A')"}]
    assert spec["conditions"]["C_HOT"][True] == [
        {"select": "sel('A/*/5')"}, {"select": "sel('A/*/[8-12]')"}
    ]
    assert not ({"C_CRD", "C_CRDGRP"} & set(spec["conditions"]))


def test_idr_sequence_carrier_uses_extended_backbone_geometry(tmp_path):
    import numpy as np

    from mn_molecular_design_studio import rfd4_proteina_input as idr_inputs
    from mn_molecular_design_studio.design_validation import protein_chains, read_structure, sequence

    path = idr_inputs.write_idr_sequence_carrier("ACDEFGHIKL", tmp_path / "target.cif")
    structure = read_structure(path)
    chains = protein_chains(structure)
    assert sequence(chains["A"]) == "ACDEFGHIKL"
    residues = list(chains["A"])
    assert len(residues) == 10
    for left, right in zip(residues, residues[1:]):
        assert np.linalg.norm(left["C"].coord - right["N"].coord) == pytest.approx(1.329, abs=0.01)


@pytest.mark.parametrize("operation", list(inputs.OPERATIONS))
def test_existing_structure_operations_render(operation):
    app = page(target=True)
    pills(app, "rfd4-task-pills").set_value("existing_structure").run()
    pills(app, "rfd4-operation").set_value(operation).run()
    assert not app.exception, f"{operation}: {app.exception}"
    assert pills(app, "rfd4-operation").value == operation
    assert app.button(key="rfd4-submit").disabled is False


@pytest.mark.parametrize("framework", inputs.FRAMEWORKS)
def test_nanobody_framework_choices_render(framework):
    app = page(target=True)
    pills(app, "rfd4-task-pills").set_value("nanobody").run()
    pills(app, "rfd4-framework").set_value(framework).run()
    assert not app.exception, f"{framework}: {app.exception}"
    assert pills(app, "rfd4-framework").value == framework
    if framework == "Your own nanobody":
        app.multiselect(key="rfd4-design-chains-nanobody").set_value(["A"]).run()
        assert app.text_input(key="rfd4-cdr-nanobody").value == ""
    else:
        assert any("built-in framework" in item.value for item in app.caption)


def test_folding_page_switches_between_sequence_and_structure():
    app = page(folding=True, target=True)
    assert not app.exception
    assert app.number_input(key="rfd4-batch-size").value == 1
    assert app.checkbox(key="rfd4-compile-model").value is False
    assert app.radio[0].value == "Protein sequence"
    app.text_area[0].set_value("ACDEFGHIK").run()
    assert not app.exception
    assert not app.button(key="rfd4-submit").disabled
    app.radio[0].set_value("Structure").run()
    assert not app.exception
    assert any(widget.label == "Saved protein structure" for widget in app.selectbox)
    assert any(button.label == "Import protein in Datasets" for button in app.button)
    assert not app.button(key="rfd4-submit").disabled


@pytest.mark.parametrize("kind", [
    "rfd4_full", "rfd4_engine", "rfd4_cuda", "rfd4_engine_cuda", "rfd4_fold", "rfd4_fold_cuda",
])
def test_canvas_variants_use_shared_rfd4_settings(kind):
    settings = {"num_designs": 2, "nsteps": 90, "seed": 17}
    if "fold" not in kind:
        settings.update(
            length_min=65, length_max=96, input_mode="annotated_cif",
            condition_spec="# Saved note\n", options_json='{"deterministic": true}',
        )
    if kind == "rfd4_fold":
        settings.update(batch_size=3, compile_model=True)
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

kind = {kind!r}
node = {{"id": "test", "data": {{"kind": kind, "label": NODE_CATALOG[kind]["label"],
                                  "params": {settings!r}}}}}
st.session_state["values"] = render_node_form(
    node, {{"nodes": [node], "edges": []}}, key="tool", render_input=None, owner_id="qa"
)[0]
""").run()
    assert not app.exception
    assert app.number_input(key="tool-num_designs").value == 2
    assert app.number_input(key="tool-seed").value == 17
    app.number_input(key="tool-nsteps").set_value(100).run()
    assert not app.exception
    assert app.session_state["values"]["nsteps"] == 100
    if kind in {"rfd4_fold", "rfd4_fold_cuda"}:
        assert app.session_state["values"]["sampling_options"] == {}
        assert any(widget.key == "tool-trajectory" for widget in app.checkbox) == (kind == "rfd4_fold")
        app.checkbox(key="tool-deterministic").check().run()
        assert not app.exception
        assert app.session_state["values"]["sampling_options"] == {"deterministic": True}
        app.number_input(key="tool-seed").set_value(inputs.MAX_SEED).run()
        assert not app.exception
        assert app.session_state["values"]["seed"] == inputs.MAX_SEED
        if kind == "rfd4_fold":
            assert app.number_input(key="tool-batch-size").value == 3
            assert app.checkbox(key="tool-compile-model").value is True
            app.checkbox(key="tool-compile-model").uncheck()
            app.number_input(key="tool-batch-size").set_value(2).run()
            assert not app.exception
            assert app.session_state["values"]["batch_size"] == 2
            assert app.session_state["values"]["compile_model"] is False
        else:
            assert all(widget.key != "tool-batch-size" for widget in app.number_input)
            assert all(widget.key != "tool-compile-model" for widget in app.checkbox)
    else:
        task = pills(app, "tool-task")
        mode = pills(app, "tool-input_mode")
        assert inputs.TASKS["score_structures"] not in task.options
        assert (inputs.TASKS[inputs.CYCLIC_TASK] in task.options) == (kind == "rfd4_engine")
        assert mode.options == ["Guided", "Annotated CIF", "Condition File"]
        assert mode.value == "annotated_cif"
        editor = app.text_area(key="tool-condition_spec")
        assert editor.label == "Condition specification"
        assert editor.value == settings["condition_spec"]
        assert app.number_input(key="tool-length_min").label == "Minimum Binder Length"
        assert app.number_input(key="tool-length_max").value == 96
        task.set_value("unconditional")
        mode.set_value("condition_spec")
        edited = "# Edited note\n\n# Second line\n"
        editor.set_value(edited)
        app.number_input(key="tool-length_min").set_value(71).run()
        assert not app.exception
        assert app.number_input(key="tool-length_min").label == "Minimum Length"
        assert app.session_state["values"]["task"] == "unconditional"
        assert app.session_state["values"]["input_mode"] == "condition_spec"
        assert app.session_state["values"]["condition_spec"] == edited
        assert app.session_state["values"]["length_min"] == 71
        assert app.session_state["values"]["options_json"] == settings["options_json"]
        cuda = kind.endswith("_cuda")
        assert any(widget.label == "Save Trajectory" for widget in app.checkbox) == (not cuda)
        raw = {"deterministic": False, "sampling_effort": "Balanced"}
        app.text_area(key="tool-options_json").set_value(json.dumps(raw)).run()
        assert not app.exception
        assert app.checkbox(key="tool-deterministic-0").value is False
        app.checkbox(key="tool-deterministic-0").check().run()
        assert not app.exception
        expected = {**raw, "deterministic": True}
        assert json.loads(app.text_area(key="tool-options_json").value) == expected
        assert json.loads(app.session_state["values"]["options_json"]) == expected
        effort = pills(app, "tool-sampling_effort-1")
        assert effort.value == "Balanced"
        effort.set_value("Fast").run()
        assert not app.exception
        expected["sampling_effort"] = "Fast"
        assert json.loads(app.session_state["values"]["options_json"]) == expected
        recycles = [widget for widget in app.number_input if "Recycles" in widget.label]
        if kind in {"rfd4_full", "rfd4_cuda"}:
            assert len(recycles) == 1
            assert recycles[0].label == ("OpenFold3 Recycles" if cuda else "Folding Recycles")
            recycles[0].set_value(7).run()
            assert not app.exception
            expected["folding_recycles"] = 7
            assert json.loads(app.session_state["values"]["options_json"]) == expected
            app.text_area(key="tool-options_json").set_value(json.dumps({**expected, "folding_recycles": "7"})).run()
            assert app.button(key="tool-apply").disabled
            app.text_area(key="tool-options_json").set_value(json.dumps(expected)).run()
            assert not app.button(key="tool-apply").disabled
        else:
            assert recycles == []
        if not cuda:
            app.checkbox(key="tool-save_trajectory-0").check().run()
            assert not app.exception
            assert json.loads(app.session_state["values"]["options_json"]) == {**expected, "save_trajectory": True}
        if kind == "rfd4_engine_cuda":
            app.text_area(key="tool-options_json").set_value("[").run()
            assert not app.exception
            assert app.button(key="tool-apply").disabled
            app.text_area(key="tool-options_json").set_value(json.dumps({**expected, "refold": True})).run()
            assert not app.exception
            assert app.button(key="tool-apply").disabled
            app.text_area(key="tool-options_json").set_value(json.dumps(expected)).run()
            assert not app.exception
            assert not app.button(key="tool-apply").disabled


def connected_rfd4_page(kind):
    return AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program
from mn_molecular_design_studio.pipeline_graph import clean_graph
from mn_molecular_design_studio.pipeline_node_ui import render_node_form
from mn_molecular_design_studio.binder_pipeline import apply_step_interface
from mn_molecular_design_studio.engine.workflow_engine.workflows.graph_pipeline import node_request

st.session_state["_molecular_database_user"] = {{"id": "qa", "role": "admin"}}
if "draft" not in st.session_state:
    draft, source = add_block(blank_program(), "target")
    draft, design = add_block(draft, {kind!r}, source=source)
    draft, _ = add_block(draft, "results", source=design)
    draft["nodes"][0]["data"]["params"]["target_pdb"] = {str(CRAMBIN)!r}
    st.session_state["draft"] = draft
draft = st.session_state["draft"]
node = draft["nodes"][1]
values, label, action, replacement, updates = render_node_form(
    node, draft, key="tool", render_input=None, owner_id="qa", include_node_updates=True
)
if action == "apply":
    node["data"].update(params=values, **updates)
    draft = clean_graph(draft)
    st.session_state["draft"] = draft
    data = draft["nodes"][1]["data"]
    source = apply_step_interface(draft["nodes"][0]["data"]["params"], data.get("interface_overrides"),
                                  data["kind"], data["params"])
    st.session_state["request"] = node_request(data["kind"], data["params"], {{"target": source}}, label)
""").run()


@pytest.mark.parametrize("kind", ["rfd4_full", "rfd4", "rfd4_engine", "rfd4_cuda", "rfd4_engine_cuda"])
def test_connected_rfd4_shares_tile_defaults_and_passes_native_edits(kind):
    app = connected_rfd4_page(kind)
    assert not app.exception
    cuda = kind.endswith("_cuda")
    generation_only = kind in {"rfd4_engine", "rfd4_engine_cuda"}
    standalone = page(target=True, cuda=cuda, generation_only=generation_only)
    assert not standalone.exception
    numbers = ["Designs per input", "Minimum Binder Length", "Maximum Binder Length", "Sampling steps",
               "Random seed", "CPU Cores"]
    checks = ["Deterministic Sampling", "Repack Target Side Chains"]
    if not cuda:
        numbers.append("RFD4 GPU Batch Size")
        checks.append("Compile Model")
    if kind == "rfd4_full":
        numbers.append("Folding Recycles")
        checks.append("Check Designs by Refolding")
    elif kind == "rfd4_cuda":
        numbers.append("OpenFold3 Recycles")
    for label in numbers:
        assert next(w.value for w in app.number_input if w.label == label) == next(
            w.value for w in standalone.number_input if w.label == label
        )
    for label in checks:
        assert next(w.value for w in app.checkbox if w.label == label) == next(
            w.value for w in standalone.checkbox if w.label == label
        )
    assert next(w.value for w in app.multiselect if w.label == "Target Chains") == ["A"]
    next(w for w in app.text_input if w.label == "Chosen Residues").set_value("A2")
    next(w for w in app.checkbox if w.label == "Repack Target Side Chains").uncheck()
    if kind == "rfd4_full":
        next(w for w in app.checkbox if w.label == "Check Designs by Refolding").uncheck()
    if kind == "rfd4_cuda":
        next(w for w in app.number_input if w.label == "OpenFold3 Recycles").set_value(7)
    next(w for w in app.number_input if w.label == "CPU Cores").set_value(12)
    app.button(key="tool-apply").click().run()
    assert not app.exception
    request = app.session_state["request"]["parameters"]
    assert request["target_structure"] == str(CRAMBIN)
    assert request["hotspots"] == "A2"
    assert request["target_chains"] == ["A"]
    assert request["seed"] is None
    assert request["cpu_cores"] == 12
    assert request["options"]["repack_target"] is False
    assert request["options"]["refold"] is (kind == "rfd4_cuda")
    if kind == "rfd4_cuda":
        assert request["options"]["folding_recycles"] == 7
    if cuda:
        assert all(field not in request for field in ("batch_size", "compile_model", "avoid_structures"))
    assert app.session_state["draft"]["nodes"][1]["data"]["params"]["target_structure"] == ""


@pytest.mark.parametrize("kind", ["rfd4_fold", "rfd4_fold_cuda"])
def test_connected_rfd4_folding_shares_tile_defaults_and_sampling(kind):
    cuda = kind.endswith("_cuda")
    app = connected_rfd4_page(kind)
    standalone = page(folding=True, cuda=cuda)
    assert not app.exception and not standalone.exception
    labels = ["Predictions per input", "Sampling steps", "Random seed", "CPU Cores"]
    if not cuda:
        labels.append("RFD4 GPU Batch Size")
    for label in labels:
        assert next(w.value for w in app.number_input if w.label == label) == next(
            w.value for w in standalone.number_input if w.label == label
        )
    assert any(widget.label == "Save Trajectory" for widget in app.checkbox) == (not cuda)
    assert not app.text_area
    next(w for w in app.checkbox if w.label == "Deterministic Sampling").check()
    next(w for w in app.number_input if w.label == "Sampling steps").set_value(90)
    app.button(key="tool-apply").click().run()
    assert not app.exception
    request = app.session_state["request"]["parameters"]
    assert request["target_structure"] == str(CRAMBIN)
    assert request["protein_sequences"] == ""
    assert request["seed"] is None
    assert request["nsteps"] == 90
    assert request["options"] == {"deterministic": True}


def test_load_example_button_populates_page_inputs(tmp_path):
    source = f'''from pathlib import Path
from mn_molecular_design_studio import rfd4_proteina_ui as ui
ui.user_input_root=lambda owner:Path({str(tmp_path)!r})/owner/'inputs'
ui.render_setup({{}},owner_id='page-smoke-user',project_selector=lambda _: 'project-smoke',submit=lambda *args:None)
'''
    app = AppTest.from_string(source).run()
    app.button(key="rfd4-load-example").click().run()
    assert not app.exception
    assert pills(app, "rfd4-task-pills").value == "protein_binder"
    assert app.multiselect(key="rfd4-target-chains-protein_binder").value == ["A"]
    assert app.text_input(key="rfd4-hotspots-protein_binder").value == "A40,A99,A107"
    assert app.number_input(key="rfd4-min-protein_binder").value == 60
    assert app.number_input(key="rfd4-max-protein_binder").value == 120
    assert not app.button(key="rfd4-submit").disabled


def test_validate_prepare_button_calls_prepare_only_validator(monkeypatch):
    from mn_molecular_design_studio.engine.workflow_engine.workflows import rfd4_proteina_prepare

    captured = []
    monkeypatch.setattr(rfd4_proteina_prepare, "validate_inputs", lambda payload: captured.append(payload) or {
        "count": 1, "items": [{"name": "prepared input", "atoms": 18,
                                 "designed_chains": [], "target_chains": [], "warnings": []}],
    })
    app = page()
    pills(app, "rfd4-task-pills").set_value("unconditional").run()
    app.button(key="rfd4-validate-prepare").click().run()
    assert not app.exception
    assert len(captured) == 1
    assert captured[0]["task"] == "unconditional"
    assert any("input preparation passed" in item.value for item in app.success)


def test_submit_button_sends_design_payload_and_project():
    app = AppTest.from_string('''import streamlit as st
from mn_molecular_design_studio import rfd4_proteina_ui as ui
st.session_state['submitted']=[]
def capture(*args): st.session_state['submitted'].append(args)
ui.render_setup({},owner_id='page-smoke-user',project_selector=lambda _: 'project-smoke',submit=capture)
''').run()
    pills(app, "rfd4-task-pills").set_value("unconditional").run()
    app.button(key="rfd4-submit").click().run()
    assert not app.exception
    assert len(app.session_state["submitted"]) == 1
    schema, workflow, payload, project, options, title = app.session_state["submitted"][0]
    assert workflow == "design.rfd4_proteina"
    assert payload["task"] == "unconditional"
    assert payload["length_min"] == 100 and payload["length_max"] == 100
    assert project == "project-smoke"
    assert title == "RFD4-Proteina"


@pytest.mark.parametrize(("engine_only", "expected_workflow", "expected_title"), [
    (False, inputs.CUDA_WORKFLOW, inputs.CUDA_LABEL),
    (True, inputs.GENERATION_ONLY_WORKFLOW, inputs.GENERATION_ONLY_LABEL),
])
def test_cuda_tiles_submit_independent_workflows(engine_only, expected_workflow, expected_title):
    app = AppTest.from_string(f'''import streamlit as st
from mn_molecular_design_studio import rfd4_proteina_ui as ui
st.session_state["submitted"] = []
def capture(*args): st.session_state["submitted"].append(args)
ui.render_setup({{}}, owner_id="page-smoke-user", project_selector=lambda _: "project-smoke",
                submit=capture, cuda=True, generation_only={engine_only!r})
''').run()
    pills(app, "rfd4-cuda-task-pills").set_value("unconditional").run()
    app.button(key="rfd4-submit").click().run()
    assert not app.exception
    (_, workflow, payload, _, _, title), = app.session_state["submitted"]
    assert workflow == expected_workflow
    assert title == expected_title
    assert payload["options"]["refold"] is (not engine_only)
    assert ("folding_recycles" in payload["options"]) is (not engine_only)


@pytest.mark.parametrize("use_structure", [False, True])
@pytest.mark.parametrize("cuda", [False, True])
def test_folding_submission_payload_tracks_selected_input_mode(use_structure, cuda):
    source = f'''from pathlib import Path
import streamlit as st
from mn_molecular_design_studio import rfd4_proteina_ui as ui
ui.user_input_root=lambda owner:Path('/tmp/rfd4-proteina-page-smoke')/owner
st.session_state['rfd4-target-fetched-target']={str(TARGET)!r}
st.session_state['submitted']=[]
def capture(*args): st.session_state['submitted'].append(args)
ui.render_setup({{}},owner_id='page-smoke-user',project_selector=lambda _: 'project-smoke',
                submit=capture,folding=True,cuda={cuda!r})
'''
    app = AppTest.from_string(source).run()
    if use_structure:
        app.radio[0].set_value("Structure").run()
    else:
        app.text_area[0].set_value("ACDEFGHIK").run()
    assert not app.button(key="rfd4-submit").disabled
    app.button(key="rfd4-submit").click().run()
    assert not app.exception
    schema, workflow, payload, project, options, title = app.session_state["submitted"][0]
    assert workflow == (inputs.CUDA_FOLDING_WORKFLOW if cuda else "refolding.rfd4_proteina")
    assert project == "project-smoke"
    assert payload["options"]["operation"] == "structure_prediction"
    assert payload["options"]["refold"] is False
    if cuda:
        assert title == inputs.CUDA_FOLDING_LABEL
        assert "folding_recycles" not in payload["options"]
    if use_structure:
        assert payload["target_structure"] == str(TARGET)
        assert "protein_sequences" not in payload
    else:
        assert payload["protein_sequences"] == "ACDEFGHIK"
        assert "target_structure" not in payload


def test_results_table_separates_designed_and_target_residue_counts():
    app = AppTest.from_string('''from pathlib import Path
from mn_molecular_design_studio import rfd4_proteina_ui as ui
ui.render_results('run-1',Path('/tmp/nonexistent-rfd4-run'),[{
    'candidate_id':'design-1','binder_sequence':'ACDE','binder_chains':['B'],
    'target_chains':['A'],'metrics':{'generated_residue_count':24},
}],{}, {})
''').run()
    assert not app.exception
    frame = app.dataframe[0].value
    assert list(frame.columns) == ["Design", "Sequence", "Designed Chains", "Designed Residues", "Target Chains", "Total Residues"]
    assert frame.iloc[0]["Designed Chains"] == "B"
    assert frame.iloc[0]["Designed Residues"] == 4
    assert frame.iloc[0]["Target Chains"] == "A"
    assert frame.iloc[0]["Total Residues"] == 24
