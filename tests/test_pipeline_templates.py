import copy
import json

import pytest

from mn_molecular_design_studio import pipeline_graph as graphs, pipeline_starters as starters
from mn_molecular_design_studio.pipeline_templates import catalog


@pytest.fixture(autouse=True)
def isolated(monkeypatch, tmp_path):
    monkeypatch.setattr(graphs, "app_home", lambda: tmp_path)


def test_all_templates_and_variants_open_with_the_previewed_defaults():
    entries, errors = catalog("owner", None, None)
    assert not errors
    keys = set(graphs.SHARED_TEMPLATE_STARTERS)
    keys.update(route["id"] for point in graphs.PROTEIN_DESIGN_STARTING_POINTS for route in point["routes"])
    assert {e.key for e in entries} == keys and len(entries) == len(keys)
    for entry in entries:
        graphs.validate_graph(entry.graph, require_files=False)
        draft = graphs.use_shared_pipeline_template(entry.key)
        assert draft["id"] != entry.graph["id"]
        assert dict(draft, id=entry.graph["id"]) == entry.graph
        assert entry.sources
        if entry.group:
            assert entry.matches("design", "Proteins")
    assert {e.key for e in entries if e.matches("md", "MD")} >= {"md_analysis", "md_simulation"}
    assert any(e.matches("poses", "Small molecules") for e in entries)


def test_saved_input_routes_have_valid_connections_and_independent_drafts():
    view = {"nodes": list(graphs.NODE_CATALOG)}
    choices = starters.starter_choices(view)
    assert set(choices) == set(starters.STARTERS)
    for key, methods in choices.items():
        for method in methods:
            graph = starters.start_pipeline(view, key, method)
            draft = graphs.template_draft(graph)
            assert draft["edges"] == graph["edges"]
            assert draft["nodes"] == graphs.clean_graph(graph)["nodes"], (key, method)


def test_remove_inputs_without_removing_method_settings():
    graph = graphs.get_shared_pipeline_template("protein_design")["graph"]
    target, _, design, prediction, _ = graph["nodes"]
    graph["nodes"][1]["data"]["interface_overrides"] = {"target_chains": "Z", "hotspots": "Z95"}
    target["data"]["params"].update(target_chains="Z", hotspots="Z78", coldspots="Z90",
                                     target_source_molecule_id="private", target_pdb="/private/example.pdb")
    design["data"]["params"].update(sequences=11, design_chains="Z", fixed_residues="Z89")
    prediction["data"]["params"].update(target_use_msa=False, use_target_template=False)
    before = copy.deepcopy(graph)
    draft = graphs.template_draft(graph)
    assert before == graph
    assert "private" not in json.dumps(draft)
    assert "interface_overrides" not in draft["nodes"][1]["data"]
    assert draft["edges"] == before["edges"]
    target, _, design, prediction, _ = [n["data"]["params"] for n in draft["nodes"]]
    assert target["target_chains"] == "A" and not target["hotspots"] and not target["coldspots"]
    assert design["sequences"] == 11 and not design["design_chains"] and not design["fixed_residues"]
    assert not prediction["target_use_msa"] and not prediction["use_target_template"]


def test_old_publication_is_sanitized_in_memory_only():
    graph = starters.start_pipeline({"nodes": list(graphs.NODE_CATALOG)}, "pairs", "boltz2")
    graph["nodes"][0]["data"]["params"]["sequences"] = "PRIVATE"
    graph["nodes"][1]["data"]["params"]["compound_set_file"] = "/PRIVATE/test.smi"
    key = "a" * 32
    path = graphs._shared_template_path(key)
    path.parent.mkdir(parents=True)
    old = json.dumps(dict(id=key, graph=graph, revision="old", name="Pairs", saved_at="2026"))
    path.write_text(old)
    assert "PRIVATE" not in json.dumps(graphs.get_shared_pipeline_template(key))
    assert "PRIVATE" not in json.dumps(graphs.use_shared_pipeline_template(key))
    assert path.read_text() == old


def test_broken_template_does_not_hide_others_and_preset_filters_new_steps():
    graph = graphs.new_graph("md_analysis")
    graph["edges"][0]["target"] = "missing"
    key = "b" * 32
    path = graphs._shared_template_path(key)
    path.parent.mkdir(parents=True)
    path.write_text(json.dumps(dict(id=key, name="Broken", graph=graph)))
    entries, errors = catalog("owner", None, None)
    assert entries and errors == [key]
    assert key not in {e.key for e in entries}
    entries, _ = catalog("owner", None, {"nodes": ["md_source", "md_analysis", "results"]})
    assert [e.key for e in entries] == ["md_analysis"]


def test_gallery_filters_variants_and_uses_actual_graph_for_preview():
    import xml.etree.ElementTree as ET
    from mn_molecular_design_studio.pipeline_templates_ui import _cards, diagram

    entries, _ = catalog("owner", None, None)
    cards, methods = _cards(entries, "", "All", None)
    assert len(cards) == len(graphs.SHARED_TEMPLATE_STARTERS)
    assert len(methods) == 10
    assert _cards(entries, "rfd4", "MD", None) == ([], [])
    cards, _ = _cards(entries, "rfd4 openbind", "Proteins", None)
    assert [c.key for c in cards] == ["protein_design_rfd4_openbind_cuda"]
    cards, _ = _cards(entries, "", "All", "md_analysis")
    assert cards[0].key == "md_analysis"
    for entry in entries:
        graph = copy.deepcopy(entry.graph)
        graph["nodes"][0]["data"]["label"] = 'Name <script> & "test"'
        image = ET.fromstring(diagram(graph))
        assert not image.findall(".//{*}script")
        assert len(image.findall(".//{*}g")) == len(graph["nodes"])
        assert len(image.findall(".//{*}path")) == len(graph["edges"])


def library_app(monkeypatch, project="test"):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: lambda **kwargs: None)
    return AppTest.from_string(f"""
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder
render_pipeline_builder(owner_id="owner", project_selector=lambda _: {project!r},
    submit_api=lambda *a: (_ for _ in ()).throw(AssertionError("Unexpected submission")),
    search_jobs=lambda **k: {{"items": []}})
""", default_timeout=10).run()


def test_new_project_starts_in_templates_and_can_recover_from_empty_search(monkeypatch):
    app = library_app(monkeypatch)
    prefix = "visual-pipeline-test"
    assert not app.exception
    assert app.segmented_control(key=prefix + "-library-section").value == "Templates"
    app.segmented_control(key=prefix + "-template-topic").set_value("MD").run()
    app.text_input(key=prefix + "-template-search").set_value("RFD4").run()
    assert not app.exception and app.info
    app.button(key=prefix + "-template-clear").click().run()
    assert not app.exception and app.button(key=prefix + "-template-protein_design")
    app.button(key=prefix + "-template-route-protein_design_redesign").click().run()
    assert not app.exception
    assert prefix + "-graph" not in app.session_state
    assert app.session_state["visual-pipeline-shared-template-open"]["id"] == "protein_design_redesign"


def test_setup_can_edit_independent_batches_without_saving_or_submitting(monkeypatch):
    from mn_molecular_design_studio import candidate_execution

    app = library_app(monkeypatch)
    prefix = "visual-pipeline-test"
    app.button(key=prefix + "-template-use-protein_design").click().run()
    assert not app.exception
    assert app.session_state[prefix + "-view"] == "template-setup"
    assert not any(b.label in {"Run", "Submit run", "Check readiness"} for b in app.button)
    original = copy.deepcopy(app.session_state[prefix + "-graph"])
    source, _, seq, predict, _ = original["nodes"]
    assert app.button(key=prefix + "-setup-input-" + source["id"]).label == "Choose structure"
    key = prefix + "-" + original["id"]
    app.text_input(key=prefix + "-setup-name-" + original["id"]).set_value("My new draft").run()
    app.button(key=prefix + "-setup-resources").click().run()
    assert not app.exception
    for node, size in [(seq, 10000), (predict, 50)]:
        app.number_input(key=f"{key}-{node['id']}-scheduler-size").set_value(size).run()
    app.button(key=key + "-resources-apply").click().run()
    assert not app.exception and app.session_state[prefix + "-view"] == "template-setup"
    assert not graphs.list_definitions("owner", "test")
    app.button(key=prefix + "-setup-open").click().run()
    assert not app.exception and app.session_state[prefix + "-view"] == "editor"
    draft = app.session_state[prefix + "-graph"]
    assert draft["edges"] == original["edges"] and draft["name"] == "My new draft"
    assert [candidate_execution.node_policy(draft, node["data"])["batch_size"]
            for node in draft["nodes"][2:4]] == [10000, 50]
    assert graphs.get_shared_pipeline_template("protein_design")["graph"]["nodes"] == original["nodes"]


def test_setup_cancel_and_input_first_keep_graphs_independent(monkeypatch):
    app = library_app(monkeypatch)
    prefix = "visual-pipeline-test"
    app.button(key=prefix + "-template-use-md_analysis").click().run()
    old = app.session_state[prefix + "-graph"]
    app.button(key=prefix + "-setup-cancel").click().run()
    assert not app.exception and prefix + "-graph" not in app.session_state
    app.button(key=prefix + "-from-inputs").click().run()
    route = prefix + "-library-inputs"
    app.selectbox(key=route + "-source").select("pairs").run()
    app.selectbox(key=route + "-method-pairs").select("boltz2").run()
    app.button(key=route + "-start").click().run()
    assert not app.exception
    draft = app.session_state[prefix + "-graph"]
    assert draft["id"] != old["id"] and len(draft["edges"]) == 4
    assert [b.label for b in app.button if b.key and "-setup-input-" in b.key] == [
        "Choose sequences", "Choose compounds"]
    assert any("protein sequences from Datasets" in t.value for t in app.text)
    assert any("collection from Datasets" in t.value for t in app.text)
    assert not graphs.list_definitions("owner", "test")


def test_setup_does_not_replace_unsaved_canvas(monkeypatch):
    app = library_app(monkeypatch)
    prefix = "visual-pipeline-test"
    current = graphs.new_graph("md_analysis")
    app.session_state[prefix + "-graph"] = current
    app.session_state[prefix + "-reset"] = "previous-canvas"
    app.session_state[prefix + "-view"] = "library"
    app.button(key=prefix + "-template-use-protein_design").click().run()
    assert not app.exception
    assert app.session_state[prefix + "-graph"]["id"] == current["id"]
    app.button(key=prefix + "-keep-before-open").click().run()
    assert not app.exception and app.session_state[prefix + "-graph"]["id"] == current["id"]
    assert "pipeline-pending-draft" not in app.session_state


def test_first_project_selection_keeps_setup_and_does_not_move_it_again(monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import pipeline_graph_ui

    monkeypatch.setattr(pipeline_graph_ui, "_component", lambda: lambda **kwargs: None)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder
render_pipeline_builder(owner_id="owner", project_selector=lambda _: st.session_state.get("project"),
    submit_api=lambda *a: (_ for _ in ()).throw(AssertionError("Unexpected submission")),
    search_jobs=lambda **k: {"items": []})
""", default_timeout=10).run()
    prefix = "visual-pipeline-unassigned"
    app.button(key=prefix + "-template-use-md_analysis").click().run()
    graph = app.session_state[prefix + "-graph"]
    app.session_state["project"] = "one"
    app.run()
    assert not app.exception and prefix + "-graph" not in app.session_state
    assert app.session_state["visual-pipeline-one-view"] == "template-setup"
    assert app.session_state["visual-pipeline-one-graph"]["id"] == graph["id"]
    app.session_state["project"] = "two"
    app.run()
    assert not app.exception and "visual-pipeline-two-graph" not in app.session_state
    assert app.session_state["visual-pipeline-one-graph"]["id"] == graph["id"]


def test_run_setup_keeps_graph_and_reuse_on_first_project_choice_only():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import render_pipeline_builder
render_pipeline_builder(owner_id="owner", project_selector=lambda _: st.session_state.get("project"),
    submit_api=lambda *a: (_ for _ in ()).throw(AssertionError("Unexpected submission")),
    search_jobs=lambda **k: {"items": []}, read_only_projects=("locked",))
""", default_timeout=10)
    graph = graphs.use_shared_pipeline_template("compare_docking_cofolding")
    prefix = "visual-pipeline-unassigned"
    app.session_state[prefix + "-graph"] = graph
    app.session_state[prefix + "-view"] = "run-setup"
    app.run()
    assert not app.exception
    assert app.button(key=prefix + "-submit-run").disabled
    assert {button.label for button in app.button} >= {"Choose structure", "Choose compounds", "Set docking box"}
    assert [title.value for title in app.subheader][:2] == ["Run setup", "What will run"]
    app.checkbox(key=prefix + "-run-reuse-" + graph["id"]).uncheck().run()
    app.session_state["project"] = "locked"
    app.run()
    assert not app.exception and "visual-pipeline-locked-graph" not in app.session_state
    assert prefix + "-graph" in app.session_state
    app.session_state["project"] = "one"
    app.run()
    assert not app.exception and prefix + "-graph" not in app.session_state
    assert app.session_state["visual-pipeline-one-view"] == "run-setup"
    assigned = app.session_state["visual-pipeline-one-graph"]
    assert assigned["id"] == graph["id"] and assigned["edges"] == graph["edges"]
    assert not app.checkbox(key="visual-pipeline-one-run-reuse-" + graph["id"]).value
    app.session_state["project"] = "two"
    app.run()
    assert not app.exception and "visual-pipeline-two-graph" not in app.session_state


def test_nested_workflow_settings_drop_saved_queries_and_keep_engine_and_batch():
    graph = starters.start_pipeline({"nodes": list(graphs.NODE_CATALOG)}, "docking", "tile_pose_redocking")
    tool = graph["nodes"][-2]["data"]
    tool["params"]["workflow_parameters"].update(pharmacophore_query="/private/input.json",
                                                  reference_ligand_sdf="/private/ref.sdf", center_x=123,
                                                  engine="rosetta_ligand")
    tool["execution"] = {"mode": "sharded", "batch_size": 50}
    draft = graphs.template_draft(graph)
    settings = draft["nodes"][-2]["data"]
    assert settings["params"]["workflow_parameters"] == {"engine": "rosetta_ligand"}
    assert settings["execution"]["batch_size"] == 50


def test_gallery_short_view_search_and_show_all_include_the_new_recipes(monkeypatch):
    app = library_app(monkeypatch)
    prefix = "visual-pipeline-test-template"
    assert not app.exception
    assert app.button(key=prefix + "-compare_docking_cofolding")

    def uses():
        return [b for b in app.button if b.label in {"Use template", "Open canvas"}]

    assert 0 < len(uses()) < len(graphs.SHARED_TEMPLATE_STARTERS)
    app.segmented_control(key=prefix + "-topic").set_value("All").run()
    assert len(uses()) == len(graphs.SHARED_TEMPLATE_STARTERS)
    app.segmented_control(key=prefix + "-topic").set_value("Featured").run()
    app.text_input(key=prefix + "-search").set_value("OpenGBSA trajectory").run()
    assert app.segmented_control(key=prefix + "-topic").value == "All"
    app.button(key=prefix + "-use-md_segment_review").click().run()
    assert not app.exception
    assert any("one production segment" in t.value for t in app.text)


def test_small_molecule_gallery_opens_connected_draft_directly_and_keeps_stages(monkeypatch):
    from mn_molecular_design_studio.pipeline_templates_ui import SCREENING_WORKFLOWS

    app = library_app(monkeypatch)
    prefix = "visual-pipeline-test"
    base = prefix + "-template"
    app.segmented_control(key=base + "-topic").set_value("Small molecules").run()
    assert not app.exception
    assert len(SCREENING_WORKFLOWS) == 5
    assert [b.key for b in app.button if b.label == "Open canvas"] == [base + "-use-" + k for k in SCREENING_WORKFLOWS]
    chooser = app.selectbox(key=base + "-stage")
    assert chooser.value == "Main workflows" and len(chooser.options) == 15
    chooser.select("6 · Filter interactions").run()
    assert app.button(key=base + "-use-filter_pose_measurements")
    app.selectbox(key=base + "-stage").select("Main workflows").run()
    app.button(key=base + "-use-library_to_md").click().run()
    assert not app.exception
    assert app.session_state[prefix + "-view"] == "editor"
    graph = app.session_state[prefix + "-graph"]
    assert (len(graph["nodes"]), len(graph["edges"])) == (37, 46)
    edges = {(e["source"], e["target"]) for e in graph["edges"]}
    assert {("shortlist", "md-pick"), ("md-pick", "md-prepare"), ("md-prepare", "simulate"),
            ("simulate", "analyze"), ("analyze", "md-results")} <= edges


def test_preview_labels_parallel_steps_without_showing_an_unrelated_variant():
    from mn_molecular_design_studio.pipeline_templates_ui import diagram

    mixed = diagram(graphs.use_shared_pipeline_template("compare_docking_cofolding"))
    assert all(f">{title}</text>" in mixed for title in ["RosettaLigand", "Uni-Dock Pro", "AlphaFold3"])
    docking = diagram(graphs.use_shared_pipeline_template("compare_docking"))
    assert "AlphaFold3" not in docking
