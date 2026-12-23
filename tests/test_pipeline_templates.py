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
