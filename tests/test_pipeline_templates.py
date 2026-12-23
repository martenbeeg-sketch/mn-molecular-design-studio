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
    target["data"]["params"].update(target_chains="Z", hotspots="Z78", coldspots="Z90",
                                     target_source_molecule_id="private", target_pdb="/private/example.pdb")
    design["data"]["params"].update(sequences=11, design_chains="Z", fixed_residues="Z89")
    prediction["data"]["params"].update(target_use_msa=False, use_target_template=False)
    before = copy.deepcopy(graph)
    draft = graphs.template_draft(graph)
    assert before == graph
    assert "private" not in json.dumps(draft)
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
