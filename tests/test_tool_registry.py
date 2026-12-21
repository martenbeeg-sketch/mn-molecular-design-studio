"""Cross-check launch identities, modes and discovery without running tools."""
from collections import defaultdict

from mn_molecular_design_studio import (
    pipeline_graph, pipeline_node_ui, pipeline_tile_workflows, tool_catalog, tool_connections, tool_presets_ui,
)


def test_registered_modes_match_both_the_setup_and_the_canvas():
    tiles, nodes, _ = tool_presets_ui._inventory()
    public = {tile["id"]: tile for tile in tool_connections._tiles()}
    assert tiles.keys() == public.keys()
    assert len({t["display_title"] for t in tiles.values()}) == len(tiles)
    linked = defaultdict(list)
    for key, tile in tiles.items():
        modes = tile["registered_modes"]
        assert modes == public[key]["modes"]
        assert [m["workflow"] for m in modes] == tile["workflow_ids"]
        assert [row["workflow"] for row in tile["workflow_rows"]] == tile["workflow_ids"]
        if not tile["group_id"]:
            assert tile["workflow"] == modes[0]["workflow"]
        for mode in modes:
            workflow = mode["workflow"]
            assert workflow in tool_connections.WORKFLOWS
            enabled = nodes.keys() & set(mode["pipeline_operations"])
            assert enabled, (key, mode["label"])
            for kind in enabled:
                spec = pipeline_graph.NODE_CATALOG[kind]
                if mode["engine_profile"]:
                    assert mode["engine_profile"] == spec["engine_profile"]
                else:
                    assert workflow in (spec.get("workflow"), *spec.get("workflow_aliases", ()))
                assert key in nodes[kind]["tile_ids"]
                linked[kind].append(tile.get("mode_tags", {}).get(mode["label"], tile["tags"]))
    for kind, tags in linked.items():
        for dimension, labels in tool_catalog.combined_tags(tags).items():
            assert set(nodes[kind]["palette"][dimension]) == set(labels), (kind, dimension)


def test_pipeline_only_and_saved_operations_have_consistent_ports_and_defaults():
    for kind, spec in pipeline_graph.NODE_CATALOG.items():
        if spec.get("workflow"):
            assert spec["workflow"] in tool_connections.WORKFLOWS, kind
        if kind in pipeline_tile_workflows.TILES:
            assert spec["workflow"] == pipeline_tile_workflows.TILES[kind].workflow
        for side in ("inputs", "outputs"):
            ports = [p["id"] for p in spec[side]]
            assert len(ports) == len(set(ports)), kind
            assert set(ports) == {p["id"] for p in spec["capabilities"][side]}, kind
        fields = spec["fields"]
        assert len({f["name"] for f in fields}) == len(fields), kind
        defaults = pipeline_node_ui.node_form_defaults(kind)
        for field in fields:
            assert defaults[field["name"]] == field["default"], (kind, field["name"])


def test_adapters_keep_saved_ids_and_modes_separate():
    tiles, nodes, _ = tool_presets_ui._inventory()
    af2 = tiles["refolding.af2_initial_guess"]
    assert af2["workflow"] == tool_catalog.AF2_TILE_WORKFLOW
    assert af2["node_ids"] == ["af2"]
    assert "Structure (PDB)" in af2["tags"]["input_types"]
    assert af2["references"]
    assert tiles["studio.validation-acceptance"]["workflow"] == "analysis.validation_acceptance"
    assert nodes["prediction_esmfold"]["palette"]["input_types"] == ["Protein Sequences"]
    assert nodes["boltzgen_fold_batch"]["palette"]["input_types"] == ["Existing Results"]
    assert nodes["prediction_boltzgen_fold"]["palette"]["input_types"] == ["Protein Sequences"]
    assert set(nodes["rf3"]["tile_ids"]) == {"refolding.rf3", "optimized-image-rf3_foundry"}
    assert all("(" not in tiles[key]["display_title"] for key in nodes["rf3"]["tile_ids"])
    assert "Existing Results" in nodes["rf3"]["palette"]["input_types"]
    assert "Molecule Fields" in nodes["rf3"]["palette"]["input_types"]
    assert tiles["ligand.md.analysis"]["title"] == "MD Analysis"
    assert "Complex Preparation" in nodes["tile_md_amber_prepare"]["palette"]["functions"]


def test_built_in_menus_include_wire_sources_and_linked_steps():
    from mn_molecular_design_studio import tool_levels
    from mn_molecular_design_studio.cluster import tool_presets

    inventory = tool_presets_ui._inventory()
    tiles, nodes, views = inventory
    sources = defaultdict(set)
    for edge in tool_connections._connections("", "both"):
        if edge["source"] != edge["target"]:
            sources[edge["target"], edge["input"]].add(edge["source"])
    for key in ["all", *views]:
        for level in tool_levels.VIEWS:
            menu = tool_levels.view(tool_presets.initial(), key, level, {"role": "admin"}, inventory)
            steps = set(menu["nodes"] if menu else nodes)
            for tile in menu["tiles"] if menu else tiles:
                assert steps.issuperset(tiles[tile]["node_ids"]), (key, level, tile)
            shown = set(menu["tiles"] if menu else tiles)
            for kind in steps:
                linked = nodes[kind]["tile_ids"]
                if linked:
                    assert shown.intersection(linked), (key, level, kind, linked)
                for port in nodes[kind]["inputs"]:
                    # Saved docking results can optionally be taken from a screening
                    # campaign. Other menus don't need the entire screening workflow.
                    if (kind, port["id"]) == ("docked_pose_source", "screen") and port.get("optional"):
                        continue
                    assert steps & sources[kind, port["id"]], (key, level, kind, port["id"])
