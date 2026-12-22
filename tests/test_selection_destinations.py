"""One destination menu with source-specific, permission-checked transfers."""
from pathlib import Path
from types import SimpleNamespace

import pytest

from mn_molecular_design_studio import database_selections, dataset_handoff_ui, selection_ui
from mn_molecular_design_studio import result_continuation_ui, selection_destinations as choices
from mn_molecular_design_studio.data_browser import SelectedResults
from mn_molecular_design_studio.datasets import DatasetView
from test_database_browser import OTHER, USER, database
from test_dataset_selection_integrity import _versions


def _protein(*files, chains="A"):
    return {"id": "p", "components": [{"type": "protein", "chain": c, "sequence": "ACD"} for c in chains],
            "structures": [{"id": f, "format": "pdb"} for f in files]}


def _compound():
    return {"id": "c", "components": [{"type": "small_molecule", "smiles": "CCO"}], "structures": []}


def test_only_registered_and_visible_adapters_are_offered_for_a_compound_collection():
    tiles = [{"workflow_ids": ["ligand.docking.autodock_gpu"], "display_title": "AutoDock-GPU"},
             {"workflow_ids": ["unrelated"], "display_title": "Other tool"}]
    menu = choices.Menu.registered(tiles, ["compound_set_input"])
    routes = menu.records([_compound(), {**_compound(), "id": "other"}])
    tools, nodes = menu.collection({"small_molecule": 2})
    assert routes.tools == tools["small_molecule"] == {"ligand.docking.autodock_gpu": "AutoDock-GPU"}
    assert nodes == {"small_molecule": "compound_set_input"}
    assert set(routes.pipelines) == {"compounds-input"}
    assert not routes.analyses
    assert routes.unavailable()["analysis"]
    unavailable = routes.unavailable(project=False, save=True)
    assert [action for action, reason in unavailable.items() if not reason] == ["save"]
    mixed = menu.records([_protein("x"), _compound()])
    assert not mixed.tools and not mixed.pipelines


def test_one_exact_version_for_receptor_or_analysis_but_all_versions_for_the_canvas():
    menu = selection_ui.menu(None)
    many = _protein("a", "b")
    routes = menu.records([many])
    assert "analysis.sequence_qc" in routes.analyses
    assert "analysis.foldseek" not in routes.analyses
    assert "structure-input" in routes.pipelines and "pipeline" not in routes.pipelines
    assert not any(w.endswith(":receptor") for w in routes.tools)
    assert selection_ui.exact_versions([many]) == {"p": ""}
    assert selection_ui.exact_versions([_protein()]) == {"p": None}
    one = menu.records([_protein("b")])
    assert "analysis.foldseek" in one.analyses and "analysis.biotite_interface" not in one.analyses
    assert "ligand.docking.vina:receptor" in one.tools
    both = menu.records([_protein("a", chains="AB"), _protein("b", chains="AB")])
    assert "analysis.biotite_interface" in both.analyses
    assert not any(w.endswith(":receptor") for w in both.tools)
    partial = menu.records([_protein("a"), _protein()])
    assert "analysis.foldseek" not in partial.analyses and "structure-input" not in partial.pipelines


def test_pose_adapters_require_the_exact_bound_pose():
    menu = selection_ui.menu(None)
    record = _compound()
    pose = {"id": "file", "format": "sdf",
            "context": {"target_structure_id": "receptor", "database_structure_policy": "best_docking_pose"}}
    record["structures"] = [pose]
    routes = menu.records([record])
    assert "ligand.md.openmm" in routes.tools
    assert "ligand-pose-pipeline" in routes.pipelines and "analysis.plip" in routes.analyses
    record["structures"].append({**pose, "id": "other"})
    routes = menu.records([record])
    assert "ligand.md.openmm" not in routes.tools
    assert "ligand-pose-pipeline" not in routes.pipelines and not routes.analyses


def test_result_preflight_keeps_alternate_routes_when_no_analysis_is_available():
    menu = choices.Menu({"boltz2": "Boltz-2"}, frozenset(["target", "sequence_set_input"]))
    plan = SimpleNamespace(source=SimpleNamespace(kind="ranking", peer=None, run_dir=Path("ranking/example")),
                           project="p", entries=[object()])
    routes, reason = result_continuation_ui._routes(plan, menu, {"small_molecule": 2, "structure": 1})
    assert not routes.analyses and "Pose analysis" in reason
    assert not routes.pipelines  # A receptor alone would silently drop the chosen compounds.
    assert routes.tools == {"small_molecule": {"boltz2": "Boltz-2"}}
    _, reason = result_continuation_ui._routes(plan, menu, {"small_molecule": 2}, source_available=False)
    assert "source project" in reason


def test_browser_retains_original_member_even_after_newer_import_or_loss_of_access(database):
    def save(name):
        record = {**_compound(), "name": name, "metadata": {"compound_id": name}}
        del record["id"], record["structures"]
        record["components"][0]["chain"] = "L"
        return database.import_records(USER, [record], name=name)

    source = save("original")
    mid, = source["molecule_ids"]
    assert save("newer")["molecule_ids"] == [mid]
    library = SelectedResults(database.root, {mid: source["group_id"]})
    item, = library.molecules_by_ids(USER, [mid])
    assert item["name"] == item["metadata"]["compound_id"] == "original"
    with pytest.raises(PermissionError):
        library.molecules_by_ids(OTHER, [mid])
    database.remove_from_group(USER, source["group_id"], [mid])
    with pytest.raises(PermissionError):
        library.molecules_by_ids(USER, [mid])


def test_imported_dataset_review_and_checked_rows_keep_both_versions_in_order(database):
    group, mid, files = _versions(database)
    _, options = dataset_handoff_ui.inputs(database, USER, "", group)
    record, = dataset_handoff_ui._records(options)
    assert record["id"] == mid
    assert {f["id"] for f in record["structures"]} == set(files.values())
    view = DatasetView(database, group)
    ordered = list(reversed(record["structures"]))
    graph = database_selections.pipeline_for_selection(
        view, USER, [mid], "", "structure-input", structures={mid: ""}, versions={mid: ordered})
    node, = graph["nodes"]
    assert node["data"]["kind"] == "structure_set_input"
    expected = [view.structure_file(USER, f["id"]) for f in ordered]
    assert [Path(p) for p in node["data"]["params"]["structure_paths"]] == expected
    with pytest.raises(PermissionError):
        dataset_handoff_ui.inputs(database, OTHER, "", group)
