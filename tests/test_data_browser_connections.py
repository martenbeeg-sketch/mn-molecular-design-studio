"""Cross-scope links are evidence about the current visible inventory only."""
from mn_molecular_design_studio.browser_connections import connections, Evidence, relation
from mn_molecular_design_studio.browser_home import catalogue, Shortcut
from mn_molecular_design_studio.data_browser import scientific_inventory
from mn_molecular_design_studio.scientific_browser_tree import scientific_scopes
from test_database_browser import _record, _import, OTHER
from test_md_browser import _inventory
import test_database_browser

database = test_database_browser.database


def _demo(db):
    from test_data_browser_proteins import _cofold
    from test_small_molecule_scope import DATA
    _cofold(db)
    record = _record(name="Example ligand", components=[{"type": "small_molecule", "chain": "L", "smiles": "CCO"}])
    run = "mnligand-demo-series"
    source = _import(db, name="Example docking", task="docking", run_id=run, kind="evaluation", records=[record])
    group, molecule = source["group_id"], source["molecule_ids"][0]
    for i in (1, 2):
        context = dict(task_group="docking", run_id=run, is_representative=i == 2,
                       target_label="Example target", tool="rosetta_ligand", target_structure_digest="b" * 64,
                       row={"compound_id": "Demo 01", "replicate": i})
        sid = db.attach_structure(group, molecule, {"content": DATA, "name": f"pose{i}.pdb"}, context=context)
        db.add_observation(group, molecule, "rosetta_ligand", run, {"estimated_dg_reu": -i},
                           context={**context, "representation_id": sid}, source_key=f"test{i}")
    return record


def _items(database):
    index, inventory = _inventory(database)
    index["project_names"] = {}
    return catalogue(index, scientific_scopes(index, [], expand_projects=False), scientific_inventory(inventory))[0]


def test_real_projection_distinguishes_membership_from_source_and_excludes_private_data(database):
    record = _demo(database)
    _import(database, user=OTHER, name="Secret input", run_id="", kind="curated", method="user_uploads", records=[record])
    items = _items(database)
    assert not any("secret input" in i.search for i in items.values())
    cofold, = [i for i in items.values() if i.evidence.kind == "Cofolding"]
    dock, = [i for i in items.values() if i.evidence.kind == "Binding/docking"]
    dataset, = [i for i in items.values() if i.category == "collections"]
    matches = connections(items, cofold.key)
    assert matches[dock.key] == "Same molecule"
    assert matches[dataset.key] == "Dataset membership"
    assert connections(items, dataset.key)[dock.key] == "Dataset membership"
    assert len(cofold.evidence.structures) == len(dock.evidence.observations) == 2
    assert connections(items, "removed") == {}
    del items[dock.key]
    assert dock.key not in connections(items, cofold.key)


def test_same_title_project_or_target_never_implies_a_shared_result():
    def result(key, **kwargs):
        return Shortcut(key, "results", "Same label", "", "", evidence=Evidence(
            groups=frozenset({"project"}), targets=frozenset({"target"}), **kwargs))

    first = result("first", structures={"one"}, molecules={"M"})
    second = result("second", structures={"two"}, molecules={"N"})
    third = result("third", structures={"three"}, molecules={"P"}, sources={"one"})
    assert not relation(first, second)
    assert relation(first, third) == "Uses this structure"
    assert relation(third, first) == "Recorded source structure"
    assert not relation(first, first)


def test_search_uses_the_authorized_structure_and_counts_shared_results_once(database):
    from mn_molecular_design_studio.browser_home import search_sections

    _demo(database)
    items = _items(database)
    cofold, = [i for i in items.values() if i.evidence.kind == "Cofolding"]
    sid = next(iter(cofold.evidence.structures))
    for query in (sid, "CCO Boltz", "Example ProteinScope"):
        sections = search_sections(items, query, {cofold.key})
        assert sections["all"] == sections["protein"] == sections["small"] == [cofold]
        assert sections["structures"] == sections["favourites"] == [cofold]
    assert not search_sections(items, "absent", set())["all"]


def test_search_refines_by_scope_and_resets_stale_filter(database, monkeypatch):
    from test_data_browser_home import _app

    _demo(database)
    app = _app(database, monkeypatch)
    app.text_input(key="home-search").set_value("Example").run()
    app.pills(key="home-category").set_value("protein").run()
    assert not app.exception
    assert len([b for b in app.button if (b.key or "").startswith("home-open-")]) == 1
    app.text_input(key="home-search").set_value("rosetta").run()
    assert not app.exception
    assert app.pills(key="home-category").value == "all"
    assert any((b.key or "").startswith("home-open-result:") for b in app.button)
