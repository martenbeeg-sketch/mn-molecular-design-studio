"""Cross-dataset identity reuse is scoped to visible library memberships."""
from mn_molecular_design_studio import datasets, molecule_imports
from mn_molecular_design_studio.dataset_duplicates import matches
from dataset_wizard import destination, paste
from test_database_browser import OTHER, USER, database
from test_database_workspace import _app
from test_dataset_access import ADMIN, _library, _share
from test_datasets import compounds, projects


def test_matches_count_identities_once_and_refresh_permissions(database):
    project, _ = projects()
    owner = dict(USER, _cluster_project_ids=[project])
    reader = dict(OTHER, _cluster_project_ids=[project])
    fp = molecule_imports.canonical_components(compounds()[0]["components"])[1]
    private = _library(database, owner)
    assert matches(database, reader, [fp]) == (0, [])
    shared = _share(database, private, "project", [project], owner)
    assert matches(database, OTHER, [fp]) == (0, [])
    assert matches(database, reader, [fp])[0] == 1
    lab = _share(database, _library(database, ADMIN), "lab", actor=ADMIN)
    total, groups = matches(database, reader, [fp, fp])
    assert total == 1 and {g["id"] for g, hits in groups if hits == 1} == {shared["id"], lab["id"]}
    _share(database, shared, "personal", actor=owner)
    mid = datasets.DatasetView(database, lab["id"]).list_molecules(reader)["items"][0]["id"]
    total, ((visible, count),) = matches(database, reader, [mid], by_id=True)
    assert total == count == 1 and visible["id"] == lab["id"]


def test_open_existing_or_reuse_identity_with_independent_name(database, monkeypatch):
    lab = _share(database, _library(database, ADMIN), "lab", actor=ADMIN)
    app = _app(database, monkeypatch, inputs=True)
    paste(app, "OCC personal")
    next(c for c in app.checkbox if c.label.startswith("I reviewed")).check().run()
    destination(app)
    assert any("1 already in your library" in text.value for text in app.markdown)
    app.button(key="molecular-import-open-existing").click().run()
    assert not app.exception and "molecular-import-reviewed-data" not in app.session_state
    assert len(database.groups(USER)) == 1
    paste(app, "OCC personal")
    next(c for c in app.checkbox if c.label.startswith("I reviewed")).check().run()
    destination(app, "My new dataset")
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception
    original = datasets.DatasetView(database, lab["id"]).list_molecules(USER)["items"][0]
    own = next(g for g in database.groups(USER) if g["owner_id"] == USER["id"])
    imported = datasets.DatasetView(database, own["id"]).list_molecules(USER)["items"][0]
    assert original["id"] == imported["id"]
    assert original["name"] == "Ethanol" and imported["name"] == "personal"
