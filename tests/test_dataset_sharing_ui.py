"""Owner and reader experiences in Datasets and saved Results."""
import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import datasets, workspace
from test_database_browser import USER, OTHER, database
from test_dataset_access import _library, _share, ADMIN
from test_datasets import compounds


def _app(database, user, projects=()):
    return AppTest.from_string(
        "from pathlib import Path\n"
        "from mn_molecular_design_studio.data_browser import ReadOnlyLibrary\n"
        "from mn_molecular_design_studio.datasets_ui import render_datasets\n"
        f"render_datasets({user!r}, {list(projects)!r}, database=ReadOnlyLibrary(Path({str(database.root)!r})))",
        default_timeout=20).run()


def _audience(app):
    assert not app.exception
    return next(r for r in app.radio if r.label == "Who can use this dataset?")


def test_owner_shares_with_project_then_revokes_without_adding_a_reference(database):
    project = workspace.create_project("Study group", owner_id=USER["id"])
    pid = project["id"]
    owner = dict(USER, _cluster_project_ids=[pid])
    member = dict(OTHER, _cluster_project_ids=[pid])
    group = _library(database, owner)
    gid = group["id"]
    app = _app(database, owner, [project])
    share = "datasets-share-" + gid
    app.button(key=share).click().run()
    assert _audience(app).options == ["Personal", "Project"]
    _audience(app).set_value("project").run()
    assert app.button(key="datasets-share-save").disabled
    next(m for m in app.multiselect if m.label == "Share with projects").set_value([pid]).run()
    app.button(key="datasets-share-save").click().run()
    assert not app.exception and not app.error
    assert app.button(key=share).label == "Sharing · Project"
    assert not datasets.project_references(database.group(gid, owner))
    reader = _app(database, member, [project])
    assert not reader.exception and not any(b.key == share for b in reader.button)
    assert any("Study group" in c.value and "Owner" in c.value for c in reader.caption)
    reader.selectbox(key="datasets-project").set_value(pid).run()
    reader.text_input(key="datasets-member-query").set_value("Study group").run()
    assert reader.dataframe[0].value["Name"].tolist() == ["Ethanol"]
    assert reader.button(key="datasets-project-references").disabled
    assert not _app(database, OTHER).dataframe
    app.button(key=share).click().run()
    _audience(app).set_value("personal").run()
    app.button(key="datasets-share-save").click().run()
    reader.run()
    assert not reader.exception and not reader.dataframe
    assert app.button(key=share).label == "Sharing · Personal"


def test_admin_shares_saved_results_without_sharing_source_and_cancels_edit(database):
    src = database.import_records(USER, compounds(), origin=datasets.input_origin(USER))
    saved = datasets.create_dataset(database, USER, "Saved", molecule_ids=src["molecule_ids"])
    app = _app(database, ADMIN)
    app.segmented_control(key="datasets-view").set_value("Data from results").run()
    button = "datasets-share-" + saved["id"]
    app.button(key=button).click().run()
    _audience(app).set_value("lab").run()
    app.button(key="datasets-share-cancel").click().run()
    assert not database.groups(OTHER)
    app.button(key=button).click().run()
    _audience(app).set_value("lab").run()
    app.button(key="datasets-share-save").click().run()
    assert not app.exception and not app.error
    only, = database.groups(OTHER)
    assert only["id"] == saved["id"] and only["visibility"] == "lab"
    reader = _app(database, OTHER)
    reader.segmented_control(key="datasets-view").set_value("Data from results").run()
    assert reader.dataframe[0].value["Name"].tolist() == ["Ethanol"]
    assert not any(b.key in (button, "saved-selection-edit", "datasets-quick-links") for b in reader.button)


def test_sharing_change_blocks_stale_append_and_stale_dialog(database):
    group = _library(database)
    project = workspace.create_project("Student group", owner_id=USER["id"])
    app = _app(database, dict(USER, _cluster_project_ids=[project["id"]]), [project])
    app.button(key="datasets-share-" + group["id"]).click().run()
    _share(database, group, "lab", actor=ADMIN)
    with pytest.raises(datasets.DatasetConflictError):
        database.import_records(USER, compounds(), group_id=group["id"], expected_revision=datasets.source_revision(group))
    _audience(app).set_value("project").run()
    next(m for m in app.multiselect if m.label == "Share with projects").set_value([project["id"]]).run()
    app.button(key="datasets-share-save").click().run()
    assert not app.exception and any("Reopen sharing" in e.value for e in app.error)
    assert database.group(group["id"], USER)["visibility"] == "lab"
