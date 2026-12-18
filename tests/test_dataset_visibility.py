"""Access filters operate exclusively over authorised datasets."""
import json

from mn_molecular_design_studio import auth, datasets, workspace
from test_database_browser import OTHER, USER, database
from test_database_workspace import _library
from test_dataset_access import _share, ADMIN
from test_dataset_sharing_ui import _app


def _folders(app):
    assert not app.exception
    for component in app.get("component_instance"):
        if "datasets-tree" in component.proto.id:
            return [leaf for node in json.loads(component.proto.json_args)["nodes"] for leaf in node["children"]]
    return []


def _add(database, user, name, visibility="personal", projects=(), *, results=False):
    origin = datasets.input_origin(user, source_kind="results" if results else "imported")
    saved = _library(database, user=user, name=name, origin=origin)
    group = database.group(saved["group_id"], user)
    return _share(database, group, visibility, projects, actor=ADMIN) if visibility != "personal" else group


def test_visibility_counts_are_authorised_and_ownership_is_independent(database, monkeypatch):
    project = workspace.create_project("Team", owner_id=USER["id"])
    pid = project["id"]
    student = dict(OTHER, _cluster_project_ids=[pid])
    monkeypatch.setattr(auth, "list_users", lambda: [{"id": USER["id"], "display_name": "Instructor"}])
    _add(database, USER, "Private")
    _add(database, USER, "Public", "lab")
    _add(database, USER, "Team inputs", "project", [pid])
    _add(database, student, "My inputs", "project", [pid])
    _add(database, student, "My work")
    app = _app(database, student, [project])
    assert app.segmented_control(key="datasets-visibility").options == [
        "All · 4", "Personal · 1", "Project · 2", "Lab · 1"]
    assert {x["label"] for x in _folders(app)} == {"My inputs", "Team inputs", "Public", "My work"}
    app.segmented_control(key="datasets-visibility").set_value("project").run()
    app.toggle(key="datasets-mine").set_value(True).run()
    item, = _folders(app)
    assert (item["owner"], item["access"], item["label"]) == ("You", "project", "My inputs")
    app.text_input(key="datasets-member-query").set_value("Instructor").run()
    assert not _folders(app)
    app.button(key="datasets-clear-filters").click().run()
    assert {x["label"] for x in _folders(app)} == {"Public", "Team inputs"}
    assert app.text_input(key="datasets-member-query").value == "Instructor"
    outside = _app(database, dict(OTHER, id="d" * 32))
    assert outside.segmented_control(key="datasets-visibility").options == [
        "All · 1", "Personal · 0", "Project · 0", "Lab · 1"]
    outside.segmented_control(key="datasets-visibility").set_value("project").run()
    assert not _folders(outside) and not outside.dataframe


def test_admin_can_limit_personal_to_own_and_open_shared_link(database):
    _add(database, ADMIN, "Mine")
    _add(database, OTHER, "Another owner")
    lab = _add(database, OTHER, "Standard", "lab")
    app = _app(database, ADMIN)
    app.segmented_control(key="datasets-visibility").set_value("personal").run()
    assert {x["label"] for x in _folders(app)} == {"Mine", "Another owner"}
    app.toggle(key="datasets-mine").set_value(True).run()
    assert [x["label"] for x in _folders(app)] == ["Mine"]
    app.session_state["datasets-open-group"] = lab["id"]
    app.run()
    assert not app.exception and app.session_state["datasets-selected"] == lab["id"]
    assert not app.toggle(key="datasets-mine").value
    assert app.segmented_control(key="datasets-visibility").value == "all"


def test_unified_search_covers_lab_results_and_keeps_source_selection(database):
    _add(database, OTHER, "Hidden results", results=True)
    visible = _add(database, OTHER, "Ranked hits", "lab", results=True)
    _add(database, USER, "My library")
    app = _app(database, USER)
    assert {x["label"] for x in _folders(app)} == {"My library", "Ranked hits"}
    app.text_input(key="datasets-member-query").set_value("CCO").run()
    app.segmented_control(key="datasets-visibility").set_value("lab").run()
    leaf, = _folders(app)
    assert leaf["saved"] and leaf["label"] == "Ranked hits"
    assert app.session_state["datasets-selected"] == visible["id"]
    assert app.dataframe[0].value["Name"].tolist() == ["Ethanol"]
    app.button(key="datasets-select-page").click().run()
    choice, = app.session_state["datasets-page-selection"]["entries"].values()
    assert choice["source_kind"] == "results"
    assert choice["result"]["group_id"] == visible["id"]
    app.button(key="datasets-clear-filters").click().run()
    assert app.session_state["datasets-page-selection"]["ids"] == [choice["id"]]
    assert len(_folders(app)) == 2


def test_hidden_checks_are_forgotten_when_dataset_access_is_revoked(database):
    shared = _add(database, OTHER, "Shared library", "lab")
    app = _app(database, USER)
    app.button(key="datasets-select-page").click().run()
    app.text_input(key="datasets-member-query").set_value("unmatched").run()
    assert len(app.session_state["datasets-page-selection"]["ids"]) == 2
    private = _share(database, shared, "personal", actor=ADMIN)
    app.run()
    assert not app.exception and "datasets-page-selection" not in app.session_state
    _share(database, private, "lab", actor=ADMIN)
    app.run()
    app.text_input(key="datasets-member-query").set_value("").run()
    assert not app.exception and not app.session_state["datasets-page-selection"]["ids"]


def test_picker_combines_results_and_library_without_losing_authorised_picks(database):
    from streamlit.testing.v1 import AppTest
    from test_pipeline_saved_inputs import _open, _pick

    _add(database, USER, "My compounds")
    shared = _add(database, OTHER, "Screening hits", "lab", results=True)
    _add(database, OTHER, "Hidden results", results=True)
    app = AppTest.from_string(
        "from pathlib import Path\n"
        "from mn_molecular_design_studio.data_browser import ReadOnlyLibrary\n"
        "from mn_molecular_design_studio.dataset_picker import pick_members\n"
        f"pick_members('small_molecule', 'Compounds', user={USER!r}, project_id='p', key='demo', "
        f"database=ReadOnlyLibrary(Path({str(database.root)!r})), multiple=True)", default_timeout=20).run()
    _open(app, "demo")
    assert len(app.dataframe[0].value) == 4
    app.segmented_control(key="demo-access-visibility").set_value("lab")
    _open(app, "demo")
    assert len(app.dataframe[0].value) == 2
    _pick(app, "demo")
    app.segmented_control(key="demo-access-visibility").set_value("personal")
    _open(app, "demo")
    assert any("1 outside this view" in c.value for c in app.caption)
    assert not app.button(key="demo-use").disabled
    _share(database, shared, "personal", actor=OTHER)
    _open(app, "demo")
    assert app.button(key="demo-use").disabled
    assert any("no longer available" in w.value for w in app.warning)


def test_origin_and_type_apply_to_same_membership_and_off_page_checks(database):
    from test_database_browser import _record
    a = _record()
    b = _record("GQAA")
    b["components"].append({"chain": "L", "type": "small_molecule", "smiles": "CCO"})
    saved = database.import_records(USER, [a, b], origin=datasets.input_origin(USER))
    first, second = saved["molecule_ids"]
    group = datasets.create_dataset(database, USER, "Prediction", molecule_ids=[first, second],
        member_origins={first: ["Design", "Prediction"], second: ["Docking"]})
    groups = datasets.catalog(database, USER)
    view = datasets.DatasetView(database, group["id"], saved_results=True)
    for origin in ("Design", "Prediction"):
        assert list(datasets.search_folders(database, groups, "", origin_filter=origin)) == [group["id"]]
        assert view.matching_ids(USER, [first, second], origin_filter=origin) == {first}
        assert not view.list_molecules(USER, member_kinds=["protein_ligand"], origin_filter=origin)["items"]
    assert view.list_molecules(USER, member_kinds=["protein_ligand"], origin_filter="Docking")["total"] == 1
    assert datasets.DatasetView(database, saved["group_id"]).list_molecules(USER, origin_filter="Imported")["total"] == 2
