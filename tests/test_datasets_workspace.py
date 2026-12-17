"""User-facing navigation and selection in the Datasets workspace."""

from test_database_browser import USER, database
from test_database_workspace import _app, _library


def _menu(app, label):
    return next(menu for menu in app.get("popover") if menu.proto.popover.label == label)


def test_one_import_menu_and_secondary_settings(database, monkeypatch):
    _library(database)
    app = _app(database, monkeypatch, inputs=True)
    assert not app.exception
    assert {button.key for button in _menu(app, "Import").get("button")} == {
        "datasets-import", "datasets-import-structure", "datasets-import-protein",
        "datasets-import-compound", "datasets-import-sequence",
    }
    assert any(item.key == "datasets-reset-widths" for item in _menu(app, "Manage").get("button"))
    assert any(item.key == "datasets-project-references" for item in _menu(app, "Details").get("button"))
    app.button(key="datasets-import-structure").click().run()
    assert app.session_state["molecular-import-kind"] == "structure"
    app.button(key="molecular-import-cancel-0").click().run()
    assert not app.exception
    assert len(database.groups(USER)) == 1


def test_results_source_offers_a_direct_route_and_import(database, monkeypatch):
    _library(database)
    app = _app(database, monkeypatch, inputs=True)
    app.segmented_control(key="datasets-view").set_value("Data from results").run()
    app.button(key="datasets-browse-results").click().run()
    assert app.session_state["page"] == "Data Browser"
    assert app.session_state["data-browser-view"] == "Results"
    app.button(key="datasets-import-sequence").click().run()
    assert not app.exception
    assert app.segmented_control(key="datasets-view").value == "Imported data"
    assert app.session_state["molecular-import-kind"] == "sequence"
