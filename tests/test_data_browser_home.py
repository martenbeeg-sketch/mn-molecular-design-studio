"""Home and Explore must refer to the same accessible, admitted results."""
from __future__ import annotations

from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio.browser_home import (
    catalogue, directory, favourite_keys, set_favourite, view_inventory,
)
from mn_molecular_design_studio.data_browser import scientific_inventory
from mn_molecular_design_studio.scientific_browser_tree import scientific_scopes
from test_data_browser import inventory
import test_database_browser
import test_database_design_evaluations
from test_database_browser import OTHER, USER, _import, _record
from test_database_outcomes import _pass_design
from test_md_browser import _add_md

database = test_database_browser.database
design = test_database_design_evaluations.design


def _app(database, monkeypatch, projects=None):
    from mn_molecular_design_studio import data_browser_ui
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(database.root.parent / "cluster"))
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    monkeypatch.setattr(data_browser_ui, "render_tree", lambda *args, **kwargs: None)
    monkeypatch.setattr(data_browser_ui, "_render_structure", lambda *args, **kwargs: None)
    return AppTest.from_string(
        "from mn_molecular_design_studio.data_browser_ui import render_data_browser\n"
        f"render_data_browser({USER!r}, {projects or []!r}, start_page='Home')", default_timeout=30).run()


def test_catalogue_keeps_inputs_out_of_totals_and_findable_by_sequence(database, design):
    _import(database, user=OTHER, name="Other private group", records=[_record("VVVVV", name="Secret")])
    _pass_design(database, design)
    index, _, outcomes = inventory(database)
    index["project_names"] = {}
    saved = scientific_inventory(outcomes)
    items, counts = catalogue(index, scientific_scopes(index, [], expand_projects=False), saved)
    assert counts == {"protein": 1, "ensemble": 0, "small": 0}
    assert directory(items, "targets", "EFG", [], set())
    assert not directory(items, "all", "Secret", [], set())
    match, = directory(items, "results", "run-1", [], set())
    assert view_inventory(match.key, index, saved) == view_inventory("protein", index, saved)
    assert not view_inventory("result:removed", index, saved)
    index["molecules"][design["molecule_id"]]["components"].append({"type": "small_molecule"})
    assert view_inventory("small", index, saved) == view_inventory("protein", index, saved) == saved


def test_favourites_are_private_and_revalidated(database, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(database.root.parent / "cluster"))
    key = "result:removed"
    set_favourite(database, USER, key, True)
    assert favourite_keys(database, USER, [key]) == {key}
    assert not favourite_keys(database, OTHER, [key])
    assert not favourite_keys(database, USER, ["result:other"])
    set_favourite(database, USER, key, False)
    assert not favourite_keys(database, USER, [key])


def test_home_search_favourite_exact_open_and_back(database, design, monkeypatch):
    _pass_design(database, design)
    app = _app(database, monkeypatch)
    assert not app.exception
    app.text_input(key="home-search").set_value("run-1").run()
    result = next(b for b in app.button if (b.key or "").startswith("home-open-result:"))
    key = result.key.removeprefix("home-open-")
    app.button(key="home-star-" + key).click().run()
    assert favourite_keys(database, USER, [key]) == {key}
    app.button(key="home-open-" + key).click().run()
    assert not app.exception
    assert app.session_state["data-browser-scope"] == key
    selected = app.session_state["data-browser-page-selection"]["focused"]
    assert selected
    app.button(key="data-browser-back").click().run()
    assert not app.exception and app.text_input(key="home-search").value == "run-1"
    app.text_input(key="home-search").set_value("").run()
    assert app.session_state["data-browser-home"]["recent"] == [key]
    app.button(key="home-card-protein").click().run()
    assert not app.exception
    assert app.session_state["data-browser-page-selection"]["focused"] == selected


def test_md_studies_open_from_view_and_global_search(database, monkeypatch):
    _add_md(database)
    _add_md(database, replica=2, run="import-md-2")
    app = _app(database, monkeypatch)
    assert not app.exception
    assert "1 result" in app.button(key="home-card-ensemble").label
    app.button(key="home-card-ensemble").click().run()
    assert not app.exception
    assert app.session_state["data-browser-scope"] == "ensemble"
    app.button(key="data-browser-back").click().run()
    app.text_input(key="home-search").set_value("4LNW study-one-pose").run()
    next(b for b in app.button if (b.key or "").startswith("home-open-result:")).click().run()
    assert not app.exception
    assert app.session_state["data-browser-scope"].startswith("result:")
    assert app.session_state["data-browser-folder"] != app.session_state["data-browser-scope"]


def test_project_change_scopes_both_home_and_explore_and_direct_links_win(database, design, monkeypatch):
    _pass_design(database, design)
    app = _app(database, monkeypatch, [{"id": "empty", "name": "Empty"}])
    app.selectbox(key="home-project").select("project:empty").run()
    assert not app.exception
    assert "0 results" in app.button(key="home-card-protein").label
    assert not any((b.key or "").startswith("home-open-") for b in app.button)
    app.button(key="home-card-protein").click().run()
    assert not app.exception
    assert not app.session_state["data-browser-cache"].index["molecules"]
    app.session_state["data-browser-open"] = {"project_id": ""}
    app.run()
    assert not app.exception
    assert app.session_state["data-browser-scope"] == "project:personal"
    assert app.session_state["data-browser-cache"].index["molecules"]


def test_batched_home_keeps_saved_identity_and_all_replicas(database, design):
    from mn_molecular_design_studio.browser_home import snapshot, view_scope
    from mn_molecular_design_studio.database_browser_cache import BrowserCache

    _pass_design(database, design)
    _add_md(database)
    _add_md(database, replica=2, run="import-md-2")
    cache = BrowserCache(database.path)
    try:
        index = cache.get_index(database, USER, collection="library", include_related=True)
        index["project_names"] = {}
        scopes = scientific_scopes(index, [], expand_projects=False)
        items, counts = snapshot(database, cache, index, scopes, batch_size=1)
        assert not cache.results
        baseline, expected_counts = snapshot(database, cache, index, scopes)
        assert counts == expected_counts == {"protein": 1, "ensemble": 1, "small": 0}
        assert {k: v.detail for k, v in items.items()} == {k: v.detail for k, v in baseline.items()}
        for view in ("protein", "ensemble"):
            scope = view_scope(view, items, scopes["projects"]["subject"])
            saved = scientific_inventory(cache.get_saved_results(database, index, scope["subject"]))
            outcome, = view_inventory(view, index, saved)
            if view == "protein":
                assert cache.home_proteins(index, scope["subject"]) == [outcome]
            if view == "ensemble":
                assert len(outcome["originals"]) == 2
            key = "result:" + outcome["id"]
            assert key in items
            assert view_scope(key, items, scopes["projects"]["subject"])["subject"] == scope["subject"]
    finally:
        cache.close()


def test_batched_proteins_are_bounded_and_specific_to_subject_owner_and_revision(database, design, monkeypatch):
    from mn_molecular_design_studio import database_browser_cache
    from mn_molecular_design_studio.browser_home import snapshot, view_scope
    from test_data_browser_proteins import _cofold

    _pass_design(database, design)
    _cofold(database)
    cache = database_browser_cache.BrowserCache(database.path)
    try:
        index = cache.get_index(database, USER, collection="library", include_related=True)
        index["project_names"] = {}
        scopes = scientific_scopes(index, [], expand_projects=False)
        with monkeypatch.context() as limited:
            limited.setattr(database_browser_cache, "MAX_SAVED_ROWS", 1)
            items, counts = snapshot(database, cache, index, scopes, batch_size=1)
            subject = view_scope("protein", items, scopes["projects"]["subject"])["subject"]
            assert counts["protein"] == 2 and cache.home_proteins(index, subject) is None
        snapshot(database, cache, index, scopes, batch_size=1)
        assert not cache.results
        assert len(cache.home_proteins(index, subject)) == 2
        assert cache.home_proteins(index, {**subject, "group_ids": set()}) is None
        with database.connection() as conn:
            conn.execute("UPDATE molecule_members SET name='Revised' WHERE group_id=?", (design["source_group_id"],))
        assert cache.home_proteins(index, subject) is None
        fresh = cache.get_index(database, USER, collection="library", include_related=True)
        fresh["project_names"] = {}
        snapshot(database, cache, fresh, scientific_scopes(fresh, [], expand_projects=False), batch_size=1)
        assert cache.home_proteins(fresh, subject)
        other = cache.get_index(database, OTHER, collection="library", include_related=True)
        assert cache.home_proteins(fresh, subject) is None
        assert cache.home_proteins(other, subject) is None
    finally:
        cache.close()


def test_explore_resume_keeps_object_and_search(database, design, monkeypatch):
    _pass_design(database, design)
    app = _app(database, monkeypatch)
    app.text_input(key="home-search").set_value("EFG").run()
    folder = next(b for b in app.button if (b.key or "").startswith("home-open-targets:"))
    folder.click().run()
    assert not app.exception
    app.text_input(key="data-browser-result-query").set_value("run-1").run()
    app.segmented_control(key="data-browser-view").set_value("Home").run()
    assert app.text_input(key="home-search").value == "EFG"
    app.segmented_control(key="data-browser-view").set_value("Results").run()
    assert not app.exception
    assert app.session_state["data-browser-scope"] == folder.key.removeprefix("home-open-")
    assert app.text_input(key="data-browser-result-query").value == "run-1"


def test_access_change_rebuilds_home_and_hides_favourites(database, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(database.root.parent / "cluster"))
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    member = {**USER, "_cluster_project_ids": ["project"]}
    _import(database, user=member, project_id="project", name="Project experiment")
    app = AppTest.from_string(
        "import streamlit as st\n"
        "from mn_molecular_design_studio.data_browser_ui import render_data_browser\n"
        f"user = {USER!r} if st.session_state.get('revoked') else {member!r}\n"
        "render_data_browser(user, [{'id':'project', 'name':'Research'}], start_page='Home')",
        default_timeout=30).run()
    app.text_input(key="home-search").set_value("Research").run()
    app.button(key="home-star-project:project").click().run()
    assert favourite_keys(database, USER, ["project:project"])
    app.session_state["revoked"] = True
    app.run()
    assert not app.exception
    assert "project:project" not in app.session_state["data-browser-home-catalogue"][1]
    assert not any((b.key or "").startswith("home-open-") for b in app.button)
