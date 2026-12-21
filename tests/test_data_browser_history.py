"""An authorized timeline keeps versions, stored checks and other calculations distinct."""
import pytest

from mn_molecular_design_studio import browser_connections as links, browser_history as history
from mn_molecular_design_studio import browser_history_ui as ui, browser_shortlist as lists
from mn_molecular_design_studio import browser_screen_links, scope_analysis, small_molecule_scope as scope
from test_database_browser import USER, OTHER
from test_data_browser_connections import _items
from test_data_browser_home import _app
from test_data_browser_shortlist_reuse import _picks
from test_md_browser import _add_md
from test_screening_index import _campaign, database, index, USER as SCREEN_USER


def test_history_rechecks_model_membership_and_other_versions(database):
    models, _ = _picks(database)
    a, b = models
    group, molecule = a.ref[3], a.ref[2]
    for name, pick in (("analysis.current", a), ("analysis.other", b)):
        database.add_observation(group, molecule, name, name, {"confidence": 0.3}, context={
            "task_group": "analysis", "run_id": name, "source_structure_id": pick.ref[1],
            "source_structure_digest": pick.ref[-1], "calculation_structure_digest": pick.ref[-1]})
    anchor = _items(database)[a.key]
    _, events = history.history(database, USER, {}, {}, anchor, {"reference": a.ref})
    current = [e for e in events if not e.other]
    assert len(current) == 2
    assert {e.relation for e in current} == {"Selected result", "This structure"}
    assert any(e.other and e.title == "analysis.other" for e in events)
    assert all(e.title != "analysis.other" for e in current)
    with pytest.raises(ValueError):
        history.history(database, OTHER, {}, {}, anchor, {"reference": a.ref})
    with pytest.raises(ValueError):
        history.history(database, USER, {}, {}, anchor, {"reference": (*a.ref[:1], "gone", *a.ref[2:])})
    with pytest.raises(ValueError):
        history.history(database, USER, {}, {}, anchor, {"reference": (*a.ref[:-1], "stale")})


def test_conflicts_and_unverified_measurements_are_separate():
    assert history._relation({"representation_id": "s", "structure_digest": "bad"}, "s", "ok")[1]
    assert history._relation({"source_structure_id": "s", "source_structure_digest": "bad"}, "s", "ok")[1]
    assert history._relation({"source_reference_kind": "sequence"}, "s", "ok")[1]
    assert history._relation({"source_structure_digest": "ok"}, "s", "ok") == ("Derived from this structure", False)
    assert history._relation({}, "s", "ok")[1]
    assert "<script>" not in ui.timeline([history.Event("<script>", "Report", status="<script>")])


def test_docking_pose_and_additional_measurements_use_exact_digest(database, monkeypatch):
    _, poses = _picks(database)
    items = _items(database)
    pose = poses[1]
    anchor = items[links.observation_key(items, pose.key)]
    page = {"pose": (*pose.ref[:2], pose.key)}
    row = lists.resolve_poses([pose], {}, database, USER, {})[pose]
    expected = scope_analysis.source_digest(row, row["checksum"])

    def followups(db, user, project, ref):
        assert ref == expected
        return [dict(method="analysis.posebusters", observation="extra", ref=ref,
                     run="saved-check", metrics={"posebusters_passed_all": False})]

    monkeypatch.setattr(scope_analysis, "followups", followups)
    pick, events = history.history(database, USER, {}, {}, anchor, page)
    assert pick == pose
    assert [e.observation for e in events if not e.other] == [pose.key, "extra"]
    assert events[-1].status == "Fail"
    assert events[-1].metrics["posebusters_passed_all"] is False
    with pytest.raises(ValueError):
        history.history(database, USER, {}, {}, anchor, {"pose": (*pose.ref[:2], "gone")})


def test_registered_pose_history_rechecks_scope_and_candidate(database):
    index.register_campaign(_campaign())
    ready, _, _ = index.campaigns(database.root, SCREEN_USER, {})
    row = next(scope.screen_rows(ready))
    groups = {"visible": ready}
    pick = lists.pose(row)
    anchor = browser_screen_links.shortcuts(groups, {browser_screen_links.reference(row)[0]})[pick.key]
    selected, events = history.history(database, SCREEN_USER, {}, groups, anchor, {})
    assert selected == pick and events[0].relation == "Registered pose"
    with pytest.raises(ValueError):
        history.history(database, SCREEN_USER, {}, {}, anchor, {})


def test_dynamics_uses_only_study_observations(database):
    _add_md(database)
    _add_md(database, namespace="md.mmgbsa.gb", run="endpoint")
    _add_md(database, study="second", run="experiment-two", namespace="md.production")
    items = _items(database)
    anchor, = [v for v in items.values() if v.evidence.kind == "Dynamics" and "MM/GBSA" in v.evidence.reports]
    pick, events = history.history(database, USER, {}, {}, anchor, {})
    assert pick.kind == "result"
    assert {e.title for e in events} == {"MD production", "MM/GBSA"}
    assert all(e.replica == "1" for e in events)
    assert {e.observation for e in events} == set(anchor.evidence.observations)


def test_ui_history_returns_to_exact_shortlist(database, monkeypatch):
    models, poses = _picks(database)
    first, second = models[1], poses[0]
    lists.save(database, USER, "Review", [first, second])
    app = _app(database, monkeypatch)
    app.button(key="browser-shortlist-open").click().run()
    app.button(key="browser-shortlist-load").click().run()
    app.button(key="shortlist-history-0").click().run()
    assert not app.exception
    assert any("Viewing structure" in s.value for s in app.caption)
    assert app.session_state["data-browser-home"]["connections"][-1]["reference"] == first.ref
    app.button(key="link-list").click().run()
    app.button(key="shortlist-history-1").click().run()
    assert app.session_state["data-browser-home"]["connections"][-1]["pose"][2] == second.key
    app.button(key="link-list").click().run()
    assert app.session_state["browser-shortlist"] == [first, second]
    assert not app.exception


def test_compound_history_connects_to_both_scopes(database, monkeypatch):
    _picks(database)
    app = _app(database, monkeypatch)
    app.pills(key="home-category").set_value("ligands").run()
    link, = [b for b in app.button if (b.key or "").startswith("home-links-ligands:")]
    assert link.label == "History"
    link.click().run()
    assert not app.exception
    assert any("Experiments with this compound" in s.value for s in app.markdown)
    assert {b.label for b in app.button if (b.key or "").startswith("link-open-result:")} == {
        "ProteinScope", "Small Molecule Scope"}
