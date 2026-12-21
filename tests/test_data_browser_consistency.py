"""Data Browser folder identity and reuse across independent sessions."""
from __future__ import annotations

import socket
import pytest

from mn_molecular_design_studio import browser_home
from mn_molecular_design_studio.database_browser import build_browser_index, run_subjects
from mn_molecular_design_studio.database_browser_cache import BrowserCache
from mn_molecular_design_studio.scientific_browser_tree import scientific_scopes
from test_database_browser import _import, _record, database, USER, OTHER


def _home(database, user, names=None):
    cache = BrowserCache(database.path)
    try:
        index = cache.get_index(database, user, collection="library", include_related=True)
        index["project_names"] = names or {}
        scopes = scientific_scopes(index, [], expand_projects=False)
        return cache.home_catalogue(database, index, scopes)
    finally:
        cache.close()


def test_shared_home_requires_same_access_revision_and_project_names(database, monkeypatch):
    user = {**USER, "_cluster_project_ids": ["one"]}
    _import(database, user=user, project_id="one", name="Private data", kind="curated", method="user_uploads")
    calls = []
    original = browser_home.snapshot

    def counted(*args):
        calls.append(True)
        return original(*args)

    monkeypatch.setattr(browser_home, "snapshot", counted)
    first, counts = _home(database, user)
    assert any("Private data" in item.label for item in first.values())
    first.clear()
    counts.clear()
    again, totals = _home(database, user)
    assert again and totals and len(calls) == 1
    assert _home(database, user, {"one": "Study"})[0] and len(calls) == 2
    for other in (USER, OTHER):
        items, _ = _home(database, other)
        assert not any("Private data" in item.label for item in items.values())
    with database.connection() as conn:
        conn.execute("UPDATE molecule_groups SET name='Updated data'")
    assert any("Updated data" in item.label for item in _home(database, user)[0].values())


def test_home_does_not_publish_a_snapshot_changed_during_read(database, monkeypatch):
    _import(database, kind="curated", method="user_uploads")
    original = browser_home.snapshot

    def changed(*args):
        result = original(*args)
        with database.connection() as conn:
            conn.execute("UPDATE molecule_groups SET name='After edit'")
        return result

    with monkeypatch.context() as patch:
        patch.setattr(browser_home, "snapshot", changed)
        _home(database, USER)
    assert any("After edit" in i.label for i in _home(database, USER)[0].values())


@pytest.mark.parametrize("difference", ["", "workstation", "run_dir"])
def test_worker_analyses_need_one_recorded_location(database, difference):
    imported = _import(database, run_id="", kind="evaluation", records=[_record(), _record("WQQ")])
    for number, mid in enumerate(imported["molecule_ids"]):
        context = dict(task_group="analysis", source_node=f"worker-{number}", workstation="origin",
                       run_dir="/runs/analysis/report")
        if number and difference:
            context[difference] = "/other/analysis/report" if difference == "run_dir" else "other"
        database.add_observation(imported["group_id"], mid, "test", "report", {}, context=context)
    index = build_browser_index(database, USER, collection="all")
    physical = run_subjects(index, combine_campaigns=False)
    assert len(physical) == 2
    folders = run_subjects(index)
    assert len(folders) == (2 if difference else 1)
    assert set.union(*(row["run_keys"] for row in folders)) == set(index["runs"])


def test_same_local_host_and_node_keep_both_original_references(database):
    imported = _import(database, run_id="", kind="evaluation")
    for node in ("local", socket.gethostname()):
        database.add_observation(imported["group_id"], imported["molecule_ids"][0], "test", "report", {},
                                 context={"source_node": node, "task_group": "analysis"}, source_key=node)
    index = build_browser_index(database, USER, collection="all")
    assert len(index["runs"]) == 2
    assert len(run_subjects(index)) == 1


@pytest.mark.parametrize("difference", ["", "logical", "organizer", "parent"])
def test_distributed_campaign_folders_respect_conflicting_identifiers(database, difference):
    imported = _import(database, run_id="", kind="evaluation")
    for number, node in enumerate(("one", "two")):
        context = dict(task_group="design", source_node=node, campaign_id="parent", studio_run_id="shared")
        if difference == "logical":
            context["studio_run_id"] = node
        if difference == "organizer":
            context["organizer_node_id"] = node
        if difference == "parent":
            context["campaign_id"] = node
        database.add_observation(imported["group_id"], imported["molecule_ids"][0], "test", f"child-{number}",
                                 {}, context=context)
    # An additional worker evaluation of the same child has no campaign field.
    database.add_observation(imported["group_id"], imported["molecule_ids"][0], "other", "child-0", {},
                             context=dict(task_group="design", source_node="another",
                                          studio_run_id="one" if difference == "logical" else "shared"))
    index = build_browser_index(database, USER, collection="all")
    assert len(run_subjects(index, combine_campaigns=False)) == 3
    assert len(run_subjects(index)) == (2 if difference else 1)
