"""Automatic project discovery is independent of editable links and grants."""
import pytest

from mn_molecular_design_studio import datasets
from test_database_browser import USER, OTHER, database, _import
from test_dataset_access import _share, ADMIN
from test_datasets import projects


def test_source_project_follows_selected_members_and_current_access(database):
    first, second = projects()
    owner = dict(USER, _cluster_project_ids=[first, second])
    reader = dict(OTHER, _cluster_project_ids=[first])
    result = _import(database, user=owner, project_id=first)
    _import(database, user=owner, project_id=second)
    mid, = result["molecule_ids"]
    gid = result["group_id"]
    provenance = datasets.result_provenance([{
        "result": {"molecule_id": mid, "group_id": gid, "run_key": "selected-run"},
        "outcome": {"outcome_kind": "Design"}}])
    saved = datasets.create_dataset(database, owner, "Set", molecule_ids=[mid], source_groups={mid: gid},
                                    from_results=True, **provenance)
    assert saved["visibility"] == "personal" and not datasets.project_references(saved)
    assert not datasets.catalog(database, reader, project_id=first, source="results")
    assert not datasets.catalog(database, owner, project_id=second, source="results")
    updated = datasets.save_project_references(database, owner, saved["id"], [second],
                                               expected_revision=datasets.source_revision(saved))
    visible, = datasets.catalog(database, owner, project_id=first, source="results")
    assert datasets.associated_projects(visible) == sorted([first, second])
    assert visible["source_projects"] == [first]
    assert visible["project_references"] == [second]
    assert datasets.registration(visible)["result_sources"] == [datasets.result_source_key("selected-run", gid)]
    _share(database, updated, "lab", actor=ADMIN)
    shared, = datasets.catalog(database, reader, source="results")
    assert datasets.associated_projects(shared) == [first]
    names = {first: "Docking screen", second: "Cofolding screen"}
    assert datasets.search_folders(database, [shared], "Docking screen", project_names=names) == {saved["id"]: ""}
    hidden, = datasets.catalog(database, OTHER, source="results")
    assert not hidden["source_projects"] and not datasets.catalog(database, OTHER, source="results", project_id=first)
    assert not datasets.search_folders(database, [hidden], "Docking screen", project_names=names)
    assert first not in str(hidden["origin"]) and second not in str(hidden["origin"])


def test_no_access_to_secondary_source_aborts_save(database):
    first, second = projects()
    owner = dict(USER, _cluster_project_ids=[first, second])
    selected = _import(database, user=owner, project_id=first)
    other = _import(database, user=owner, project_id=second)
    mid, = selected["molecule_ids"]
    with pytest.raises(PermissionError):
        datasets.create_dataset(database, dict(OTHER, _cluster_project_ids=[first]), "Mixed", molecule_ids=[mid],
            source_groups={mid: selected["group_id"]}, result_sources=[("other", other["group_id"])])
    assert not datasets.catalog(database, owner, source="results")
