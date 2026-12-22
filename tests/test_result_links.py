"""Cross-page status must only reflect actual, accessible records on the correct workstation."""
import json

from mn_molecular_design_studio import datasets, result_evaluation_store as reviews
from mn_molecular_design_studio import result_input_dataset as inputs, result_links as links
from mn_molecular_design_studio import result_registration as reg
from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
from test_result_registration import A, B, _followup, database, models


def _links(database, user=A, **kwargs):
    return links.inspect(ReadOnlyLibrary(database.root), user, "refolding", "models", A["id"], "project-1", **kwargs)


def test_completed_review_saved_and_reusable_are_independent(database, models):
    plan = reg.review(models.subset([0]), A)
    key = links.plan_key(database, plan)
    assert _links(database) == links.Links()
    reviews.save(A["id"], "table", "Private", [], False, [], [], size=2, matches=[0], job_key=key)
    assert reviews.has_evaluation(A["id"], key)
    assert not reviews.has_evaluation(B["id"], key)
    assert not reviews.has_evaluation(A["id"], "elsewhere")
    assert _links(database) == links.Links()

    gid, *_ = inputs.create(database, A, plan, "My new inputs")
    assert _links(database) == links.Links(inputs={gid: "My new inputs"})
    registration = datasets.registration(database.group(gid, A))
    assert registration["source_job"] == key and "models" not in json.dumps(registration)
    assert links.source_reference(database, A, key, "") == "refolding/models"
    assert not links.source_reference(database, B, key, "")
    assert not _links(database, dict(B, role="admin")).inputs

    group = reg.save(reg.preview(plan.source, A, database=database), A, "One model", database=database)
    saved = _links(database)
    assert saved.collections[group][1]["count"] == 1 and not saved.evaluated
    assert _links(database, B) == links.Links()
    assert _links(database, node="another") == links.Links()
    assert not links.inspect(database, A, "refolding", "models", B["id"], "project-1").collections
    assert not links.inspect(database, A, "refolding", "models", A["id"], "project-2").collections
    member = plan.entries[0].molecule
    derived = datasets.create_dataset(database, A, "From browser", molecule_ids=[member],
                                      source_groups={member: group}, result_sources=[(key, group)])
    assert _links(database).inputs == {gid: "My new inputs", derived["id"]: "From browser"}
    with database.connection() as conn:
        conn.execute("DELETE FROM molecule_members WHERE group_id=?", (group,))
    assert _links(database) == links.Links(inputs={gid: "My new inputs"})


def test_saved_evaluation_analysis_and_replica_are_not_local_matches(database, models, monkeypatch, tmp_path):
    from test_molecular_database_peer import Replica, _sync_all

    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "test-peer"))
    _followup(database, models)
    plan = reg.preview(models.subset([0]), A, database=database)
    group = reg.save(plan, A, "My results", database=database, include_analyses=True,
                     evaluation={"versions": [{"criteria": "All", "created": "2026-01-01"}]})
    found = _links(database)
    assert found.analysis and found.evaluated and group in found.collections
    analysis = links.inspect(database, A, "analysis", plan.analyses[0].root.name, A["id"], "project-1")
    assert analysis.analysis and not analysis.evaluated and analysis.collections[group][1] == {}

    peer = reg.MolecularDatabase(tmp_path / "other-db")
    author = "bf476657-206a-48a7-8370-49cd229c9ac3"
    _sync_all(Replica(), database, peer, author=author)
    assert _links(peer) == links.Links()
    assert _links(peer, node=author).analysis
    assert _links(peer, B, node=author) == links.Links()


def test_review_pointer_does_not_count_a_missing_snapshot(database):
    reviews.save(A["id"], "table", "Removed", [], False, [], [], size=1, job_key="one")
    assert reviews.has_evaluation(A["id"], "one")
    next(reviews._folder(A["id"], "table").glob("*.json")).unlink()
    assert not reviews.has_evaluation(A["id"], "one")


def test_legacy_selection_with_no_score_uses_only_owning_node(database):
    from mn_molecular_design_studio import molecule_imports

    for node in ("local", "elsewhere"):
        origin = {"type": "user", "collection_kind": "curated", "task_group": "old", "run_id": "shared-name"}
        group = database.create_group(A, node, origin=origin)
        database.import_records(A, molecule_imports.parse_sequences("ACDEFG"), group_id=group,
                                origin={**origin, "source_node": node})
    saved = links.inspect(database, A, "old", "shared-name", A["id"])
    assert list(saved.collections.values()) == [("local", {})]
    assert not saved.analysis and not saved.evaluated


def test_md_measurements_on_an_input_dataset_do_not_turn_it_into_a_derived_dataset(database):
    from mn_molecular_design_studio import molecule_imports

    original = database.import_records(A, molecule_imports.parse_smiles("CCO sample"), name="Original",
                                       origin=datasets.input_origin(A))
    group = original["group_id"]
    database.add_observation(group, original["molecule_ids"][0], "md.production", "example", {"frames": 5},
                             context={"task_group": "md-study", "run_id": "example"}, source_key="md-example")
    status = links.inspect(database, A, "md-study", "example", A["id"])
    assert status.analysis and list(status.collections) == [group] and not status.inputs
    assert links.inspect(database, B, "md-study", "example", A["id"]) == links.Links()
