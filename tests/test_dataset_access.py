"""Private datasets, explicit sharing, read-only reuse and revocation."""
import pytest

from mn_molecular_design_studio import auth, dataset_access, datasets, entity_names, entity_properties
from mn_molecular_design_studio.database_browser import build_browser_index
from mn_molecular_design_studio.database_browser_cache import BrowserCache
from test_database_browser import USER, OTHER, database
from test_datasets import compounds, projects
from test_binderscope_api import preserved_api
from test_datasets_api import headers

ADMIN = {"id": "c" * 32, "role": "admin"}


def _share(database, group, visibility, audience=(), actor=USER):
    return dataset_access.save_sharing(database, actor, group["id"], visibility, audience,
                                       expected_revision=datasets.source_revision(group))


def _library(database, user=USER, references=()):
    saved = database.import_records(user, compounds(), name="Reusable", origin=datasets.input_origin(user, references))
    return database.group(saved["group_id"], user)


def test_reference_and_sharing_have_independent_effects_and_one_revision(database):
    a, b = projects()
    owner = dict(USER, _cluster_project_ids=[a, b])
    reader = dict(OTHER, _cluster_project_ids=[a])
    group = _library(database, owner, [b])
    gid = group["id"]
    assert group["visibility"] == "personal" and not database.groups(reader)
    shared = _share(database, group, "project", [a], owner)
    assert shared["owner_id"] == USER["id"] and not shared["project_id"]
    assert datasets.project_references(shared) == [b]
    assert not database.groups(dict(OTHER, _cluster_project_ids=[b]))
    visible, = datasets.catalog(database, reader, project_id=a)
    assert visible["id"] == gid and visible["read_only"] and not visible["project_references"]
    assert database.groups(reader, scope="shared")[0]["id"] == gid
    assert database._authorize_group_ids_for_query(reader, [gid]) == {gid}
    assert datasets.DatasetView(database, gid).list_molecules(reader)["total"] == 1
    assert not database.groups(OTHER)
    with pytest.raises(datasets.DatasetConflictError):
        _share(database, group, "personal")
    with pytest.raises(datasets.DatasetConflictError):
        datasets.save_project_references(database, owner, gid, [], expected_revision=datasets.source_revision(group))
    edited = datasets.save_project_references(database, owner, gid, [], expected_revision=datasets.source_revision(shared))
    assert database.group(gid, reader)["visibility"] == "project"
    cache = BrowserCache(database.path)
    assert gid in cache.get_index(database, reader)["groups"]
    assert gid not in cache.get_index(database, OTHER)["groups"]
    _share(database, edited, "personal")
    assert gid not in cache.get_index(database, reader)["groups"]
    cache.close()
    with pytest.raises(PermissionError):
        database._authorize_group_ids_for_query(reader, [gid])
    with pytest.raises(PermissionError):
        datasets.DatasetView(database, gid).list_molecules(reader)


def test_lab_requires_admin_and_readers_cannot_edit_or_share(database):
    group = _library(database)
    with pytest.raises(PermissionError):
        _share(database, group, "lab")
    with pytest.raises(ValueError):
        _share(database, group, "project")
    with pytest.raises(PermissionError):
        _share(database, group, "project", [projects()[0]])
    with pytest.raises(ValueError):
        _share(database, group, "personal", ["extra"])
    lab = _share(database, group, "lab", actor=ADMIN)
    gid = group["id"]
    assert database.group(gid, OTHER)["visibility"] == "lab"
    assert not database.groups(dict(OTHER, disabled=True))
    assert not database.groups(dict(OTHER, id=""))
    assert database.group(gid, USER, write=True)["owner_id"] == USER["id"]
    with pytest.raises(PermissionError):
        database.import_records(OTHER, compounds(), group_id=gid)
    with pytest.raises(PermissionError):
        _share(database, lab, "personal", actor=OTHER)
    with pytest.raises(PermissionError):
        database.remove_from_group(OTHER, gid, ["x"])
    with pytest.raises(PermissionError):
        datasets.save_project_references(database, OTHER, gid, [], expected_revision=datasets.source_revision(lab))
    _share(database, lab, "personal")
    assert not database.groups(OTHER)


def test_only_independent_inputs_can_be_shared_and_bad_grants_fail_closed(database):
    project, _ = projects()
    bound = database.create_group(ADMIN, "Fixed", project_id=project)
    generated = database.create_group(ADMIN, "Automatic", origin={"type": "job", "collection_kind": "generated"})
    for gid in (bound, generated):
        with pytest.raises(ValueError):
            _share(database, database.group(gid, ADMIN), "lab", actor=ADMIN)
    assert database.group(bound, dict(OTHER, _cluster_project_ids=[project]))["visibility"] == "project"
    group = _library(database)
    for malformed in (None, {}, {"visibility": "lab"}, {"version": 1, "visibility": "project", "projects": "all"}):
        group["origin"]["dataset_registration"]["sharing"] = malformed
        assert not dataset_access.can_read(group, OTHER)


def test_sharing_keeps_private_aliases_and_other_memberships_out_of_search(database):
    private = _library(database)
    shared = _library(database)
    mid = datasets.DatasetView(database, shared["id"]).list_molecules(USER)["items"][0]["id"]
    for group, name in [(private, "Private alias"), (shared, "Shared label")]:
        snapshot = entity_properties.entry_snapshot(database, USER, group["id"], mid)
        entity_properties.save_group_properties(database, USER, snapshot, name, {}, [], expected_revision="")
    with database.connection() as connection:
        entity_names._write(connection, "target", entity_names.component_id(compounds()[0]["components"][0]),
                            entity_names.group_scope(private), "Owner secret", USER, "")
    _share(database, shared, "lab", actor=ADMIN)
    view = datasets.DatasetView(database, shared["id"])
    assert view.list_molecules(OTHER)["items"][0]["name"] == "Shared label"
    assert view.list_molecules(OTHER, query="Shared label")["total"] == 1
    for secret in ("Private alias", "Owner secret"):
        assert not view.list_molecules(OTHER, query=secret)["items"]
        assert not database.list_molecules(OTHER, query=secret)["items"]
        assert not datasets.search_folders(database, datasets.catalog(database, OTHER), secret)
    assert {row["name"] for row in build_browser_index(database, OTHER)["entity_names"]} == {"Shared label"}


def test_sharing_api_requires_authority_and_revokes_existing_sessions(preserved_api):
    case = preserved_api
    client, database = case["client"], case["database"]
    admin, other = case["actor"], auth.resolve_session(case["other_token"])
    group = _library(database, admin)
    gid = group["id"]
    address = f"/api/v1/molecules/datasets/{gid}"
    project = case["payload"]["project_id"]
    payload = {"visibility": "project", "projects": [project], "expected_revision": datasets.source_revision(group)}
    assert client.patch(address + "/sharing", json=payload).status_code == 401
    result = client.patch(address + "/sharing", headers=headers(case), json=payload)
    assert result.status_code == 200, result.text
    assert client.patch(address + "/sharing", headers=headers(case), json=payload).status_code == 409
    def read():
        return client.get(address + "/members", headers=headers(case, other=True)).status_code
    assert read() == 404
    auth.grant_project_access(project, other["id"], actor=admin)
    assert read() == 200
    assert client.patch(address + "/sharing", headers=headers(case, other=True), json=payload).status_code == 404
    auth.revoke_project_access(project, other["id"], actor=admin)
    assert read() == 404
    for visibility, status in [("lab", 200), ("personal", 404)]:
        result = client.patch(address + "/sharing", headers=headers(case), json={
            "visibility": visibility, "expected_revision": result.json()["reference_revision"]})
        assert result.status_code == 200
        assert read() == status


def test_shared_compounds_exclude_original_upload_and_rejected_rows(database):
    from mn_molecular_design_studio import molecule_imports
    content = b"ID,SMILES\nvisible,CCO\nexcluded,broken\n"
    report = molecule_imports.analyze_small_molecule_table(content, "private.csv", smiles_column="SMILES", id_column="ID")
    saved = database.import_records(USER, datasets.input_records(report["records"]), origin=datasets.input_origin(USER),
                                    import_audit=report, source_content=content)
    gid, batch = saved["group_id"], saved["import_batch_id"]
    _share(database, database.group(gid, USER), "lab", actor=ADMIN)
    assert len(database.import_batch_rows(USER, batch)) == 2
    assert database.import_batches(OTHER, gid) == []
    assert "Original import files" not in entity_properties.dataset_snapshot(database, OTHER, gid)["source"]
    with pytest.raises(PermissionError):
        database.import_batch_rows(OTHER, batch)
    with pytest.raises(PermissionError):
        database.import_source_file(OTHER, batch)
