"""Portable recipes on three isolated, independently authenticated workstations."""
import copy
import json

import pytest

from mn_molecular_design_studio import auth, pipeline_graph as graphs, pipeline_template_library as library
from mn_molecular_design_studio import pipeline_template_sync as sync, pipeline_templates, workspace
from mn_molecular_design_studio.cluster import transport
from mn_molecular_design_studio.cluster.replication import Replica, sync_peer
from test_peer_workstations import PASSWORD, SNAPSHOT, account, network, peers, transfer
from test_pipeline_template_library import source


@pytest.fixture(autouse=True)
def isolated_connection(monkeypatch):
    for key in ("MDS_API_BASE_URL", "MDS_READ_ONLY_PREVIEW"):
        monkeypatch.delenv(key, raising=False)


def publications():
    return [r for r in Replica().export(0)["records"] if r["kind"] == sync.KIND]


def test_three_workstations_access_revocation_and_withdrawal(peers, monkeypatch):
    nodes, on = peers
    network(peers, monkeypatch, set())
    with on(0):
        admin = auth.create_initial_admin("research_instructor", "Teacher", PASSWORD)
        student = auth.create_user("anita", "Anita", PASSWORD, actor=admin)
        project = workspace.create_project("Example", owner_id=admin["id"])["id"]
        auth.grant_project_access(project, student["id"], actor=admin)
        recipe = source()
        personal = library.save(student, scope="personal", name="My pairs", graph=recipe)
        shared = library.save(student, scope="project", name="Our pairs", project_id=project, graph=recipe)
        lab = library.save(admin, scope="lab", name="Course pairs", graph=recipe)
        assert len(publications()) == 3 and "PRIVATE" not in json.dumps(publications())
        sync_peer(nodes[1], copy.deepcopy(SNAPSHOT))
    with on(1):
        assert library.entries(student, "personal") == ([personal], [])
        assert library.entries(admin, "personal") == ([], [])
        with pytest.raises(LookupError):
            library.use(admin, "personal", personal["id"])
        assert library.entries(admin, "project", project) == ([dict(shared, mine=False)], [])
        with pytest.raises(PermissionError):
            library.remove(admin, scope="project", project_id=project, template_id=shared["id"],
                           expected_revision=shared["revision"])
        with pytest.raises(PermissionError):
            library.remove(student, scope="lab", template_id=lab["id"], expected_revision=lab["revision"])
        before = publications()
        assert library.save(student, scope="personal", name="My pairs", graph=recipe) == personal
        assert publications() == before
        sync_peer(nodes[2], copy.deepcopy(SNAPSHOT))
    with on(2):
        cards, errors = pipeline_templates.catalog(student["id"], project, None, user=student)
        assert not errors
        assert {c.name: c.origin for c in cards if c.key in (personal["id"], shared["id"], lab["id"])} == {
            "My pairs": "Personal", "Our pairs": "Project", "Course pairs": "Lab"}
        draft = library.use(student, "project", shared["id"], project)
        assert draft["nodes"][-2]["data"]["execution"]["batch_size"] == 50
        assert draft["edges"] == recipe["edges"] and "PRIVATE" not in json.dumps(draft)
        with pytest.raises(graphs.PipelineDraftConflictError):
            library.remove(student, scope="personal", template_id=personal["id"], expected_revision="0" * 64)
        library.remove(student, scope="personal", template_id=personal["id"], expected_revision=personal["revision"])
        library.remove(admin, scope="lab", template_id=lab["id"], expected_revision=lab["revision"])
        sync_peer(nodes[0], copy.deepcopy(SNAPSHOT))
    with on(0):
        auth.revoke_project_access(project, student["id"], actor=admin)
        sync_peer(nodes[1], copy.deepcopy(SNAPSHOT))
    with on(1):
        sync_peer(nodes[2], copy.deepcopy(SNAPSHOT))
    for index in range(3):
        with on(index):
            assert library.entries(student, "personal") == ([], [])
            with pytest.raises(LookupError):
                graphs.get_shared_pipeline_template(lab["id"])
            with pytest.raises(PermissionError):
                library.use(student, "project", shared["id"], project)
            assert library.use(admin, "project", shared["id"], project)["edges"] == draft["edges"]


def test_migration_sanitizes_existing_copies_and_never_resurrects_files(peers, monkeypatch):
    _, on = peers
    user, project = account(on)
    legacy = "b" * 32
    paths = []
    for index in (0, 2):
        with on(index), monkeypatch.context() as mp:
            mp.setattr(sync, "enabled", lambda: False)
            saved = library.save(user, scope="personal", name="Original", graph=source())
            paths.append(library._root(user, "personal", None) / (saved["id"] + ".json"))
            path = graphs.scope_root(user["id"], project["id"]) / "templates" / (legacy + ".json")
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(dict(id=legacy, name="Legacy", graph=source(), created_at="2025")))
    originals = [p.read_bytes() for p in paths]
    with on(0):
        sync.migrate_local(Replica())
        assert len(publications()) == 2 and "PRIVATE" not in json.dumps(publications())
        assert library.entries(user, "personal")[0][0]["id"] == saved["id"]
        first = library.entries(user, "personal")[0][0]
    transfer(on, 0, 1)
    with on(1):
        assert library.entries(user, "personal") == ([first], [])
        assert graphs.list_pipeline_templates(user["id"], project["id"])[0]["id"] == legacy
        draft = graphs.new_pipeline_from_template(user["id"], project["id"], legacy)
        assert draft["name"] == "Legacy" and "PRIVATE" not in json.dumps(draft)
        library.remove(user, scope="personal", template_id=first["id"], expected_revision=first["revision"])
    with on(2):
        sync.migrate_local(Replica())
    transfer(on, 2, 1)
    transfer(on, 1, 0)
    transfer(on, 1, 2)
    for index in range(3):
        with on(index):
            sync.migrate_local(Replica())
            assert library.entries(user, "personal") == ([], [])
            with pytest.raises(LookupError):
                library.use(user, "personal", first["id"])
    assert [p.read_bytes() for p in paths] == originals


def test_older_lab_recipe_preserves_method_option_without_syncing_drafts(peers, monkeypatch):
    from mn_molecular_design_studio import pipeline_blocks as blocks

    _, on = peers
    with on(0):
        graph, _ = blocks.add_block(blocks.blank_program(), "ligandmpnn")
        graph["nodes"][0]["data"]["params"].update(pack_side_chains=True, fixed_residues="PRIVATE")
        path = graphs._shared_template_path("c" * 32)
        path.parent.mkdir(parents=True)
        original = json.dumps(dict(id=path.stem, graph=graph, revision="old", saved_at="2025", name="Course"))
        path.write_text(original)
        draft = graphs.scope_root("owner", "project") / "drafts" / ("a" * 32 + ".json")
        draft.parent.mkdir(parents=True)
        draft.write_text(original)
        with monkeypatch.context() as mp:
            mp.setenv("MDS_READ_ONLY_PREVIEW", "1")
            sync.migrate_local(Replica())
            assert not publications()
        sync.migrate_local(Replica())
        assert path.read_text() == draft.read_text() == original
        assert len(publications()) == 1 and "PRIVATE" not in json.dumps(publications())
    transfer(on, 0, 1)
    with on(1):
        recipe = graphs.use_shared_pipeline_template(path.stem)
        assert recipe["nodes"][0]["data"]["params"]["pack_side_chains"] is True
        assert "PRIVATE" not in json.dumps(recipe)


def test_old_peer_negotiation_and_offline_same_name(peers, monkeypatch):
    nodes, on = peers
    network(peers, monkeypatch, set())
    user, _ = account(on)
    for index in (0, 1):
        with on(index):
            graph = source()
            graph["nodes"][-2]["data"]["execution"]["batch_size"] += index
            library.save(user, scope="personal", name="Pairs", graph=graph)
    request = transport.request

    def legacy(path, *args, **kwargs):
        response = request(path, *args, **kwargs)
        if path.endswith("/peer/hello"):
            response["replication_features"].remove(sync.FEATURE)
        return response

    with on(0), monkeypatch.context() as mp:
        mp.setattr(transport, "request", legacy)
        sync_peer(nodes[1], copy.deepcopy(SNAPSHOT))
        assert len(publications()) == 1
    with on(1):
        assert len(publications()) == 1
    with on(0):
        sync_peer(nodes[1], copy.deepcopy(SNAPSHOT))
    for index in (0, 1):
        with on(index):
            saved, errors = library.entries(user, "personal", include_graph=True)
            assert not errors and len(saved) == 2
            assert {r["graph"]["nodes"][-2]["data"]["execution"]["batch_size"] for r in saved} == {50, 51}
            for item in saved:
                retry = library.save(user, scope="personal", name="Pairs", graph=item["graph"])
                assert retry["id"] == item["id"] and retry["revision"] == item["revision"]


def test_upgraded_reader_catches_up_after_older_client_skipped_templates(peers, monkeypatch):
    nodes, on = peers
    network(peers, monkeypatch, set())
    user, _ = account(on)
    with on(1):
        item = library.save(user, scope="personal", name="While upgrading", graph=source())
        replica = Replica()
        skipped = replica.export(include_templates=False)
        assert not any(row["kind"] == sync.KIND for row in skipped["records"])
        assert skipped["cursor"] >= sync.first_sequence(replica)
    with on(0):
        Replica().set_state("peer:" + nodes[1]["id"], dict(epoch=skipped["epoch"], pull=skipped["cursor"], push=0))
        sync_peer(nodes[1], copy.deepcopy(SNAPSHOT))
        assert library.entries(user, "personal") == ([item], [])


def test_instructor_override_keeps_revision_and_starter_identity(peers):
    _, on = peers
    key = "sequence_compound_pairs"
    with on(0):
        starter = graphs.get_shared_pipeline_template(key)
        assert publications() == []
        override = graphs.save_shared_pipeline_template(source(), template_id=key, name="Class",
                                                        expected_revision=starter["revision"])
    transfer(on, 0, 1)
    with on(1):
        item = graphs.get_shared_pipeline_template(key)
        assert item["graph"]["id"] == starter["graph"]["id"]
        assert item["graph"] == override["graph"]
        assert item["revision"] == graphs._template_revision(item["graph"])
        assert "PRIVATE" not in json.dumps(item)
        assert len(publications()) == 1


def test_invalid_audience_and_unfiltered_payload_rejected(peers):
    _, on = peers
    user, _ = account(on)
    with on(0):
        library.save(user, scope="personal", name="Example", graph=source())
        record, = publications()
        key, value = record["key"], record["value"]
        sync.validate(key, value)
        with pytest.raises(ValueError):
            sync.validate(key, dict(value, owner_id="someone-else"))
        with pytest.raises(ValueError):
            sync.validate(key, dict(value, graph=source()))
        with pytest.raises(ValueError):
            sync.validate(key, dict(value, notes="PRIVATE"))
        with pytest.raises(ValueError):
            sync.validate(sync.KIND + ":lab:../file", None)
        with pytest.raises(ValueError):
            sync.validate(key + ":other", None)
