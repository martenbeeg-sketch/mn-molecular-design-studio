"""One audience for Datasets, tool pickers and deferred pipeline selections."""
from types import SimpleNamespace

import pytest

from mn_molecular_design_studio import dataset_picker as picker, dataset_structure_input, datasets, workspace
from mn_molecular_design_studio import pipeline_saved_inputs as pipeline
from mn_molecular_design_studio.database_selections import freeze_protein_selection
from mn_molecular_design_studio.engine.workflow_engine.core import jobs
from mn_molecular_design_studio.target_editor import _saved_protein_inputs
from test_database_browser import OTHER, USER, _record, database
from test_dataset_access import ADMIN, _library, _share
from test_datasets import projects


def test_project_grant_not_reference_controls_compound_inputs_and_snapshots(database):
    a, b = projects()
    owner = dict(USER, _cluster_project_ids=[a, b])
    reader = dict(OTHER, _cluster_project_ids=[a, b])
    group = _library(database, owner, [b])
    gid = group["id"]
    assert not picker.options(database, reader, b, "small_molecule")
    group = _share(database, group, "project", [a], owner)
    row, = picker.options(database, reader, a, "small_molecule").values()
    members = [(gid, row["molecule_id"])]
    assert gid in pipeline._groups(database, reader, a)
    assert not picker.options(database, reader, b, "small_molecule")
    assert gid not in pipeline._groups(database, reader, b)
    assert database.compound_group_snapshot(reader, gid, project_id=a)["compound_count"] == 1
    assert database.compound_member_snapshot(reader, members, project_id=a)["compound_count"] == 1
    with pytest.raises(PermissionError):
        database.compound_group_snapshot(reader, gid, project_id=b)
    with pytest.raises(PermissionError):
        database.compound_member_snapshot(reader, members, project_id=b)
    lab = _share(database, group, "lab", actor=ADMIN)
    stale = picker._datasets(database, reader, b)
    assert gid in stale and gid in pipeline._groups(database, reader, b)
    assert database.compound_member_snapshot(reader, members, project_id=b)["compound_count"] == 1
    shared = _share(database, lab, "project", [a], owner)
    assert not picker.options(database, reader, b, "small_molecule", groups=stale)
    _share(database, shared, "personal", actor=owner)
    assert not picker.options(database, reader, a, "small_molecule", groups=stale)
    with pytest.raises(PermissionError):
        database.compound_member_snapshot(reader, members, project_id=a)
    with pytest.raises(PermissionError):
        database.compound_group_snapshot(reader, gid, project_id=a)


def test_sequences_and_structures_resolve_the_same_grant_until_confirmation(database, monkeypatch, tmp_path):
    a, b = projects()
    owner = dict(USER, _cluster_project_ids=[a, b])
    reader = dict(OTHER, _cluster_project_ids=[a, b])
    monkeypatch.setattr(jobs, "create_job", lambda *args: SimpleNamespace(run_dir=tmp_path))
    monkeypatch.setattr(jobs, "finish_job", lambda *args: None)
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *args, **kwargs: None)
    gid = database.create_group(owner, "Targets", origin=datasets.input_origin(owner))
    with database.connection() as connection:
        database._put(connection, gid, _record(files=[{"name": "sample.pdb", "content": b"coordinates"}]))
        database._put(connection, gid, _record("GQAA"))
    group = _share(database, database.group(gid, owner), "project", [a], owner)
    assert not dataset_structure_input.options(database, reader, project_id=b)
    assert not _saved_protein_inputs(database, reader, project_id=b, sequences=True)
    for project in (a, b):
        if project == b:
            group = _share(database, group, "lab", actor=ADMIN)
        assert _saved_protein_inputs(database, reader, project_id=project, sequences=True)
        structure, = picker.options(database, reader, project, "structure").values()
        other, = dataset_structure_input.options(database, reader, project_id=project)
        assert structure["structure_id"] == other["id"]
        assert database.structure_file(reader, other["id"]).read_bytes() == b"coordinates"
        proteins = picker.options(database, reader, project, "protein")
        assert len(proteins) == 2
    memberships = {row["molecule_id"]: gid for row in proteins.values()}
    freeze_protein_selection(database, reader, list(memberships), b, memberships=memberships)
    assert (tmp_path / "selection_snapshot.json").exists()
    _share(database, group, "personal", actor=owner)
    assert not picker.options(database, reader, a, "structure")
    with pytest.raises(PermissionError):
        database.structure_file(reader, other["id"])
    with pytest.raises(PermissionError):
        freeze_protein_selection(database, reader, list(memberships), b, memberships=memberships)
