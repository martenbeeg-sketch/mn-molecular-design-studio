"""Cross-page input handoffs keep exact versions and do not manufacture Results."""
import json
from pathlib import Path

import pytest
import streamlit as st

from mn_molecular_design_studio import auth, database_selections as selection, datasets, docking_preparations
from mn_molecular_design_studio import job_catalog, pipeline_graph_ui, selection_inputs
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from test_api_integrations import api_data
from test_dataset_selection_integrity import _versions


def test_private_input_is_not_a_job_or_visible_to_another_project_member(api_data, monkeypatch):
    data = api_data
    user, other, project = data["student"], data["other"], data["project"]["id"]
    auth.grant_project_access(project, other["id"], actor=data["admin"])
    library = MolecularDatabase()
    group, mid, versions = _versions(library, user)
    view = datasets.DatasetView(library, group)
    key = f"visual-pipeline-{project}-graph"
    original = {"name": "In progress"}
    state = {key: original}
    monkeypatch.setattr(st, "session_state", state)
    for sid in versions.values():
        expected = view.structure_file(user, sid).read_bytes()
        selection.open_in_tool(view, user, [mid], "pipeline", project, structures={mid: sid})
        assert state[key] is original
        graph = state["pipeline-pending-draft"]["graph"]
        folder = Path(graph["nodes"][0]["data"]["params"]["source_run_dir"])
        frozen, = (folder / "artifacts/structures").iterdir()
        assert frozen.read_bytes() == expected
        assert json.loads((folder / "selection_snapshot.json").read_text())["structure_ids"] == {mid: sid}
        job_catalog.reconcile()
        assert not job_catalog.job_paths_for_reference(folder.name)
        record = job_catalog.get_job_access_record(folder.parent.name, folder.name)
        assert auth.can_access_job(user, record)
        assert not auth.can_access_job(other, record)
        assert not auth.job_in_scope(record, user["id"], [])
        for actor, permitted in ((user, True), (other, False)):
            assert job_catalog.path_is_within_accessible_job(
                frozen, access_owner_id=actor["id"], accessible_project_ids=[project]) is permitted
        selection.open_in_tool(view, user, [mid], "structure-input", project, structures={mid: sid})
        target, = state["pipeline-pending-draft"]["graph"]["nodes"]
        params = target["data"]["params"]
        assert params["target_source_structure_id"] == sid
        assert Path(params["target_pdb"]).read_bytes() == expected
        workflow = "ligand.docking.vina"
        selection.open_in_tool(view, user, [mid], workflow + ":receptor", project, structures={mid: sid})
        picked = next(value for k, value in state.items() if k.startswith("docking-preparation-choice-"))
        saved = next(r for r in docking_preparations.list_saved(user["id"], project, workflow) if r["id"] == picked)
        assert Path(saved["state"]["vina-target-path"]).read_bytes() == expected
    for invalid in (None, {mid: ""}, {mid: "missing"}):
        with pytest.raises(ValueError):
            selection.freeze_protein_selection(view, user, [mid], project, structures=invalid)
    empty = selection.freeze_protein_selection(view, user, [mid], project, structures={mid: None})
    assert not list((empty / "artifacts/structures").glob("*"))
    assert len(list(empty.parent.iterdir())) == 3
    assert job_catalog.get_job_access_record(selection_inputs.GROUP, "../invalid") is None


def test_incoming_draft_never_replaces_edits_on_failed_save(monkeypatch):
    old = {"id": "untitled", "name": "Open"}
    pending = {"graph": {"name": "Incoming"}}
    state = {"canvas-graph": old, "pipeline-pending-draft": pending}
    monkeypatch.setattr(st, "session_state", state)
    monkeypatch.setattr(st, "button", lambda label, **kw: label == "Save changes and open")
    errors = []
    monkeypatch.setattr(st, "error", errors.append)

    def rejected(*args):
        raise ValueError("revision changed")

    assert not pipeline_graph_ui._confirm_incoming("canvas", "p", old, None, pending, rejected)
    assert errors and state["canvas-graph"] == old and state["pipeline-pending-draft"] == pending
