import json

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import project_storage as storage, project_storage_ui
from test_project_lifecycle import ADMIN, confirm, fixture


def test_storage_counts_only_real_files_of_verified_local_runs(fixture):
    home, runs, project, _, node, _, run, _ = fixture
    folder = run()
    outside = home / "other-project"
    outside.mkdir()
    (outside / "file").write_bytes(b"other data")
    (folder / "linked").symlink_to(outside, target_is_directory=True)
    (folder / "linked-file").symlink_to(outside / "file")
    (folder.parent / "other").symlink_to(outside, target_is_directory=True)
    other = run("changed")
    (other / "molecular_design_studio.json").write_text(json.dumps({"project_id": "foreign"}))
    base = dict(project_id=project["id"], node_id="local", task_group="design", run_id="one")
    jobs = [base, base, dict(base, node_id="peer"), dict(base, run_id="missing"),
            dict(base, run_id="changed"), dict(base, run_id="other"), dict(base, project_id="foreign")]
    result = storage.measure(node, dict(project=project, jobs=jobs))
    assert len(result["sizes"]) == 1
    assert result["sizes"][0]["size"] == sum((folder / f).stat().st_size for f in ["metadata.json", "result.txt"])
    assert sum(result["skipped"].values()) == 4
    assert not node.root.exists()


def _deleted(fixture):
    _, runs, project, db, node, coordinator, run, group = fixture
    run()
    record = group()
    db.attach_structure(record["group_id"], record["molecule_ids"][0],
                        {"name": "model.pdb", "content": b"HEADER model\nEND\n"})
    operation = coordinator.prepare(ADMIN, project["id"], mode="delete")
    outcome = confirm(coordinator, operation)
    assert outcome["status"] == "completed"
    return project["id"], operation["id"], runs.parent / ".project-recovery" / operation["id"]


def test_receipts_after_project_deletion_are_actor_scoped_and_verifiable(fixture, monkeypatch):
    node, coordinator = fixture[4:6]
    pid, key, folder = _deleted(fixture)
    assert storage.receipts(node, ADMIN, "other") == ([], 0)
    assert storage.receipts(node, dict(ADMIN, id="other")) == ([], 0)
    with pytest.raises(PermissionError):
        storage.receipts(node, dict(ADMIN, role="user"))
    with pytest.raises(PermissionError):
        storage.verify(node, dict(ADMIN, id="other"), pid, key)
    with pytest.raises(ValueError):
        storage.verify(node, ADMIN, "other", key)
    assert storage.verify(node, ADMIN, pid, key)["files"] >= 4
    monkeypatch.setattr(project_storage_ui, "_coordinator", coordinator, raising=False)
    app = AppTest.from_string(f"""
from mn_molecular_design_studio import project_storage_ui as ui
ui.directory({ADMIN!r}, ui._coordinator, False)
""").run()
    app.toggle(key="projects-directory-recovery").set_value(True).run()
    assert not app.exception and app.selectbox[0].value == key
    app.button(key="project-verify-directory" + key).click().run()
    assert any("files verified" in result.value for result in app.success)
    (folder / "runs/design/one/result.txt").write_text("changed")
    app.button(key="project-verify-directory" + key).click().run()
    assert app.error and not app.success
    assert node.project(pid, allow_deleted=True)["deleted_at"]


@pytest.mark.parametrize("damage", ["receipt", "snapshot", "structure", "symlink"])
def test_verify_rejects_damaged_recovery_without_rewriting_it(fixture, damage):
    node = fixture[4]
    pid, key, folder = _deleted(fixture)
    file = folder / "molecular_library.sqlite3"
    if damage == "receipt":
        file = folder / "receipt.json"
    if damage == "structure":
        file = next((folder / "structures").iterdir())
    if damage == "symlink":
        target = folder / "moved-file"
        file.rename(target)
        file.symlink_to(target)
    else:
        file.write_bytes(b"{}")
    with pytest.raises(ValueError):
        storage.verify(node, ADMIN, pid, key)
    assert file.is_symlink() if damage == "symlink" else file.read_bytes() == b"{}"


def test_interrupted_cleanup_needs_explicit_review_before_retry(fixture, monkeypatch):
    from mn_molecular_design_studio import project_lifecycle_ui as ui

    _, _, project, _, node, coordinator, run, group = fixture
    run()
    group()
    operation = coordinator.prepare(ADMIN, project["id"], mode="clean", selected_runs=["local:design/one"])
    original = node.execute
    def interrupt(*args, **kwargs):
        raise OSError("Preview interruption")
    monkeypatch.setattr(node, "execute", interrupt)
    assert confirm(coordinator, operation)["status"] == "attention"
    monkeypatch.setattr(node, "execute", original)
    monkeypatch.setattr(ui, "_coordinator", coordinator, raising=False)
    app = AppTest.from_string(f"""
from mn_molecular_design_studio import project_lifecycle_ui as ui
ui.render_pending({ADMIN!r}, ui._coordinator)
""").run()
    assert not app.exception and app.button[0].disabled
    assert any("Prepared" in status.value for status in app.text)
    app.checkbox[0].check().run()
    assert not app.button[0].disabled and coordinator.pending(ADMIN)
    app.button[0].click().run()
    assert not app.exception and not coordinator.pending(ADMIN)
    assert storage.verify(node, ADMIN, project["id"], operation["id"])["files"] > 0
