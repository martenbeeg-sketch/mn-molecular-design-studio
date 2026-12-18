"""Access, immutable snapshots and comparison for reviewed dataset preparations."""

import pytest

from mn_molecular_design_studio import dataset_preparations as versions, datasets, molecule_imports
from mn_molecular_design_studio.preparation_history import extend_history, sha256
from test_database_browser import USER, OTHER, database
from test_dataset_access import ADMIN, _share
from test_dataset_sharing_ui import _app
from test_molecular_database_policy import _pdb_acd


def _prepared(db, user=USER, name="Prepared", *, history=True, data=None):
    data = data or _pdb_acd().encode()
    record, = molecule_imports.parse_structure(data, "source.pdb")
    if history:
        record["files"][0]["preparation_history"] = extend_history(
            None, sha256(b"original"), sha256(data), [{"label": "Select chains"}])
    saved = db.import_records(user, [record], name=name, origin=datasets.input_origin(user))
    gid = saved["group_id"]
    row, = datasets.DatasetView(db, gid).list_molecules(user)["items"]
    return gid, row["id"], row["structures"][0]["id"]


def _decide(db, group, state, user=ADMIN):
    return versions.review(db, user, group["id"], state, expected_revision=datasets.source_revision(group))


def test_review_freezes_only_the_chosen_structure_and_leaves_existing_versions(database):
    target = _prepared(database)
    gid, mid, sid = target
    database.attach_structure(gid, mid, {"name": "other.pdb", "content": b"other"})
    proposal = versions.save_version(database, USER, *target, "Lab standard", submit=True)
    with pytest.raises(ValueError, match="already submitted"):
        versions.save_version(database, USER, *target, "Duplicate", submit=True)
    assert proposal["read_only"] and not database.groups(OTHER)
    with pytest.raises(PermissionError):
        _decide(database, proposal, "approved", USER)
    with pytest.raises(PermissionError):
        _share(database, proposal, "lab", actor=ADMIN)
    approved = _decide(database, proposal, "approved")
    with pytest.raises(datasets.DatasetConflictError):
        _decide(database, proposal, "declined")
    copy, = datasets.catalog(database, OTHER)
    assert copy["id"] == approved["id"] and copy["visibility"] == "lab"
    assert database.group(gid, USER)["visibility"] == "personal"
    with pytest.raises(PermissionError):
        database.remove_from_group(USER, copy["id"], [mid])
    with pytest.raises(PermissionError):
        database.attach_structure(copy["id"], mid, {"name": "new.pdb", "content": b"new"})
    with pytest.raises(PermissionError):
        database.update_metadata(ADMIN, copy["id"], mid, {})
    row, = datasets.DatasetView(database, copy["id"]).list_molecules(OTHER)["items"]
    structure, = row["structures"]
    path = database.structure_file(OTHER, structure["id"])
    assert path.read_bytes() == database.structure_file(USER, sid).read_bytes()
    assert not versions.related_versions(database, OTHER, copy["id"], mid, structure["id"])
    personal = versions.save_version(database, OTHER, copy["id"], mid, structure["id"], "For my project")
    assert not personal["read_only"] and personal["visibility"] == "personal"
    with pytest.raises(PermissionError):
        _decide(database, approved, "withdrawn", OTHER)
    _decide(database, approved, "withdrawn", USER)
    with pytest.raises(PermissionError):
        database.structure_file(OTHER, structure["id"])
    assert path.read_bytes() == _pdb_acd().encode()
    assert database.group(personal["id"], OTHER)


def test_review_needs_history_and_revalidates_its_digest(database):
    with pytest.raises(ValueError):
        versions.save_version(database, USER, *_prepared(database, history=False), "Missing", submit=True)
    proposal = versions.save_version(database, USER, *_prepared(database), "Example", submit=True)
    with database.connection() as conn:
        conn.execute("UPDATE molecule_structures SET context=json_set(context, "
                     "'$.preparation_history.steps[0].label', 'changed') WHERE group_id=?", (proposal["id"],))
    with pytest.raises(ValueError, match="history"):
        _decide(database, proposal, "approved")
    assert _decide(database, proposal, "declined")["visibility"] == "personal"
    assert not database.groups(OTHER)


def test_submit_review_and_approve_in_datasets(database):
    gid, mid, sid = _prepared(database)
    app = _app(database, USER)
    app.session_state["preparation-version-" + sid] = True
    app.run()
    assert not app.exception
    app.button(key="preparation-version-" + sid + "-submit").click()
    app.session_state["preparation-version-" + sid] = True
    app.run()
    assert not app.exception and not app.error
    assert len(database.groups(USER)) == 2
    assert not database.groups(OTHER)
    admin = _app(database, ADMIN)
    admin.selectbox(key="datasets-review-status").set_value("pending").run()
    assert not admin.exception and not admin.error
    group = database.group(admin.session_state["datasets-selected"], ADMIN)
    assert versions.release(group)["state"] == "pending"
    button = next(b for b in admin.button if b.label == "Approve for lab")
    button.click()
    admin.session_state[next(e.key for e in admin.expander if e.label == "Preparation versions")] = True
    admin.run()
    assert not admin.exception and not admin.error
    assert database.group(group["id"], OTHER)["visibility"] == "lab"
