"""Exercise publication is independent of permission grants and library ownership."""
import pytest

from mn_molecular_design_studio import auth, datasets, getting_started as guide, workspace
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from test_api_integrations import api_data
from test_dataset_access import _library, _share


def test_welcome_preference_is_per_account_and_does_not_require_a_project(api_data):
    first, second = api_data["other"], api_data["student"]
    assert not guide.hidden(first)
    guide.set_hidden(first, True)
    assert guide.hidden(dict(first)) and not guide.hidden(second)
    guide.set_hidden(first, False)
    assert not guide.hidden(first)


def test_published_exercise_never_grants_dataset_access(api_data):
    db = MolecularDatabase()
    teacher, reader, other = (api_data[k] for k in ("admin", "student", "other"))
    pid = api_data["project"]["id"]
    personal = _library(db, user=teacher, references=[pid])
    gid = personal["id"]
    with pytest.raises(PermissionError):
        guide.publish(reader, pid, "Lesson", "", "", previous=None, database=db)
    with pytest.raises(ValueError, match="shared"):
        guide.publish(teacher, pid, "Lesson", "", gid, previous=None, database=db)
    shared = _share(db, personal, "project", [pid], actor=teacher)
    guide.publish(teacher, pid, "Lesson", "Compare records.", gid, previous=None, database=db)
    def lesson():
        return guide.exercise(next(row for row in workspace.load_organization()["projects"] if row["id"] == pid))
    assert lesson() == {"title": "Lesson", "instructions": "Compare records.", "dataset_id": gid}
    assert gid in guide.teaching_groups(datasets.catalog(db, reader), pid)
    assert not guide.teaching_groups(datasets.catalog(db, other), pid)
    with pytest.raises(ValueError, match="another session"):
        guide.publish(teacher, pid, "Stale", "", gid, previous=None, database=db)
    _share(db, shared, "personal", actor=teacher)
    assert not guide.teaching_groups(datasets.catalog(db, reader), pid)
    assert not guide.teaching_groups(datasets.catalog(db, teacher), pid)
    guide.publish(teacher, pid, None, "", "", previous=lesson(), database=db)
    assert lesson() is None
    assert auth.accessible_project_ids(other) == []


def test_project_only_exercise_can_be_opened_without_a_dataset(api_data):
    project = api_data["project"]
    guide.publish(api_data["admin"], project["id"], "Explore", "", "", previous=None, database=None)
    row = next(p for p in workspace.load_organization()["projects"] if p["id"] == project["id"])
    assert guide.exercise(row)["title"] == "Explore"
    assert guide.exercise(dict(row, archived_at="today")) is None
