from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import auth, workspace
from test_api_integrations import api_data


def _app(token, page):
    app = AppTest.from_file(str(Path(__file__).parents[1] / "mn_molecular_design_studio/run_app.py"),
                            default_timeout=20)
    app.session_state["studio-session-token"] = token
    app.session_state["page"] = page
    app.run()
    assert not app.exception
    return app


def test_admin_sees_existing_projects_and_can_change_one_students_access(api_data):
    user, admin = api_data["student"], api_data["admin"]
    first = api_data["project"]["id"]
    second = workspace.create_project("Second", owner_id=admin["id"])["id"]
    app = _app(api_data["admin_token"], "Users & access")

    def selection():
        return next(x for x in app.multiselect if str(x.key).startswith(f"admin-project-access-{user['id']}-"))

    assert selection().value == [first]
    selection().set_value([second]).run()
    next(x for x in app.button if str(x.key).startswith(f"admin-save-access-{user['id']}-")).click().run()
    assert not app.exception
    assert selection().value == [second]
    assert auth.accessible_project_ids(user) == [second]
    assert not auth.accessible_project_ids(api_data["other"])
    student = _app(api_data["student_token"], "Projects")
    assert student.session_state["projects-inventory"]["scope"][2] == (second,)
    student.session_state["projects-focus"] = second
    student.run()
    assert student.selectbox(key="projects-selected").value == second
    assert len(student.selectbox(key="projects-selected").options) == 1
    assert not any(b.label == "Users & access" for b in student.button)


def test_scoped_membership_changes_reject_stale_edits_and_retain_other_grants(api_data):
    user, admin = api_data["student"], api_data["admin"]
    first = api_data["project"]["id"]
    other = workspace.create_project("Other", owner_id=admin["id"])["id"]
    auth.grant_project_access(other, user["id"], actor=admin)
    edit = dict(visible=[first], expected=[first], requested=[])
    with pytest.raises(PermissionError):
        auth.save_project_memberships(user["id"], actor=user, **edit)
    with pytest.raises(ValueError, match="changed"):
        auth.save_project_memberships(user["id"], actor=admin, visible=[first, other], expected=[first], requested=[])
    assert set(auth.accessible_project_ids(user)) == {first, other}
    auth.save_project_memberships(user["id"], actor=admin, **edit)
    assert auth.accessible_project_ids(user) == [other]
