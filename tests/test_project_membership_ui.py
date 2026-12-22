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
    app.selectbox(key="assignment-user").set_value(user["id"]).run()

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


def _manage(api_data, account):
    pid = api_data["project"]["id"]
    app = _app(api_data[account + "_token"], "Projects")
    app.session_state["projects-focus"] = pid
    app.run()
    app.segmented_control(key="project-section-" + pid).set_value("Manage").run()
    assert not app.exception
    return app


def test_manage_project_members_and_shared_notes(api_data):
    pid = api_data["project"]["id"]
    other = api_data["other"]
    admin, student = api_data["admin"], api_data["student"]
    second = workspace.create_project("Other", owner_id=admin["id"])
    auth.grant_project_access(second["id"], other["id"], actor=admin)
    app = _manage(api_data, "admin")
    assert app.dataframe[0].value["Name"].tolist() == ["Student"]
    picker = "project-member-" + pid
    app.selectbox(key=picker).set_value(other["id"]).run()
    next(b for b in app.button if b.label == "Add member").click().run()
    assert not app.exception
    assert set(auth.accessible_project_ids(other)) == {pid, second["id"]}
    assert app.selectbox(key=picker).value is None
    member = _manage(api_data, "student")
    assert not any(b.label in {"Add member", "Edit details and notes"} for b in member.button)
    assert not any(box.key == picker for box in member.selectbox)
    assert "Username" not in member.dataframe[0].value
    assert sorted(member.dataframe[0].value["Name"].tolist()) == ["Other", "Student"]

    app.button(key="project-edit-notes").click().run()
    assert not app.exception
    next(field for field in app.text_area if field.label == "Notes").set_value("Shared research decisions")
    next(field for field in app.text_input if field.label == "Tags").set_value("research")
    next(b for b in app.button if b.label == "Save changes").click().run()
    assert not app.exception
    member.run()
    assert any("Shared research decisions" == entry.value for entry in member.text)
    assert any("Tags · research" == entry.value for entry in member.text)

    app.selectbox(key=picker).set_value(other["id"]).run()
    assert not any(b.label == "Remove access" for b in app.button)
    next(box for box in app.checkbox if box.label.startswith("Remove this member")).check().run()
    next(b for b in app.button if b.label == "Remove access").click().run()
    assert not app.exception
    assert auth.accessible_project_ids(other) == [second["id"]]
    assert auth.accessible_project_ids(student) == [pid]
    with pytest.raises(PermissionError):
        auth.project_team(other, pid)


def test_closed_or_stale_access_views_do_not_apply_changes(api_data):
    pid = api_data["project"]["id"]
    other, admin = api_data["other"], api_data["admin"]
    app = _manage(api_data, "admin")
    app.selectbox(key="project-member-" + pid).set_value(other["id"]).run()
    auth.grant_project_access(pid, other["id"], actor=admin)
    next(b for b in app.button if b.label == "Add member").click().run()
    assert not app.exception and auth.accessible_project_ids(other) == [pid]
    assert not any(b.label == "Remove access" for b in app.button)
    from mn_molecular_design_studio.project_lifecycle import archive_project
    archive_project(admin, pid)
    app.run()
    assert not app.exception and not any(b.key == "project-member-" + pid for b in app.selectbox)
    assert not any(b.key == "project-edit-notes" for b in app.button)
