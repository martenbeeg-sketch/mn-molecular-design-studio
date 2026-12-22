import copy
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import auth, people_ui, workspace
from mn_molecular_design_studio.cluster import tool_presets, workstation_access as access
from test_api_integrations import api_data
from test_workstation_access import USERS, NEEDS, lab, web, URL


def test_compute_preview_matches_placement_and_preserves_every_other_account(lab, web):
    store, local, remote, payload = lab
    client, _ = web
    payload["rules"][local]["paused_gpu_ids"] = [1]
    store.pulse(local, {"resources": {"gpus": [{"gpu_id": 1}, {"gpu_id": 2}], "cpu_free": 4,
                                     "free_gpus": [], "reservations": 0},
                        "accept_jobs": True, "scheduler_online": True})
    assert client.put(URL, json=payload).status_code == 200
    report = client.get(URL).json()
    before = copy.deepcopy(report)
    added = people_ui.membership_edit(report, "g", ["Students"], [])
    preview = people_ui.compute_preview(report, "g", added)
    assert next(row for row in preview if row["Permission"] == "Allowed")["GPU IDs"] == "2"
    assert report == before
    assert client.put(URL, json=added).status_code == 200
    assert access.read()["groups"]["Students"] == ["s", "g"]
    assert client.put(URL, json=added).status_code == 409
    report = client.get(URL).json()
    blocked = people_ui.membership_edit(report, "g", ["Students"], [local])
    assert all(r["Permission"] == "Blocked" for r in people_ui.compute_preview(report, "g", blocked))
    assert client.put(URL, json=blocked).status_code == 200
    assert access.paused_ids(access.read(), local) == {1}
    access.require_local("s")
    with pytest.raises(PermissionError):
        access.require_local("g")
    assert any(n["node_id"] == local for n in store.placement_options(NEEDS, origin_node=local, owner_id="s"))
    assert not store.placement_options(NEEDS, origin_node=local, owner_id="g")
    report = client.get(URL).json()
    # Restoring a personal restriction cannot override a group restriction.
    restored = people_ui.membership_edit(report, "g", [], [])
    assert client.put(URL, json=restored).status_code == 200
    assert not access.permits(access.read(), local, "g")
    assert access.permits(access.read(), local, "s")


def test_individual_restrictions_on_open_computer_are_private_and_not_lost(lab, web):
    store, local, remote, _ = lab
    client, actor = web
    saved = client.get(URL).json()
    edit = people_ui.membership_edit(saved, "s", [], [local])
    for ids in (["d"], ["unknown"], ["s", "s"], "s"):
        invalid = copy.deepcopy(edit)
        invalid["rules"][local]["excluded_users"] = ids
        assert client.put(URL, json=invalid).status_code == 422
    assert client.put(URL, json=edit).status_code == 200
    assert not access.permits(access.read(), local, "s")
    assert access.permits(access.read(), local, "g")
    assert access.permits(access.read(), remote, "s")
    missing = people_ui.membership_edit(client.get(URL).json(), "g", [], [])
    missing["rules"][local].pop("excluded_users")
    assert client.put(URL, json=missing).status_code == 409
    actor.update(USERS[1])
    response = client.get("/api/v1/cluster/nodes")
    assert response.status_code == 200 and "excluded_users" not in response.text
    assert client.get(URL).status_code == 403
    assert client.put(URL, json=edit).status_code == 403


def _app(data):
    path = str(Path(__file__).parents[1] / "mn_molecular_design_studio/run_app.py")
    app = AppTest.from_file(path, default_timeout=20)
    app.session_state["studio-session-token"] = data["admin_token"]
    app.session_state["page"] = "Users & access"
    app.run()
    assert not app.exception
    return app


def test_switching_people_cannot_carry_unsaved_project_or_tool_edits(api_data):
    user, other = api_data["student"], api_data["other"]
    more = workspace.create_project("Second", owner_id=api_data["admin"]["id"])["id"]
    app = _app(api_data)
    app.selectbox(key="assignment-user").set_value(user["id"]).run()
    next(m for m in app.multiselect if m.label.startswith("Projects")).set_value([more]).run()
    next(b for b in app.button if b.label == "Clear all").click().run()
    assert app.selectbox(key="assignment-user").disabled
    app.button(key="people-discard").click().run()
    assert not app.exception and not app.selectbox(key="assignment-user").disabled
    app.selectbox(key="assignment-user").set_value(other["id"]).run()
    assert next(m for m in app.multiselect if m.label.startswith("Projects")).value == []
    assert next(c for c in app.checkbox if c.key.endswith("-all")).value
    assert auth.accessible_project_ids(user) == [api_data["project"]["id"]]
    assert not tool_presets.read().get("assignments")


def test_standalone_creation_selects_new_account_and_disable_restore_preserves_grants(api_data):
    app = _app(api_data)
    for key, value in [("username", "fresh"), ("display-name", "Fresh"),
                       ("password", "new-student-password"), ("password-confirm", "new-student-password")]:
        app.text_input(key="admin-new-" + key).set_value(value)
    next(b for b in app.button if b.label == "Create account").click().run()
    assert not app.exception
    uid = next(u["id"] for u in auth.list_users() if u["username"] == "fresh")
    assert app.selectbox(key="assignment-user").value == uid
    auth.grant_project_access(api_data["project"]["id"], uid, actor=api_data["admin"])
    app.run()
    next(b for b in app.button if b.label == "Confirm disable account").click().run()
    assert app.selectbox(key="assignment-user").value == uid
    assert not any(b.label == "Save project access" for b in app.button)
    assert auth.authenticate("fresh", "new-student-password") is None
    next(b for b in app.button if b.label == "Confirm restore account").click().run()
    assert not app.exception
    assert auth.accessible_project_ids({"id": uid}) == [api_data["project"]["id"]]


def test_legacy_preset_order_and_level_do_not_lock_the_person_picker(api_data):
    user = api_data["other"]
    legacy = {"level": "Intermediate", "overrides": {"analysis": "Intermediate"},
              "presets": ["analysis", "design"], "start": "analysis"}
    tool_presets.assign(api_data["admin"], "0@", user["id"], legacy)
    app = _app(api_data)
    app.selectbox(key="assignment-user").set_value(user["id"]).run()
    assert not app.exception and not app.selectbox(key="assignment-user").disabled
    assert tool_presets.read()["assignments"][user["id"]] == legacy
