"""The shared browser uses Workshop sign-in while Studio owns scientific permissions."""
from pathlib import Path

from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import auth
from test_api_integrations import api_data


def workshop(token, subject, page):
    path = Path(__file__).parents[1] / "mn_molecular_design_studio/run_app.py"
    source = f"""
import runpy
import streamlit as st
if st.session_state.get("ended"):
    st.stop()
def logout():
    st.session_state["ended"] = True
entry = dict(portal='https://lab.invalid', subject={subject!r}, logout=logout)
runpy.run_path({str(path)!r}, init_globals={{'_workshop_entry': entry}}, run_name='__main__')
"""
    app = AppTest.from_string(source, default_timeout=20)
    app.session_state["studio-session-token"] = token
    app.session_state["page"] = page
    app.run()
    assert not app.exception
    return app


def test_workshop_admin_retains_projects_and_tools_without_credential_forms(api_data):
    app = workshop(api_data["admin_token"], api_data["admin"]["id"], "Users & access")
    assert {"Project access", "Student tools"} <= {r.value for r in app.subheader}
    assert any(b.label == "Save project access" for b in app.button)
    assert not any(b.label in {"Create account", "Reset and sign out", "Disable account", "Restore account"}
                   for b in app.button)
    assert not any("password" in w.label.lower() for w in app.text_input)


def test_workshop_onboarding_distinguishes_launch_from_project_grants(api_data, monkeypatch):
    people = [dict(p, studio_launch=p["role"] == "admin") for p in auth.list_users()]
    monkeypatch.setattr(auth, "list_users", lambda: people)
    app = workshop(api_data["admin_token"], api_data["admin"]["id"], "Users & access")
    assert any("choose Launch in Workshop" in s.value for s in app.info)
    assert any(b.label == "Save project access" for b in app.button)
    assert not any(b.label == "Create account" for b in app.button)


def test_workshop_account_has_no_local_password_form_and_revokes_session(api_data):
    token = api_data["student_token"]
    app = workshop(token, api_data["student"]["id"], "Account")
    assert any(h.value == "Codex access" for h in app.subheader)
    assert not any("password" in w.label.lower() for w in app.text_input)
    assert not any(b.label in {"Users & access", "Settings"} for b in app.button)
    app.button(key="account-sign-out").click().run()
    assert not app.exception
    assert app.session_state["ended"] and auth.resolve_session(token) is None


def test_rejected_workshop_identity_never_falls_back_to_local_sign_in(api_data):
    for token in ("missing", api_data["admin_token"]):
        app = workshop(token, api_data["student"]["id"], "Users & access")
        assert "studio-session-token" not in app.session_state
        assert not app.text_input and not app.button
        assert any("Lab Workshop" in item.value for item in app.info)


def test_standalone_keeps_independent_sign_in_and_password_change(api_data):
    path = Path(__file__).parents[1] / "mn_molecular_design_studio/run_app.py"
    app = AppTest.from_file(str(path), default_timeout=20).run()
    assert not app.exception and any(b.label == "Sign in" for b in app.button)
    app.session_state["studio-session-token"] = api_data["student_token"]
    app.session_state["page"] = "Account"
    app.run()
    assert not app.exception and any(b.label == "Change password" for b in app.button)
