"""Tools submission checks use a fake transport and never queue work."""

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio.tool_submission_ui import validation_message


def _app(*, validation=None, response=None, fail_at="", marker_failure=False):
    app = AppTest.from_string("""
import streamlit as st
from unittest.mock import patch
from mn_molecular_design_studio.tool_submission_ui import submit_request

state = st.session_state
def post(path, payload):
    state.calls.append((path, payload))
    if state.fail_at == path:
        raise ValueError("source_job must be a visible job ID or code.")
    return state.validation if path.endswith("/validate") else state.response

@st.fragment
def setup():
    if st.button("Submit"):
        with patch("mn_molecular_design_studio.tool_submission_ui.mark_studio_job") as marker:
            if state.marker_failure:
                marker.side_effect = ValueError("unknown project")
            submit_request(state.payload, "Example", post=post, owner_id="student")
            if marker.called:
                state.marked = marker.call_args.kwargs

if state.page == "Workflow setup":
    setup()
else:
    st.text(state.page)
""")
    for key, value in {
        "page": "Workflow setup", "calls": [], "pipeline-step-return": {"previous": "other"},
        "payload": {"project_id": "sample", "workflow": "demo", "parameters": {"x": 1}},
        "validation": validation if validation is not None else {"valid": True},
        "response": response, "fail_at": fail_at, "marker_failure": marker_failure,
    }.items():
        app.session_state[key] = value
    app.run()
    app.button[0].click().run()
    assert not app.exception
    return app


@pytest.mark.parametrize("job, reference, status", [
    ({"task_group": "analysis", "run_id": "example", "status": "queued"}, "analysis/example", "Queued"),
    ({"cluster_job_id": "abc", "status": "waiting_for_workstation"}, "cluster:abc", "Waiting for workstation"),
    ({"cluster_job_id": "abc", "task_group": "a", "run_id": "b", "status": "running"}, "cluster:abc", "Running"),
])
def test_one_submission_opens_the_exact_job_from_a_fragment(job, reference, status):
    app = _app(response={"job": job})
    state = app.session_state
    assert state.marked == {"project_id": "sample", "owner_id": "student", "allow_private_source": False}
    assert status in app.success[0].value
    assert state.last_submitted_job == job
    assert state.calls == [("/api/v1/workflows/validate", state.payload), ("/api/v1/workflows", state.payload)]
    app.button[1].click().run()
    assert not app.exception
    assert state.page == "Job details"
    assert state["selected-job-reference"] == reference
    assert "pipeline-step-return" not in state
    assert len(state.calls) == 2


def test_partial_run_opens_project_results_instead_of_one_child():
    jobs = [{"cluster_job_id": "1"}, {"cluster_job_id": "2"}]
    app = _app(response={"jobs": jobs, "job": jobs[0], "dispatch_errors": {"2": "no space"}})
    assert "2 jobs submitted" in app.warning[0].value
    app.button[1].click().run()
    assert app.session_state.page == "My runs"
    assert app.session_state["results-project-filter"] == "sample"
    assert len(app.session_state.calls) == 2


def test_input_errors_stop_submission_and_only_display_the_field_and_reason():
    error = {"loc": ["body", "parameters", "job_name"], "msg": "Field required", "input": "private"}
    app = _app(validation={"valid": False, "errors": [error, error]})
    assert "No job was submitted" in app.error[0].value
    assert app.text[0].value == "job name · Field required"
    assert len(app.session_state.calls) == 1
    assert "last_submitted_job" not in app.session_state
    assert not app.success
    assert "/tmp" not in validation_message(ValueError("Could not read /tmp/private/in.json"))
    assert "localhost" not in validation_message("Could not reach the local workflow API at http://localhost:3000")


@pytest.mark.parametrize("path", ["/api/v1/workflows/validate", "/api/v1/workflows"])
def test_failed_transport_distinguishes_validation_from_uncertain_dispatch(path):
    app = _app(fail_at=path)
    assert app.text[0].value == "source job must be a visible job ID or code."
    assert ("No job was submitted" in app.error[0].value) == path.endswith("/validate")
    assert len(app.session_state.calls) == (1 if path.endswith("/validate") else 2)
    assert "last_submitted_job" not in app.session_state


def test_marking_failure_preserves_the_receipt():
    job = {"cluster_job_id": "accepted"}
    app = _app(response={"job": job}, marker_failure=True)
    assert "project link" in app.warning[0].value
    assert app.session_state.last_submitted_job == job
    assert len(app.session_state.calls) == 2


def test_invalid_collection_explains_the_failed_source():
    app = _app(validation={"valid": False, "sources": [
        {"valid": True, "parameters": "private"},
        {"valid": False, "detail": {"msg": "Select another source."}},
    ]})
    assert app.text[0].value == "Select another source."
    assert len(app.session_state.calls) == 1


def test_empty_receipt_never_appears_as_queued():
    app = _app(response={})
    assert "no job reference" in app.warning[0].value
    assert "last_submitted_job" not in app.session_state
    assert not app.success
    app.button[1].click().run()
    assert app.session_state.page == "My runs"
    assert len(app.session_state.calls) == 2


def test_multiple_uncertain_receipts_in_one_project_can_still_open_results():
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.tool_submission_ui import submit_request

def post(path, payload):
    if path.endswith("/validate"):
        return {"valid": True}
    st.session_state["attempts"] += 1
    raise OSError("Connection lost")

st.session_state.setdefault("page", "Workflow setup")
st.session_state.setdefault("attempts", 0)
if st.session_state.page == "Workflow setup" and st.button("Submit batch"):
    for name in ("One", "Two"):
        submit_request({"project_id": "sample", "workflow": name}, name, post=post, owner_id="student")
""").run()
    app.button[0].click().run()
    assert not app.exception
    assert len(app.error) == 2
    assert len(app.button) == 3
    app.button[2].click().run()
    assert not app.exception
    assert app.session_state.page == "My runs"
    assert app.session_state["results-project-filter"] == "sample"
    assert app.session_state.attempts == 2
