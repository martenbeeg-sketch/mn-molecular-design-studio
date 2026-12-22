"""Submission feedback for the Tools workspace. The API owns validation and placement."""
from __future__ import annotations

import re
from uuid import uuid4

import streamlit as st

from .navigation import open_project_results
from .workspace import mark_studio_job


def validation_message(detail) -> str:
    """Extract useful field feedback without printing request bodies or local paths."""
    if isinstance(detail, Exception):
        detail = detail.args[0] if detail.args else ""
    if isinstance(detail, dict):
        if detail.get("msg"):
            field = " · ".join(str(key).replace("_", " ") for key in detail.get("loc", ())
                               if key not in ("body", "parameters"))
            return " · ".join(filter(None, (field, validation_message(detail["msg"]))))
        reason = detail.get("detail") or detail.get("errors") or detail.get("message")
        if not reason and isinstance(detail.get("sources"), list):
            reason = [source for source in detail["sources"] if isinstance(source, dict) and not source.get("valid")]
        return validation_message(reason or "")
    if isinstance(detail, list):
        return "\n".join(dict.fromkeys(validation_message(item) for item in detail[:4]))
    message = " ".join(str(detail).split())
    if not message or message.startswith(("{", "[", "<", "Traceback")):
        return "Review the required inputs and the selected project."
    if "Could not reach the local workflow API" in message:
        return "Studio could not reach the workflow service. Check the connection."
    message = re.sub(r"(?:\w+://|(?<!\w)/)[^\s]*", "[location]", message)
    message = re.sub(r"\b(?:parameters\.)?([a-z]\w*_[a-z]\w*)\b",
                     lambda match: match[1].replace("_", " "), message)
    return message[:420]


def _job_reference(job):
    if job.get("cluster_job_id"):
        return "cluster:" + job["cluster_job_id"]
    if job.get("task_group") and job.get("run_id"):
        return f"{job['task_group']}/{job['run_id']}"
    return ""


def _select_results(reference, project_id):
    if reference:
        st.session_state.pop("pipeline-step-return", None)
        st.session_state.update({"page": "Job details", "selected-job-reference": reference,
                                 "cluster-results-force-refresh": True})
    else:
        open_project_results(st.session_state, project_id)


def _open_results(reference, project_id):
    # A single click can produce multiple receipts for the same project or
    # even the same job. Keep each button's key stable for its fragment reruns.
    key = f"tool-results-{uuid4().hex}"

    @st.fragment
    def action():
        label = "Open in My Results" if reference else "View My Results"
        if st.button(label, icon=":material/query_stats:", key=key,
                     on_click=_select_results, args=(reference, project_id)):
            st.rerun()

    action()


def _receipt(result, label, project_id, *, pipeline=False):
    job = result["job"]
    count = len(result.get("jobs") or [job])
    reference = _job_reference(job)
    if count > 1:
        message = f"{label} · {count} jobs submitted"
    else:
        status = str(job.get("status") or "submitted").replace("_", " ").capitalize()
        code = job.get("job_code") or job.get("run_id")
        message = " · ".join(filter(None, (label, f"Job {code}" if code else "", status)))
    if result.get("dispatch_errors"):
        failed = len(result["dispatch_errors"])
        st.warning(f"{message}. {failed} submission{'s' if failed > 1 else ''} failed. Check My Results before retrying.")
    elif job.get("status") in {"failed", "cancelled", "canceled"}:
        st.warning(message)
    else:
        st.success(message)
    if pipeline or st.session_state.get("page") == "Workflow setup":
        from .calculation_ui import guide
        if not result.get("dispatch_errors") and count == 1:
            guide(job.get("status"), job.get("error"), job=job)
        _open_results(reference if count == 1 else "", project_id)


def submit_request(payload, label, *, post, owner_id, allow_private_source=False):
    """Validate and submit the same payload once. Preserve receipts used by follow-up tools."""
    standalone = st.session_state.get("page") == "Workflow setup"
    validating = True
    try:
        validation = post("/api/v1/workflows/validate", payload)
        if not validation.get("valid"):
            raise ValueError(validation_message(validation))
        validating = False
        result = post("/api/v1/workflows", payload)
    except (ValueError, OSError) as exc:
        # Collection screens aggregate their own errors and count successful calls.
        if not standalone:
            raise
        if validating:
            st.error("Input check failed. No job was submitted.")
        else:
            st.error("Submission could not be confirmed. Check My Results before retrying.")
        st.text(validation_message(exc))
        if not validating:
            _open_results("", payload.get("project_id"))
        return None

    job = result.get("job")
    if not job:
        if not standalone:
            raise ValueError("Missing job receipt. Check My Results before retrying.")
        st.warning("Studio received no job reference. Check My Results before retrying.")
        _open_results("", payload.get("project_id"))
        return None

    st.session_state["last_submitted_job"] = job
    project_id = payload.get("project_id")
    try:
        mark_studio_job(result, project_id=project_id, owner_id=owner_id,
                        allow_private_source=allow_private_source)
    except (OSError, ValueError):
        st.warning("Job submitted. Studio could not confirm the project link. Check My Results before retrying.")
    _receipt(result, label, project_id)
    return result
