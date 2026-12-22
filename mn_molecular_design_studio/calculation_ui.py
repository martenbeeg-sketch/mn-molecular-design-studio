"""Shared run review, placement guidance and recovery for authorized calculations."""
from __future__ import annotations

from html import escape

import streamlit as st

from .cluster import config

_FAILED = {"failed", "error", "interrupted", "aborted", "lost", "timed_out", "blocked"}
_WAITING = {"queued", "pending", "waiting", "waiting_for_workstation", "dispatching", "submitted"}
_ACTIVE = {"running", "preparing", "starting", "staging", "retrying", "transferring"}


def _count(value):
    if isinstance(value, (tuple, list, dict)):
        return len(value)
    if type(value) is int or (isinstance(value, str) and value.isdecimal() and len(value) < 12):
        return max(0, int(value))
    return 0


def quantity(value, noun):
    return f"{value:,} {noun}{'s' if value != 1 else ''}"


def request_facts(params):
    """Report only explicit counts and input types. Never render raw parameters or paths."""
    inputs, work = [], []
    for keys, label in (
        (("candidate_ids", "selected_candidate_ids"), "selected record"),
        (("structure_paths", "pdb_paths"), "structure"),
        (("compound_count", "num_compounds"), "compound"),
        (("sequence_count",), "sequence"),
    ):
        count = max(_count(params.get(k)) for k in keys)
        if count:
            inputs.append(quantity(count, label))
    if not inputs:
        for keys, label in (
            (("target_pdb", "input_pdb", "pdb_path", "receptor_pdb", "target_structure"), "Structure"),
            (("compound_set_file", "ligand_file", "compound_input"), "Compound input"),
            (("target_sequence", "sequence", "sequences", "fasta_path"), "Sequence input"),
            (("source_job", "source_run_dir", "database_source"), "Selected results"),
        ):
            if any(params.get(k) for k in keys):
                inputs.append(label)
    for keys, label in (
        (("num_designs", "n_designs", "design_count"), "design"),
        (("num_samples", "n_samples", "num_diffusion_samples", "diffusion_samples"), "sample"),
        (("num_sequences", "num_seq_per_target"), "sequence"),
        (("requested_count",), "requested item"),
    ):
        count = max(_count(params.get(k)) for k in keys)
        if count:
            work.append(quantity(count, label))
    batches = []
    for key in ("batch_size", "inference_batch_size", "compounds_per_batch", "sequences_per_batch"):
        if size := _count(params.get(key)):
            batches.append(f"{size:,} per tool batch")
            break
    return " · ".join(inputs), " · ".join(work), " · ".join(batches)


def review(*, inputs="", work="", compute="", batches="", local=False, placement=""):
    placement = placement or ("This workstation" if local or not config.enabled() else
                 "Automatic · Studio checks permitted workstations and available capacity")
    rows = (("Inputs", inputs), ("Requested", work), ("Batching", batches),
            ("Compute", compute), ("Placement", placement))
    lines = "".join(f"<div><strong>{label}</strong><span>{escape(value)}</span></div>"
                    for label, value in rows if value)
    st.html(f'<div class="studio-request-preview" role="status">{lines}</div>')


def pipeline_review(rows, *, local=False):
    """Use the step forecast directly. Downstream and parent counts overlap, so never sum them."""
    active = [r for r in rows if r.step["status"] != "Disabled"]
    main = [r for r in active if r.main]
    inputs = [r.selection.summary for r in active if not r.main and r.selection]
    if not inputs and main:
        inputs = [main[0].inputs]
    resources = list(dict.fromkeys(r.resources for r in main if r.resources))
    work = [r.work for r in main if r.work and r.work != "—"]
    batches = list(dict.fromkeys(r.batch for r in main if r.batch and r.batch not in {"—", "Native"}))

    def brief(values):
        return " · ".join(values[:2]) + (f" · +{len(values)-2} more" if len(values) > 2 else "")

    expected = work[0] if len(main) == len(work) == 1 else quantity(len(main), "processing step")
    review(inputs=brief(inputs), work=expected if main else "No processing steps yet",
           compute=brief(resources) or ("See each step" if main else "No compute requested"), local=local,
           batches=("Per step · " + brief(batches)) if batches else "")
    if batches:
        st.caption("A batch is one portion of the input. Steps can use different sizes. "
                   "Inherited sizes follow the upstream step. Tool batches can run inside one job.")


def progress_text(progress):
    if not isinstance(progress, dict):
        return ""
    for done, total, noun in (("completed_units", "total_units", "items"),
                              ("completed_batches", "total_batches", "batches"),
                              ("completed_steps", "total_steps", "steps"),
                              ("trajectories_completed", "trajectory_limit", "attempts")):
        if done in progress and _count(progress.get(total)):
            return f"{_count(progress[done]):,} of {_count(progress[total]):,} {noun} complete"
    return ""


def retry_tile(rows, job, metadata):
    """Never infer a workflow from free text or expose a tool outside the current menu."""
    workflow = metadata.get("workflow") or job.get("workflow") or job.get("workflow_id")
    if not workflow:
        return None
    matches = [row for row in rows if workflow in row.get("workflow_ids", [])]
    if any(row.get("optimized_engine") for row in matches):
        engine = metadata.get("engine") or job.get("engine") or job.get("tool")
        if not engine:
            return None
        matches = [row for row in matches if row.get("optimized_engine") == engine]
    return matches[0] if len(matches) == 1 else None


def _recover(job, metadata, *, reference, project, user, pipeline, logs, remote):
    from . import result_workspace_ui, tool_browser_ui, tool_presets_ui

    def switch(section):
        st.session_state[result_workspace_ui.section_key(reference)] = section

    with st.container(horizontal=True, vertical_alignment="center"):
        if logs:
            st.button("Review logs", on_click=switch, args=("Logs",), key="failure-logs-" + reference)
        st.button("Check run settings", on_click=switch, args=("Run details",), key="failure-details-" + reference)
        if pipeline:
            st.button("Review steps", on_click=switch, args=("Steps",), key="failure-steps-" + reference)
        elif user and project:
            rows, _ = tool_presets_ui.tile_rows(tool_presets_ui.current_preset(user))
            tile = retry_tile(rows, job, metadata)
            if tile and st.button("Reopen " + tile["display_title"], key="failure-tool-" + reference,
                                  help="Opens the tool in this project. Check inputs and settings before starting a new run."):
                if tool_browser_ui.open_tile(st.session_state, rows, tile["key"]):
                    st.session_state["tool-project-default"] = (user["id"], project)
                    st.session_state["workspace-project-request"] = project
                    st.rerun(scope="app")
    if pipeline:
        st.caption("Inspect the failed step. Where available, retry only failed batches or edit a copy of the pipeline.")
    elif remote and not logs:
        st.caption("Check the original workstation for any files that are still unavailable.")
    else:
        st.caption("Compare the recorded settings with your inputs before retrying. Reopening a tool does not "
                   "restore every setting or submit a job.")


def guide(status, failure=None, *, reference="", job=None, metadata=None, project="", user=None,
          pipeline=False, logs=True, remote=False, compact=False):
    state = str(status or "").lower()
    job = job or {}
    if state in _FAILED:
        from .tool_submission_ui import validation_message
        st.error("This run stopped before it finished. Review the cause before trying again.")
        if failure:
            st.text(validation_message(failure))
            if not compact:
                with st.expander("Technical details"):
                    st.code(str(failure), language="text", wrap_lines=True)
        if reference:
            _recover(job, metadata or {}, reference=reference, project=project, user=user,
                     pipeline=pipeline, logs=logs, remote=remote)
    elif state in {"cancelled", "canceled", "partial", "mixed"}:
        st.warning("Some outputs may be incomplete. Check which items finished before using these results.")
    elif state == "paused":
        st.info("Paused. This calculation will not resume until it is released.")
    elif state in _ACTIVE | _WAITING:
        progress = progress_text(job.get("progress"))
        if state in _WAITING:
            message = "Waiting for a workstation" if state == "waiting_for_workstation" else "Waiting to start"
        else:
            message = state.replace("_", " ").capitalize()
        st.caption(" · ".join(filter(None, (message, progress))) +
                   ". Refresh for the latest report or return later from My Results.")
    elif state in {"completed", "succeeded"} and compact:
        st.caption("Review the outputs and any warnings before drawing conclusions.")
