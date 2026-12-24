"""Shared workstation controls; remote files are opened only on request."""
from __future__ import annotations

import hashlib
import logging
import json
import sqlite3
import sys
import uuid
import csv
import io
import time
import tempfile
import zipfile
import re
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath

import pandas as pd
import streamlit as st

from mn_molecular_design_studio import workspace_controls as controls_ui
from mn_molecular_design_studio.pipeline_outcome import display_status

from . import config, progress as job_progress, result_history, result_history_ui, transport
from .workstation_access import activity as _activity

from mn_molecular_design_studio.result_details_ui import render_result_details, result_value_text


_TOOL_LABELS = {
    "visual_pipeline": "Visual pipeline",
    "optimized_prediction": "Structure Prediction",
    "bindcraft": "BindCraft",
    "bindcraft2": "BindCraft2",
    "turbocraft2": "TurboCraft2",
    "bindcraft2_generator": "BindCraft2 Generator",
    "boltzgen": "BoltzGen",
    "boltzgen_generator": "BoltzGen Generator",
    "boltzgen_fold": "BoltzGen Fold",
    "proteina_complexa": "Proteina-Complexa",
    "proteina_complexa_generator": "Proteina-Complexa Generator",
    "pxdesign": "PXDesign",
    "pxdesign_generator": "PXDesign",
    "rfdiffusion": "RFdiffusion",
    "rfdiffusion_classic": "RFdiffusion",
    "rfdiffusion_generator": "RFdiffusion Generator",
    "rfdiffusion_beta_pairing": "RFdiffusion β-pairing",
    "kejia_idr": "Kejia IDR Binder",
    "peptide_trap": "Peptide Trap",
    "rfdiffusion3": "RFdiffusion3",
    "rfdiffusion3_foundry": "RFdiffusion3",
    "genie3": "Genie3",
    "genie3_generator": "Genie3 Generator",
    "protpardelle_1c": "Protpardelle-1C",
    "protpardelle_generator": "Protpardelle-1C Generator",
    "rfantibody": "RFantibody",
    "esmfold2_binder_design": "ESMFold2 Binder Design",
    "esmfold2_binder": "ESMFold2 Binder Design",
    "esmfold2_cofolding": "ESMFold2",
    "esmfold2_monomer": "ESMFold2",
    "esmfold2_complex_validation": "ESMFold2",
    "esmfold": "ESMFold",
    "af2_initial_guess": "AlphaFold2 Initial Guess",
    "alphafold2": "AlphaFold2",
    "af3_jax_cofolding": "ColabFold 2.0 preview",
    "alphafold3": "AlphaFold3 JAX",
    "af3_torch": "AlphaFold3 PyTorch",
    "openfold3": "OpenFold3",
    "rf3": "RosettaFold3",
    "protenix": "Protenix",
    "protenix_v1": "Protenix CLI",
    "boltz2": "Boltz-2",
    "boltz2_complex": "Boltz-2",
    "boltz2_monomer": "Boltz-2",
    "boltz2_initial_guess": "Boltz-2",
    "ligandmpnn": "ProteinMPNN",
    "abmpnn": "AbMPNN",
    "foundry_mpnn": "ProteinMPNN (Foundry)",
    "esm_if1": "ESM-IF1",
    "caliby": "Caliby",
    "boltzgen_inverse": "BoltzGen Inverse Folding",
    "scannet": "ScanNet",
    "pesto": "PeSTo",
    "surf2spot": "Surf2Spot",
    "masif_seed": "MaSIF-seed",
    "ipsae": "ipSAE & Structure Analysis",
    "rosetta_metrics": "Rosetta Interface Metrics",
}


def display_tool_label(row):
    tool = str(row.get("display_tool") or row.get("tool") or row.get("job_type") or "").strip()
    optimized_prefix = "optimized_prediction_"
    if tool.startswith(optimized_prefix):
        engine = tool[len(optimized_prefix):]
        try:
            from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES
            profile = ENGINE_PROFILES.get(engine)
            if profile:
                return str(profile.get("label") or engine)
        except (ImportError, AttributeError):
            pass
    if "." in tool:
        try:
            from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import WORKFLOWS
            spec = WORKFLOWS.get(tool)
            if spec:
                tool = spec.tool
        except (ImportError, AttributeError):
            pass
    if tool in _TOOL_LABELS:
        return _TOOL_LABELS[tool]
    workflow_aliases = {
        "design.bindcraft2": "BindCraft2",
        "design.bindcraft2_generator": "BindCraft2 Generator",
        "design.boltzgen": "BoltzGen",
        "design.boltzgen_generator": "BoltzGen Generator",
        "design.proteina_complexa": "Proteina-Complexa",
        "design.proteina_complexa_generate": "Proteina-Complexa Generator",
        "design.pxdesign_generate": "PXDesign",
        "design.rfdiffusion_generate": "RFdiffusion Generator",
        "design.rfdiffusion_beta_pairing": "RFdiffusion β-pairing",
        "design.kejia_idr": "Kejia IDR Binder",
        "design.peptide_trap": "Peptide Trap",
        "design.rfdiffusion3": "RFdiffusion3",
        "design.genie3_generate": "Genie3 Generator",
        "design.protpardelle_generate": "Protpardelle-1C Generator",
        "sequence.mpnn": "ProteinMPNN",
        "sequence.ligandmpnn": "ProteinMPNN",
        "sequence.abmpnn": "AbMPNN",
        "sequence.foundry_mpnn": "ProteinMPNN (Foundry)",
        "sequence.esm_if1": "ESM-IF1",
        "sequence.caliby": "Caliby",
        "sequence.boltzgen_inverse": "BoltzGen Inverse Folding",
        "refolding.af3_jax_cofolding": "ColabFold 2.0 preview",
        "refolding.af2_initial_guess": "AlphaFold2 Initial Guess",
        "refolding.openfold3": "OpenFold3",
        "refolding.rf3": "RosettaFold3",
        "refolding.protenix": "Protenix",
        "refolding.boltzgen_fold": "BoltzGen Fold",
    }
    if tool in workflow_aliases:
        return workflow_aliases[tool]
    return tool.replace("_", " ").strip().title() or "Unknown tool"


def _request(path, token, payload=None, method="GET", **kwargs):
    return transport.request("/api/v1/cluster" + path, payload, token=token, method=method, **kwargs)


def _is_bindcraft2_job(row):
    identity = " ".join(str(row.get(key) or "") for key in ("tool", "job_type", "workflow")).casefold()
    collapsed = identity.replace(" ", "")
    return "bindcraft2" in collapsed or "turbocraft2" in collapsed


def _row_progress(row):
    progress = row.get("progress")
    if isinstance(progress, dict) and progress.get("engine") == "bindcraft2":
        return progress
    if row.get("node_id") != config.identity() or not _is_bindcraft2_job(row):
        return None
    run_dir = row.get("run_dir")
    if not isinstance(run_dir, str) or not run_dir:
        return None
    try:
        return job_progress.bindcraft2_progress(Path(run_dir))
    except OSError:
        return None


def _progress_summary(progress):
    if not isinstance(progress, dict):
        return ""
    completed = int(progress.get("trajectories_completed") or 0)
    active = int(progress.get("trajectories_in_progress") or 0)
    interrupted = int(progress.get("trajectories_interrupted") or 0)
    accepted = int(progress.get("designs_accepted") or 0)
    trajectory_limit = progress.get("trajectory_limit")
    design_target = progress.get("design_target")
    trajectory_label = f"{completed:,} / {int(trajectory_limit):,}" if trajectory_limit else f"{completed:,} completed"
    design_label = f"{accepted:,} / {int(design_target):,}" if design_target else f"{accepted:,} accepted"
    activity_label = f"{interrupted:,} interrupted" if interrupted else f"{active:,} running"
    return f"Progress: {trajectory_label} trajectories · {activity_label} · {design_label} accepted"


_RESULTS_TERMINAL_STATUSES = {"completed", "succeeded", "failed", "cancelled", "canceled"}


def _artifact_failure_detail(error, *, connection_failure=False):
    """Give artifact failures distinct, actionable labels without exposing ACL state."""
    message = str(error or "The artifact request failed.").strip()
    lowered = message.casefold()
    if connection_failure:
        return f"Retrieval/connection failure: {message}"
    if "512 mb" in lowered or "exceeds the" in lowered and "transfer limit" in lowered:
        return f"Oversized source artifact: {message}"
    if "missing" in lowered or "no such file" in lowered or "file not found" in lowered:
        return f"Missing source artifact: {message}"
    if "outside its source job" in lowered or "run-relative" in lowered or "invalid" in lowered and "path" in lowered:
        return f"Rejected artifact path: {message}"
    if any(term in lowered for term in ("not found", "not authorized", "unauthorized", "permission", "forbidden", "access denied")):
        return "Source job unavailable or you are not authorized to retrieve this artifact."
    return f"Artifact retrieval failure: {message}"


def _results_job_reference(row):
    return str(row.get("cluster_job_id") or (str(row.get("task_group") or "") + "/" + str(row.get("run_id") or "")))


def _is_visual_pipeline_row(row):
    return str(row.get("tool") or "").casefold() == "visual_pipeline" or str(row.get("job_type") or "").casefold() == "visual_pipeline"


def _grouped_pipeline_roots(members):
    pipelines = [row for row in members if _is_visual_pipeline_row(row) and row.get("studio_run_id")
                 and not (row.get("parent_run_id") or row.get("campaign_id"))]
    return pipelines if len(pipelines) > 1 else []


def _visual_pipeline_groups(rows):
    """Use the same Run membership as analysis selectors and the API."""
    from mn_molecular_design_studio.logical_runs import group_runs, apply_operation_links
    groups, mapping = {}, {}
    for run in group_runs(apply_operation_links(rows)):
        root = run["root"]
        if not _is_visual_pipeline_row(root) or _grouped_pipeline_roots(run["jobs"]):
            continue
        root_ref = _results_job_reference(root)
        members = [root, *[r for r in run["jobs"] if _results_job_reference(r) != root_ref]]
        groups[root_ref] = members
        mapping.update((_results_job_reference(row), root_ref) for row in members)
    return groups, mapping


_BATCH_NAME = re.compile(r"(?i)\bbatch\s*#?(\d+)\b")
_BATCH_DATE = re.compile(r"\b(20\d{2}-\d{2}-\d{2})\b")


def _campaign_batch_name(row):
    """Recognize legacy `campaign · batch N · workstation · date` job names."""
    name = str(row.get("campaign_name") or "").strip()
    match = _BATCH_NAME.search(name)
    if not match:
        return None
    label = name[:match.start()].strip(" ·|-")
    if not label:
        return None
    date_match = _BATCH_DATE.search(name[match.end():])
    date = date_match.group(1) if date_match else ""
    return {"label": f"{label} · {date}" if date else label, "batch_number": int(match.group(1))}


def _campaign_request_parameters(row):
    summary = row.get("request_summary")
    if not isinstance(summary, dict):
        return {}
    payload = summary.get("payload") if isinstance(summary.get("payload"), dict) else summary
    parameters = payload.get("parameters") or payload.get("params")
    return parameters if isinstance(parameters, dict) else {}


def _campaign_batch_groups(rows, *, excluded_references=()):
    """Group explicit campaign batches and recognizable legacy batch names."""
    excluded = set(excluded_references)
    grouped = {}
    labels = {}
    order = {}
    for row in rows:
        reference = _results_job_reference(row)
        if reference in excluded or _is_visual_pipeline_row(row):
            continue
        request_parameters = _campaign_request_parameters(row)
        explicit_id = str(row.get("campaign_group_id") or request_parameters.get("campaign_group_id") or "").strip()
        legacy = _campaign_batch_name(row)
        if explicit_id:
            identity = ("id", explicit_id)
            label = str(row.get("campaign_group_name") or request_parameters.get("campaign_group_name")
                        or (legacy or {}).get("label")
                        or row.get("campaign_name") or "Campaign")
            batch_number = None
        elif legacy:
            identity = ("name", legacy["label"])
            label = legacy["label"]
            batch_number = legacy["batch_number"]
        else:
            continue
        scope = (str(row.get("project_id") or ""), str(row.get("owner_id") or ""),
                 str(row.get("tool") or row.get("job_type") or "").casefold(), *identity)
        stable_ref = "campaign:" + hashlib.sha1(repr(scope).encode("utf-8")).hexdigest()[:16]
        grouped.setdefault(stable_ref, []).append(row)
        labels[stable_ref] = label
        order[(stable_ref, reference)] = batch_number

    groups = {}
    row_to_group = {}
    for stable_ref, members in grouped.items():
        if len(members) < 2:
            continue
        members.sort(key=lambda row: (
            order.get((stable_ref, _results_job_reference(row))) is None,
            order.get((stable_ref, _results_job_reference(row))) or 0,
            str(row.get("created_at") or ""),
            str(row.get("job_code") or ""),
        ))
        groups[stable_ref] = members
        for member in members:
            row_to_group[_results_job_reference(member)] = stable_ref
    return groups, row_to_group, labels


def _campaign_counts(members):
    from collections import Counter
    from mn_molecular_design_studio.run_listing_ui import status_group

    def category(row):
        state = str(row.get("status") or "unknown").casefold()
        if state in {"partial", "mixed"}:
            return "Partial"
        return status_group(state)

    return Counter(category(row) for row in members)


def _campaign_group_status(members):
    counts = _campaign_counts(members)
    completed = counts["Completed"]
    if counts["Active"]:
        status = "Running"
    elif counts["Other"]:
        status = "Mixed" if len(counts) > 1 else "Unknown"
    elif counts["Partial"] or len(counts) > 1:
        status = "Partial"
    elif counts["Needs attention"]:
        status = "Failed"
    elif counts["Cancelled"]:
        status = "Cancelled"
    else:
        status = "Completed"
    progress = f"{completed}/{len(members)} complete"
    for group, label in (("Active", "active"), ("Needs attention", "failed"), ("Partial", "partial"),
                         ("Cancelled", "cancelled"), ("Other", "unknown")):
        if counts[group]:
            progress += f" · {counts[group]} {label}"
    return status, progress


def _entry_status(entry):
    if entry["kind"] == "campaign":
        members = entry["members"]
        return _campaign_group_status(_grouped_pipeline_roots(members) or members)[0]
    row = entry.get("root") or entry["row"]
    return str(row.get("status") or "unknown").replace("_", " ").title()


def _run_summary_csv(entries, projects, *, stale):
    """Keep the same grouping and ordering as the listing, across all pages."""
    from mn_molecular_design_studio.data_browser_table import table_csv

    records = []
    for entry in entries:
        row = entry.get("root") or entry["row"]
        members = entry.get("members") or [row]
        records.append({
            "Run": config.display_text(entry.get("label") or row.get("campaign_name") or row.get("tool") or "Job"),
            "Project": projects.get(row.get("project_id"), ""),
            "Status": _entry_status(entry),
            "Created": row.get("created_at"),
            "Kind": entry["kind"],
            "Jobs": len(members),
            "Job references": " | ".join(_results_job_reference(member) for member in members),
            "Workstations": " | ".join(sorted({str(member["node_id"]) for member in members if member.get("node_id")})),
            "Snapshot": "Last synchronized" if stale else "Loaded",
        })
    return table_csv(records)


def _campaign_wall_elapsed(members, *, now=None):
    """Return wall-clock duration for grouped jobs, never a sum of parallel runtimes."""
    def parse(value):
        if not isinstance(value, str) or not value.strip():
            return None
        try:
            result = datetime.fromisoformat(value.strip().replace("Z", "+00:00"))
        except ValueError:
            return None
        return result.replace(tzinfo=timezone.utc) if result.tzinfo is None else result.astimezone(timezone.utc)

    if not members:
        return "—"
    started = []
    for row in members:
        first = None
        for key in ("worker_started_at", "queue_wait_started_at", "created_at"):
            first = parse(row.get(key))
            if first:
                break
        if first:
            started.append(first)
    if not started:
        return "—"
    terminal = {"completed", "succeeded", "failed", "lost", "cancelled", "canceled", "stopped", "partial"}
    active = any(str(row.get("status") or "unknown").casefold() not in terminal for row in members)
    if active:
        finished = now or datetime.now(timezone.utc)
        finished = finished.replace(tzinfo=timezone.utc) if finished.tzinfo is None else finished.astimezone(timezone.utc)
    else:
        completed = []
        for row in members:
            last = parse(row.get("completed_at")) or parse(row.get("updated_at"))
            if last:
                completed.append(last)
        if not completed:
            return "—"
        finished = max(completed)
    elapsed = max(0, int((finished - min(started)).total_seconds()))
    hours, remainder = divmod(elapsed, 3600)
    minutes, seconds = divmod(remainder, 60)
    duration = f"{hours}h {minutes:02d}m" if hours else f"{minutes}m {seconds:02d}s" if minutes else f"{seconds}s"
    return f"Running · {duration} wall" if active else f"{duration} wall"


def _logical_run_groups(rows, excluded_references=()):
    from mn_molecular_design_studio.logical_runs import apply_operation_links, group_runs
    excluded = set(excluded_references)
    groups, mapping, labels = {}, {}, {}
    for run in group_runs(apply_operation_links(rows)):
        members = [row for row in run["jobs"] if _results_job_reference(row) not in excluded]
        if not members:
            continue
        if len(members) == 1:
            # Native singleton Results retain their specialized structure,
            # docking, trajectory and library viewers.
            continue
        root = run["root"]
        members.sort(key=lambda row: (_results_job_reference(row) != _results_job_reference(root), str(row.get("created_at") or "")))
        groups[run["id"]] = members
        labels[run["id"]] = run["name"]
        mapping.update((_results_job_reference(row), run["id"]) for row in members)
    return groups, mapping, labels


def _pipeline_iterations(children):
    grouped = {}
    for child in children:
        try:
            iteration = int(child.get("pipeline_iteration") or 0)
        except (TypeError, ValueError):
            iteration = 0
        grouped.setdefault(iteration, []).append(child)
    return dict(sorted(grouped.items())) if any(number > 0 for number in grouped) else {}


def _pipeline_iteration_status(root, number, children, highest):
    statuses = {str(child.get("status") or "unknown").casefold() for child in children}
    if statuses & {"failed"}:
        return "Failed"
    if statuses & {"running", "starting", "preparing"}:
        return "Running"
    if not statuses.issubset(_RESULTS_TERMINAL_STATUSES):
        return "Queued"
    if str(root.get("status") or "").casefold() not in _RESULTS_TERMINAL_STATUSES and number == highest:
        return "In progress"
    if statuses & {"cancelled", "canceled"}:
        return "Cancelled"
    return "Completed"


def _pipeline_step_count_label(root, children, *, overview=False):
    iterations = _pipeline_iterations(children)
    if iterations:
        if str(root.get("status") or "").casefold() not in _RESULTS_TERMINAL_STATUSES:
            return f"Iteration {max(iterations)}"
        return f"{len([number for number in iterations if number > 0])} iterations"
    if not children:
        return "No jobs created yet" if str(root.get("status") or "").casefold() not in _RESULTS_TERMINAL_STATUSES else "No linked jobs"
    finished = sum(str(child.get("status") or "unknown").casefold() in _RESULTS_TERMINAL_STATUSES for child in children)
    qualifier = " jobs finished" if overview else " finished"
    if str(root.get("status") or "").casefold() not in _RESULTS_TERMINAL_STATUSES:
        qualifier = " created jobs finished"
    return f"{finished}/{len(children)}{qualifier}"


def _pipeline_step_label(row, pipeline_name):
    name = str(row.get("campaign_step") or row.get("campaign_name") or "").strip()
    prefix = str(pipeline_name or "").strip() + " · "
    if prefix != " · " and name.startswith(prefix):
        name = name[len(prefix):].strip()
    return name or display_tool_label(row)


def _update_results_table_selection(table_key, entry_members):
    selected_jobs = st.session_state.setdefault("cluster-results-selected", {})
    edits = st.session_state.get(table_key, {}).get("edited_rows", {})
    for index, changes in edits.items():
        if "Select" not in changes or not 0 <= int(index) < len(entry_members):
            continue
        for member in entry_members[int(index)]:
            reference = _results_job_reference(member)
            if changes["Select"]:
                selected_jobs[reference] = member
            else:
                selected_jobs.pop(reference, None)
    st.session_state["cluster-results-selected"] = selected_jobs
    st.session_state.pop("cluster-results-pending-remove-and-purge", None)


def _request_results_pipeline_steps(click_key, entry_refs):
    click = st.session_state.get(click_key)
    if not click:
        return
    index = int(click["row"])
    if 0 <= index < len(entry_refs) and entry_refs[index]:
        target = entry_refs[index]
        if isinstance(target, dict) and target.get("kind") == "campaign":
            members = target["members"]
            st.session_state["cluster-results-campaign-details-request"] = members
            st.session_state["run-execution-" + _campaign_results_key(members)] = True
            return
        st.session_state["cluster-results-pipeline-details-request"] = target
        st.session_state.pop("cluster-results-pipeline-iteration-request", None)


def _request_pipeline_iteration_view(click_key, reference, numbers):
    click = st.session_state.get(click_key)
    if click and 0 <= int(click["row"]) < len(numbers):
        st.session_state["cluster-results-pipeline-details-request"] = reference
        st.session_state["cluster-results-pipeline-iteration-request"] = numbers[int(click["row"])]


def _request_results_pipeline_results(click_key, entry_refs):
    click = st.session_state.get(click_key)
    if not click or not 0 <= int(click["row"]) < len(entry_refs):
        return
    target = entry_refs[int(click["row"])]
    if not target:
        return
    if isinstance(target, dict) and target.get("kind") == "campaign":
        st.session_state["cluster-results-campaign-details-request"] = target.get("members") or []
    else:
        reference = target.get("reference") if isinstance(target, dict) else target
        if reference:
            _navigate_to_job_details(reference, final_results=True)


def _request_results_job_view(click_key, entry_refs):
    click = st.session_state.get(click_key)
    if not click:
        return
    index = int(click["row"])
    if 0 <= index < len(entry_refs) and entry_refs[index]:
        target = entry_refs[index]
        if isinstance(target, dict) and target.get("kind") == "campaign":
            st.session_state["cluster-results-campaign-details-request"] = target["members"]
        else:
            _navigate_to_job_details(target)


def _request_pipeline_dialog_job_view(click_key, entry_refs):
    click = st.session_state.get(click_key)
    if not click:
        return
    index = int(click["row"])
    if 0 <= index < len(entry_refs) and entry_refs[index]:
        _navigate_to_job_details(entry_refs[index])


def _request_results_worker_details(click_key, entry_workers):
    click = st.session_state.get(click_key)
    if not click:
        return
    index = int(click["row"])
    if 0 <= index < len(entry_workers) and entry_workers[index]:
        st.session_state["cluster-results-library-workers-request"] = entry_workers[index]


def _library_worker_details(row, members):
    workers = {}
    for member in members:
        metrics = member.get("metrics") if isinstance(member.get("metrics"), dict) else {}
        plans = member.get("worker_plan") if isinstance(member.get("worker_plan"), list) else []
        actual = metrics.get("workers") if isinstance(metrics.get("workers"), list) else []
        for item in plans + actual:
            if not isinstance(item, dict):
                continue
            node_id = str(item.get("node_id") or item.get("name") or "")
            if not node_id:
                continue
            current = workers.setdefault(node_id, {"node_id": node_id})
            current.update(item)
            if item in actual:
                current["completed"] = str(item.get("status") or "").casefold() == "completed"
    if not workers:
        return None
    return {
        "job_name": config.display_text(row.get("campaign_name") or row.get("tool") or "Library preparation"),
        "job_status": str(row.get("status") or "unknown").replace("_", " ").title(),
        "current_phase": str(row.get("current_phase") or row.get("progress") or ""),
        "task_kind": "centroids" if any(w.get("task_kind") == "centroids" for w in workers.values()) else "fingerprints",
        "workers": sorted(workers.values(), key=lambda item: str(item.get("name") or "").casefold()),
    }


def _navigate_to_job_details(reference, *, final_results=False):
    st.session_state["pipeline-final-results-reference"] = reference if final_results else None
    st.session_state["selected-job-reference"] = reference
    st.session_state["page"] = "Job details"
    st.rerun(scope="app")


def _job_details_reference(row):
    if row.get("node_id") == config.identity() and row.get("local_reference"):
        return str(row["local_reference"])
    if row.get("cluster_job_id"):
        return "cluster:" + str(row["cluster_job_id"])
    return _results_job_reference(row)


@st.dialog("Pipeline steps", width="large")
def _render_results_pipeline_steps(members, elapsed_label=None, user=None, token=None, submit=None, iteration=None):
    root, *children = members
    pipeline_name = config.display_text(root.get("pipeline_name") or root.get("campaign_name") or "Pipeline run")
    st.markdown(f"**{pipeline_name}**")
    st.caption(
        f"{str(root.get('status') or 'unknown').replace('_', ' ').title()} · "
        f"{root.get('job_code') or root.get('run_id') or ''} · "
        f"{config.display_name(root.get('node_name') or 'Not assigned')}"
    )
    st.button(
        "View pipeline run",
        key="cluster-results-pipeline-root-view",
        type="tertiary",
        on_click=_navigate_to_job_details,
        args=(_job_details_reference(root),),
    )
    if st.button("Final results" if str(root.get("status") or "").casefold() in {"completed", "succeeded"} else "Results so far",
                 key="cluster-pipeline-final-results", type="primary"):
        _navigate_to_job_details(_job_details_reference(root), final_results=True)
    if not children:
        st.info("No linked tool-call jobs are available for this pipeline.")
        return
    metrics = root.get("metrics") if isinstance(root.get("metrics"), dict) else {}
    if metrics.get("round_count"):
        docking = sum(str(child.get("tool") or "") == "unidock_pro" for child in children)
        models = sum(str(child.get("tool") or "") == "active_learning_model" for child in children)
        st.caption(f"{int(metrics['round_count'])} rounds · {docking} docking batches · {models} neural-network jobs · "
                   f"{len({child.get('node_id') for child in children if child.get('node_id')})} computers")
    if str(root.get("status") or "").casefold() not in _RESULTS_TERMINAL_STATUSES:
        st.caption("Counts include jobs created so far. A looping pipeline adds jobs until its stopping criteria or iteration limit are reached.")
    iterations = _pipeline_iterations(children)
    if iterations:
        numbers = list(iterations)
        iteration_rows = []
        for number, jobs in iterations.items():
            iteration_rows.append({"Iteration": f"Iteration {number}" if number else "Other jobs",
                "Status": _pipeline_iteration_status(root, number, jobs, max(numbers)),
                "Batches created": sum(str(child.get("tool")) == "unidock_pro" for child in jobs),
                "Neural-network jobs": sum(str(child.get("tool")) == "active_learning_model" for child in jobs),
                "Computers": len({child.get("node_id") for child in jobs if child.get("node_id")}),
                "Inspect": "View jobs"})
        key = "pipeline-iteration-inspect"
        st.dataframe(pd.DataFrame(iteration_rows).style.map(lambda _: "color: #2f6fba; font-weight: 600;", subset=["Inspect"]),
            hide_index=True, width="stretch", column_config={"Inspect": st.column_config.ButtonColumn(
                "Inspect", type="tertiary", key=key, on_click=_request_pipeline_iteration_view,
                args=(key, _results_job_reference(root), numbers))})
        st.caption("Each row represents one active-learning iteration. Open an iteration to inspect its individual batch and neural-network jobs.")
        if iteration not in iterations:
            return
        st.subheader(f"Iteration {iteration} · job details" if iteration else "Other job details")
        children = iterations[iteration]
    child_refs = []
    step_rows = []
    for child in children:
        child_ref = _results_job_reference(child)
        child_refs.append(child_ref)
        step_rows.append({
        "Step": _pipeline_step_label(child, pipeline_name),
        "View": "View",
        "Tool": display_tool_label(child),
        "#": str(child.get("job_code") or ""),
        "Status": str(child.get("status") or "unknown").replace("_", " ").title(),
        "Elapsed": elapsed_label(child) if elapsed_label else "—",
        "Workstation": config.display_name(child.get("node_name") or "Not assigned"),
        "Progress": _progress_summary(child.get("progress")),
        })
    view_key = "cluster-results-pipeline-child-view"
    styled_steps = pd.DataFrame(step_rows).style.map(
        lambda _: "color: #2f6fba; font-weight: 600;",
        subset=["View"],
    )
    st.dataframe(
        styled_steps,
        hide_index=True,
        width="stretch",
        column_config={"View": st.column_config.ButtonColumn(
            "View", width="small", type="tertiary", key=view_key,
            on_click=_request_pipeline_dialog_job_view,
            args=(view_key, [_job_details_reference(child) for child in children]),
        )},
        height=min(420, 36 * len(step_rows) + 42),
    )


def _campaign_parameter_rows(members):
    labels = {
        "iptm_cutoff": "ipTM cutoff", "min_iptm": "Minimum ipTM",
        "ipae_cutoff": "iPAE cutoff", "max_ipae": "Maximum iPAE",
        "ipsae_cutoff": "ipSAE cutoff", "rmsd_cutoff": "RMSD cutoff",
        "min_plddt": "Minimum pLDDT", "max_rmsd": "Maximum RMSD",
    }
    values_by_key = {}
    for member in members:
        parameters = member.get("campaign_parameters")
        if not isinstance(parameters, dict):
            raw_parameters = _campaign_request_parameters(member)
            if raw_parameters:
                from mn_molecular_design_studio.engine.workflow_engine.core.jobs import campaign_result_parameters
                parameters = campaign_result_parameters(raw_parameters)
        if not isinstance(parameters, dict):
            continue
        for key, value in parameters.items():
            encoded = json.dumps(value, sort_keys=True, ensure_ascii=False)
            bucket = values_by_key.setdefault(str(key), {})
            bucket[encoded] = bucket.get(encoded, 0) + 1
    rows = []
    for key in sorted(values_by_key, key=str.casefold):
        values = values_by_key[key]
        rendered = []
        for encoded, count in sorted(values.items(), key=lambda item: item[0].casefold()):
            try:
                decoded = json.loads(encoded)
            except json.JSONDecodeError:
                decoded = encoded
            label = result_value_text(decoded, summarize_fields=True)
            rendered.append(f"{label} ({count} jobs)")
        rows.append({
            "Parameter": labels.get(key.casefold(), key.replace("_", " ").strip().title()),
            "Value": rendered[0] if len(rendered) == 1 and next(iter(values.values())) == len(members)
            else " · ".join(rendered) + (f" · not recorded for {len(members) - sum(values.values())} jobs"
                                         if sum(values.values()) < len(members) else ""),
        })
    return rows


def _campaign_candidate_result_rows(records):
    """Show candidate measurements with common definitions and native provenance."""
    from mn_molecular_design_studio.output_vocabulary import DEFINITIONS, candidate_output

    rows = []
    definitions = {}
    for record in records:
        member = record.get("job") if isinstance(record.get("job"), dict) else {}
        candidate = record.get("candidate") if isinstance(record.get("candidate"), dict) else {}
        source_tool = candidate.get("source_tool") or member.get("tool") or member.get("workflow") or "unknown"
        candidate_for_output = dict(candidate)
        if not candidate_for_output.get("source_tool"):
            candidate_for_output["source_tool"] = source_tool
        try:
            output = candidate_output(candidate_for_output)
        except (TypeError, ValueError):
            output = {"metrics": {}, "provenance": {}, "conflicts": {}}
        common_values = output.get("metrics") if isinstance(output.get("metrics"), dict) else {}
        provenance = output.get("provenance") if isinstance(output.get("provenance"), dict) else {}
        conflicts = output.get("conflicts") if isinstance(output.get("conflicts"), dict) else {}
        common_columns = {}
        used_native_fields = set()
        for field, value in common_values.items():
            definition = DEFINITIONS.get(field)
            if definition is None:
                continue
            column = f"{definition.label} ({definition.unit})"
            if column in definitions and definitions[column]["_field"] != field:
                column = f"{column} · {field}"
            common_columns[column] = value
            details = provenance.get(field) if isinstance(provenance.get(field), dict) else {}
            aliases = details.get("aliases") if isinstance(details.get("aliases"), list) else []
            sources = sorted({str(alias.get("source_field") or "") for alias in aliases if isinstance(alias, dict) and alias.get("source_field")})
            used_native_fields.update(sources)
            definition_row = definitions.setdefault(column, {
                "Metric": column,
                "_field": field,
                "Field": field,
                "Scope": definition.scope,
                "Methods": set(),
                "Source fields": set(),
            })
            definition_row["Methods"].update(str(alias.get("method")) for alias in aliases if isinstance(alias, dict) and alias.get("method"))
            definition_row["Methods"].add(definition.method)
            definition_row["Source fields"].update(sources)
        raw_metrics = candidate.get("metrics") if isinstance(candidate.get("metrics"), dict) else {}
        # Keep unnormalized producer fields visible under their source tool. This
        # includes tool-specific PAE fields and conflicting aliases; it does not
        # promote them into a shared metric or quality decision.
        native = {
            str(key): value for key, value in raw_metrics.items()
            if key not in used_native_fields
            and not str(key).casefold().endswith(("_error", "_traceback"))
            and isinstance(value, (str, int, float, bool, type(None), list, dict))
        }
        if conflicts:
            native["normalization_conflicts"] = conflicts
        row = {
            "Candidate": str(candidate.get("candidate_id") or candidate.get("design_id") or f"Design {len(rows) + 1}"),
            "Batch job": str(member.get("campaign_name") or member.get("job_code") or ""),
            "Tool": display_tool_label(member) if member else str(source_tool),
            "Workstation": config.display_name(member.get("node_name") or "Not assigned"),
            "Sequence": candidate.get("binder_sequence") or candidate.get("sequence") or "—",
            **common_columns,
            "Native metrics": result_value_text(native, summarize_fields=True),
        }
        rows.append(row)
    for row in rows:
        for column in definitions:
            row.setdefault(column, "—")
    definition_rows = []
    for item in definitions.values():
        row = {key: value for key, value in item.items() if key != "_field"}
        row["Methods"] = "; ".join(sorted(item["Methods"]))
        row["Source fields"] = ", ".join(sorted(item["Source fields"]))
        definition_rows.append(row)
    return rows, definition_rows


def _campaign_results_key(members):
    references = tuple(_results_job_reference(member) for member in members)
    return hashlib.sha1(repr(references).encode("utf-8")).hexdigest()[:16]


def _render_campaign_candidate_measurements(members, token):
    group_key = _campaign_results_key(members)
    eligible = [member for member in members
                if member.get("local_reference")
                and str(member.get("status") or "").casefold() in {"completed", "succeeded"}
                and (member.get("node_id") == config.identity() or member.get("availability") == "online")]
    offline = sum(
        bool(member.get("local_reference"))
        and str(member.get("status") or "").casefold() in {"completed", "succeeded"}
        and member.get("node_id") != config.identity()
        and member.get("availability") != "online"
        for member in members
    )
    st.subheader("Measured design results")
    st.caption(
        "Candidate-level measurements are loaded from completed batches on their owning workstations. "
        "Common fields use the Studio metric definitions; other values retain their native tool names. "
        "No missing measurement is treated as passing."
    )
    if offline:
        st.info(f"{offline} completed batch job(s) are offline; their full results will be available when the owning workstation reconnects.")
    if not eligible:
        st.info("No completed, reachable batch has candidate-level results to load yet.")
        return

    page_size = st.selectbox(
        "Completed batches per results page", [10, 25, 50, 100], index=0,
        key=f"cluster-campaign-results-page-size-{group_key}",
    )
    page_count = max(1, (len(eligible) + int(page_size) - 1) // int(page_size))
    page_number = st.number_input(
        "Results page", min_value=1, max_value=page_count, value=1, step=1,
        key=f"cluster-campaign-results-page-{group_key}",
    )
    start = (int(page_number) - 1) * int(page_size)
    page_members = eligible[start:start + int(page_size)]
    st.caption(f"Showing batch jobs {start + 1}–{start + len(page_members)} of {len(eligible)} reachable completed jobs.")

    state_key = f"cluster-campaign-candidate-results-{group_key}"
    state = st.session_state.setdefault(state_key, {})
    if st.button("Load candidate measurements", type="primary", key=f"cluster-campaign-load-results-{group_key}-{page_number}"):
        for member in page_members:
            reference = _job_details_reference(member)
            jid = str(member.get("cluster_job_id") or "")
            previous = state.get(jid, {}) if jid else {}
            if previous.get("status") == "completed":
                continue
            if reference.startswith("cluster:"):
                try:
                    operation = _request(
                        "/jobs/" + reference.removeprefix("cluster:") + "/actions", token,
                        {"action": "inspect"}, method="POST",
                    )
                    state[jid] = {"status": "pending", "command_id": operation["command_id"], "job": member}
                except (ValueError, transport.ClusterUnavailable) as exc:
                    state[jid] = {"status": "failed", "error": str(exc), "job": member}
            else:
                try:
                    from mn_molecular_design_studio.engine.workflow_engine.services.local_automation import job_results
                    ref = str(member.get("local_reference") or reference)
                    state[jid or reference] = {
                        "status": "completed", "job": member,
                        "candidates": job_results(ref, include_candidates=True, include_hidden=True).get("candidates", []),
                    }
                except (OSError, ValueError, KeyError) as exc:
                    state[jid or reference] = {"status": "failed", "error": str(exc), "job": member}
        st.session_state[state_key] = state

    page_ids = {str(member.get("cluster_job_id") or _job_details_reference(member)) for member in page_members}

    @st.fragment(run_every=2)
    def campaign_results_fragment():
        current = st.session_state.get(state_key, {})
        changed = False
        for job_id in page_ids:
            item = current.get(job_id)
            if not isinstance(item, dict) or item.get("status") != "pending":
                continue
            try:
                operation = _request("/commands/" + str(item["command_id"]), token)
            except (ValueError, transport.ClusterUnavailable) as exc:
                item.update(status="failed", error=str(exc))
                changed = True
                continue
            if operation.get("status") == "failed":
                item.update(status="failed", error=operation.get("error") or "The owning workstation could not return results.")
                changed = True
            elif operation.get("status") == "completed":
                response = operation.get("response") or {}
                candidates = (response.get("results") or {}).get("candidates", [])
                item.update(status="completed", candidates=candidates)
                changed = True
        if changed:
            st.session_state[state_key] = current
        loaded = []
        pending = 0
        failures = []
        for member in page_members:
            job_id = str(member.get("cluster_job_id") or _job_details_reference(member))
            item = current.get(job_id) or current.get(str(member.get("cluster_job_id") or ""))
            if not isinstance(item, dict):
                continue
            if item.get("status") == "pending":
                pending += 1
            elif item.get("status") == "failed":
                failures.append((item.get("job") or member, item.get("error") or "Results unavailable"))
            elif item.get("status") == "completed":
                loaded.extend({"job": member, "candidate": candidate}
                              for candidate in item.get("candidates", []) if isinstance(candidate, dict))
        if pending:
            st.info(f"Loading candidate results from {pending} workstation job(s)…")
        for failed_job, error in failures:
            st.warning(f"{failed_job.get('job_code') or failed_job.get('campaign_name') or 'Batch'}: {error}")
        if loaded:
            rows, definition_rows = _campaign_candidate_result_rows(loaded)
            st.dataframe(
                pd.DataFrame(rows), hide_index=True, width="stretch",
                height=min(560, 36 * min(len(rows), 15) + 42),
                column_config={"Sequence": st.column_config.TextColumn(width="large"),
                               "Native metrics": st.column_config.TextColumn(width="large")},
            )
            st.caption(f"{len(rows)} candidate records loaded. Values are reported per design; this table does not average metrics across tools or batches.")
            if definition_rows:
                with st.expander("Metric definitions and provenance"):
                    st.dataframe(pd.DataFrame(definition_rows), hide_index=True, width="stretch")
            candidates = []
            for record in loaded:
                member = record["job"]
                candidate = record["candidate"]
                candidates.append((candidate, member))
            if candidates:
                selected = st.selectbox(
                    "Open a design structure",
                    range(len(candidates)),
                    format_func=lambda index: (
                        f"{candidates[index][0].get('candidate_id') or 'Design'} · "
                        f"{display_tool_label(candidates[index][1])} · "
                        f"{config.display_name(candidates[index][1].get('node_name') or 'Not assigned')}"
                    ),
                    key=f"cluster-campaign-structure-select-{group_key}-{page_number}",
                )
                if st.button("Open selected design", key=f"cluster-campaign-structure-open-{group_key}-{page_number}"):
                    candidate, member = candidates[selected]
                    reference = _job_details_reference(member)
                    jid = str(member.get("cluster_job_id") or reference.removeprefix("cluster:"))
                    st.session_state.pop(f"cluster-candidate-{jid}", None)
                    st.session_state[f"cluster-candidate-default-{jid}"] = str(candidate.get("candidate_id") or "")
                    _navigate_to_job_details(reference, final_results=True)
                st.caption("The full structure is fetched only after opening the candidate on its source job; it stays on that workstation until requested.")
        elif not pending and not failures:
            st.info("Choose Load candidate measurements to retrieve the saved designs for this page.")

    campaign_results_fragment()


def _render_run_output_results(run, output, token):
    from mn_molecular_design_studio import logical_runs, run_results
    from mn_molecular_design_studio.auth import development_user, is_development_mode
    user = st.session_state.get("_molecular_database_user")
    if not user and is_development_mode():
        user = development_user()
    if not user:
        _render_campaign_candidate_measurements(output["sources"], token)
        return
    key = "run-measurements-" + output["reference"]
    last_result = st.session_state.get(key) or {}
    label = "Retry loading Run results" if last_result.get("source_errors") else "Load Run results"
    if st.button(label, key=key + "-load", type="primary"):
        st.session_state[key] = run_results.collect(run, output, user, token=token or "", refresh=True, retry_failed=True)

    @st.fragment(run_every=2)
    def measured_results():
        result = st.session_state.get(key)
        if result is None:
            st.caption("Load the complete saved output, including measurements held on the source computers.")
            return
        if result.get("pending_sources"):
            result = run_results.collect(run, output, user, token=token or "")
            st.session_state[key] = result
        if result["pending_sources"]:
            st.info(f"Loading saved results from {len(result['pending_sources'])} source collection(s)…")
        for error in result["source_errors"]:
            st.warning(f"{error['source_job']}: {error['error']}")
        if result.get("inspection_required"):
            st.caption("Load Run results to request inspection of the remaining remote collections.")
        if result["excluded_sources"]:
            st.caption(f"{len(result['excluded_sources'])} source collection(s) are unfinished or have no saved candidates. Execution details retain their status.")
        by_reference = {logical_runs.source_reference(row): row for row in output["sources"]}
        records = [{"job": by_reference[row["source_job"]], "candidate": row} for row in result["candidates"]]
        rows, definitions = _campaign_candidate_result_rows(records)
        for table_row, record in zip(rows, records):
            table_row["Run candidate ID"] = record["candidate"]["run_candidate_id"]
        if rows:
            st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch", height=min(560, 36 * min(len(rows), 15) + 42))
            st.caption(f"{len(rows):,} candidates in this output. Native candidate IDs and source provenance are retained; Run candidate IDs distinguish duplicate names across batches.")
            if definitions:
                with st.expander("Metric definitions and provenance"):
                    st.dataframe(pd.DataFrame(definitions), hide_index=True, width="stretch")
            if result["complete"]:
                a, b = st.columns(2)
                a.download_button("Export output CSV", pd.DataFrame(rows).to_csv(index=False).encode(), "run-results.csv", "text/csv", key=key + "-csv")
                b.download_button("Export output JSONL", "".join(json.dumps(row, sort_keys=True) + "\n" for row in result["candidates"]), "run-results.jsonl", "application/x-ndjson", key=key + "-jsonl")
            candidate_index = st.selectbox("Design structure", range(len(records)),
                format_func=lambda i: f"{records[i]['candidate']['candidate_id']} · {config.display_name(records[i]['job'].get('node_name') or 'This workstation')} · {records[i]['candidate']['run_candidate_id'][:8]}", key=key + "-structure")
            if st.button("Open selected structure", key=key + "-open"):
                record = records[candidate_index]
                member = record["job"]
                jid = str(member.get("cluster_job_id") or _job_details_reference(member).removeprefix("cluster:"))
                st.session_state.pop("cluster-candidate-" + jid, None)
                st.session_state["cluster-candidate-default-" + jid] = record["candidate"]["candidate_id"]
                _navigate_to_job_details(_job_details_reference(member), final_results=True)
        elif not result["pending_sources"] and not result["source_errors"]:
            st.info("No saved candidate records are available in this output.")
    measured_results()


@st.dialog("Run results", width="large")
def _render_results_campaign_batches(members, elapsed_label=None, token=None):
    if not members:
        st.info("No campaign batch jobs are available.")
        return
    first = members[0]
    pipelines = _grouped_pipeline_roots(members)
    progress_members = pipelines or members
    label = str(first.get("studio_run_name") or first.get("campaign_group_name") or (_campaign_batch_name(first) or {}).get("label")
                or first.get("campaign_name") or "Campaign")
    status, progress = _campaign_group_status(progress_members)
    counts = _campaign_counts(progress_members)
    st.markdown(f"**{config.display_text(label)}**")
    wall_elapsed = _campaign_wall_elapsed(members)
    job_label = "pipelines" if pipelines else "jobs"
    st.caption(f"{status} · {len(progress_members)} {job_label} · {len({row.get('node_id') for row in members if row.get('node_id')})} computers · {progress} · {wall_elapsed}")
    metric_columns = st.columns(4)
    metric_columns[0].metric("Pipelines" if pipelines else "Batch jobs", len(progress_members))
    metric_columns[1].metric("Completed", counts["Completed"])
    metric_columns[2].metric("Active", counts["Active"])
    metric_columns[3].metric("Needs attention", counts["Needs attention"] + counts["Partial"])

    from mn_molecular_design_studio.logical_runs import group_runs, apply_operation_links
    logical = group_runs(apply_operation_links(members))
    if logical and logical[0]["outputs"]:
        by_id = {o["id"]: o for o in logical[0]["outputs"]}
        output_id = st.selectbox("Run output", list(by_id), format_func=lambda value: str(by_id[value]["name"]),
                                 key="run-output-" + logical[0]["id"])
        output = by_id[output_id]
        from mn_molecular_design_studio.workspace import _studio_home, load_settings
        operation_path = _studio_home() / "run_operations" / (output_id + ".json")
        if operation_path.is_file():
            operation = json.loads(operation_path.read_text())
            if operation.get("errors"):
                st.error(f"{len(operation['errors'])} source collection(s) could not be submitted. Their existing data is retained.")
                with st.expander("Dispatch errors"):
                    render_result_details(st, operation["errors"])
                if st.button("Retry unsubmitted work", key="retry-" + output_id):
                    import os
                    base = os.environ.get("MDS_API_BASE_URL") or load_settings()["api_base_url"]
                    response = transport.request("/api/v1/run-operations/" + output_id + "/retry", token=token or "",
                                                 method="POST", base_url=base, timeout=60)
                    st.info(f"{response['submitted_job_count']} source jobs recorded; {len(response['dispatch_errors'])} dispatch errors remain. Refresh Results to update the Run.")
            if operation.get("excluded"):
                st.caption(f"{len(operation['excluded'])} unfinished or unavailable source collections were excluded when this output's inputs were frozen.")
            with st.expander("Output settings"):
                render_result_details(st, operation.get("payload", {}).get("parameters", {}))
        st.caption("Select this complete output in another tool. Analysis and filtering outputs keep their original source lineage.")
        _render_run_output_results(logical[0], output, token)
    else:
        _render_campaign_candidate_measurements(members, token)

    parameters = _campaign_parameter_rows(members)
    st.subheader("Important parameters")
    if parameters:
        st.dataframe(parameters, hide_index=True, width="stretch")
        st.caption("Values are read from each job's saved input settings. Different values are shown with the number of jobs using each value.")
    else:
        st.info("This campaign's saved job records do not include a summary of the supported scientific settings.")

    st.subheader("Execution details")
    show_execution = st.checkbox("Show individual jobs, computers and logs", key="run-execution-" + _campaign_results_key(members))
    if not show_execution:
        return
    table_rows = []
    references = []
    for index, row in enumerate(members, 1):
        references.append(_job_details_reference(row))
        table_rows.append({
            ("Job" if pipelines else "Batch job"): config.display_text(row.get("campaign_name") or f"Job {index}"),
            "View": "View",
            "Tool": display_tool_label(row),
            "#": str(row.get("job_code") or ""),
            "Status": str(row.get("status") or "unknown").replace("_", " ").title(),
            "Elapsed": elapsed_label(row) if elapsed_label else "—",
            "Workstation": config.display_name(row.get("node_name") or "Not assigned"),
            "GPU / resources": str(row.get("resource_allocation") or ""),
        })
    key = "cluster-campaign-batch-view-" + hashlib.sha1(
        repr(tuple(references)).encode("utf-8")
    ).hexdigest()[:12]
    view_key = key + "-button"
    st.data_editor(
        pd.DataFrame(table_rows).style.map(lambda _: "color: #2f6fba; font-weight: 600;", subset=["View"]),
        key=key,
        hide_index=True,
        num_rows="fixed",
        disabled=[column for column in table_rows[0] if column != "View"],
        width="stretch",
        column_config={"View": st.column_config.ButtonColumn(
            "View", width="small", type="tertiary", key=view_key,
            on_click=_request_pipeline_dialog_job_view, args=(view_key, references),
        )},
        height=min(480, 36 * len(table_rows) + 42),
    )


def _campaign_files_label(members, *, stale=False):
    states = [str(row.get("availability") or "pending").casefold() for row in members]
    online = sum(state == "online" for state in states)
    if online == len(members):
        summary = "Online"
    elif online:
        summary = f"{online}/{len(members)} online"
    elif len(set(states)) == 1:
        summary = states[0].replace("_", " ").title()
    else:
        summary = "Mixed"
    return f"Last known · {summary}" if stale else summary


@st.dialog("Distributed library workers", width="large")
def _render_library_worker_details(details):
    workers = details.get("workers") or []
    centroids = details.get("task_kind") == "centroids"
    st.markdown(f"**{details.get('job_name') or 'Library preparation'}**")
    caption = f"{details.get('job_status') or 'Unknown'} · One Studio job · {len(workers)} computers"
    if details.get("current_phase"):
        caption += f" · {details['current_phase']}"
    st.caption(caption)
    st.caption("Random fingerprint chunks are sent from the source workstation to CPU workers. Representatives return after all workers in each round finish; the original library stays in place."
               if centroids else "The original library file stays on the organizer. Record batches stream to the selected computers; generated outputs return after all workers finish.")

    selected_key = "cluster-results-library-worker-selected"
    selected_node = st.session_state.get(selected_key)
    by_node = {str(worker.get("node_id") or worker.get("name")): worker for worker in workers}
    if selected_node not in by_node:
        selected_node = None
        st.session_state.pop(selected_key, None)

    if selected_node:
        worker = by_node[selected_node]
        back_col, _ = st.columns([0.2, 0.8])
        if back_col.button("All computers", key="cluster-library-worker-back"):
            selected_node = None
            st.session_state.pop(selected_key, None)
        if selected_node:
            st.subheader(config.display_name(worker.get("name") or selected_node))
            running = details.get("job_status", "").casefold() in {"running", "starting"}
            status = "completed" if worker.get("completed") else "in progress" if running else "planned"
            job_completed = details.get("job_status", "").casefold() in {"completed", "succeeded"}
            summary = [
                {"Step": "Receive source records", "Status": "Complete" if worker.get("completed") else status.title(),
                 "Details": (f"{int(worker.get('input_rows') or 0):,} rows streamed from the organizer"
                             if worker.get("input_rows") is not None else "Source rows are assigned across the selected computers.")},
                {"Step": "Calculate Morgan fingerprints", "Status": "Complete" if worker.get("completed") else status.title(),
                 "Details": (f"Feature Morgan · radius 2 · 1024 bits · {int(worker.get('cpu_worker_count') or 0)} CPU processes · "
                             f"{int(worker.get('row_count') or 0):,} valid compounds"
                             if worker.get("completed") else "CPU processes calculate fingerprints in bounded batches.")},
                {"Step": "Write compact Parquet output", "Status": "Complete" if worker.get("completed") else status.title(),
                 "Details": (f"{int(worker.get('shard_count') or 0):,} fingerprint shards · "
                             f"{int(worker.get('rejected_rows') or 0):,} rejected rows · "
                             f"{int(worker.get('output_size_bytes') or 0):,} bytes"
                             if worker.get("completed") else "Each worker writes compressed output and a rejected-row table.")},
                {"Step": "Return output to organizer", "Status": "Complete" if worker.get("completed") else "After all workers finish",
                 "Details": "Only generated fingerprint outputs are copied back; the original source file stays on the organizer."},
                {"Step": "Organizer merge and validation", "Status": "Complete" if job_completed else "After worker transfer",
                 "Details": "The organizer verifies shard checksums and unique IDs, then writes the final manifest."},
            ]
            if centroids:
                phase_status = "Complete" if worker.get("completed") else status.title()
                summary = [
                    {"Step": "Receive random balanced chunks", "Status": phase_status,
                     "Details": f"{int(worker.get('chunk_count') or 0):,} chunks across all rounds · {int(worker.get('input_rows') or 0):,} input rows"},
                    {"Step": "Cluster on CPUs", "Status": phase_status,
                     "Details": f"{int(worker.get('cpu_worker_count') or 0)} scheduled CPU slots · {int(worker.get('parallel_chunks') or 0)} concurrent chunks · {int(worker.get('cores_per_chunk') or 0)} threads per chunk"},
                    {"Step": "Write representatives", "Status": phase_status,
                     "Details": f"{int(worker.get('row_count') or 0):,} representatives produced across all rounds · compressed Parquet"},
                    {"Step": "Return outputs to coordinator", "Status": phase_status if worker.get("completed") else "After all workers finish the round",
                     "Details": "Generated representatives are collected and their checksums and row counts verified."},
                    {"Step": "Final comparison and retention", "Status": "Complete" if job_completed else "After chunk collection",
                     "Details": "Run the sampled final comparison or further merge rounds. Keep the final centroid table and manifest; remove temporary chunks."},
                ]
            st.dataframe(pd.DataFrame(summary), hide_index=True, use_container_width=True)
    else:
        for index, worker in enumerate(workers):
            node_id = str(worker.get("node_id") or worker.get("name") or index)
            name = config.display_name(worker.get("name") or node_id)
            cpu_count = int(worker.get("cpu_worker_count") or 0)
            completed = bool(worker.get("completed"))
            status = "Completed" if completed else "Assigned" if details.get("job_status", "").casefold() in {"running", "starting"} else "Planned"
            left, middle, right = st.columns([0.48, 0.25, 0.27], vertical_alignment="center")
            left.markdown(f"**{name}**")
            middle.caption(f"{cpu_count} CPU slots")
            if completed:
                right.caption(f"{int(worker.get('row_count') or 0):,} representatives · {int(worker.get('chunk_count') or 0):,} chunks"
                              if centroids else f"{int(worker.get('row_count') or 0):,} fingerprints · {int(worker.get('rejected_rows') or 0):,} rejected")
            else:
                right.caption(status)
            if st.button(f"View {name} steps", key=f"cluster-library-worker-view-{node_id}", type="tertiary"):
                selected_node = node_id
                st.session_state[selected_key] = node_id


def _render_bindcraft2_progress(row, job_id, token):
    terminal = {"completed", "succeeded", "failed", "cancelled"}
    run_every = 15 if row.get("status") not in terminal else None

    @st.fragment(run_every=run_every)
    def live_progress():
        current = row
        try:
            current = _request("/jobs/" + job_id, token)
        except (transport.ClusterUnavailable, ValueError):
            pass
        progress = _row_progress(current)
        st.subheader("BindCraft progress")
        if not progress:
            st.caption("Live campaign counters will appear when BindCraft starts writing progress.")
            return

        completed = int(progress.get("trajectories_completed") or 0)
        active = int(progress.get("trajectories_in_progress") or 0)
        accepted = int(progress.get("designs_accepted") or 0)
        trajectory_limit = progress.get("trajectory_limit")
        design_target = progress.get("design_target")
        attempts_col, accepted_col = st.columns(2)
        attempts_value = f"{completed:,}" + (f" / {int(trajectory_limit):,}" if trajectory_limit else "")
        accepted_value = f"{accepted:,}" + (f" / {int(design_target):,}" if design_target else "")
        attempts_col.metric("Completed trajectories", attempts_value, delta=f"{active:,} running" if active else None)
        accepted_col.metric("Accepted designs", accepted_value)
        if trajectory_limit:
            attempts_col.progress(min(1.0, completed / max(1, int(trajectory_limit))), text="Attempt cap")
        if design_target:
            accepted_col.progress(min(1.0, accepted / max(1, int(design_target))), text="Accepted-design goal")
        if progress.get("updated_at"):
            st.caption("Counters update while the campaign runs; the trajectory count is completed attempts, with active workers shown separately.")

    live_progress()


def _candidate_structure_path(candidate, data, *, prediction=False):
    """Return a run-relative candidate structure path safe for the artifact API."""
    if not isinstance(candidate, dict) or not isinstance(data, dict):
        return None
    run_dir = (data.get("job") or {}).get("run_dir")
    if not isinstance(run_dir, str) or not run_dir:
        return None
    root = PurePosixPath(run_dir)
    fields = ("complex_pdb", "raw_metadata.structure_file") if prediction else ("complex_pdb", "binder_pdb")
    for key in fields:
        value = ((candidate.get("raw_metadata") or {}).get("structure_file")
                 if key == "raw_metadata.structure_file" else candidate.get(key))
        if prediction and key == "raw_metadata.structure_file" and candidate.get("complex_pdb"):
            break
        if not isinstance(value, str) or not value.strip():
            continue
        path = PurePosixPath(value.strip())
        if path.is_absolute():
            try:
                path = path.relative_to(root)
            except ValueError:
                continue
        if not path.parts or "://" in value or any(part in {".", ".."} for part in path.parts):
            continue
        return str(path), key
    return None


_BINDCRAFT2_RESULT_COLUMNS = (
    "i_pDAE",
    "i_pTM",
    "pLDDT",
    "pTM",
    "i_pAE",
    "Unbound_Binder_pLDDT",
    "Target_pLDDT",
    "Interface_Residues",
    "Binder_RMSD",
    "Target_Crop_Length",
    "Backbone_Clashes",
    "All_Atom_Clashes",
    "Interface_BuriedArea",
    "Interface_BuriedArea_Fraction",
    "Surface_Hydrophobicity",
    "Interface_Hydrophobicity",
    "Binder_Helix_Fraction",
    "Binder_BetaSheet_Fraction",
    "Binder_Loop_Fraction",
    "SS_pLDDT",
    "Interface_Helix_Fraction",
    "Interface_BetaSheet_Fraction",
    "Interface_Loop_Fraction",
    "Binder_Disulfides",
    "Binder_Mass_kDa",
    "Binder_pI",
    "Binder_Net_Charge",
    "Binder_Cysteines",
    "Binder_Extinction",
    "Binder_Free_Cysteines",
    "Interface_Binder_Residues",
    "Interface_Target_Residues",
)


def _candidate_result_rows(candidates, tool=""):
    """Build a cross-tool result table, retaining BindCraft2's native metrics."""
    is_bindcraft2 = _is_bindcraft2_job({"tool": tool}) or any(
        isinstance(candidate, dict) and _is_bindcraft2_job({"tool": candidate.get("source_tool") or candidate.get("tool")})
        for candidate in candidates
    )
    metric_columns = (
        ("pred_lddt", "pLDDT"),
        ("interaction_pae", "Interaction PAE"),
        ("pae", "PAE"),
        ("hotspot_atom_contact_fraction", "Hotspot atom contacts"),
        ("hotspot_ca_contact_fraction", "Hotspot CA contacts"),
        ("rf2_repeat", "RF2 repeat"),
        ("cyclic", "Cyclic"),
    )
    rows = []
    for rank, candidate in enumerate(candidates, 1):
        if not isinstance(candidate, dict):
            continue
        metrics = candidate.get("metrics") if isinstance(candidate.get("metrics"), dict) else {}
        raw_metadata = candidate.get("raw_metadata") if isinstance(candidate.get("raw_metadata"), dict) else {}
        native_row = raw_metadata.get("bindcraft2_row") if isinstance(raw_metadata.get("bindcraft2_row"), dict) else {}
        row = {
            "Rank": metrics.get("bindcraft2_rank", native_row.get("rank", rank)) if is_bindcraft2 else rank,
            "Design": (
                native_row.get("design")
                or raw_metadata.get("bindcraft2_design")
                or candidate.get("candidate_id")
                or f"Design {rank}"
            ),
            "Sequence": candidate.get("binder_sequence") or candidate.get("sequence") or "—",
            "Length": candidate.get("binder_length") or metrics.get("binder_length"),
        }
        if is_bindcraft2:
            for key in _BINDCRAFT2_RESULT_COLUMNS:
                value = metrics.get(key, native_row.get(key))
                if value not in (None, ""):
                    row[key] = value
            if "native_pass_filters" in metrics:
                row["Passed filters"] = metrics["native_pass_filters"]
        else:
            for key, label in metric_columns:
                if key in metrics:
                    row[label] = metrics[key]
        rows.append(row)
    return rows


def _bindcraft2_run_parameter_rows(data):
    """Select human-readable BindCraft2 inputs and filter thresholds from inspect data."""
    input_payload = data.get("input") if isinstance(data, dict) else None
    if not isinstance(input_payload, dict):
        return [], []
    params = input_payload.get("params") if isinstance(input_payload.get("params"), dict) else {}
    inputs = input_payload.get("inputs") if isinstance(input_payload.get("inputs"), dict) else {}

    def present(value):
        return value not in (None, "", [], {})

    rows = []
    values = (
        ("Campaign", params.get("campaign_name") or input_payload.get("campaign_name")),
        ("Target", params.get("target_name") or inputs.get("target_name")),
        ("Target type", params.get("target_type") or inputs.get("target_type")),
        ("Target chains", params.get("target_chains") or inputs.get("target_chains")),
        ("Design format", params.get("modality")),
        ("Binder length range", params.get("binder_length")),
        ("Designs requested", params.get("number_of_final_designs")),
        ("Maximum trajectories", params.get("max_trajectories")),
        ("Target crop count", params.get("target_crop_count")),
        ("Target crop lengths", params.get("target_crop_lengths")),
        ("Hotspots", params.get("hotspots")),
        ("Coldspots", params.get("coldspots")),
        ("Random seed", params.get("campaign_seed")),
        ("GPU device", params.get("gpu_device")),
    )
    for label, value in values:
        if present(value):
            if isinstance(value, (list, tuple)):
                value = ", ".join(map(str, value))
            rows.append({"Parameter": label, "Value": value})

    quality = params.get("quality_filters") if isinstance(params.get("quality_filters"), dict) else {}
    filters = quality.get("filters") if isinstance(quality.get("filters"), dict) else {}
    filter_rows = []
    for name, value in quality.items():
        if name == "filters" or value is None:
            continue
        try:
            value = f"{float(value):g}"
        except (TypeError, ValueError):
            value = str(value)
        key = str(name)
        direction = "≤" if key.startswith("max_") else "≥" if key.startswith("min_") else ""
        detail = key.removeprefix("min_").removeprefix("max_")
        parts = detail.split("_")
        if parts[0] in {"iptm", "plddt"} and len(parts) > 1:
            metric = "i_pTM" if parts[0] == "iptm" else "pLDDT"
            label = f"{parts[-1].title()} {metric} stage minimum"
        else:
            label = detail.replace("_", " ").title()
        filter_rows.append({"Filter": label, "Requirement": f"{direction} {value}".strip()})
    for name, config in filters.items():
        if not isinstance(config, dict) or config.get("threshold") is None:
            continue
        threshold = config["threshold"]
        try:
            threshold = float(threshold)
            threshold = f"{threshold:g}"
        except (TypeError, ValueError):
            threshold = str(threshold)
        direction = "≥" if config.get("higher") else "≤"
        filter_rows.append({"Filter": str(name).replace("_", " "), "Requirement": f"{direction} {threshold}"})
    filter_rows.sort(key=lambda item: item["Filter"].casefold())
    return rows, filter_rows


def _safe_run_artifact_path(value):
    if not isinstance(value, str) or not value.strip():
        return None
    path = PurePosixPath(value.strip())
    if path.is_absolute() or not path.parts or any(part in {".", ".."} for part in path.parts):
        return None
    return str(path)


def _bindcraft2_refolded_table_path(data):
    result = data.get("result") if isinstance(data, dict) else None
    outputs = result.get("outputs") if isinstance(result, dict) else None
    artifacts = outputs.get("artifacts") if isinstance(outputs, dict) else None
    for artifact in artifacts if isinstance(artifacts, list) else []:
        if isinstance(artifact, dict) and artifact.get("type") == "bindcraft2_refolded_table":
            path = _safe_run_artifact_path(artifact.get("path"))
            if path:
                return path
    return "artifacts/raw/bindcraft2/output/2_Refolded/!_Refolded.csv"


def _bindcraft2_monomer_path(refolded_csv, candidate):
    raw = candidate.get("raw_metadata") if isinstance(candidate, dict) else None
    raw = raw if isinstance(raw, dict) else {}
    direct_path = _safe_run_artifact_path(raw.get("bindcraft2_binder_monomer"))
    if direct_path:
        return direct_path
    if not refolded_csv:
        return None
    native = raw.get("bindcraft2_row") if isinstance(raw.get("bindcraft2_row"), dict) else {}
    wanted_sequence = "".join(str(candidate.get("binder_sequence") or native.get("Binder_Sequence") or "").split()).upper()
    matches = []
    if wanted_sequence:
        csv_text = str(refolded_csv or "").lstrip("\ufeff")
        for row in csv.DictReader(io.StringIO(csv_text)):
            sequence = "".join(str(row.get("Binder_Sequence") or "").split()).upper()
            if sequence != wanted_sequence:
                continue
            failed = str(row.get("failed_filters") or "").strip()
            outcome = str(row.get("outcome") or "").strip().casefold()
            matches.append((not failed and outcome in {"", "passed"}, row))
    if not matches:
        design = str(raw.get("bindcraft2_design") or native.get("design") or "").strip()
    else:
        _, matched = next((item for item in matches if item[0]), matches[0])
        design = str(matched.get("design") or "").strip()
    design = PurePosixPath(design).name
    if not design or design in {".", ".."}:
        return None
    if design.endswith("_monomer.cif"):
        return _safe_run_artifact_path(
            f"artifacts/raw/bindcraft2/output/2_Refolded/BinderMonomer/{design}"
        )
    if design.endswith((".cif", ".mmcif", ".pdb")):
        design = PurePosixPath(design).stem
    return _safe_run_artifact_path(
        f"artifacts/raw/bindcraft2/output/2_Refolded/BinderMonomer/{design}_monomer.cif"
    )


def _fetch_remote_artifact_bytes(jid, path, token, state_key, label="saved structure", *, max_bytes=None):
    relative = _safe_run_artifact_path(path)
    if not relative:
        st.warning("The saved structure path is invalid.")
        return None
    command_id = st.session_state.get(state_key)
    if not command_id:
        try:
            operation = _request(
                "/jobs/" + jid + "/actions",
                token,
                {"action": "artifact", "parameters": {"path": relative}},
                method="POST",
            )
            command_id = operation["command_id"]
            st.session_state[state_key] = command_id
        except (ValueError, transport.ClusterUnavailable) as exc:
            st.warning(_artifact_failure_detail(exc, connection_failure=isinstance(exc, transport.ClusterUnavailable)))
            return None
    try:
        status = _request("/commands/" + command_id, token)
        if status["status"] == "failed":
            error = status.get("error") or f"The workstation could not serve this {label}."
            st.warning(f"{_artifact_failure_detail(error)} Requested path: {relative}")
            return None
        if status["status"] != "completed":
            st.info(f"Loading the {label} from the owning workstation…")
            return None
        size = (status.get("response") or {}).get("size_bytes")
        if max_bytes is not None and (not isinstance(size, int) or not 0 <= size <= max_bytes):
            st.info(f"The {label} exceeds the preview limit or its size is unavailable. Use the saved-file controls to download it.")
            return None
        content_key = "cluster-artifact-bytes-" + command_id
        if content_key not in st.session_state:
            st.session_state[content_key] = _request(
                "/commands/" + command_id + "/file", token, raw=True, timeout=60
            )
        return st.session_state[content_key]
    except (ValueError, transport.ClusterUnavailable) as exc:
        st.warning(_artifact_failure_detail(exc, connection_failure=isinstance(exc, transport.ClusterUnavailable)))
        return None


def _fetch_remote_artifact_text(jid, path, token, state_key, label="saved structure"):
    content = _fetch_remote_artifact_bytes(jid, path, token, state_key, label)
    return content.decode("utf-8", errors="replace") if content is not None else None


@st.cache_data(show_spinner=False, ttl=900, max_entries=6)
def _remote_prediction_preview(structure_path, content, sidecars, has_confidence):
    """Render the same model with the selected owner's delivered artifact bytes."""
    from mn_molecular_design_studio.cofolding_results import read_confidence
    from mn_molecular_design_studio.cofolding_results_ui import prediction_viewer_html

    with tempfile.TemporaryDirectory(prefix="studio-peer-prediction-") as scratch:
        root = Path(scratch)
        structure = root / structure_path
        structure.parent.mkdir(parents=True, exist_ok=True)
        structure.write_bytes(content)
        files = []
        for relative, blob in sidecars:
            path = root / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(blob)
            files.append(path)
        confidence = read_confidence(structure, tuple(files)) if has_confidence else None
        return prediction_viewer_html(structure, confidence), confidence


def _selection_origin(row):
    from mn_molecular_design_studio.result_peer import origin
    return origin(row)


def _render_remote_prediction_results(jid, row, data, candidates, user, token):
    import streamlit.components.v1 as components
    from mn_molecular_design_studio import cofolding_results as prediction
    from mn_molecular_design_studio.cofolding_results_ui import render_confidence_plots, select_models

    st.subheader(f"{display_tool_label(data.get('job') or row).removesuffix(' optimized')} predictions")
    if not candidates:
        st.info("No predictions have been saved yet.")
        return

    manifest_available = "prediction_confidence_artifacts" in data
    if not manifest_available:
        st.caption("Reload full results from the owning workstation to refresh model-specific scores and confidence files.")
    labels = data.get("prediction_input_labels") or {}
    if manifest_available:
        candidates = prediction.ranked_candidates(candidates)
    else:
        candidates = [{**item, "metrics": {}} for item in candidates]
    models, model_labels, selected = select_models(
        candidates, key=f"cluster-cofolding-{jid}", input_labels=labels, scores_available=manifest_available,
        peer=_selection_origin(row) if manifest_available else None,
    )
    if selected is None:
        return
    candidate = models[selected]
    st.subheader("Predicted structure")
    st.caption(f"{prediction.complex_label(candidate, input_labels=labels)} · {model_labels[selected]}")
    structure = _candidate_structure_path(candidate, data, prediction=True)
    if structure is None:
        st.info("The selected prediction has no available PDB or mmCIF structure file.")
    elif row.get("availability") != "online":
        st.info("The structure will load when the owning workstation reconnects.")
    else:
        relative, field = structure
        artifact_key = hashlib.sha256(relative.encode()).hexdigest()[:16]
        model_key = f"cluster-cofolding-{jid}-{artifact_key}"
        content = _fetch_remote_artifact_bytes(jid, relative, token, model_key, "predicted structure",
                                               max_bytes=50 * 1024 * 1024)
        if content is not None:
            candidate_id = str(candidate.get("candidate_id") or "")
            if manifest_available and st.button("Analyze selected structure", icon=":material/biotech:", key=f"{model_key}-analyze"):
                from mn_molecular_design_studio.complex_analysis_ui import open_remote_result_complex

                try:
                    open_remote_result_complex(
                        row, candidate, relative, user=user, structure_content=content,
                        source_run_dir=data["job"]["run_dir"], structure_field=field,
                        structure_sha256=hashlib.sha256(content).hexdigest(),
                    )
                except (OSError, ValueError, transport.ClusterUnavailable) as exc:
                    st.warning(str(exc))
            st.download_button("Download predicted structure", content, file_name=Path(relative).name,
                               key=f"{model_key}-download", on_click="ignore")
            has_confidence = (candidate.get("raw_metadata") or {}).get("confidence_available") is not False
            sidecars = []
            files_by_candidate = data.get("prediction_confidence_artifacts") or {}
            load_confidence = manifest_available and has_confidence and st.toggle(
                "Load confidence plots", key=f"{model_key}-confidence",
            )
            remaining = 24 * 1024 * 1024
            if load_confidence:
                for descriptor in files_by_candidate.get(candidate_id, []):
                    path = _safe_run_artifact_path(descriptor.get("path"))
                    size = descriptor.get("size_bytes")
                    if not path or path == relative or not isinstance(size, int) or size <= 0:
                        continue
                    if size > remaining:
                        st.caption(f"{Path(path).name} exceeds the confidence preview limit.")
                        continue
                    remaining -= size
                    identity = hashlib.sha256(path.encode()).hexdigest()[:16]
                    blob = _fetch_remote_artifact_bytes(jid, path, token, f"{model_key}-{identity}",
                                                        "model confidence file", max_bytes=size)
                    if blob is not None:
                        sidecars.append((path, blob))
            try:
                html, confidence = _remote_prediction_preview(relative, content, tuple(sidecars), load_confidence)
                components.html(html, height=660, scrolling=False)
                if load_confidence:
                    render_confidence_plots(confidence)
            except (ImportError, OSError, ValueError, RuntimeError) as exc:
                st.warning(f"Could not build the prediction preview: {exc}")
            if not has_confidence:
                st.caption("This model has no confidence head.")
            from mn_molecular_design_studio.selected_pose_interactions_ui import render_cofolding_interactions

            render_cofolding_interactions(Path(relative).name, lambda: content, candidate,
                                          key=f"{model_key}-interactions")

    st.subheader(f"Model quality · {prediction.complex_label(candidate, input_labels=labels)}")
    table = pd.DataFrame([{"Model": label, **(prediction.model_scores(item) if manifest_available else {})}
                          for label, item in zip(model_labels, models)])
    st.dataframe(table, hide_index=True, use_container_width=True)
    st.download_button("Download metrics CSV", table.to_csv(index=False), file_name=f"{jid}_prediction_metrics.csv",
                       mime="text/csv", key=f"cluster-cofolding-metrics-{jid}", on_click="ignore")


def _render_remote_docking_preview(jid, row, data, token):
    from mn_molecular_design_studio import docking_results

    metadata = data.get("metadata") if isinstance(data.get("metadata"), dict) else {}

    st.subheader("Docked protein–ligand complex")
    score_text = _fetch_remote_artifact_text(
        jid,
        "artifacts/docking_scores.csv",
        token,
        f"cluster-docking-scores-{jid}",
        label="docking score table",
    )
    if score_text is None:
        st.button("Refresh docking scores", key=f"refresh-docking-{jid}")
        return
    try:
        pose_rows = docking_results.pose_rows(io.StringIO(score_text), _safe_run_artifact_path)
    except csv.Error:
        st.warning("The saved docking score table could not be read.")
        return
    if not pose_rows:
        st.info("No docked pose is recorded in the saved score table.")
        return

    saved = data.get("results") if isinstance(data.get("results"), dict) else {}
    result = data.get("result") or saved.get("result")
    from mn_molecular_design_studio.specialist_results_ui import select_pose
    selected = select_pose(pose_rows, result, key=f"cluster-docking-pose-{jid}", peer=_selection_origin(row))
    if selected is None:
        return
    pose_row = pose_rows[selected]
    pose_path = pose_row["_pose_file"]
    pose_text = _fetch_remote_artifact_text(
        jid, pose_path, token, f"cluster-docking-pose-text-{jid}-{selected}", label="docked pose"
    )
    if pose_text is None:
        return
    reason = docking_results.pose_analysis_blocker(row, pose_row)
    if st.button("Analyze this pose", key=f"cluster-analyze-docking-pose-{jid}",
                 disabled=reason is not None, help=reason):
        from mn_molecular_design_studio.results_followup_ui import open_followup
        inputs = {pose_path, "artifacts/input/receptor.pdb", "artifacts/input/target.pdb"}
        manifest = [item for item in row.get("artifacts", []) if isinstance(item, dict)
                    and any(str(item.get("relative_path") or "") == path
                            or str(item.get("relative_path") or "").endswith("/" + path) for path in inputs)]
        source_identity = str(metadata.get("source_job_reference") or
                              f"{metadata.get('task_group') or row['task_group']}:{metadata.get('run_id') or row['run_id']}")
        open_followup("dock", {**row, "cluster_job_id": jid}, {"row_index": pose_row["_score_row_index"],
            "pose_path": pose_path, "compound_id": str(pose_row.get("compound_id") or pose_row.get("compound") or "").strip(),
            "artifacts": manifest, "source_identity": source_identity}, remote=True)

    artifacts = [
        _safe_run_artifact_path(str(item.get("relative_path") or ""))
        for item in row.get("artifacts", [])
        if isinstance(item, dict)
    ]
    artifacts = [path for path in artifacts if path]
    receptor_relative = None
    for suffix in docking_results.RECEPTOR_PATHS:
        receptor_relative = next(
            (suffix for artifact in artifacts if artifact.casefold().endswith("/" + suffix.casefold()) or artifact.casefold() == suffix.casefold()),
            None,
        )
        if receptor_relative:
            break
    receptor_text = None
    if receptor_relative:
        receptor_text = _fetch_remote_artifact_text(
            jid,
            receptor_relative,
            token,
            f"cluster-docking-receptor-text-{jid}",
            label="prepared receptor",
        )
        if receptor_text is None:
            return

    pose_name = Path(pose_path).name
    structures = docking_results.pose_visualizations(
        pose_text,
        pose_name,
        receptor_text,
        Path(receptor_relative).name if receptor_relative else "",
    )
    if pose_name.casefold().endswith(".pdbqt") and receptor_text is None:
        st.warning("The prepared receptor is unavailable, so this preview can show only the ligand pose.")
    from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component
    molstar_custom_component(
        structures,
        key=f"cluster-docking-complex-{jid}-{selected}",
        height=520,
        show_controls=False,
        show_structure_tools=False,
    )
    st.caption(
        f"Pose: `{pose_name}` · "
        + (f"receptor: `{Path(receptor_relative).name}`" if receptor_relative else "protein and ligand from the docked pose file")
    )
    from mn_molecular_design_studio.selected_pose_interactions_ui import render_docking_interactions

    def load_compounds():
        payload = _fetch_remote_artifact_text(
            jid, "artifacts/input/compound_set.json", token, f"cluster-docking-compounds-{jid}",
            label="consumed compound set",
        )
        return json.loads(payload) if payload is not None else None

    render_docking_interactions(
        pose_name, pose_text.encode("utf-8"), Path(receptor_relative).name if receptor_relative else "",
        receptor_text.encode("utf-8") if receptor_text is not None else None,
        str(pose_row.get("compound_id") or pose_row.get("compound") or "").strip(), load_compounds,
        key=f"cluster-docking-interactions-{jid}-{selected}",
    )


def _align_bindcraft2_monomer_to_complex(complex_text, monomer_text, candidate):
    """Fit the binder-alone CIF onto its binder chain in the predicted complex."""
    from Bio.PDB import MMCIFIO, MMCIFParser, Superimposer
    from mn_molecular_design_studio.design_validation import protein_chains, residue_pairs, sequence
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import _mmcif_text_with_default_occupancy

    def parse(text, name):
        prepared = _mmcif_text_with_default_occupancy(str(text))
        return MMCIFParser(QUIET=True).get_structure(name, io.StringIO(prepared))

    complex_structure = parse(complex_text, "bindcraft2_complex")
    monomer_structure = parse(monomer_text, "bindcraft2_binder_monomer")
    complex_chains = protein_chains(complex_structure)
    monomer_chains = protein_chains(monomer_structure)
    expected = str(candidate.get("binder_sequence") or "").replace(" ", "").upper()
    if not expected:
        raise ValueError("The candidate sequence is missing, so its binder chain cannot be matched.")

    def best_chain(chains, preferred=()):
        ordered = [chain for chain in preferred if chain in chains]
        ordered.extend(chain for chain in chains if chain not in ordered)
        scored = []
        for chain in ordered:
            observed = sequence(chains[chain])
            pairs = residue_pairs(expected, observed)
            identity = sum(expected[i] == observed[j] for i, j in pairs) / max(1, len(pairs))
            scored.append((identity, chain, pairs))
        return max(scored, default=(0.0, None, []))

    binder_chains = candidate.get("binder_chains") or []
    complex_identity, complex_chain, _ = best_chain(complex_chains, binder_chains)
    monomer_identity, monomer_chain, _ = best_chain(monomer_chains)
    if complex_chain is None or monomer_chain is None or min(complex_identity, monomer_identity) < 0.5:
        raise ValueError("Could not identify the binder chain in both structures.")
    complex_residues, monomer_residues = complex_chains[complex_chain], monomer_chains[monomer_chain]
    complex_sequence, monomer_sequence = sequence(complex_residues), sequence(monomer_residues)
    pairs = residue_pairs(complex_sequence, monomer_sequence)
    pairs = [(i, j) for i, j in pairs if "CA" in complex_residues[i] and "CA" in monomer_residues[j]]
    if len(pairs) < 3:
        raise ValueError("Fewer than three matching binder C-alpha atoms are available for alignment.")
    fixed = [complex_residues[i]["CA"] for i, _ in pairs]
    moving = [monomer_residues[j]["CA"] for _, j in pairs]
    superimposer = Superimposer()
    superimposer.set_atoms(fixed, moving)
    for atom in monomer_structure.get_atoms():
        atom.transform(*superimposer.rotran)
    output = io.StringIO()
    writer = MMCIFIO()
    writer.set_structure(monomer_structure)
    writer.save(output)
    return output.getvalue(), float(superimposer.rms), len(pairs)


def _candidate_structure_color(candidate, structure_text=""):
    """Use pLDDT colors only when per-atom confidence values are in the PDB."""
    metrics = candidate.get("metrics") if isinstance(candidate, dict) else None
    metrics = metrics if isinstance(metrics, dict) else {}
    has_confidence_metric = any(
        isinstance(metrics.get(key), (int, float))
        for key in ("pred_lddt", "plddt", "mean_plddt")
    )
    if has_confidence_metric:
        factors = []
        for line in str(structure_text).splitlines():
            if line.startswith(("ATOM  ", "HETATM")):
                try:
                    factors.append(float(line[60:66]))
                except ValueError:
                    continue
        if len(factors) > 1 and max(factors) - min(factors) > 0.01:
            return "plddt"
    return "chain-id"


def _cache(user_id, name):
    safe = hashlib.sha256(str(user_id).encode()).hexdigest()[:24]
    return config.home() / (name + "-" + safe + ".json")


_LOG = logging.getLogger(__name__)


def _check_catalog_page(page, expected=None):
    if (not isinstance(page, dict) or not isinstance(page.get("items"), list)
            or type(page.get("total")) is not int or page["total"] < len(page["items"])
            or any(not isinstance(row, dict) for row in page["items"])):
        raise transport.ClusterUnavailable("Invalid job catalog response.")
    if expected is not None and (page["total"] != expected or not page["items"]):
        raise transport.ClusterUnavailable("Job catalog changed during pagination.")


def _check_complete_catalog(page):
    _check_catalog_page(page)
    ids = [row["cluster_job_id"] for row in page["items"] if row.get("cluster_job_id")]
    if (len(page["items"]) != page["total"] or any(not isinstance(key, str) for key in ids)
            or len(set(ids)) != len(ids)):
        raise transport.ClusterUnavailable("Incomplete or overlapping job catalog pages.")


def catalog(user, token, *, include_hidden=False):
    """Replace the per-user offline copy only after receiving a complete listing."""
    path = _cache(user["id"], "catalog-cache-hidden" if include_hidden else "catalog-cache")
    suffix = "&include_hidden=true" if include_hidden else ""
    try:
        page = _request("/jobs?limit=1000" + suffix, token)
        _check_catalog_page(page)
        result = {**page, "items": list(page["items"])}
        while len(result["items"]) < result["total"]:
            page = _request(f"/jobs?limit=1000&offset={len(result['items'])}" + suffix, token)
            _check_catalog_page(page, result["total"])
            result["items"].extend(page["items"])
        _check_complete_catalog(result)
    except (transport.ClusterUnavailable, json.JSONDecodeError, UnicodeDecodeError) as exc:
        _LOG.warning("Could not refresh the job catalog (%s). Checking the offline copy.", type(exc).__name__)
        try:
            saved = json.loads(path.read_text(encoding="utf-8"))
            _check_complete_catalog(saved)
            return saved, True
        except (OSError, ValueError, transport.ClusterUnavailable) as cache_error:
            _LOG.warning("No complete offline job catalog (%s). Showing local jobs.", type(cache_error).__name__)
            return {"items": [], "total": 0}, True
    result["synchronized_at"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    try:
        config.atomic_json(path, result, compact=True)
    except OSError as exc:
        _LOG.warning("Could not save the offline job catalog (%s).", type(exc).__name__)
        result["cache_write_failed"] = True
    return result, False


def _refresh_results_snapshot(user, token, local_search):
    """Load remote and local rows once for Results filtering and display."""
    page, stale = catalog(user, token, include_hidden=True)
    rows = list(page["items"])
    local_page = local_search(limit=1000)
    local = list(local_page["items"])
    while len(local) < local_page["total"]:
        more = local_search(limit=1000, offset=len(local))["items"]
        if not more:
            break
        local.extend(more)
    local_name = config.load()["name"]
    local_id = config.identity()
    known = {(r.get("node_id"), r.get("task_group"), r.get("run_id")): i for i, r in enumerate(rows)}
    for row in local:
        key = (local_id, row["task_group"], row["run_id"])
        item = dict(row, node_id=local_id, node_name=local_name, availability="online", data_state="present")
        item.pop("scheduler_idle_at", None)  # Only the owning agent can attest to an idle queue.
        if _is_bindcraft2_job(item):
            item["progress"] = _row_progress(item)
        if key in known:
            rows[known[key]] = rows[known[key]] | item
            rows[known[key]].pop("migration_target", None)
        else:
            rows.append(item)
    for row in rows:
        if _is_bindcraft2_job(row) and not row.get("progress"):
            row["progress"] = _row_progress(row)
    return {
        "items": rows,
        "stale": stale,
        "synchronized_at": page.get("synchronized_at"),
        "cache_write_failed": page.get("cache_write_failed", False),
        "has_remote_snapshot": bool(page.get("synchronized_at") or page["items"]),
        "user_id": str(user.get("id") or ""),
        "refreshed_at": time.monotonic(),
    }


def _resource_report(node):
    snapshot = node.get("snapshot") if isinstance(node.get("snapshot"), dict) else {}
    resources = snapshot.get("resources") if isinstance(snapshot.get("resources"), dict) else {}
    return snapshot, resources


def _gpu_counts(node):
    _, resources = _resource_report(node)
    detected = resources.get("gpus")
    free = resources.get("free_gpus")
    paused = {str(g) for g in node.get("paused_gpu_ids", [])}
    available = (sum(str(g.get("gpu_id", g.get("index"))) not in paused for g in free if isinstance(g, dict))
                 if isinstance(free, list) else None)
    if isinstance(detected, list):
        if not isinstance(free, list):
            return len(detected), None, None
        return len(detected), available, max(0, len(detected) - len(free))
    if isinstance(free, list):
        return None, available, None
    return None, None, None


def _workstation_issue(node):
    """Explain why a reported free device is outside the current pool."""
    snapshot, _ = _resource_report(node)
    if node.get("disabled"):
        return "Disabled"
    if str(node.get("availability") or "").casefold() != "online":
        return "Offline" if node.get("availability") == "offline" else "Connection unknown"
    if node.get("pool_enabled") is False:
        return "Paused by administrator"
    if node.get("permitted") is False:
        return "Restricted"
    if node.get("access_current") is False:
        return "Syncing access"
    if snapshot.get("scheduler_online") is False:
        return "Scheduler offline"
    if snapshot.get("accept_jobs") is False:
        return "New jobs paused"
    return ""


def _gpu_pool_summary(nodes, *, snapshot_current=True):
    if not snapshot_current:
        return "Cached workstation reports. Current GPU availability is unknown."
    counts = [_gpu_counts(node) for node in nodes if not _workstation_issue(node)]
    if not counts:
        return "No current GPU pool report is available."
    totals = [str(sum(values)) if None not in values else "unknown" for values in zip(*counts)]
    return (f"{len(counts)} of {len(nodes)} workstations in the pool · "
            f"{totals[0]} detected · {totals[1]} available · {totals[2]} allocated GPUs")


def _workstation_rows(nodes):
    rows = []
    for node in nodes:
        snapshot, resources = _resource_report(node)
        issue = _workstation_issue(node)
        detected, available, allocated = _gpu_counts(node)
        rows.append({
            "Workstation": config.display_name(str(node.get("name") or node.get("id") or "Unknown")),
            "Connection": node.get("availability") or "unknown",
            "Activity": _activity(node), "Active Studio jobs": node.get("active_jobs"),
            "Your access": issue or "Allowed",
            "Policy": "Updating" if node.get("access_current") is False else "Current",
            "Scheduler": {True: "Online", False: "Offline"}.get(snapshot.get("scheduler_online"), "Not reported"),
            "Studio revision": str(snapshot.get("code_revision") or "")[:12] or "Not reported",
            "Detected GPUs": detected, "Available GPUs": None if issue else available,
            "Allocated GPUs": None if issue else allocated,
            "Paused GPUs": ", ".join(str(i) for i in node.get("paused_gpu_ids", [])) or "—",
            "Free CPU threads": None if issue else resources.get("cpu_free"),
            "System load (1 min)": resources.get("host_load_1m") if node.get("availability") == "online" else None,
            "Accepts jobs": snapshot.get("accept_jobs"), "Last seen": node.get("last_seen_at"),
        })
    return rows


def _show_revision_notice(nodes):
    revisions = set()
    for node in nodes:
        snapshot, _ = _resource_report(node)
        if not _workstation_issue(node) and snapshot.get("code_revision"):
            revisions.add(str(snapshot["code_revision"]))
    if len(revisions) > 1:
        st.warning("Online workstations report different Studio revisions. Jobs that require a matching revision may wait.")


def _gpu_inventory_rows(nodes, *, snapshot_current=True):
    rows = []
    for node in nodes:
        _, resources = _resource_report(node)
        detected = resources.get("gpus")
        free = resources.get("free_gpus")
        free_known = isinstance(free, list)
        free = free if free_known else []
        devices = detected if isinstance(detected, list) else free
        free_ids = {
            str(gpu.get("gpu_id", gpu.get("index")))
            for gpu in free if isinstance(gpu, dict) and gpu.get("gpu_id", gpu.get("index")) is not None
        }
        issue = _workstation_issue(node)
        is_online = snapshot_current and not issue
        for gpu in devices:
            if not isinstance(gpu, dict):
                continue
            device_id = str(gpu.get("gpu_id") if gpu.get("gpu_id") is not None else gpu.get("index", "—"))
            available = device_id in free_ids
            load = gpu.get("utilization_percent")
            current = snapshot_current and node.get("availability") == "online"
            usage = f"{load:.0f}%" if current and isinstance(load, (int, float)) and 0 <= load <= 100 else "—"
            paused = node.get("pool_enabled") is False or device_id in {str(i) for i in node.get("paused_gpu_ids", [])}
            if paused and snapshot_current:
                if node.get("availability") != "online" or not free_known:
                    state = "Paused · status unknown"
                elif node.get("access_current") is False:
                    state = "Pause pending sync"
                else:
                    state = "Paused · no reservation" if available else "Draining · still allocated"
            elif not free_known:
                state = "Allocation status not reported" if is_online else "Last reported allocation status unavailable"
            elif is_online:
                state = "Available now" if available else "Allocated now"
                if available and usage != "—" and load >= 10:
                    state = "In use · no reservation"
            elif snapshot_current and issue in {"Disabled", "New jobs paused", "Scheduler offline"}:
                state = issue
            else:
                state = "Last reported available" if available else "Last reported allocated"
            rows.append({
                "Workstation": config.display_name(str(node.get("name") or node.get("id") or "Unknown")),
                "Device": device_id,
                "Model": str(gpu.get("name") or gpu.get("model") or "GPU model not reported"),
                "GPU use": usage,
                "Scheduler state": state,
                "Connection": str(node.get("availability") or "unknown").title(),
                "Resource snapshot": str(node.get("last_seen_at") or "Not timestamped"),
            })
    return rows


def _cached_execution_nodes(user_id):
    """Return this user's last workstation snapshot without contacting the coordinator."""
    session_key = f"cluster-nodes-snapshot:{user_id}"
    nodes = st.session_state.get(session_key)
    if isinstance(nodes, list):
        return nodes
    try:
        nodes = json.loads(_cache(user_id, "nodes-cache").read_text())["nodes"]
        if not isinstance(nodes, list):
            nodes = []
    except (OSError, json.JSONDecodeError, KeyError, TypeError):
        nodes = []
    st.session_state[session_key] = nodes
    return nodes


def execution_selector(user, token, *, refresh_nodes=True):
    if not config.enabled():
        return
    st.session_state.pop("cluster-placement", None)
    with st.sidebar:
        _live_pool(str(user["id"]), token, refresh_nodes)


@st.fragment(run_every="15s")
def _live_pool(user_id, token, refresh_nodes):
    session_key = f"cluster-nodes-snapshot:{user_id}"
    checked = session_key + ":checked"
    now = time.monotonic()
    manual = st.button("Refresh workstation list", key="cluster-refresh-nodes")
    # Keep browsing responsive on the first render. A fragment tick will fetch
    # a fresh report even if the user never clicks the refresh button.
    if not refresh_nodes:
        st.session_state.setdefault(checked, now)
    due = now - st.session_state.get(checked, -100) >= 12
    if manual or due:
        st.session_state[checked] = now
        try:
            nodes = _request("/nodes", token, timeout=3)["nodes"]
            if not isinstance(nodes, list):
                raise ValueError("Invalid workstation list")
            st.session_state[session_key] = nodes
            st.session_state[session_key + ":fresh"] = True
            try:
                config.atomic_json(_cache(user_id, "nodes-cache"), {"nodes": nodes})
            except OSError:
                logging.getLogger(__name__).debug("Cannot cache workstation reports", exc_info=True)
        except (transport.ClusterUnavailable, ValueError, KeyError, TypeError):
            st.session_state[session_key + ":fresh"] = False
    snapshot_current = st.session_state.get(session_key + ":fresh", False)
    nodes = [node for node in _cached_execution_nodes(user_id) if isinstance(node, dict)]
    st.caption("Studio assigns jobs automatically · refreshes every 15 s")
    if not nodes:
        st.caption("No saved workstation list yet. Waiting for reports.")
    else:
        eligible = [n for n in nodes if not _workstation_issue(n)]
        idle = sum(_activity(n) == "Idle" for n in eligible)
        busy = sum(_activity(n) == "Busy" for n in eligible)
        label = f"{idle} idle · {busy} busy" if snapshot_current else "Status unavailable"
        with st.expander("Workstations · " + label):
            st.caption(_gpu_pool_summary(nodes, snapshot_current=snapshot_current))
            if snapshot_current:
                _show_revision_notice(nodes)
            for node in nodes:
                snapshot, resource = _resource_report(node)
                name = config.display_name(node.get("name") or node.get("id") or "Unknown")
                status = (_workstation_issue(node) or _activity(node)) if snapshot_current else node.get("availability", "unknown")
                st.write(f"**{name}** · {status}" if snapshot_current else f"**{name}** · Last reported {status.lower()}")
                detected, free, allocated = _gpu_counts(node)
                report = []
                if not snapshot_current or _workstation_issue(node):
                    report.append("Last report")
                report.append(f"{free} free GPUs" if free is not None else "Free GPU count unknown")
                if detected is not None:
                    report.append(f"{detected} detected")
                if allocated is not None:
                    report.append(f"{allocated} allocated")
                if resource.get("cpu_free") is not None:
                    report.append(f"{resource['cpu_free']} free CPU threads")
                if isinstance(resource.get("ram_available_gb"), (int, float)):
                    report.append(f"{resource['ram_available_gb']:.0f} GB RAM available")
                if revision := snapshot.get("code_revision"):
                    report.append(f"Studio {str(revision)[:12]}")
                st.caption(" · ".join(report))
                for gpu_row in _gpu_inventory_rows([node], snapshot_current=snapshot_current):
                    usage = "" if gpu_row["GPU use"] == "—" else f" · {gpu_row['GPU use']} load"
                    st.caption(f"GPU {gpu_row['Device']} · {gpu_row['Model']}{usage} · {gpu_row['Scheduler state']}")


def _status_cards(nodes):
    from html import escape

    if not nodes:
        st.info("No enrolled computers have reported yet. Check Connection on this computer.")
        return
    connected = sum(n.get("availability") == "online" for n in nodes)
    st.markdown(f"**{connected} of {len(nodes)} online** · Updated every 15 seconds")
    st.caption(f"Your account · {_gpu_pool_summary(nodes)}")
    rows = _workstation_rows(nodes)
    for start in range(0, len(nodes), 2):
        for col, node, row in zip(st.columns(2), nodes[start:start + 2], rows[start:start + 2]):
            with col.container(border=True, gap="small"):
                issue = _workstation_issue(node)
                online = node.get("availability") == "online"
                snapshot, resources = _resource_report(node)
                with st.container(horizontal=True, vertical_alignment="center", gap="small"):
                    st.html(f'<strong style="overflow-wrap:anywhere">{escape(row["Workstation"])}</strong>',
                            width="content")
                    st.badge("Online" if online else row["Connection"].title(), color="green" if online else "gray")
                    if online and row["Activity"] in ("Busy", "Idle"):
                        st.badge(row["Activity"], color="blue" if row["Activity"] == "Busy" else "gray")
                if issue and issue != "Offline":
                    st.badge(issue, color="orange")
                if online:
                    jobs = row["Active Studio jobs"]
                    load = f"{jobs} active Studio job{'s' if jobs != 1 else ''}" if jobs is not None else "Job count unknown"
                    st.caption(f"Scheduler · {row['Scheduler'].lower()}　·　{load}")
                else:
                    st.caption("Last seen · " + str(row["Last seen"] or "No report"))
                if not issue:
                    available, total = row["Available GPUs"], row["Detected GPUs"]
                    gpu = "Unknown" if available is None else str(available)
                    if total is not None:
                        gpu += f" of {total}"
                    free, size = row["Free CPU threads"], resources.get("cpu_total")
                    cpu = str(free) if free is not None else "Unknown"
                    if size is not None:
                        cpu += f" of {size}"
                    prefix = "" if snapshot.get("scheduler_online") is True else "Last report · "
                    st.markdown(f"{prefix}**{gpu}** GPUs free · **{cpu}** CPU threads free")
                elif issue == "Restricted":
                    st.caption("Your account cannot submit work here. Check Access & GPUs for group rules.")
                else:
                    st.caption("Current capacity unavailable for new jobs.")
                if node.get("paused_gpu_ids"):
                    st.text("Paused GPU IDs · " + row["Paused GPUs"])
                if node.get("access_current") is False and issue != "Syncing access":
                    st.caption("Access changes pending sync")
                if online and (devices := _gpu_inventory_rows([node])):
                    with st.expander("Device details"):
                        for device in devices:
                            st.text(f"GPU {device['Device']} · {device['Model']}")
                            st.caption(f"{device['Scheduler state']} · GPU use {device['GPU use']}")


@st.fragment(run_every="15s")
def _live_inventory(token):
    try:
        nodes = [n for n in _request("/nodes", token, timeout=4)["nodes"] if isinstance(n, dict)]
    except (transport.ClusterUnavailable, ValueError, KeyError, TypeError) as exc:
        st.warning(f"Live workstation status unavailable. {exc}")
        return
    _show_revision_notice(nodes)
    _status_cards(nodes)
    if not nodes:
        return
    with st.expander("Compare workstation reports and versions"):
        st.caption("Busy indicates active work, reserved capacity, GPU use of at least 10% or a one-minute system "
                   "load of at least 0.8 per CPU thread. Busy computers may still have free slots.")
        st.dataframe(pd.DataFrame(_workstation_rows(nodes)), hide_index=True, width="stretch")
    with st.expander("GPU inventory"):
        st.caption("Available counts exclude reservations and pauses. GPU use also reflects work outside Studio.")
        gpu_rows = _gpu_inventory_rows(nodes)
        if gpu_rows:
            st.dataframe(gpu_rows, hide_index=True, width="stretch")
        else:
            st.info("No GPU inventory has been reported.")


def _access_changes(computers, accounts, groups, members, rules):
    """Compare permissions independently of live capacity, using the scheduler's own rules."""
    from .workstation_access import permits

    def allowed(node, policy):
        if node.get("disabled"):
            return set()
        return {uid for uid in accounts if permits(policy, node["id"], uid)}

    before = {"groups": groups, "rules": {n["id"]: n for n in computers}, "version": 1}
    after = {"groups": members, "rules": rules, "version": 1}
    previous, proposed = set(), set()
    rows = []
    for node in computers:
        old, new = allowed(node, before), allowed(node, after)
        previous.update(old)
        proposed.update(new)
        rule = rules[node["id"]]
        paused = set(node.get("paused_gpu_ids", ()))
        updated = set(rule["paused_gpu_ids"])
        if (old != new or paused != updated or node["enabled"] != rule["enabled"]
                or node["groups"] != rule["groups"]):
            rows.append({"Computer": config.display_name(node["name"]),
                         "Access after saving": "Disabled" if node.get("disabled") else
                         "Paused" if not rule["enabled"] else f"{len(new)} of {len(accounts)} accounts",
                         "Gain access": ", ".join(sorted(accounts[u] for u in new - old)) or "—",
                         "Lose access": ", ".join(sorted(accounts[u] for u in old - new)) or "—",
                         "Pause GPU IDs": ", ".join(map(str, sorted(updated - paused))) or "—",
                         "Resume GPU IDs": ", ".join(map(str, sorted(paused - updated))) or "—"})
    return rows, sorted(accounts[u] for u in previous - proposed)


def _access_editor(user, token):
    st.subheader("Workstation access")
    st.badge("All workstations", color="blue")
    st.caption("Turn off a computer or pause individual GPUs, then save. Running jobs finish. "
               "Unclaimed automatic jobs can use other compatible computers. Work already queued locally, "
               "or tied to specific files or devices, may wait.")
    key = "access-editor:" + str(user["id"])
    if st.session_state.pop(key + ":saved", False):
        st.success("Access saved. Connected computers update at their next heartbeat.")
    if st.button("Reload saved access", key=key + ":reload", icon=":material/refresh:",
                 help="Discard unsaved group and computer edits and reload the account list."):
        st.session_state.pop(key, None)
    if key not in st.session_state:
        try:
            response = _request("/workstation-access", token, timeout=5)
            if not all(field in response for field in ("accounts", "computers", "groups", "revision")):
                raise ValueError("The workstation API needs an update.")
            st.session_state[key] = dict(response, nonce=uuid.uuid4().hex)
        except (transport.ClusterUnavailable, ValueError, TypeError) as exc:
            st.warning(f"Cannot load workstation access. {exc}")
            return
    saved = st.session_state[key]
    prefix = "ws:" + saved["nonce"]
    original_groups = saved["groups"]
    groups = saved.setdefault("draft_groups", original_groups.copy())
    accounts = {u["id"]: u["username"] for u in saved["accounts"] if not u.get("disabled")}
    st.markdown("**User groups**")
    name_col, add_col = st.columns([3, 1], vertical_alignment="bottom")
    new = name_col.text_input("New group name", max_chars=60, placeholder="Students", key=prefix + "new").strip()
    if add_col.button("Add group", key=prefix + "add"):
        if not new or new.casefold() in {name.casefold() for name in groups}:
            st.warning("Enter a unique group name.")
        else:
            groups[new] = []
    members = {}
    for index, (name, ids) in enumerate(groups.items()):
        left, right = st.columns([3, 1], vertical_alignment="bottom")
        members[name] = left.multiselect(
            f"Members of {name}", list(accounts), default=[uid for uid in ids if uid in accounts],
            format_func=accounts.get, key=f"{prefix}:members:{index}")
        # Hidden accounts stay in their groups until explicitly removed or the group is deleted.
        members[name] = members[name] + [uid for uid in ids if uid not in accounts]
        if right.checkbox("Remove group", key=f"{prefix}:remove:{index}"):
            members.pop(name)
    st.markdown("**Computers**")
    st.caption("Group restrictions include administrators. After the first save, newly enrolled PCs stay paused until enabled here.")
    rules = {}
    invalid = False
    for node in saved["computers"]:
        node_id = node["id"]
        label = config.display_name(node["name"])
        with st.container(border=True):
            left, right = st.columns([1, 2], vertical_alignment="center")
            enabled = left.toggle(f"Use {label}", value=node["enabled"], key=prefix + node_id)
            if node.get("disabled"):
                st.caption("Enrollment disabled. Changing group access cannot enable this computer.")
            elif not node.get("synced", True):
                st.caption("Waiting for this computer to receive the last saved rules.")
            selected = node["groups"]
            limited = right.radio(f"Access to {label}", ("All users", "Selected groups"),
                                  index=int(selected is not None), horizontal=True, key=prefix + "limit:" + node_id)
            allowed = None
            if limited == "Selected groups":
                allowed = st.multiselect(f"Groups allowed on {label}", list(members),
                                         default=[g for g in (selected or []) if g in members],
                                         key=prefix + "groups:" + node_id)
                if enabled and not allowed:
                    st.warning("Select a group or pause this computer.")
                    invalid = True
            paused = node.get("paused_gpu_ids", [])
            devices = {d["id"]: d["name"] for d in node.get("devices", [])}
            for slot in paused:
                devices.setdefault(slot, "Last reported")
            if devices:
                paused = st.multiselect(
                    f"Pause GPUs on {label}", sorted(devices), default=paused,
                    format_func=lambda slot, names=devices: f"GPU {slot} · {names[slot]}".rstrip(" ·"),
                    key=prefix + "pause:" + node_id, placeholder="No GPUs paused",
                    help="These GPU indices are set aside for other work. Remove a GPU from this list to resume it. "
                         "Check GPU inventory for pending sync or running allocations before using a device.")
            rules[node_id] = {"enabled": enabled, "groups": allowed, "paused_gpu_ids": sorted(paused)}
            if node.get("excluded_users"):
                rules[node_id]["excluded_users"] = node["excluded_users"]
                st.caption("Individual restrictions apply even with All users. Edit them in People & permissions.")
                st.text("Excluded · " + ", ".join(accounts.get(uid, "Inactive account") for uid in node["excluded_users"]))
    if not rules:
        st.info("Enroll a workstation to configure its access.")
        return
    if not any(r["enabled"] for r in rules.values()):
        st.warning("Saving will pause new work on every computer.")
    from ..settings_ui import pending
    changes, blocked = _access_changes(saved["computers"], accounts, original_groups, members, rules)
    dirty = members != original_groups or bool(changes)
    pending(dirty)
    if dirty:
        st.markdown("**Review before saving**")
        if changes:
            st.dataframe(changes, hide_index=True, width="stretch")
        else:
            st.caption("Group membership changes only. Computer permissions and GPU pauses stay the same.")
        if blocked:
            st.warning("These accounts will lose access to every enrolled computer.")
            st.text(", ".join(blocked))
    if st.button("Save workstation access", type="primary", disabled=invalid or not dirty, key=prefix + "apply"):
        try:
            _request("/workstation-access", token, {"revision": saved["revision"], "groups": members, "rules": rules},
                     method="PUT")
        except (ValueError, transport.ClusterUnavailable) as exc:
            st.error(str(exc))
        else:
            del st.session_state[key]
            st.session_state.pop("people-compute-report", None)
            st.session_state[key + ":saved"] = True
            st.session_state["workstations-target"] = "Access & GPUs"
            st.rerun()


def settings(user, token):
    st.subheader("Workstations")
    current = config.load()
    if user.get("role") != "admin" or user.get("disabled") or user.get("mcp_session"):
        st.write(f"{current['name']} · {current['mode']}")
        st.caption("Molecular Database sharing is enabled." if current.get("share_molecular_database", True)
                   else "Molecular Database sharing is disabled on this workstation.")
        return
    from .scheduler_queue_ui import queue_panel
    connected = current["mode"] != "disabled"
    views = ["Status", "Queues", "Access & GPUs", "Connection"] if connected else ["Queues", "Connection"]
    key = "workstations-tabs"
    editor = "access-editor:" + str(user.get("id", ""))
    if editor + ":reload" not in st.session_state:
        st.session_state.pop(editor, None)
    target = st.session_state.pop("workstations-target", None)
    if target in views:
        st.session_state[key] = target
    elif st.session_state.get(key) not in views:
        st.session_state[key] = views[0]
    tabs = dict(zip(views, st.tabs(views, key=key, on_change="rerun")))
    if connected and tabs["Status"].open:
        with tabs["Status"]:
            _live_inventory(token)
    if tabs["Queues"].open:
        with tabs["Queues"]:
            queue_panel(current)
            _scheduler_connection()
    # Keep open forms mounted across tab changes so checking status never loses edits.
    if connected and (tabs["Access & GPUs"].open or editor in st.session_state):
        with tabs["Access & GPUs"]:
            _access_editor(user, token)
    if tabs["Connection"].open or "cluster-settings-mode" in st.session_state:
        with tabs["Connection"]:
            _connection_settings(current, token)


@st.fragment
def _scheduler_connection():
    from ..engine.workflow_engine.core.central_scheduler import scheduler_status

    st.markdown("**Local scheduler connection**")
    st.caption("Check the scheduler and Studio workers on this computer.")
    if st.button("Check scheduler connection", key="settings-check-scheduler"):
        try:
            scheduler = scheduler_status()
        except (OSError, ValueError, RuntimeError, KeyError, TypeError) as exc:
            st.warning(f"Could not connect to the scheduler. {exc}")
        else:
            st.success(f"Scheduler online · {len(scheduler['workers'])} Studio workers online")
            st.text(scheduler["url"])


def _connection_values(current):
    return {"mode": current["mode"], "name": config.display_name(current["name"]),
            "url": current["coordinator_url"] or "http://127.0.0.1:8766",
            "accept": current["accept_jobs"], "share-molecular-database": current.get("share_molecular_database", True)}


def _reload_connection():
    saved = _connection_values(config.load())
    st.session_state["connection-saved-values"] = saved
    for field, value in saved.items():
        st.session_state["cluster-settings-" + field] = value


def _connection_settings(current, token):
    from ..settings_ui import pending, scope

    scope("This computer", "Local admission and sharing apply here. Group rules apply across workstations.")
    if message := st.session_state.pop("connection-notice", None):
        st.success(message)
    latest = _connection_values(current)
    if "cluster-settings-mode" not in st.session_state:
        st.session_state["connection-saved-values"] = latest
    saved = st.session_state.setdefault("connection-saved-values", latest)
    stale = saved != latest
    if stale:
        st.warning("Local settings changed. Reload to review the latest saved values.")
    modes = ["disabled", "peer", "coordinator", "worker"]
    for field, value in saved.items():
        st.session_state.setdefault("cluster-settings-" + field, value)
    left, right = st.columns(2)
    mode = left.selectbox("Workstation connection", modes,
                          format_func=lambda v: {"disabled": "Standalone", "peer": "Independent workstations",
                                                 "coordinator": "Coordinator (legacy)",
                                                 "worker": "Connected workstation (legacy)"}[v], key="cluster-settings-mode")
    name = right.text_input("Workstation name", key="cluster-settings-name").strip()
    address = saved["url"]
    if mode != "disabled":
        address = st.text_input("Local API address" if mode == "peer" else "Coordinator API address",
                                key="cluster-settings-url").strip()
    accept = st.checkbox("Accept new jobs on this workstation", key="cluster-settings-accept",
                         help="This local switch can also pause admissions. Enabling it never overrides group restrictions.")
    share_database = st.checkbox(
        "Share molecular Database records with trusted peers",
        key="cluster-settings-share-molecular-database",
        help="Replicates collections, molecule entries, linked structure metadata, provenance, and score observations, including Complex Analysis results. Portable structures and analysis files are shared. Original run folders and trajectories stay on the source workstation.",
    )
    connection_changed = mode != saved["mode"] or name != saved["name"] or address != saved["url"]
    dirty = connection_changed or accept != saved["accept"] or share_database != saved["share-molecular-database"]
    pending(dirty)
    if connection_changed:
        st.caption("Changing the connection requires a service restart. Saving here does not restart services.")
    if accept != saved["accept"] and not accept:
        st.caption("New admissions will pause on this computer. Running jobs can finish.")
    if share_database != saved["share-molecular-database"]:
        st.caption("Sharing changes at the next peer sync. Original run folders and trajectories stay on their source computer.")
    save, discard = st.columns([2, 1])
    discard.button("Reload settings" if stale else "Discard edits", on_click=_reload_connection,
                   width="stretch", disabled=not dirty and not stale, key="cluster-settings-discard")
    if mode == "peer" and current["mode"] != "peer":
        st.info("Connect trusted peers with the cluster enable-peers command. Each installation keeps its accounts, scheduler and results available independently.")
    elif mode == "worker" and current["mode"] != "worker":
        st.info("Enroll this workstation on the coordinator, then import its private enrollment file with the cluster join command.")
        st.code("mn-molecular-design-studio cluster join workstation-enrollment.json --coordinator-url " + address, language="bash")
    elif save.button("Save workstation settings", key="cluster-settings-save", disabled=stale or not dirty,
                     width="stretch", type="primary"):
        try:
            if _connection_values(config.load(strict=True)) != saved:
                raise ValueError("Local settings changed. Reload before saving.")
            changes = {"accept_jobs": accept, "share_molecular_database": share_database}
            if connection_changed:
                changes.update(mode=mode, name=name if name != saved["name"] else current["name"],
                               coordinator_url=address)
            config.validated(current | changes)
            if mode == "coordinator" and not current["node_token"]:
                from .store import Store
                enrollment = Store().enroll(name, config.identity())
                changes.update(node_token=enrollment["node_token"], default_placement="auto")
            config.save(changes)
            restart_required = any(changes[key] != current.get(key) for key in changes
                                   if key not in {"share_molecular_database", "accept_jobs"})
            st.session_state["connection-saved-values"] = _connection_values(config.load())
            st.session_state["connection-notice"] = (
                "Workstation settings saved. Start or restart the API and agent services to apply connection changes."
                if restart_required else
                "Settings saved. Local admission updates on the next heartbeat. Database sharing updates on the next peer sync."
            )
            st.session_state["workstations-target"] = "Connection"
            st.rerun()
        except (ValueError, OSError) as exc:
            st.error(str(exc))
    with st.expander("Workstation ID and service setup"):
        st.text("Permanent workstation ID · " + config.identity())
        if mode != "disabled":
            st.code("mn-molecular-design-studio cluster install-services --enable", language="bash")
            st.caption("The background agent publishes resources and accepts work while the browser interface is closed.")
    if current["mode"] == "disabled":
        return
    if current["mode"] == "peer":
        st.caption("Accounts and projects are stored locally and synchronized with trusted workstations. Each machine remains usable when the others are offline.")
        from .replication import Replica
        with Replica().db() as db:
            conflicts = db.execute("SELECT key,error FROM conflicts ORDER BY key").fetchall()
        if conflicts:
            st.warning(f"{len(conflicts)} metadata changes need administrator attention. Existing account and job identities have been preserved.")
            st.dataframe([dict(r) for r in conflicts], hide_index=True)
    if current["mode"] == "coordinator":
        with st.expander("Enroll another workstation"):
            new_name = st.text_input("New workstation name", placeholder="pc004032", key="cluster-enroll-name")
            if st.button("Create enrollment file", key="cluster-enroll-create"):
                try:
                    enrollment = _request("/nodes", token, {"name": new_name}, method="POST")
                    st.session_state["cluster-enrollment"] = enrollment
                except (ValueError, transport.ClusterUnavailable) as exc:
                    st.error(str(exc))
            enrollment = st.session_state.get("cluster-enrollment")
            if enrollment:
                st.download_button("Download private enrollment file", json.dumps(enrollment, indent=2),
                                   file_name=f"studio-{enrollment['node_id']}-enrollment.json", mime="application/json")
                st.caption("This file grants access to one workstation agent. Copy it privately to that workstation.")


def render_runs(user, token, local_search, *, elapsed_label=None, elapsed_since=None, submit=None):
    live_updates = bool(st.session_state.get("cluster-results-live-updates", False))
    has_active_jobs = bool(st.session_state.get("cluster-results-has-active-jobs", False))
    run_every = 2 if st.session_state.get("cluster-results-purge-operations") else (
        15 if live_updates and has_active_jobs else None
    )
    @st.fragment(run_every=run_every)
    def live_results():
        _render_runs_content(
            user, token, local_search, elapsed_label=elapsed_label,
            elapsed_since=elapsed_since, submit=submit,
        )

    live_results()


def _rerun_results_app():
    st.rerun(scope="app")


def _render_run_overview(entries, projects, *, stale, elapsed_label, user, token, submit):
    from mn_molecular_design_studio import results_overview
    from mn_molecular_design_studio.run_listing_ui import overview_pager

    if not entries:
        st.info("No matching runs. Try another status or clear the filters.")
        return
    size = 10
    key = "cluster-results-overview-page"
    page = max(1, min(int(st.session_state.get(key, 1)), (len(entries) + size - 1) // size))
    start = (page - 1) * size
    visible = entries[start:start + size]
    items, identities = [], []
    local_id = config.identity()
    for entry in visible:
        row = entry.get("root") or entry["row"]
        members = entry.get("members") or [row]
        identities.append((entry["kind"], [_results_job_reference(r) for r in members]))
        workstation = config.display_name(row.get("node_name") or "")
        collection = steps = ""
        if entry["kind"] == "campaign":
            units = _grouped_pipeline_roots(members) or members
            _, collection = _campaign_group_status(units)
            nodes = {r["node_id"] for r in members if r.get("node_id")}
            if len(nodes) > 1:
                workstation = f"{len(nodes)} workstations"
        elif entry["kind"] == "pipeline" and len(members) > 1:
            steps = _pipeline_step_count_label(row, members[1:], overview=True)
        files = _campaign_files_label(members, stale=stale and any(r.get("node_id") != local_id for r in members))
        items.append(results_overview.overview_item(
            row, name=config.display_text(entry.get("label") or row.get("campaign_name") or ""),
            project=projects.get(row.get("project_id"), "No project"), tool=display_tool_label(row),
            status=_entry_status(entry), workstation=workstation, files="" if files == "Online" else files,
            steps=steps, collection=collection, matched_tool=entry.get("matched_tool", ""),
        ))
    if choice := results_overview.render(items, identities, key="cluster-results-overview"):
        index, action = choice
        entry = visible[index]
        if entry["kind"] == "campaign":
            _render_results_campaign_batches(entry["members"], elapsed_label, token)
        elif action == "steps":
            _render_results_pipeline_steps(entry["members"], elapsed_label, user, token, submit)
        else:
            row = entry.get("root") or entry["row"]
            _navigate_to_job_details(_job_details_reference(row), final_results=entry["kind"] == "pipeline")
    overview_pager("cluster-results", start, size, len(entries))


def _render_runs_content(user, token, local_search, *, elapsed_label=None, elapsed_since=None, submit=None):
    from collections import Counter
    from mn_molecular_design_studio.run_listing_ui import (
        ACTIVE, active_filters, listing_controls, producer, results_view, status_group,
    )

    if st.session_state.pop("cluster-results-reset-selection", False):
        for key in list(st.session_state):
            if str(key).startswith(("cluster-results-select-", "cluster-results-table-", "cluster-results-pipeline-select-")):
                st.session_state.pop(key, None)
        st.session_state["cluster-results-selected"] = {}
    header = controls_ui.header("results-header")
    controls_ui.title(header, "My Results")
    switch = header.container(width="content")
    actions = controls_ui.actions(header)
    with actions:
        controls_ui.compact(user)
    live_updates = actions.toggle(
        "Live updates",
        key="cluster-results-live-updates",
        help="Refresh the job list every 15 seconds while jobs are active.",
        on_change=_rerun_results_app,
    )
    refresh_requested = controls_ui.refresh("cluster-results-refresh", "workstation results", panel=actions)
    if message := st.session_state.pop("cluster-results-flash", None):
        st.success(message)
    if failures := st.session_state.pop("cluster-results-purge-errors", None):
        for failure in failures:
            st.error(failure)
    purge_operations = list(st.session_state.get("cluster-results-purge-operations") or [])
    purge_poll_finished = False
    if purge_operations:
        remaining_operations = []
        completed_operations = 0
        for operation in purge_operations:
            try:
                result = _request("/commands/" + operation["command_id"], token)
            except (ValueError, transport.ClusterUnavailable) as exc:
                remaining_operations.append(operation)
                st.info(f"Waiting for purge on {operation.get('workstation', 'the owning workstation')}: {exc}")
                continue
            if result.get("status") == "completed":
                completed_operations += 1
            elif result.get("status") == "failed":
                st.error(
                    f"Could not purge {operation.get('name') or 'a selected run'} on "
                    f"{operation.get('workstation', 'its workstation')}: {result.get('error') or 'operation failed'}"
                )
            else:
                remaining_operations.append(operation)
        if remaining_operations:
            st.session_state["cluster-results-purge-operations"] = remaining_operations
            st.info(f"Physically removing {len(remaining_operations)} run folder(s) on the owning workstation(s)…")
        else:
            st.session_state.pop("cluster-results-purge-operations", None)
            purge_poll_finished = True
            st.session_state["cluster-results-force-refresh"] = True
            if completed_operations:
                st.success(f"Physically removed {completed_operations} remote run folder(s) and their automatic Database records.")
    snapshot = st.session_state.get("cluster-results-catalog-snapshot")
    same_user = isinstance(snapshot, dict) and snapshot.get("user_id") == str(user.get("id") or "")
    if not same_user:
        snapshot = None
    refresh_due = bool(
        live_updates
        and snapshot
        and time.monotonic() - float(snapshot.get("refreshed_at") or 0) >= 14.5
    )
    force_refresh = st.session_state.pop("cluster-results-force-refresh", False)
    if refresh_requested or force_refresh or snapshot is None or refresh_due:
        try:
            snapshot = _refresh_results_snapshot(user, token, local_search)
            st.session_state["cluster-results-catalog-snapshot"] = snapshot
        except (OSError, ValueError, transport.ClusterUnavailable, sqlite3.Error) as exc:
            if snapshot is None:
                st.error(f"Could not load jobs: {exc}")
                return
            snapshot = {**snapshot, "stale": True}
            st.session_state["cluster-results-catalog-snapshot"] = snapshot
            st.error(f"Refresh failed. Showing the last loaded jobs. {exc}")
    rows = list(snapshot.get("items") or [])
    stale = bool(snapshot.get("stale"))
    if stale and not snapshot.get("has_remote_snapshot", True):
        st.warning("No complete workstation report is available. Only local jobs are shown.")
    elif stale:
        st.info("The workstation refresh was incomplete. Remote job statuses are from the last successful refresh.")
    history = controls_ui.menu("History", panel=actions, icon="history")
    if synced := snapshot.get("synchronized_at"):
        history.caption("Last complete workstation report · " + str(synced)[:19].replace("T", " ") + " UTC")
    if snapshot.get("cache_write_failed"):
        st.warning("The current job list could not be saved for offline use.")
    show_removed = history.toggle("Show removed jobs", key="cluster-results-show-removed")
    old_has_active = bool(st.session_state.get("cluster-results-has-active-jobs", False))
    if stale:
        rows = [{k: v for k, v in row.items() if k != "scheduler_idle_at"} if "scheduler_idle_at" in row else row
                for row in rows]
    has_active_jobs = any(str(row.get("status") or "").casefold() in ACTIVE
                          and not result_history.unconfirmed(row) and (show_removed or not row.get("hidden"))
                          for row in rows)
    st.session_state["cluster-results-has-active-jobs"] = has_active_jobs
    if purge_poll_finished or (live_updates and old_has_active != has_active_jobs):
        st.rerun(scope="app")
    if live_updates and not has_active_jobs:
        st.caption("No active jobs to track. Refresh manually to check for new jobs.")
    if snapshot:
        age_seconds = max(0, int(time.monotonic() - float(snapshot.get("refreshed_at") or time.monotonic())))
        age_label = "just now" if age_seconds < 5 else f"{age_seconds}s ago" if age_seconds < 60 else f"{age_seconds // 60}m ago"
        history.caption(f"Job list refreshed {age_label}.")
    status_options = sorted({str(r.get("status") or "unknown").replace("_", " ").title() for r in rows}, key=str.casefold)
    with history:
        record_kind, record_rows = result_history_ui.choose_records(rows, show_removed)
    uncertain = sum(1 for row in rows if (show_removed or not row.get("hidden")) and result_history.unconfirmed(row))
    if uncertain and record_kind == "Current":
        st.caption(f"History → Unconfirmed · {uncertain:,} older records have no confirmed live job.")
    history_view = record_kind != "Current"
    targets = result_history.replacements(rows) if history_view and not stale else {}
    group_pipeline_runs = not history_view
    group_campaign_batches = not history_view
    view = "Table"
    if history_view:
        switch.subheader(record_kind + " jobs")
    else:
        view = results_view(switch, "cluster-results")
    if show_removed:
        st.caption("Includes removed jobs. Change this in History.")
    names = {r.get("node_id"): config.display_name(r.get("node_name") or "Not assigned") for r in rows if r.get("node_id")}
    tools = sorted({str(r.get("tool") or r.get("job_type") or "Unknown") for r in rows})
    query, project_col, filters, selected_tools, statuses, machine, sort_by, producers = listing_controls(
        "cluster-results", status_options, tools, {producer(r) for r in rows}, machines=names,
    )
    group = "All" if history_view else st.session_state.get("cluster-results-group", "All")
    from mn_molecular_design_studio.workspace import load_organization
    project_records = [p for p in load_organization().get("projects", []) if isinstance(p, dict) and p.get("id")]
    known_project_ids = {str(p["id"]) for p in project_records}
    for row in rows:
        project_id = str(row.get("project_id") or "")
        if project_id and project_id not in known_project_ids:
            project_records.append({"id": project_id, "name": f"Project {project_id[:8]}"})
            known_project_ids.add(project_id)
    project_names = {str(p["id"]): str(p.get("name") or "Unnamed project") for p in project_records}
    project_activity = {}
    for row in rows:
        project_id = str(row.get("project_id") or "")
        updated_at = str(row.get("updated_at") or row.get("completed_at") or row.get("created_at") or "")
        if project_id and updated_at > project_activity.get(project_id, ""):
            project_activity[project_id] = updated_at
    project_order = filters.selectbox(
        "Project order",
        ["modified_desc", "created_desc", "name_asc"],
        format_func=lambda value: {
            "modified_desc": "Last modified (newest first)",
            "created_desc": "Created (newest first)",
            "name_asc": "Name (A–Z)",
        }[value],
        key="cluster-results-project-order", persist_state="session",
        help="Last modified is based on the newest updated job in each project; projects without jobs fall back to their creation date.",
    )
    if project_order == "name_asc":
        project_records.sort(key=lambda p: (str(p.get("name") or "").casefold(), str(p.get("id") or "")))
    elif project_order == "created_desc":
        project_records.sort(key=lambda p: (str(p.get("name") or "").casefold(), str(p.get("id") or "")))
        project_records.sort(key=lambda p: str(p.get("created_at") or ""), reverse=True)
    else:
        project_records.sort(key=lambda p: (str(p.get("name") or "").casefold(), str(p.get("id") or "")))
        project_records.sort(
            key=lambda p: max(
                str(p.get("updated_at") or ""),
                project_activity.get(str(p.get("id") or ""), ""),
                str(p.get("created_at") or ""),
            ),
            reverse=True,
        )
    project_options = ["", *[str(p["id"]) for p in project_records]]
    if st.session_state.get("cluster-results-project", "") not in project_options:
        st.session_state["cluster-results-project"] = ""
    project = project_col.selectbox(
        "Project",
        project_options,
        format_func=lambda value: project_names.get(value, "All projects"),
        key="cluster-results-project", label_visibility="collapsed",
        persist_state="session",
    )
    if history_view:
        active_filters("cluster-results", query, project, selected_tools, statuses, names.get(machine))
    filters_key = (query, machine, project, tuple(sorted(statuses)), tuple(sorted(selected_tools)), group,
                   producers, sort_by, show_removed, record_kind)
    if st.session_state.get("cluster-results-filter-state") != filters_key:
        st.session_state["cluster-results-filter-state"] = filters_key
        st.session_state["cluster-results-page"] = 1
        st.session_state["cluster-results-history-page"] = 1
        st.session_state["cluster-results-overview-page"] = 1
        st.session_state["cluster-results-selected"] = {}
        st.session_state.pop("cluster-results-pending-remove-and-purge", None)
    rows = record_rows
    pipeline_groups, row_to_group = _visual_pipeline_groups(rows) if group_pipeline_runs else ({}, {})
    campaign_groups, row_to_campaign, campaign_labels = _logical_run_groups(
        rows, excluded_references=row_to_group,
    ) if group_campaign_batches else ({}, {}, {})

    def matches_run_search(row):
        group_label = campaign_labels.get(row_to_campaign.get(_results_job_reference(row)), "")
        values = [group_label, *(str(row.get(k) or "") for k in ("campaign_name", "pipeline_name", "run_id", "tool", "job_code"))]
        if history_view and (target := result_history.replacement(row, targets)):
            values.extend(str(target.get(key) or "") for key in ("campaign_name", "run_id"))
        values.append(display_tool_label(row))
        text = " ".join(values)
        return query in (text + " " + config.display_text(text)).casefold()

    scope_rows = [r for r in rows if (show_removed or not r.get("hidden"))
                  and (not machine or r.get("node_id") == machine)
                  and (not project or r.get("project_id") == project)]
    chosen = [r for r in scope_rows
              if (not statuses or str(r.get("status") or "unknown").replace("_", " ").title() in statuses)
              and (producers is None or producer(r) in producers)
              and (not selected_tools or (r.get("tool") or r.get("job_type") or "Unknown") in selected_tools)
              and (not query or matches_run_search(r))]
    page_sort_key = "cluster-results-last-sort"
    if st.session_state.get(page_sort_key) != sort_by:
        st.session_state[page_sort_key] = sort_by
        st.session_state["cluster-results-page"] = 1
    if sort_by == "name_asc":
        chosen.sort(
            key=lambda r: (
                str(r.get("campaign_name") or r.get("tool") or r.get("job_type") or "Job").casefold(),
                str(r.get("created_at") or ""),
            )
        )
    elif sort_by == "status_asc":
        chosen.sort(
            key=lambda r: (
                str(r.get("status") or "unknown").replace("_", " ").casefold(),
                str(r.get("created_at") or ""),
            )
        )
    elif sort_by == "active_desc":
        finished_statuses = {"completed", "succeeded", "failed", "cancelled", "canceled"}
        active_rows = [r for r in chosen if str(r.get("status") or "unknown").casefold() not in finished_statuses]
        finished_rows = [r for r in chosen if str(r.get("status") or "unknown").casefold() in finished_statuses]
        def newest_key(row):
            return str(row.get("updated_at") or row.get("completed_at") or row.get("created_at") or "")

        active_rows.sort(key=newest_key, reverse=True)
        finished_rows.sort(key=newest_key, reverse=True)
        chosen = active_rows + finished_rows
    else:
        finished_statuses = {"completed", "succeeded", "failed", "cancelled", "canceled"}
        chosen.sort(
            key=lambda r: (
                str(r.get("status") or "unknown").casefold() in finished_statuses,
                str(r.get("completed_at") or r.get("updated_at") or r.get("created_at") or ""),
                str(r.get("created_at") or ""),
            ),
            reverse=True,
        )
    if history_view:
        st.session_state["cluster-results-selected"] = {}

        def open_history_job(original, expected=None):
            # Recheck both identities and the viewer's access after a cached
            # display. Use normal job navigation, never a path from the index.
            try:
                fresh = _refresh_results_snapshot(user, token, local_search)
            except (OSError, ValueError, transport.ClusterUnavailable, sqlite3.Error):
                st.warning("Could not verify access to this job. Refresh and try again.")
                return
            st.session_state["cluster-results-catalog-snapshot"] = fresh
            original_id = result_history.identity(original)
            source = next((job for job in fresh["items"] if result_history.identity(job) == original_id), None)
            if expected is None:
                if (fresh["stale"] or not source or (source.get("hidden") and not show_removed)
                        or source.get("availability") != "online" or source.get("data_state") != "present"):
                    st.warning("The record is no longer available. Refresh the job list.")
                    return
                _navigate_to_job_details(_job_details_reference(source))
                return
            target = result_history.replacement(source, result_history.replacements(fresh["items"])) if source else None
            if (fresh["stale"] or not target or (source.get("hidden") and not show_removed)
                    or result_history.identity(target) != result_history.identity(expected)):
                st.warning("The replacement is no longer available. Refresh the job list.")
                return
            _navigate_to_job_details(_job_details_reference(target))

        def save_label(row, label, expected):
            from urllib.parse import quote

            _request("/jobs/" + quote(row["cluster_job_id"], safe="") + "/history-label", token, {
                "identity": result_history.identity(row), "label": label, "expected": expected,
            }, method="PUT")

        result_history_ui.render_records(record_kind, chosen, project_names, targets, user, stale,
                                         open_history_job, save_label)
        return
    selected_jobs = st.session_state.setdefault("cluster-results-selected", {})
    row_by_ref = {_results_job_reference(row): row for row in rows}
    for reference in list(selected_jobs):
        if reference in row_by_ref:
            selected_jobs[reference] = row_by_ref[reference]
        else:
            selected_jobs.pop(reference, None)

    if group_pipeline_runs:
        for root_ref, members in pipeline_groups.items():
            if root_ref in selected_jobs:
                selected_jobs.update((_results_job_reference(member), member) for member in members)
    matched = {_results_job_reference(row) for row in chosen}
    display_entries = []
    seen_groups = set()
    seen_campaigns = set()
    for row in chosen:
        reference = _results_job_reference(row)
        group_ref = row_to_group.get(reference) if group_pipeline_runs else None
        if group_ref:
            if group_ref in seen_groups:
                continue
            seen_groups.add(group_ref)
            members = pipeline_groups[group_ref]
            display_entries.append({
                "kind": "pipeline",
                "matched_tool": display_tool_label(row) if group_ref not in matched else "",
                "root": members[0],
                "members": members,
            })
        else:
            campaign_ref = row_to_campaign.get(reference) if group_campaign_batches else None
            if campaign_ref:
                if campaign_ref in seen_campaigns:
                    continue
                seen_campaigns.add(campaign_ref)
                members = campaign_groups[campaign_ref]
                display_entries.append({
                    "kind": "campaign",
                    "root": members[0],
                    "members": members,
                    "label": campaign_labels[campaign_ref],
                })
            else:
                display_entries.append({"kind": "job", "row": row})

    active_filters("cluster-results", query, project, selected_tools, statuses, names.get(machine),
                   counts=Counter(_entry_status(entry) for entry in display_entries))
    if group != "All":
        display_entries = [entry for entry in display_entries if status_group(_entry_status(entry)) == group]

    if not rows and not stale and not (query or selected_tools or statuses or machine or producers) and group == "All":
        from mn_molecular_design_studio.getting_started_ui import empty_results
        empty_results()
        return
    if view == "Calendar":
        from mn_molecular_design_studio.results_calendar_ui import render_results_calendar

        calendar_runs, targets = [], {}
        for entry in display_entries:
            row = entry.get("root") or entry["row"]
            reference = _results_job_reference(row)
            status = str(row.get("status") or "unknown").replace("_", " ").title()
            if entry["kind"] == "campaign":
                targets[reference] = entry["members"]
                status, _ = _campaign_group_status(_grouped_pipeline_roots(entry["members"]) or entry["members"])
            else:
                targets[reference] = _job_details_reference(row)
            calendar_runs.append({
                "reference": reference, "created_at": row.get("created_at"), "status": status,
                "name": config.display_text(entry.get("label") or row.get("campaign_name") or row.get("tool") or "Run"),
                "project": project_names.get(row.get("project_id"), ""),
            })
        selected = render_results_calendar(calendar_runs, key="cluster-results-calendar")
        if target := targets.get(selected):
            if isinstance(target, list):
                _render_results_campaign_batches(target, elapsed_label, token)
            else:
                _navigate_to_job_details(target)
        return

    if view == "Overview":
        _render_run_overview(display_entries, project_names, stale=stale, elapsed_label=elapsed_label,
                             user=user, token=token, submit=submit)
        return

    grouped_count = sum(entry["kind"] == "pipeline" for entry in display_entries)
    caption = f"{len(display_entries)} Runs · Execution status and file availability are tracked separately."
    if grouped_count:
        caption += f" {grouped_count} pipeline run{'s' if grouped_count != 1 else ''} grouped."
    campaign_count = sum(entry["kind"] == "campaign" for entry in display_entries)
    if campaign_count:
        caption += f" {campaign_count} result collection{'s' if campaign_count != 1 else ''}."
    if statuses or machine or query or selected_tools or producers:
        caption += " A matching job includes its whole run. Counts show the run status."
    summary, download = st.columns([3, 1], vertical_alignment="center")
    summary.caption(caption)
    if display_entries:
        download.download_button("Run summary CSV", lambda: _run_summary_csv(display_entries, project_names, stale=stale),
                                 file_name="run-summary.csv", mime="text/csv", key="cluster-results-summary-csv",
                                 on_click="ignore", help="Download all matching runs across pages, including job references.")
    page_size_col, page_col, range_col = st.columns([0.24, 0.24, 0.52], vertical_alignment="bottom")
    page_size = page_size_col.selectbox("Entries per page", [25, 50, 100], index=1, key="cluster-results-page-size")
    page_size_key = "cluster-results-page-size-last"
    if st.session_state.get(page_size_key) != page_size:
        st.session_state[page_size_key] = page_size
        st.session_state["cluster-results-page"] = 1
    pages = max(1, (len(display_entries) + page_size - 1) // page_size)
    page_key = "cluster-results-page"
    if st.session_state.get(page_key, 1) > pages:
        st.session_state[page_key] = pages
    selected_page = int(page_col.number_input("Page", min_value=1, max_value=pages, value=1, step=1, key=page_key))
    first_index = (selected_page - 1) * page_size
    last_index = min(first_index + page_size, len(display_entries))
    range_col.caption(f"{first_index + 1 if display_entries else 0}–{last_index} of {len(display_entries)}")
    page_entries = display_entries[first_index:last_index]

    if not page_entries:
        st.info("No jobs match your search and filters.")
    else:
        entry_worker_details = []
        for entry in page_entries:
            row = entry["root"] if entry["kind"] in {"pipeline", "campaign"} else entry["row"]
            members = entry["members"] if entry["kind"] in {"pipeline", "campaign"} else [row]
            entry_worker_details.append(_library_worker_details(row, members))
        show_computers = any(entry_worker_details)
        table_rows = []
        entry_members = []
        entry_pipeline_refs = []
        entry_view_refs = []
        entry_result_refs = []
        for entry_index, entry in enumerate(page_entries):
            is_pipeline = entry["kind"] == "pipeline"
            is_campaign = entry["kind"] == "campaign"
            row = entry["root"] if is_pipeline or is_campaign else entry["row"]
            ref = _results_job_reference(row)
            members = entry["members"] if is_pipeline or is_campaign else [row]
            grouped_pipelines = _grouped_pipeline_roots(members) if is_campaign else []
            execution_label = f"{len(grouped_pipelines)} pipelines" if grouped_pipelines else f"{len(members)} jobs"
            entry_members.append(members)
            entry_pipeline_refs.append(ref if is_pipeline else {"kind": "campaign", "members": members} if is_campaign else None)
            entry_view_refs.append({"kind": "campaign", "members": members} if is_campaign else _job_details_reference(row))
            entry_result_refs.append(
                {"kind": "campaign", "members": members} if is_campaign else
                {"reference": _job_details_reference(row)} if is_pipeline else None
            )
            worker_details = entry_worker_details[entry_index]
            availability = "Last known" if stale and row.get("node_id") != config.identity() else str(row.get("availability", "pending")).title()
            if row.get("last_seen_at"):
                availability += " · " + str(row["last_seen_at"])
            table_row = {
                "_reference": ref,
                "Select": all(_results_job_reference(member) in selected_jobs for member in members),
                "Job": config.display_text(entry.get("label") if is_campaign else row.get("campaign_name") or row.get("tool") or "Job"),
                "View": "View",
            }
            if group_pipeline_runs or group_campaign_batches:
                table_row["Results"] = (
                    "Results" if is_campaign else
                    ("Final results" if str(row.get("status") or "").casefold() in {"completed", "succeeded"}
                     else "Results so far") if is_pipeline else None
                )
            if show_computers:
                table_row["Computers"] = f"{len(worker_details['workers'])} computers" if worker_details else None
            if group_pipeline_runs:
                children = members[1:] if is_pipeline else []
                table_row["Steps"] = (
                    _pipeline_step_count_label(row, children) if is_pipeline else
                    execution_label if is_campaign else None
                )
            table_row.update({
                "Project": project_names.get(row.get("project_id"), "Project"),
                "Tool": display_tool_label(row),
            })
            if not group_pipeline_runs:
                table_row["Pipeline"] = config.display_text(str(row.get("pipeline_name") or "").strip() or "—")
            if is_campaign:
                campaign_status, campaign_progress = _campaign_group_status(grouped_pipelines or members)
                table_row["Status"] = campaign_status
                table_row["Elapsed"] = _campaign_wall_elapsed(members)
                latest_update = max(
                    (str(member.get("updated_at") or member.get("completed_at") or member.get("created_at") or "")
                     for member in members), default="",
                )
                table_row["Updated"] = elapsed_since({"updated_at": latest_update}) if elapsed_since else latest_update
                computer_count = len({member.get("node_id") for member in members if member.get("node_id")})
                table_row["Workstation"] = f"{computer_count} computers" if computer_count else "Not assigned"
                table_row["Progress"] = campaign_progress
            else:
                table_row.update({
                "Code": str(row.get("job_code") or ""),
                "Status": display_status(row),
                "Elapsed": elapsed_label(row) if elapsed_label else "—",
                "Updated": elapsed_since(row) if elapsed_since else "",
                "Workstation": config.display_name(row.get("node_name") or "Not assigned"),
                "Files": availability,
                "Progress": _progress_summary(row.get("progress")),
                })
            if is_campaign:
                table_row["Files"] = _campaign_files_label(
                    members, stale=stale and any(member.get("node_id") != config.identity() for member in members),
                )
                table_row["Code"] = execution_label
            table_rows.append(table_row)
        table = pd.DataFrame(table_rows).set_index("_reference")
        table_key = "cluster-results-table-" + hashlib.sha1(
            repr((query, machine, project, tuple(sorted(statuses)), sort_by, show_removed,
                  group_pipeline_runs, group_campaign_batches, selected_page, page_size,
                  tuple(table.index), tuple(table.columns),
                  tuple(sorted(selected_jobs)))).encode("utf-8")
        ).hexdigest()[:12]
        column_config = {
            "Select": st.column_config.CheckboxColumn(
                "Select", width="small",
                help="Selecting a pipeline includes its parent run and every tool-call job. Finish or cancel jobs before purging them.",
            ),
            "Job": st.column_config.TextColumn("Run", width="large"),
            "View": st.column_config.ButtonColumn(
                "View", width="small", type="tertiary", key=table_key + "-view",
                on_click=_request_results_job_view,
                args=(table_key + "-view", entry_view_refs),
            ),
            "Project": st.column_config.TextColumn("Project", width="medium"),
            "Tool": st.column_config.TextColumn("Tool", width="medium"),
            "Pipeline": st.column_config.TextColumn("Pipeline", width="medium"),
            "Code": st.column_config.TextColumn("#", width="small"),
            "Status": st.column_config.TextColumn("Status", width="small"),
            "Elapsed": st.column_config.TextColumn(
                "Elapsed", width="small",
                help="Grouped Runs show wall time from the earliest job start to the latest finish. Parallel job durations are not added together.",
            ),
            "Updated": st.column_config.TextColumn("Updated", width="medium"),
            "Workstation": st.column_config.TextColumn("Workstation", width="medium"),
            "Files": st.column_config.TextColumn("Files", width="medium"),
            "Progress": st.column_config.TextColumn("Progress", width="large"),
        }
        if show_computers:
            worker_click_key = table_key + "-computers"
            column_config["Computers"] = st.column_config.ButtonColumn(
                "Computers", width="small", type="tertiary",
                help="Open the distributed worker computers and inspect each computer's processing steps.",
                key=worker_click_key,
                on_click=_request_results_worker_details,
                args=(worker_click_key, entry_worker_details),
            )
        if group_pipeline_runs or group_campaign_batches:
            results_key = table_key + "-results"
            column_config["Results"] = st.column_config.ButtonColumn("Results", width=120, type="tertiary",
                help="Open the Run's result outputs, measurements and structures.", key=results_key,
                on_click=_request_results_pipeline_results, args=(results_key, entry_result_refs))
        if group_pipeline_runs:
            click_key = table_key + "-steps"
            column_config["Steps"] = st.column_config.ButtonColumn(
                "Steps", width=120, type="tertiary",
                help="Open pipeline iterations, then drill into their batch and neural-network jobs. Includes jobs on every computer.",
                key=click_key,
                on_click=_request_results_pipeline_steps,
                args=(click_key, entry_pipeline_refs),
            )
        styled_table = table.style.map(
            lambda _: "color: #2f6fba; font-weight: 600;",
            subset=[column for column in ("View", "Results", "Computers", "Steps") if column in table.columns],
        )
        st.data_editor(
            styled_table,
            key=table_key,
            hide_index=True,
            num_rows="fixed",
            disabled=[column for column in table.columns if column not in {"Select", "Steps", "View", "Results", "Computers"}],
            column_config=column_config,
            on_change=_update_results_table_selection,
            args=(table_key, entry_members),
            width="stretch",
            row_height=36,
            height=min(680, len(table_rows) * 36 + 42),
        )
    details_reference = st.session_state.pop("cluster-results-pipeline-details-request", None)
    if details_reference in pipeline_groups:
        _render_results_pipeline_steps(
            pipeline_groups[details_reference], elapsed_label, user, token, submit,
            iteration=st.session_state.pop("cluster-results-pipeline-iteration-request", None),
        )
    campaign_details = st.session_state.pop("cluster-results-campaign-details-request", None)
    if campaign_details:
        _render_results_campaign_batches(campaign_details, elapsed_label, token)
    worker_details_request = st.session_state.pop("cluster-results-library-workers-request", None)
    if worker_details_request:
        _render_library_worker_details(worker_details_request)
    st.session_state["cluster-results-selected"] = selected_jobs
    selected_rows = list(selected_jobs.values())
    if selected_rows:
        st.caption(f"{len(selected_rows)} job{'s' if len(selected_rows) != 1 else ''} selected")
        if show_removed:
            available_to_restore = [row for row in selected_rows if row.get("hidden")]
            if available_to_restore and st.button("Restore selected jobs", key="cluster-results-restore-selected"):
                failures = []
                restored = 0
                for row in available_to_restore:
                    try:
                        jid = str(row.get("cluster_job_id") or "")
                        if jid:
                            _request("/jobs/" + jid + "/actions", token, {"action": "restore"}, method="POST")
                        elif row.get("node_id") == config.identity() and row.get("task_group") and row.get("run_id"):
                            from mn_molecular_design_studio.auth import can_access_job
                            from mn_molecular_design_studio.job_catalog import set_job_hidden, get_job_access_record
                            access_record = get_job_access_record(str(row["task_group"]), str(row["run_id"]))
                            if not can_access_job(user, access_record):
                                raise PermissionError("Job not found.")
                            set_job_hidden(str(row["task_group"]), str(row["run_id"]), False)
                        else:
                            raise ValueError("This job cannot be updated while its workstation is unavailable.")
                        restored += 1
                    except (ValueError, PermissionError, transport.ClusterUnavailable) as exc:
                        failures.append(str(exc))
                st.session_state["cluster-results-selected"] = {}
                st.session_state["cluster-results-reset-selection"] = True
                st.session_state["cluster-results-force-refresh"] = True
                if restored:
                    st.session_state["cluster-results-flash"] = f"Restored {restored} job{'s' if restored != 1 else ''}."
                for failure in failures:
                    st.error(failure)
                st.rerun()
        else:
            pending_key = "cluster-results-pending-remove-and-purge"
            active_selected = any(
                str(row.get("status") or "unknown").casefold() not in _RESULTS_TERMINAL_STATUSES
                for row in selected_rows
            )
            pending = st.session_state.get(pending_key)
            if pending and (active_selected or {_results_job_reference(row) for row in pending} != set(selected_jobs)):
                st.session_state.pop(pending_key, None)
            if active_selected:
                st.info("Finish or cancel the selected jobs before removing them. A pipeline selection includes all its steps.")
            if st.button("Remove and purge selected", key="cluster-results-remove-and-purge-request", disabled=active_selected):
                pending_rows = [dict(row) for row in selected_rows]
                pending_rows.sort(key=_is_visual_pipeline_row)
                st.session_state[pending_key] = pending_rows
            pending = st.session_state.get(pending_key)
            if pending:
                st.warning("Confirming permanently deletes each selected finished run folder from its workstation's Results directory and removes its automatic Database records. Queued or running jobs cannot be purged. Molecules explicitly saved to user collections are kept. Remote runs are deleted when their workstation receives the request.")
                confirm, cancel = st.columns(2)
                if confirm.button("Confirm removal and purge", type="primary", key="cluster-results-remove-and-purge-confirm"):
                    removed_sources = removed_members = succeeded = 0
                    queued_operations = []
                    failures = []
                    for row in pending:
                        try:
                            jid = str(row.get("cluster_job_id") or "")
                            if jid:
                                result = _request("/jobs/" + jid + "/purge", token, method="DELETE")
                                if result.get("status") == "purge_queued":
                                    queued_operations.append({
                                        "command_id": result["command_id"],
                                        "workstation": config.display_name(row.get("node_name") or result.get("node_id")),
                                        "name": row.get("campaign_name") or row.get("run_id") or jid,
                                    })
                                else:
                                    database = result.get("database") or {}
                                    removed_sources += int(database.get("removed_sources", 0))
                                    removed_members += int(database.get("removed_members", 0))
                                    succeeded += 1
                            elif row.get("node_id") == config.identity() and row.get("task_group") and row.get("run_id"):
                                from mn_molecular_design_studio.auth import can_access_job
                                from mn_molecular_design_studio.job_catalog import get_job_access_record, reconcile
                                from mn_molecular_design_studio.molecular_database_results import remove_run_records
                                from mn_molecular_design_studio.engine.workflow_engine.core.jobs import delete_job_run, runs_root
                                access_record = get_job_access_record(str(row["task_group"]), str(row["run_id"]))
                                if not can_access_job(user, access_record):
                                    raise PermissionError("Job not found.")
                                if str(row.get("status") or "").casefold() not in {"completed", "succeeded", "cancelled", "failed"}:
                                    raise ValueError("Only finished jobs can be permanently removed.")
                                result = remove_run_records(
                                    row["task_group"], row["run_id"], user,
                                    owner_id=row.get("owner_id"), project_id=row.get("project_id"),
                                )
                                removed_sources += result["removed_sources"]
                                removed_members += result["removed_members"]
                                try:
                                    delete_job_run(row["task_group"], row["run_id"])
                                except FileNotFoundError:
                                    pass
                                reconcile(runs_root())
                                succeeded += 1
                            else:
                                raise ValueError("This job cannot be updated while its workstation is unavailable.")
                        except (ValueError, PermissionError, OSError, sqlite3.Error, transport.ClusterUnavailable) as exc:
                            failures.append(f"{row.get('campaign_name') or row.get('run_id') or 'Selected job'}: {exc}")
                    st.session_state.pop(pending_key, None)
                    st.session_state["cluster-results-selected"] = {}
                    st.session_state["cluster-results-reset-selection"] = True
                    st.session_state["cluster-results-force-refresh"] = True
                    if queued_operations:
                        st.session_state["cluster-results-purge-operations"] = queued_operations
                    messages = []
                    if succeeded:
                        messages.append(
                            f"Physically removed {succeeded} run folder{'s' if succeeded != 1 else ''} "
                            f"and their automatic Database records "
                            f"({removed_sources} source links, {removed_members} run records)."
                        )
                    if queued_operations:
                        messages.append(
                            f"Queued physical deletion of {len(queued_operations)} run folder"
                            f"{'s' if len(queued_operations) != 1 else ''} on the owning workstation(s)."
                        )
                    if messages:
                        st.session_state["cluster-results-flash"] = " ".join(messages)
                    if failures:
                        st.session_state["cluster-results-purge-errors"] = failures
                    st.rerun()
                if cancel.button("Cancel", key="cluster-results-remove-and-purge-cancel"):
                    st.session_state.pop(pending_key, None)
                    st.rerun()
        clear_col, _ = st.columns([1, 4])
        if clear_col.button("Clear selection", key="cluster-results-clear-selection"):
            st.session_state["cluster-results-selected"] = {}
            st.session_state["cluster-results-reset-selection"] = True
            st.rerun()


def _workspace_command(command_id, token, waiting):
    """Poll pending work only. A finished viewer should keep its position and selection."""
    path = "/commands/" + command_id
    try:
        operation = _request(path, token)
    except (ValueError, transport.ClusterUnavailable) as exc:
        st.info(str(exc))
        return None
    if operation["status"] == "completed":
        return operation
    if operation["status"] in {"failed", "cancelled", "canceled"}:
        st.error(operation.get("error") or "This request was cancelled.")
        return None

    @st.fragment(run_every=2)
    def wait_for_report():
        try:
            current = _request(path, token)
        except (ValueError, transport.ClusterUnavailable) as exc:
            st.info(str(exc))
            return
        if current["status"] in {"completed", "failed", "cancelled", "canceled"}:
            st.rerun(scope="app")
        st.info(waiting)

    wait_for_report()
    return None


def _remote_job_files(jid, artifacts, token, *, logs=False):
    """Prepare only the explicitly selected path on the owning workstation."""
    from mn_molecular_design_studio import result_workspace_ui as workspace

    rows = []
    for item in artifacts:
        path = item.get("relative_path")
        if not path or (logs and not workspace.is_log(path)):
            continue
        try:
            size = workspace.format_bytes(item.get("size_bytes"))
        except (ValueError, TypeError):
            size = "Unknown"
        rows.append({"File": path, "Type": workspace.file_kind(path), "Size": size})
    if not logs:
        st.subheader("Workstation files")
    position = workspace.choose_file(rows, ("cluster-log-" if logs else "cluster-file-") + jid, logs=logs)
    if position is None:
        return
    path = rows[position]["File"]
    key = "cluster-file-op-" + jid
    if st.button("Load log" if logs else "Prepare file for viewing or download", key="cluster-file-load-" + jid):
        try:
            operation = _request("/jobs/" + jid + "/actions", token,
                                 {"action": "artifact", "parameters": {"path": path}}, method="POST")
        except (ValueError, transport.ClusterUnavailable) as exc:
            st.warning(str(exc))
            return
        st.session_state[key] = (path, operation["command_id"])
    requested = st.session_state.get(key)
    if not requested or requested[0] != path:
        return
    command_id = requested[1]

    try:
        cache = "cluster-file-bytes-" + command_id
        if cache not in st.session_state:
            operation = _workspace_command(command_id, token, "Waiting for the workstation to serve this file.")
            if not operation:
                return
            content = _request("/commands/" + command_id + "/file", token, raw=True, timeout=60)
            st.session_state[cache] = (operation["response"].get("name") or Path(path).name, content)
        name, content = st.session_state[cache]
        st.download_button("Download " + name, content, file_name=name, key="cluster-download-" + command_id)
        if workspace.is_log(path):
            workspace.log_tail(content, len(content))
        elif Path(name).suffix.lower() in {".pdb", ".cif", ".mmcif"} and len(content) < 50 * 1024 * 1024:
            from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component
            from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer.dataclasses import StructureVisualization
            model = StructureVisualization(pdb=content.decode("utf-8", errors="replace"), color="plddt")
            molstar_custom_component([model], key="cluster-viewer-" + command_id, height=520,
                                     show_controls=False, show_structure_tools=False)
    except (ValueError, transport.ClusterUnavailable) as exc:
        st.info(str(exc))


def _remote_job_actions(jid, row, user, token, submit):
    if _is_visual_pipeline_row(row) and row.get("status") == "completed" and row.get("node_id"):
        from mn_molecular_design_studio.screening_registration import render_registration
        render_registration(row.get("run_id"), user, node=row["node_id"])
    acceptance_counts = (row.get("candidate_summary") or {}).get("acceptance_counts") or {}
    accepted_count = int(acceptance_counts.get("accepted") or 0)
    if accepted_count and row.get("local_reference") and row.get("availability") == "online":
        st.info(
            f"Validation explicitly accepted {accepted_count:,} design(s). Their structures remain on "
            f"{config.display_name(row.get('node_name') or 'the source workstation')} until you collect them."
        )
        if st.button("Collect accepted designs into shared Database", type="primary", key="cluster-collect-accepted-" + jid):
            try:
                operation = _request(
                    "/jobs/" + jid + "/actions", token,
                    {"action": "collect_accepted_designs"}, method="POST",
                )
                st.session_state["cluster-accepted-collect-op-" + jid] = operation["command_id"]
            except (ValueError, transport.ClusterUnavailable) as exc:
                st.error(f"Could not request accepted-design collection: {exc}")

        @st.fragment(run_every=2)
        def accepted_collection_operation():
            command_id = st.session_state.get("cluster-accepted-collect-op-" + jid)
            if not command_id:
                return
            try:
                operation = _request("/commands/" + command_id, token)
                if operation["status"] == "failed":
                    st.error(operation.get("error") or "Accepted-design collection failed.")
                    return
                if operation["status"] != "completed":
                    st.info("The source workstation is packaging accepted designs and their structures.")
                    return
                response = operation.get("response") or {}
                bytes_key = "cluster-accepted-bundle-" + command_id
                if bytes_key not in st.session_state:
                    st.session_state[bytes_key] = _request(
                        "/commands/" + command_id + "/file", token, raw=True, timeout=180,
                    )
                if "cluster-accepted-promotion-" + command_id not in st.session_state:
                    from mn_molecular_design_studio.accepted_design_import import promote_accepted_design_bundle
                    promoted = promote_accepted_design_bundle(
                        st.session_state[bytes_key], user=user, project_id=str(row.get("project_id") or ""),
                    )
                    st.session_state["cluster-accepted-promotion-" + command_id] = promoted
                promoted = st.session_state["cluster-accepted-promotion-" + command_id]
                duplicate = " (already collected)" if promoted.get("already_imported") else ""
                st.success(
                    f"Collected {promoted['candidate_count']:,} accepted design(s) into the shared Database{duplicate}."
                )
            except (ValueError, OSError, zipfile.BadZipFile, transport.ClusterUnavailable) as exc:
                st.error(f"Could not finish accepted-design collection: {exc}")

        accepted_collection_operation()
    if row.get("local_reference"):
        with st.expander("Use the whole source job"):
            st.caption("This action uses the full job. For individual records, open a saved selection or "
                       "choose Use selected data in Results.")
            workflow = st.selectbox("Next step", ["analysis.ipsae", "analysis.rosetta", "sequence.mpnn", "refolding.boltz2_complex"],
                                    format_func=lambda v: {"analysis.ipsae": "ipSAE interface confidence", "analysis.rosetta": "Rosetta interface analysis", "sequence.mpnn": "ProteinMPNN sequence redesign", "refolding.boltz2_complex": "Boltz-2 complex prediction"}[v], key="cluster-analysis-" + jid)
            if workflow == "analysis.ipsae":
                parameters = {"pae_cutoff": st.number_input("PAE cutoff", 1.0, 40.0, 10.0, key="cluster-pae-" + jid),
                              "dist_cutoff": st.number_input("ipSAE contact distance cutoff (Å)", 1.0, 40.0, 10.0, key="cluster-dist-" + jid),
                              "ipdae_contact_cutoff": st.number_input("i_pDAE Cα contact cutoff (Å)", 1.0, 40.0, 8.0, key="cluster-ipdae-dist-" + jid)}
            elif workflow == "analysis.rosetta":
                parameters = {"nprocs": st.number_input("CPU processes", 1, 64, 4, key="cluster-nprocs-" + jid)}
            elif workflow == "sequence.mpnn":
                parameters = {"model_type": st.selectbox("MPNN model", ["protein_mpnn", "ligand_mpnn", "soluble_mpnn", "hyper_mpnn", "ab_mpnn"], key="cluster-mpnn-" + jid),
                              "num_seq_per_target": st.number_input("Sequences per design", 1, 1000, 2, key="cluster-sequences-" + jid),
                              "fix_interface_residues": st.checkbox("Keep interface residues when a valid source sequence is available", key="cluster-interface-" + jid)}
            else:
                parameters = {"require_monomer_success": False, "recycling_steps": st.number_input("Recycles", 1, 20, 3, key="cluster-recycles-" + jid),
                              "sampling_steps": st.number_input("Sampling steps", 1, 1000, 200, key="cluster-steps-" + jid),
                              "diffusion_samples": st.number_input("Samples", 1, 20, 1, key="cluster-samples-" + jid)}
            if st.button("Queue for whole job", key="cluster-next-" + jid):
                result = submit("/api/v1/workflows", {"schema_version": 1, "workflow": workflow, "parameters": parameters,
                                                     "project_id": row["project_id"], "source_job": "cluster:" + jid,
                                                     "execution": {"placement": "auto", "idempotency_key": str(uuid.uuid4())}})
                st.success("Queued with data locality preserved · " + result["job"].get("job_code", "submitted"))


def render_job(reference, user, token, submit, *, projects=()):
    jid = reference.removeprefix("cluster:")
    try:
        row = _request("/jobs/" + jid, token)
    except transport.ClusterUnavailable:
        cached, _ = catalog(user, token)
        row = next((j for j in cached["items"] if j.get("cluster_job_id") == jid), None)
        if not row:
            st.info("The coordinator and this job's cached record are unavailable.")
            return
        row = dict(row, availability="last known")
    from mn_molecular_design_studio import result_workspace_ui as workspace_ui
    st.title(config.display_text(row.get("campaign_name") or row.get("tool") or "Job"))
    from mn_molecular_design_studio.result_summary import summarize
    from mn_molecular_design_studio.result_details_ui import render_summary
    from mn_molecular_design_studio.results_calendar_ui import _submission_time
    project = next((p["name"] for p in projects if p.get("id") == row.get("project_id")),
                   "Project unavailable" if row.get("project_id") else "No project")
    submitted = _submission_time(row.get("created_at"))
    output_panel = st.empty()
    output_context = dict(
        tool=display_tool_label(row), pipeline=config.display_text(str(row.get("pipeline_name") or "")),
        run_id=row.get("run_id") or jid, submitted=submitted.strftime("%d %b %Y · %H:%M") if submitted else "",
        location=row.get("location") or "",
        context=(("Status", display_status(row)),
                 ("Project", project),
                 ("Workstation", config.display_name(row.get("node_name") or "Not assigned")),
                 ("Data availability", str(row.get("availability") or "unknown").replace("_", " ").title())),
    )
    run_summary = summarize(row)
    render_summary(output_panel, run_summary, **output_context)
    if row.get("availability") != "online":
        st.info("Showing the last workstation report. Refresh after the workstation reconnects to open saved files and full results.")
    if row.get("wait_reason"):
        st.info(row["wait_reason"])
    from mn_molecular_design_studio.tool_presets_ui import result_guide
    transfer = row.get("library_transfer")
    if transfer:
        transferred = int(transfer.get("transferred_bytes") or 0)
        total = int(transfer.get("total_bytes") or 0)
        state = str(transfer.get("status") or "waiting").replace("_", " ").title()
        st.caption(f"Fingerprint outputs to organizer: {state} · {transferred:,} / {total:,} bytes")
        if total:
            st.progress(min(1.0, transferred / total))
        if transfer.get("error"):
            st.warning(transfer["error"])
    if row.get("status") not in {"completed", "succeeded", "failed", "cancelled"}:
        st.caption("Cancellation includes recorded downstream jobs. Completed results and unrelated branches are preserved; offline workstations stop work when they reconnect.")
        if st.button("Cancel job + downstream", key="cluster-cancel-" + jid):
            response = _request("/jobs/" + jid + "/actions", token, {"action": "cancel"}, method="POST")
            st.success(f"Cancellation requested, including {response.get('downstream_count', 0)} recorded downstream jobs. Workstations confirm when execution has stopped.")

    online = row.get("availability") == "online"
    pipeline = _is_visual_pipeline_row(row)
    inspectable = bool(online and row.get("local_reference"))
    artifacts = [a for a in row.get("artifacts") or [] if a.get("relative_path")] if inspectable else []
    can_register = online and pipeline and row.get("status") == "completed" and row.get("node_id")
    logs = any(workspace_ui.is_log(a["relative_path"]) for a in artifacts)
    result_guide(row.get("status"), row.get("error"), remote=True, reference=reference, job=row,
                 project=row.get("project_id"), user=user, pipeline=pipeline and inspectable, logs=logs)
    from mn_molecular_design_studio.result_links_ui import storage
    storage(reference, row, user, peer=True)
    view = workspace_ui.section(
        reference, pipeline=pipeline and inspectable, files=bool(artifacts),
        logs=logs,
        actions=bool(inspectable or can_register),
    )
    if view == "Use results":
        workspace_ui.selection_link(reference, reference, job=_selection_origin(row))
        _remote_job_actions(jid, row, user, token, submit)
        return
    if view in {"Files", "Logs"}:
        _remote_job_files(jid, artifacts, token, logs=view == "Logs")
        return
    if view == "Results" and online:
        if (st.session_state.get("pipeline-final-results-reference") == reference and pipeline
                and "unique_docked_compounds" in (row.get("metrics") or {})):
            _render_remote_pipeline_results(jid, row, token)
            return
        if _is_bindcraft2_job(row):
            _render_bindcraft2_progress(row, jid, token)
        if str(row.get("task_group") or "") in {"ligand-md", "ligand-mmgbsa", "md-analysis"}:
            from mn_molecular_design_studio.md_remote_ui import render_remote_md_results
            render_remote_md_results(st, jid, row, token, _fetch_remote_artifact_text)
    if inspectable:
        has_candidate_table = view == "Results" and run_summary.can_page
        if has_candidate_table:
            from mn_molecular_design_studio.candidate_table_ui import render_candidate_table

            render_candidate_table(
                "remote-candidate-table-" + jid,
                lambda query: _request("/jobs/" + jid + "/actions", token,
                                       {"action": "candidate_table", "parameters": query.model_dump()}, method="POST"),
                poll=lambda command: _request("/commands/" + command, token),
            )
        inspect_key = "cluster-details-op-" + jid
        if view == "Steps" and not st.session_state.get(inspect_key):
            st.caption("Load the saved pipeline graph to explore each step and its outputs.")
        load_results = st.button("Reload from workstation" if st.session_state.get(inspect_key)
                                 else "Load full results from workstation", key="cluster-inspect-" + jid)
        step_link = st.session_state.get("pipeline-step-return") or {}
        open_from_pipeline = view == "Results" and step_link.get("child") == reference
        if load_results or (open_from_pipeline and not has_candidate_table and inspect_key not in st.session_state):
            try:
                operation = _request("/jobs/" + jid + "/actions", token, {"action": "inspect"}, method="POST")
                st.session_state[inspect_key] = operation["command_id"]
            except (ValueError, transport.ClusterUnavailable) as exc:
                st.warning(str(exc))
        if not st.session_state.get(inspect_key):
            if view == "Run details":
                st.caption("Load the run to see its inputs, settings and citations.")
                if row.get("metrics"):
                    st.subheader("Reported measurements")
                    render_result_details(st, row["metrics"])
            return

        def inspect_operation():
            op = _workspace_command(st.session_state[inspect_key], token,
                                    "Waiting for the workstation to return the results.")
            if not op:
                return
            data = op["response"]
            try:
                inspected = summarize(row, data)
            except ValueError as exc:
                st.warning(str(exc))
                return
            inspected_context = (("Status", display_status(row, result=data.get("result"))),
                                 *output_context["context"][1:])
            render_summary(output_panel, inspected, **dict(output_context, context=inspected_context))
            if view == "Run details":
                record = data.get("result") or {}
                metrics = {**(row.get("metrics") or {}), **(record.get("metrics") or {})}
                workspace_ui.run_details(reference, data.get("input") or {}, data.get("metadata") or {},
                                         {**record, "metrics": metrics}, campaign=data.get("distributed_campaign_context"))
                return
            if pipeline:
                outputs = (data.get("result") or {}).get("outputs") or {}
                graph = ((data.get("input") or {}).get("params") or {}).get("graph") or {}
                execution = {"nodes": outputs.get("pipeline_nodes") or {},
                             "shared_campaign": outputs.get("shared_campaign"),
                             "comparison_status": outputs.get("comparison_status"),
                             "target_groups": outputs.get("target_groups") or []}
                if view == "Steps":
                    from mn_molecular_design_studio.pipeline_run_results_ui import origin_links, render_pipeline_steps
                    directory = (data.get("job") or {}).get("run_dir")
                    origin_links(reference, graph, row.get("project_id"), user["id"])
                    render_pipeline_steps(reference, row, graph, execution, [], history=data.get("pipeline_history"),
                                          run_dir=Path(directory) if directory else None, user_id=user["id"])
                    return
                md_batch_analyses = [report for report in outputs.get("md_analyses", []) if report.get("pipeline_batch_id")]
                if md_batch_analyses and row.get("node_id"):
                    from mn_molecular_design_studio.md_remote_ui import render_remote_pipeline_md_results
                    render_remote_pipeline_md_results(st, jid, row["node_id"], md_batch_analyses, token,
                                                      _fetch_remote_artifact_text)
                elif execution["nodes"] and not (data.get("results") or {}).get("candidates") and not has_candidate_table:
                    from mn_molecular_design_studio.pipeline_run_results_ui import render_step_highlights
                    render_step_highlights(reference, row, graph, execution)
            from mn_molecular_design_studio.ligand_pose_contacts import POSE_METHODS

            method = str(row.get("tool") or (data.get("metadata") or {}).get("tool") or "")
            if method in POSE_METHODS and row.get("status") in {"completed", "succeeded"}:
                from mn_molecular_design_studio.quality_ui import remote_pose_artifact_loader, render_ligand_pose_results

                if not render_ligand_pose_results(None, method, f"remote-interactions-{jid}",
                        artifact_loader=remote_pose_artifact_loader(jid, token), user=user):
                    st.button("Refresh interaction files", key=f"remote-interactions-{jid}-refresh")
            results = data.get("results") or {}
            if view == "Results" and results.get("screening_results"):
                _remote_ranking(jid, row, results, st.session_state[inspect_key])
            candidates = results.get("candidates", [])
            from mn_molecular_design_studio.binder_results_ui import render_binder_outcomes
            job_identity = {**(data.get("job") or {}), **row}
            render_binder_outcomes(job_identity, candidates, user,
                inputs=data.get("input"), digests=data.get("candidate_structure_digests", {}),
                key=f"cluster-binder-outcomes-{jid}")
            from mn_molecular_design_studio.cofolding_results import is_prediction_run
            prediction_job = is_prediction_run(
                row, data.get("job") or {}, data.get("metadata") or {}, data.get("input") or {}, data.get("result") or {},
            )
            if prediction_job:
                _render_remote_prediction_results(jid, row, data, candidates, user, token)
            elif candidates:
                tool = " ".join(
                    str(row.get(key) or "")
                    for key in ("tool", "job_type", "workflow", "pipeline_name", "campaign_name")
                ).casefold() + " " + display_tool_label(row).casefold()
                if "rfpeptides" in tool:
                    st.info("RFpeptides generated cyclic peptide backbones. It does not design amino-acid sequences; run ProteinMPNN or another sequence-design tool as a follow-up.")
                from mn_molecular_design_studio.specialist_results_ui import select_design
                candidates = [item for item in candidates if isinstance(item, dict)]
                if not candidates:
                    st.caption("No readable candidates were recorded.")
                    return
                rows = _candidate_result_rows(candidates, tool=tool)
                is_bindcraft2 = _is_bindcraft2_job(job_identity)
                if is_bindcraft2:
                    st.caption("Scroll horizontally to see the ranked confidence, interface, clash, and developability metrics.")
                parameter_rows, filter_rows = ([], [])
                if is_bindcraft2:
                    parameter_rows, filter_rows = _bindcraft2_run_parameter_rows(data)
                requested_candidate = st.session_state.pop(f"cluster-candidate-default-{jid}", None)
                default_candidate_index = next(
                    (index for index, candidate_row in enumerate(candidates)
                     if str(candidate_row.get("candidate_id") or "") == str(requested_candidate)),
                    0,
                )
                selected = select_design(
                    "Design to visualize", candidates, rows, key="cluster-candidate-" + jid, peer=_selection_origin(row),
                    default=default_candidate_index,
                    labels=[f"{i + 1}. {item.get('candidate_id') or 'Design'}"
                            for i, item in enumerate(candidates)],
                )
                if selected is None:
                    return
                candidate = candidates[selected]
                sequence = candidate.get("binder_sequence") or candidate.get("sequence")
                if sequence:
                    st.markdown("**Designed molecule sequence**")
                    st.code(sequence, language=None)
                elif "rfpeptides" in tool:
                    st.caption("Sequence: not applicable yet; this run contains a backbone structure only.")

                structure = _candidate_structure_path(candidate, data)
                if not structure:
                    st.info("No candidate structure file was recorded for this design.")
                elif row.get("availability") != "online":
                    st.info("The structure is saved on the owning workstation and will load when that workstation reconnects.")
                else:
                    relative_path, structure_field = structure
                    candidate_key = str(candidate.get("candidate_id") or selected)
                    file_key = f"cluster-candidate-file-{jid}-{candidate_key}"
                    command_id = st.session_state.get(file_key)
                    if not command_id:
                        try:
                            file_operation = _request(
                                "/jobs/" + jid + "/actions",
                                token,
                                {"action": "artifact", "parameters": {"path": relative_path}},
                                method="POST",
                            )
                            command_id = file_operation["command_id"]
                            st.session_state[file_key] = command_id
                        except (ValueError, transport.ClusterUnavailable) as exc:
                            st.warning(f"Could not request the representative structure: {exc}")
                    if command_id:
                        try:
                            file_status = _request("/commands/" + command_id, token)
                            if file_status["status"] == "failed":
                                st.warning(file_status.get("error") or "The workstation could not serve this structure.")
                            elif file_status["status"] != "completed":
                                st.info("Loading the representative structure from the owning workstation…")
                            else:
                                metadata = file_status.get("response") or {}
                                name = metadata.get("name") or Path(relative_path).name
                                if metadata.get("size_bytes", 0) > 50 * 1024 * 1024:
                                    st.info(f"{name} is too large for the inline structure viewer. Use the saved-file controls below to download it.")
                                else:
                                    content_key = "cluster-candidate-bytes-" + command_id
                                    if content_key not in st.session_state:
                                        st.session_state[content_key] = _request(
                                            "/commands/" + command_id + "/file",
                                            token,
                                            raw=True,
                                            timeout=60,
                                        )
                                    content = st.session_state[content_key]
                                    structure_text = content.decode("utf-8", errors="replace")
                                    st.subheader("Representative structure")
                                    from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component
                                    from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer.dataclasses import StructureVisualization
                                    visualizations = [StructureVisualization(
                                        pdb=structure_text,
                                        color=_candidate_structure_color(candidate, structure_text),
                                        representation_type="cartoon",
                                    )]
                                    overlay_key = None
                                    if is_bindcraft2:
                                        candidate_token = hashlib.sha256(candidate_key.encode()).hexdigest()[:12]
                                        overlay_key = f"cluster-bc2-overlay-{jid}-{candidate_token}"
                                        if st.checkbox(
                                            "Overlay binder-alone monomer",
                                            key=overlay_key + "-enabled",
                                            help="Align the saved binder-only prediction onto the binder chain in this complex.",
                                        ):
                                            monomer_path = _bindcraft2_monomer_path("", candidate)
                                            if not monomer_path:
                                                refolded_csv = _fetch_remote_artifact_text(
                                                    jid,
                                                    _bindcraft2_refolded_table_path(data),
                                                    token,
                                                    overlay_key + "-refolded-csv",
                                                    label="BindCraft2 refolded results table",
                                                )
                                                if refolded_csv:
                                                    monomer_path = _bindcraft2_monomer_path(refolded_csv, candidate)
                                            if monomer_path:
                                                monomer_token = hashlib.sha256(monomer_path.encode()).hexdigest()[:12]
                                                monomer_text = _fetch_remote_artifact_text(
                                                    jid,
                                                    monomer_path,
                                                    token,
                                                    overlay_key + "-monomer-" + monomer_token,
                                                    label="binder-alone monomer",
                                                )
                                                if monomer_text:
                                                    aligned_key = overlay_key + "-aligned-" + monomer_token
                                                    if aligned_key not in st.session_state:
                                                        try:
                                                            aligned_text, overlay_rmsd, matched_residues = _align_bindcraft2_monomer_to_complex(
                                                                structure_text, monomer_text, candidate
                                                            )
                                                            st.session_state[aligned_key] = {
                                                                "text": aligned_text,
                                                                "rmsd": overlay_rmsd,
                                                                "matched_residues": matched_residues,
                                                            }
                                                        except (ImportError, KeyError, ValueError, OSError) as exc:
                                                            st.warning(f"Could not align the binder-alone monomer: {exc}")
                                                    aligned = st.session_state.get(aligned_key)
                                                    if aligned:
                                                        visualizations.append(StructureVisualization(
                                                            pdb=aligned["text"],
                                                            color="uniform",
                                                            color_params={"value": "0xff7d45"},
                                                            representation_type="cartoon",
                                                        ))
                                                        st.caption(
                                                            "Orange: binder-alone monomer, fitted onto the complex binder. "
                                                            f"Cα RMSD: {aligned['rmsd']:.2f} Å over {aligned['matched_residues']} matched residues."
                                                        )
                                            else:
                                                st.warning("No matching binder-alone monomer file was found for this accepted sequence.")
                                    molstar_custom_component(
                                        visualizations,
                                        key=f"cluster-candidate-view-{jid}-{selected}-{structure_field}-overlay-{bool(overlay_key and overlay_key + '-enabled' in st.session_state and st.session_state[overlay_key + '-enabled'])}",
                                        height=520,
                                        show_controls=True,
                                        show_structure_tools=False,
                                    )
                                    st.download_button(
                                        "Download candidate structure",
                                        content,
                                        file_name=name,
                                        key=f"cluster-candidate-download-{command_id}",
                                    )
                                    if st.button(
                                        "Analyze selected structure",
                                        key=f"cluster-candidate-inspector-{jid}-{selected}-{structure_field}",
                                    ):
                                        from mn_molecular_design_studio.complex_analysis_ui import open_remote_result_complex
                                        try:
                                            open_remote_result_complex(
                                                row, candidate, relative_path, user=user,
                                                structure_content=content,
                                                source_run_dir=str((data.get("job") or {}).get("run_dir") or ""),
                                                structure_field=structure_field,
                                                structure_sha256=hashlib.sha256(content).hexdigest(),
                                            )
                                        except (PermissionError, ValueError, OSError, transport.ClusterUnavailable) as exc:
                                            st.error(f"Could not open this remote structure in Scientific Inspector: {exc}")
                        except (ValueError, transport.ClusterUnavailable) as exc:
                            st.info(str(exc))
                if parameter_rows:
                    st.markdown("**BindCraft2 run parameters**")
                    st.dataframe(
                        pd.DataFrame(parameter_rows),
                        hide_index=True,
                        use_container_width=True,
                        height=min(360, 35 * (len(parameter_rows) + 1) + 3),
                    )
                if filter_rows:
                    st.markdown("**Quality filters used**")
                    st.dataframe(
                        pd.DataFrame(filter_rows),
                        hide_index=True,
                        use_container_width=True,
                        height=min(260, 35 * (len(filter_rows) + 1) + 3),
                    )
            if inspected.profile.key == "docking":
                _render_remote_docking_preview(jid, row, data, token)
            record = data.get("result") or {}
            if not (candidates or has_candidate_table or pipeline) and workspace_ui.needs_report(inspected, row.get("status")):
                workspace_ui.recorded_report(reference, inspected, record.get("metrics"),
                                             (a["relative_path"] for a in artifacts), allow_files=bool(artifacts))
            messages = {key: record[key] for key in ("error", "message", "warnings") if record.get(key)}
            if messages:
                render_result_details(st, messages)
            if candidates and not prediction_job and "rfantibody" in tool:
                from mn_molecular_design_studio.rfantibody_ui import render_confidence_guide
                render_confidence_guide()
        inspect_operation()
    elif view == "Run details":
        if row.get("metrics"):
            st.subheader("Reported measurements")
            render_result_details(st, row["metrics"])
        st.caption("The full settings and citations require the original run on its workstation.")


def _remote_ranking(jid, row, results, inspection):
    from mn_molecular_design_studio.screening_results_ui import render_summary

    render_summary(results.get("screening_results"), (results.get("result") or {}).get("metrics") or row.get("metrics") or {},
                   name=row.get("campaign_name") or "Pipeline", status=row.get("status") or "unknown",
                   embedded=True, review_key="cluster-screening-review-" + jid,
                   peer=_selection_origin(row), inspection=inspection)


def _render_remote_pipeline_results(jid, row, token):
    st.caption("Results are stored on " + config.display_name(row.get("node_name") or "the organizer"))
    key = "cluster-screening-inspect-" + jid
    if st.button("Refresh combined results", key=key + "-refresh"):
        st.session_state.pop(key, None)
        st.session_state.pop(key + "-response", None)
    cached = st.session_state.get(key + "-response")
    if cached is not None:
        _remote_ranking(jid, row, cached, st.session_state.get(key))
        return
    if not st.session_state.get(key):
        try:
            response = _request("/jobs/" + jid + "/actions", token, {"action": "inspect"}, method="POST")
            st.session_state[key] = response["command_id"]
        except (ValueError, transport.ClusterUnavailable) as exc:
            st.warning(str(exc))
            return
    @st.fragment(run_every=2)
    def completed_inspection():
        try:
            operation = _request("/commands/" + st.session_state[key], token)
        except (ValueError, transport.ClusterUnavailable) as exc:
            st.info(str(exc))
            return
        if operation.get("status") == "failed":
            st.error(operation.get("error") or "Could not retrieve the campaign results.")
            return
        if operation.get("status") != "completed":
            st.info("Loading the combined campaign results from its organizer…")
            return
        results = (operation.get("response") or {}).get("results") or {}
        st.session_state[key + "-response"] = results
        st.rerun(scope="app")
    completed_inspection()
