"""Render pipeline steps and navigate to their tool and batch results."""

from collections import Counter
import hashlib

import pandas as pd
import streamlit as st

from mn_molecular_design_studio import pipeline_run_results
from mn_molecular_design_studio.pipeline_outcome import ISSUES as _ISSUES
from mn_molecular_design_studio.pipeline_display import prediction_label, recorded_predictions, step_labels
from mn_molecular_design_studio.cluster import config
from mn_molecular_design_studio.data_browser_table import table_csv
from mn_molecular_design_studio.result_details_ui import render_result_details, result_field_label


def origin_links(reference, graph, project_id, user_id):
    """Return to the run list in this tab or open the saved draft without replacing edits."""
    from urllib.parse import urlencode
    from mn_molecular_design_studio.pipeline_graph import find_definition

    if not project_id or not user_id:
        return
    origin = st.session_state.get("pipeline-history-return") or {}
    prefix = f"visual-pipeline-{project_id}"
    returning = (origin.get("reference") == reference and origin.get("project") == project_id
                 and origin.get("graph") == (st.session_state.get(prefix + "-graph") or {}).get("id"))
    graph_id = graph.get("id")
    try:
        draft = find_definition(user_id, project_id, graph_id) if graph_id else None
    except (OSError, ValueError, RecursionError):
        draft = None
    if not returning and not draft:
        return
    with st.container(horizontal=True):
        if returning and st.button("Back to pipeline runs", key="pipeline-history-back"):
            st.session_state.setdefault("project-pending-selection", {})["visual-pipeline-project-id"] = project_id
            st.session_state[prefix + "-view"] = "runs" if origin.get("graph") else "library"
            st.session_state[prefix + "-library-next-section"] = "Runs"
            st.session_state[prefix + "-selected-run"] = origin["root"]
            st.session_state["page"] = "Pipelines"
            st.rerun(scope="app")
        if draft and not (draft.get("archived_at") or draft.get("trashed_at")):
            query = urlencode({"pipeline": graph_id, "pipeline_project": project_id})
            st.link_button("Open saved pipeline", f"?{query}", help="Open the current saved draft in a separate tab.")


def _status(value):
    return str(value or "unknown").replace("_", " ").capitalize()


def _needs_review(step):
    return step["status"].lower() in _ISSUES or any(
        count and status.lower() in _ISSUES for status, count in step["worker_batch_statuses"].items())


def _review_count(issues, steps):
    verb = "needs" if len(issues) == 1 else "need"
    return f"{len(issues):,} of {len(steps):,} steps {verb} review."


def _step_controls(steps, key):
    counts = Counter(_status(step["status"]) for step in steps)
    st.caption(" · ".join(f"{count:,} {status.lower()}" for status, count in counts.items()))
    issues = [step for step in steps if _needs_review(step)]
    if issues:
        message, jump = st.columns([3, 2], vertical_alignment="center")
        message.warning(_review_count(issues, steps))
        jump.button("Inspect first issue", key=key + "-first-issue", width="stretch",
                    on_click=st.session_state.update, kwargs={key: issues[0]["id"], key + "-search": "",
                                                            key + "-status": []})
    if len(steps) >= 5:
        search, status = st.columns(2)
        query = search.text_input("Find a step", key=key + "-search", placeholder="Name or step ID").strip().casefold()
        if not set(st.session_state.get(key + "-status", [])).issubset(counts):
            st.session_state[key + "-status"] = []
        statuses = status.multiselect("Step status", list(counts), key=key + "-status", placeholder="All statuses")
        steps = [step for step in steps if (not statuses or _status(step["status"]) in statuses)
                 and query in f"{step['id']} {step['label']}".casefold()]
    return steps


def render_docked_pose_shortlist(path, key):
    columns = {
        "shortlist_rank": "Rank",
        "compound_id": "Compound",
        "shortlist_status": "Status",
        "shortlist_selected": "Selected for MD",
        "vina_score": "Vina score (kcal/mol)",
        "rosetta_ligand_interface_reu": "Rosetta interface energy (REU)",
        "rosetta_interface_delta_vs_reference_reu": "Interface energy vs. control (REU)",
        "posebusters_passed_all": "PoseBusters passed",
        "shortlist_contact_method": "Contact analysis",
        "target_contact_residue": "Author residue",
        "target_contact_atom": "Exact atom",
        "target_side_chain_proximity_contact": "Side-chain proximity (≤4.5 Å)",
        "target_backbone_proximity_contact": "Backbone proximity (≤4.5 Å)",
        "target_side_chain_hydrogen_bond": "Reported side-chain H-bond",
        "target_backbone_hydrogen_bond": "Reported backbone H-bond",
        "target_side_chain_angle_supported_hydrogen_bond": "Angle-supported side-chain H-bond",
        "target_backbone_angle_supported_hydrogen_bond": "Angle-supported backbone H-bond",
        "shortlist_preferred_contacts_matched": "Preferred contacts matched",
        "pharmit_fraction_matched": "Pharmit feature fraction",
    }
    st.subheader("Docked pose shortlist")
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json

    for receipt_path in sorted((path.parent / "pose_controls").glob("*/control.json")):
        receipt = read_json(receipt_path)
        energy = (receipt.get("metrics") or {}).get("rosetta_ligand_interface_reu")
        if isinstance(energy, (int, float)):
            ligand = receipt.get("source", {}).get("ligand_residue") or ""
            identity = " ".join(filter(None, [receipt.get("source", {}).get("pdb_id"), ligand]))
            preparation = "reused from Datasets" if receipt.get("status") == "reused" else "prepared for this run"
            assessments = receipt.get("assessments") or {}
            contacts = (assessments.get("native_ligand_interactions", {}).get("metrics") or {}).get(
                "native_ligand_contact_residues")
            posebusters = assessments.get("posebusters", {}).get("metrics") or {}
            values = [f"Native control {identity}", f"Rosetta interface energy {energy:.2f} REU"]
            if isinstance(contacts, int):
                values.append(f"{contacts} contacting residues")
            passed, failed = (posebusters.get(f"posebusters_{outcome}_test_count") for outcome in ("passed", "failed"))
            if isinstance(passed, (int, float)) and isinstance(failed, (int, float)):
                values.append(f"PoseBusters {passed:.0f}/{passed + failed:.0f} checks passed")
            st.caption(" · ".join([*values, preparation]))
    from .bulk_screening_results import REVIEW_ROWS
    from .result_evaluation_ui import evaluation_controls
    from .specialist_results_ui import select_record

    review = evaluation_controls(key)
    limit = REVIEW_ROWS if review else pipeline_run_results.PREVIEW_LIMIT
    try:
        preview = pd.read_csv(path, usecols=lambda name: name in columns, nrows=limit + 1,
                              dtype={"compound_id": str, "target_contact_residue": str})
    except (OSError, ValueError, UnicodeError) as exc:
        st.warning(f"Could not read the shortlist preview. {exc}")
    else:
        visible = preview.head(limit)[[name for name in columns if name in preview]].rename(columns=columns)
        if len(preview) > limit:
            st.caption(f"Showing only the first {limit:,} ranked poses. The CSV includes all poses and structure references.")
        if review and len(visible):
            rows = visible.astype(object).where(visible.notna(), None).to_dict("records")
            labels = [str(row.get("Compound") or f"Pose {i + 1}") for i, row in enumerate(rows)]
            measures = [field for field in visible if field != "Rank" and pd.api.types.is_numeric_dtype(visible[field])
                        and not pd.api.types.is_bool_dtype(visible[field])]
            select_record("Ranked pose", labels, rows, key=key + "-record", measures=measures, evaluation=review)
        else:
            st.dataframe(visible, hide_index=True, width="stretch")
    st.download_button("Download all ranked poses (CSV)", data=path.read_bytes, file_name=path.name,
                       mime="text/csv", key=key)


def _select_step(click_key, state_key, order):
    index = (st.session_state.get(click_key) or {}).get("row")
    if isinstance(index, int) and 0 <= index < len(order):
        st.session_state[state_key] = order[index]
        # Inspect in place first, even if a separate tool result exists.
        st.session_state.pop(state_key + "-open", None)


def open_step_job(reference, parent_ref, step_label):
    st.session_state["pipeline-step-return"] = {"parent": parent_ref, "child": reference, "step": step_label}
    st.session_state["pipeline-final-results-reference"] = None
    st.session_state["selected-job-reference"] = reference
    st.session_state["page"] = "Job details"


def _open_batch(click_key, references, parent_ref, step_label):
    index = (st.session_state.get(click_key) or {}).get("row")
    if isinstance(index, int) and 0 <= index < len(references) and references[index]:
        open_step_job(references[index], parent_ref, step_label)


def _device(value):
    if value is None or value == "":
        return "—"
    return "CPU only" if str(value) in {"none", "cpu"} else "GPU " + str(value)


def _render_batches(batches, key, parent_ref, step_label, user_id):
    counts = Counter(_status(row["status"]) for row in batches)
    st.markdown("**Batches**")
    st.caption(" · ".join(f"{n:,} {state.lower()}" for state, n in counts.items()))
    if "Unconfirmed" in counts:
        st.caption("This run has ended. Unconfirmed batches have no verified final worker status.")
    workstations = {node["id"]: node.get("name") or node["id"]
                    for node in st.session_state.get(f"cluster-nodes-snapshot:{user_id}", [])
                    if isinstance(node, dict) and node.get("id")}
    if len(batches) > 5:
        statuses = sorted({_status(row["status"]) for row in batches})
        if set(st.session_state.get(key + "-status", [])) - set(statuses):
            st.session_state[key + "-status"] = []
        selected = st.multiselect("Batch status", statuses, key=key + "-status", placeholder="All batches")
        if selected:
            batches = [row for row in batches if _status(row["status"]) in selected]
    rows = []
    references = [row["result_reference"] for row in batches]
    for row in batches:
        node = row["workstation_id"]
        name = row["workstation_name"] or workstations.get(node) or node
        rows.append({
            "Batch": row["number"], "Results": "Open" if row["result_reference"] else "",
            "Status": _status(row["status"]), "Inputs": row["input_count"],
            "Processed": row.get("completed_count"), "Outputs": row["output_count"],
            "Workstation": config.display_name(name) if name else "—", "Device": _device(row.get("gpu_device")),
            "CPU cores": row.get("cpu_cores"),
            "Attempts": row["attempt_count"], "Detail": row["detail"],
        })
    key += "-" + hashlib.sha256(repr(references).encode()).hexdigest()[:16]
    st.dataframe(rows, hide_index=True, width="stretch",
                 column_config={"Results": st.column_config.ButtonColumn(
                     "Results", type="tertiary", key=key, pinned=True,
                     on_click=_open_batch, args=(key, references, parent_ref, step_label),
                 )})
    if not any(references):
        st.caption("No worker job is linked to the recorded batches.")
    failures = [row for row in batches if row["status"] in _ISSUES and row["detail"]]
    if failures:
        first = failures[0]
        st.error(f"Batch {first['number']} · {first['detail']}")


def _render_saved_inputs(run_dir, execution, step_id, key):
    try:
        rows = pipeline_run_results.saved_input_rows(run_dir, execution, step_id)
    except ValueError as exc:
        st.warning(str(exc))
        return
    if not rows:
        st.caption("The saved input set is empty.")
        return
    shown = rows[:pipeline_run_results.PREVIEW_LIMIT]
    st.caption(f"Showing {len(shown):,} of {len(rows):,} saved input rows. Inputs are separate from generated results.")
    st.dataframe(shown, hide_index=True, width="stretch")
    st.download_button("Download all input rows (CSV)", table_csv(rows), file_name="saved-inputs.csv",
                       mime="text/csv", key=key + "-inputs-csv", on_click="ignore")


def _branch_rows(records, graph, key):
    """Use only the recorded source in the submitted graph. Tools may repeat."""
    labels = step_labels(graph)
    for node in graph.get("nodes", []):
        labels.setdefault(node["id"], node["id"])
    sources = [r["source_node"] if r["source_node"] in labels else "" for r in records]
    counts = Counter(sources)
    if not any(counts):
        return [("", r) for r in records]
    names = {source: labels.get(source, "Unrecorded source") for source in counts}
    chosen = []
    if len(counts) > 1:
        chosen = st.pills("Compare branches", list(counts), selection_mode="multi", key=key+"-branches",
                          format_func=lambda source: f"{names[source]} ({counts[source]:,})")
        st.caption("Counts cover this preview. Clear the selection to see all branches.")
    visible = [(names[source], r) for source, r in zip(sources, records) if not chosen or source in chosen]
    st.caption(f"{len(visible):,} of {len(records):,} preview rows")
    return visible


def _render_candidate_preview(run_dir, execution, step_id, key, graph):
    panel = st.expander("Collected candidate preview", key=key + "-collected", on_change="rerun")
    if not panel.open:
        return
    with panel:
        preview = pipeline_run_results.candidate_preview(run_dir, execution, step_id, include_sources=True)
        if preview is None:
            st.caption("The collected candidate file is unavailable.")
        elif preview.get("error"):
            st.caption(preview["error"])
        elif preview["rows"]:
            rows = [{**({"Branch": branch} if branch else {}), "Candidate": row["candidate_id"],
                     "Method": row["source_tool"],
                     **{result_field_label(name): value for name, value in row["metrics"].items()
                        if result_field_label(name) not in {"Branch", "Candidate", "Method"}}}
                    for branch, row in _branch_rows(preview["rows"], graph, key)]
            st.dataframe(rows, hide_index=True, width="stretch")
            st.download_button("Download preview CSV", table_csv(rows), file_name="candidate-preview.csv",
                               mime="text/csv", key=key + "-preview-csv", on_click="ignore")
        else:
            st.caption("The collected file contains no candidate rows in the preview.")
        if preview and preview["truncated"]:
            st.caption(f"Showing a preview of up to {pipeline_run_results.PREVIEW_LIMIT} collected candidates.")


def _decision_reports(owner_id, pipeline_id, steps, key):
    from mn_molecular_design_studio import outcome_routing

    try:
        saved = outcome_routing.load(owner_id, pipeline_id)
        if not saved["flow"]["nodes"]:
            return
        rows = outcome_routing.evaluate(saved["flow"], [
            {**step, "attention": _needs_review(step)} for step in steps])
    except (OSError, ValueError, RecursionError):
        st.caption("Decision reports unavailable. Check the source step in the pipeline’s Decisions view.")
        return
    with st.expander("Decision reports · " + str(len(rows)) + " steps"):
        st.caption("Current private decisions applied to the complete recorded run, before display filters. "
                   "Rules " + saved["revision"][:8])
        counts = Counter(row["Report"] for row in rows)
        selected = st.selectbox("Report", [None, *counts], key=key + "-route-" + saved["revision"],
            format_func=lambda label: f"{label} · {counts[label]}" if label else "All branches")
        data = [row for row in rows if not selected or row["Report"] == selected]
        st.dataframe(data, hide_index=True, width="stretch")
        st.download_button("Download decision report", table_csv(data), file_name="decision-report.csv",
                           mime="text/csv", key=key + "-decision-csv", on_click="ignore")


def render_step_highlights(parent_ref, parent, graph, execution):
    """Offer direct links when the outputs live on steps, without reading child jobs."""
    from .result_workspace_ui import section_key

    view = pipeline_run_results.project_steps(parent_ref, parent, graph, execution)
    steps = view["steps"]
    if not steps:
        st.caption("Step execution has not been recorded for this pipeline.")
        return
    groups = {g["id"]: g["name"] for g in view.get("target_groups", [])}
    issues = [s for s in steps if _needs_review(s)]
    outputs = [s for s in steps if s["output_summary"] and not _needs_review(s)]
    # Keep the last outputs in pipeline order. A zero count is a real result.
    limit = 5
    remaining = max(0, limit - len(issues))
    visible = issues[:limit] + (outputs[-remaining:] if remaining else [])
    if not visible:
        visible = steps[-limit:]
    key = f"pipeline-run-step-{parent_ref}"
    with st.container(border=True, gap="small"):
        st.markdown("**Step results**")
        for step in visible:
            target = groups.get(step.get("target_group"))
            label = str(step["label"])
            if target:
                label = f"{target} · {label}"
            status = _status(step["status"])
            if _needs_review(step) and status.lower() not in _ISSUES:
                status += " · Check batches"
            with st.container(horizontal=True, vertical_alignment="center"):
                st.button(label, type="tertiary", icon=":material/arrow_forward:",
                          key=key + "-jump-" + step["id"], on_click=st.session_state.update,
                          args=({section_key(parent_ref): "Steps", key: step["id"],
                                 key + "-search": "", key + "-status": [], key + "-target": ""},))
                st.caption(" · ".join(filter(None, (status, step["output_summary"]))))
        if len(steps) > len(visible):
            st.button(f"See all {len(steps):,} steps", key=key + "-all-steps",
                      on_click=st.session_state.update,
                      args=({section_key(parent_ref): "Steps", key + "-search": "",
                             key + "-status": [], key + "-target": ""},))


def _campaign_card(execution, status):
    from mn_molecular_design_studio.pipeline_monitor import campaign_progress

    report = campaign_progress(execution, status)
    if not report:
        return
    with st.container(border=True, gap="xsmall"):
        with st.container(horizontal=True, vertical_alignment="center"):
            st.markdown("**Campaign progress**", width="content")
            st.badge(report["badge"], color=report["color"])
            st.space("stretch")
            st.markdown(f"**{report['heading']}**", width="content")
        if report["fraction"] is not None:
            st.progress(report["fraction"])
        if report["details"]:
            st.write(" · ".join(report["details"]))
        if report["limits"]:
            st.caption(" · ".join(report["limits"]))
        if report["linked"]:
            st.caption("Source · Linked job report")


def render_pipeline_steps(parent_ref, parent, graph, execution, linked, *, run_dir=None, user_id=None, history=None):
    from .pipeline_history import read_history, with_history

    if not parent_ref.startswith("cluster:"):
        history = read_history(parent, execution, run_dir)
    execution = with_history(execution, history)
    _campaign_card(execution, parent.get("status"))
    key = f"pipeline-run-step-{parent_ref}"
    view = pipeline_run_results.project_steps(parent_ref, parent, graph, execution, linked,
                                              run_dir=run_dir, step_id=st.session_state.get(key))
    steps = view["steps"]
    if not steps:
        st.caption("Step execution has not been recorded for this run.")
        return
    if user_id and graph.get("id"):
        _decision_reports(user_id, graph["id"], steps, key)
    active_group = ""
    if target_groups := view.get("target_groups"):
        st.dataframe(pd.DataFrame([
            {"Target": group["name"], "Inputs": group["input_count"], "Outputs": group["outputs"],
             "Saved to Data Browser": group["published"],
             "Steps": " · ".join(f"{count} {status}" for status, count in group["statuses"].items())}
            for group in target_groups
        ]), hide_index=True, width="stretch")
        labels = {group["id"]: group["name"] for group in target_groups}
        active_group = st.selectbox("Show steps for", ["", *labels], format_func=lambda value: labels.get(value, "All targets"),
                                    key=key + "-target")
        if active_group:
            steps = [step for step in steps if step.get("target_group") == active_group]
    steps = _step_controls(steps, key)
    if not steps:
        st.info("No steps match these filters.")
        return
    from mn_molecular_design_studio.pipeline_monitor import monitor_graph
    cards = {card["id"]: card for card in monitor_graph(parent_ref, parent, graph, execution, linked)["cards"]}
    rows = [{"Step": step["label"], "Status": cards[step["id"]]["status"],
             "Progress": (cards[step["id"]]["detail"] if cards[step["id"]]["detail"] != step["output_summary"] else ""),
             "Outputs": step["output_summary"],
             "Batches": " · ".join(f"{count} {status.replace('_', ' ')}"
                                   for status, count in step["worker_batch_statuses"].items())}
            for step in steps]
    ids = [step["id"] for step in steps]
    inputs = []
    if run_dir is not None and not parent_ref.startswith("cluster:"):
        inputs = [node for node in pipeline_run_results.saved_input_steps(graph, execution) if node in ids]
    click_key = key + "-click-" + hashlib.sha256(repr(ids).encode()).hexdigest()[:16]
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch",
                 column_config={"Step": st.column_config.ButtonColumn(
                     "Step", type="tertiary", alignment="left", key=click_key,
                     on_click=_select_step, args=(click_key, key, ids),
                 )})
    with st.container(horizontal=True, vertical_alignment="center"):
        st.caption("Select a step to inspect its results and batches.")
        final = [n["id"] for n in graph.get("nodes", []) if (n.get("data") or {}).get("kind") == "results"
                 and n["id"] in ids]
        if len(final) == 1 and run_dir is not None and not parent_ref.startswith("cluster:"):
            st.button("View collected outputs", key=key + "-final", on_click=st.session_state.update,
                      args=({key: final[0], key + "-" + final[0] + "-collected": True},))
        if len(inputs) == 1:
            st.button("View saved inputs", key=key + "-inputs", on_click=st.session_state.update, kwargs={key: inputs[0]})
        elif inputs:
            st.caption("Select an input step to inspect its saved rows.")
        export = [{**row, "Step ID": step["id"], "Target group": step.get("target_group"),
                   "Run": parent_ref, "Error": (execution.get("nodes", {}).get(step["id"]) or {}).get("error")}
                  for row, step in zip(rows, steps)]
        st.download_button("Download steps CSV", table_csv(export), file_name="pipeline-steps.csv",
                           mime="text/csv", key=key + "-export", on_click="ignore")

    request = st.session_state.pop(key + "-open", None)
    step = view.get("step")
    if not step or step["id"] not in ids:
        return
    selected, label, direct = step["id"], step["label"], step["result_reference"]
    if direct and request == selected:
        open_step_job(direct, parent_ref, label)
        st.rerun(scope="app")

    render_step_details(step, parent_ref, graph, execution, run_dir, user_id, key, inputs)


def _job_assignments(state, parent_ref, run_dir, label, key):
    """Show only recorded worker allocations, never reconstruct devices from settings."""
    from mn_molecular_design_studio.pipeline_run_results import _job_reference

    workers = state.get("worker_nodes") or []
    if workers:
        st.markdown("**Workers**")
        for index, worker in enumerate(workers):
            name = config.display_name(worker.get("name") or worker.get("node_id")) or "Worker"
            counts = [name, _status(worker.get("status")), _device(worker.get("gpu_device"))]
            if worker.get("scored_count") is not None:
                counts.append(f"{worker['scored_count']:,} scored")
            if worker.get("failed_count"):
                counts.append(f"{worker['failed_count']:,} failed")
            st.text(" · ".join(counts))
            codes = worker.get("job_codes") or [worker.get("job_code")]
            paths = worker.get("run_dirs") or [worker.get("run_dir")]
            with st.container(horizontal=True):
                for i, path in enumerate(paths[:10]):
                    code = codes[i] if i < len(codes) else None
                    node = worker.get("node_id")
                    local = not node or node == config.identity()
                    reference = (_job_reference(path, parent_ref, run_dir, node)
                                 if local or parent_ref.startswith("cluster:") else None)
                    if reference and st.button(f"Job {code or i + 1}", key=f"{key}-worker-{index}-{i}"):
                        open_step_job(reference, parent_ref, label)
                        st.rerun(scope="app")
                    elif not reference and code:
                        st.text(f"Job {code}")
            if len(paths) > 10:
                st.caption(f"Showing the first 10 of {len(paths):,} worker jobs.")
    elif not state.get("batches"):
        receipt = ((state.get("native_execution") or {}).get("allocation_receipts") or [{}])[-1]
        parts = []
        if state.get("job_code"):
            parts.append(f"Job {state['job_code']}")
        if receipt.get("cpu_cores"):
            count = receipt["cpu_cores"]
            parts.append(f"{count} CPU core" + ("" if count == 1 else "s"))
        if receipt.get("gpu_device") is not None:
            parts.append(_device(receipt["gpu_device"]))
        if parts:
            st.caption(" · ".join(parts))


def _recorded_inputs(graph, execution, selected, key):
    from pathlib import Path

    names = step_labels(graph)
    states = execution.get("nodes") or {}
    parents = [e["source"] for e in graph.get("edges") or [] if e.get("target") == selected and not e.get("loop_back")]
    shown = False
    sources = []
    for node in dict.fromkeys(parents or [selected]):
        output = (states.get(node) or {}).get("output") or {}
        sources.append(output)
        records = output.get("structure_paths") or output.get("sequence_set") or []
        if records:
            labels = [str(item.get("name") or "Sequence") if isinstance(item, dict) else Path(str(item)).name
                      for item in records[:12]]
            if len(records) > 12:
                labels.append(f"+{len(records)-12:,} more")
            st.text(" · ".join([names.get(node) or "Saved inputs", *labels]))
            shown = True
        elif node != selected and names.get(node):
            st.text("From " + names[node])
            shown = True
    tasks, noun = recorded_predictions(states.get(selected) or {}, sources)
    if tasks:
        unit = "prediction input" if noun == "input" else noun
        st.caption(f"{len(tasks):,} recorded {unit}{'' if len(tasks) == 1 else 's'}")
        page_size = 12
        pages = (len(tasks) + page_size - 1) // page_size
        page = st.number_input("Input page", 1, pages, key=key + "-input-page") if pages > 1 else 1
        start = (page - 1) * page_size
        labels = [prediction_label(task) or f"Input {i}"
                  for i, task in enumerate(tasks[start:start + page_size], start + 1)]
        st.text(" · ".join(labels))
        shown = True
    return shown


def render_step_details(step, parent_ref, graph, execution, run_dir, user_id, key, inputs):
    from mn_molecular_design_studio.pipeline_monitor import status_label, step_reason

    selected, label, direct = step["id"], step["label"], step["result_reference"]
    st.subheader(label, help=step.get("review"))
    state = (execution.get("nodes") or {}).get(selected) or {}
    caption = status_label(step["status"])
    parts = [step.get("result_label"), step.get("output_summary")]
    st.caption(" · ".join([caption, *dict.fromkeys(part for part in parts if part and part != label)]))
    _job_assignments(state, parent_ref, run_dir, label, key + "-" + selected)
    shown_inputs = _recorded_inputs(graph, execution, selected, key + "-" + selected)
    if selection := step.get("refold_selection"):
        st.caption(f"{selection['selected_models']:,} of {selection['input_models']:,} models sent downstream.")
        if selection["unranked_inputs"]:
            st.warning(f"{selection['unranked_inputs']:,} inputs had several models with no rank or confidence score.")
        if selection["missing_structure_inputs"]:
            st.warning(f"{selection['missing_structure_inputs']:,} inputs had no available structure.")
    reason = step_reason(graph, execution, step)
    if step["status"] == "blocked" and step["error"] == "An upstream step failed." and reason:
        st.warning(reason)
    elif step["error"]:
        st.error(str(step["error"]))
    elif reason:
        st.info(reason)
    if direct and st.button("Open tool results", key=key + "-tool-" + selected):
        open_step_job(direct, parent_ref, label)
        st.rerun(scope="app")
    if step["batches"]:
        _render_batches(step["batches"], key + "-batch-" + selected, parent_ref, label, user_id)
    if step["candidate_preview_available"]:
        _render_candidate_preview(run_dir, execution, selected, key + "-" + selected, graph)
    if selected in inputs:
        _render_saved_inputs(run_dir, execution, selected, key + "-" + selected)
    elif not (step["candidate_preview_available"] or step["batches"] or direct or step["error"] or reason
              or shown_inputs or state.get("worker_nodes") or step.get("output_summary")):
        st.caption("This step has no separate tool result.")
    graph_node = next((node for node in graph.get("nodes", []) if node.get("id") == selected), {})
    params = (graph_node.get("data") or {}).get("params")
    if params:
        panel = st.expander("Recorded step settings", key=key + "-settings-" + selected, on_change="rerun")
        if panel.open:
            with panel:
                render_result_details(st, params)



def recovery_controls(row, graph, execution, user_id, submit_api, *, can_submit=True):
    """Offer one explicit action, with the scope visible before it can queue anything."""
    from mn_molecular_design_studio.cluster.workstation_access import require_local
    from mn_molecular_design_studio.pipeline_recovery import recovery_plan

    if execution.get("recovery_history"):
        last = execution["recovery_history"][-1]
        st.caption(f"Resumed · {len(last['kept']):,} steps kept · {len(last['previous']):,} retried")
    if row.get("status") != "failed" or row.get("task_group") != "campaign":
        return
    try:
        plan = recovery_plan(graph, execution)
    except ValueError as exc:
        st.caption(str(exc))
        return
    if row.get("cluster_job_id") or row.get("owner_id") != user_id:
        st.caption("Recovery is available to the run owner on the original workstation.")
        return
    with st.popover("Review recovery", icon=":material/replay:"):
        st.markdown("**Resume this run**")
        for key in plan["failed"]:
            batches = [batch for node, batch in plan["batches"] if node == key]
            st.text(plan["labels"][key])
            if batches:
                st.caption(f"Retry {len(batches):,} failed batches · " + ", ".join(batches[:12]))
            else:
                st.caption("Retry this step with its submitted settings.")
        retained, blocked = len(plan["keep"]), len(plan["blocked"])
        st.caption(f"Keep {retained:,} recorded {'step' if retained == 1 else 'steps'} and all successful batches.")
        if blocked:
            st.caption(f"Continue {blocked:,} blocked {'step' if blocked == 1 else 'steps'} after the retry succeeds.")
        st.caption("Studio verifies saved files and checks that old jobs have stopped before queuing work.")
        try:
            require_local(user_id)
        except PermissionError:
            can_submit = False
            st.warning("This workstation is paused or unavailable to your account.")
        else:
            if not can_submit or not submit_api:
                st.warning("Submission is unavailable. Check your project access and scheduler status.")
        can_submit = bool(can_submit and submit_api)
        label = "Retry failed batches" if plan["batches"] else "Resume from failed step"
        if st.button(label, key="pipeline-resume-" + row["run_id"], type="primary", disabled=not can_submit):
            reference = "local:campaign:" + row["run_id"]
            try:
                reply = submit_api(f"/api/v1/executions/{reference}/pipeline-recovery", {"version": plan["version"]})
                if reply.get("status") != "accepted":
                    raise ValueError("The controller did not acknowledge the request. Refresh the run before retrying.")
            except (OSError, ValueError, RuntimeError) as exc:
                st.error(str(exc))
            else:
                st.session_state["pipeline-recovery-notice"] = row["run_id"]
                st.rerun(scope="app")


def render_monitor(row, graph, component, diagnostics, user_id, submit_api=None, can_submit=True):
    """Refresh only this saved execution, never the editable canvas or its draft."""
    from pathlib import Path
    from mn_molecular_design_studio.cluster.ui import _job_details_reference
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json_raw
    from mn_molecular_design_studio.logical_runs import TERMINAL
    from mn_molecular_design_studio.pipeline_monitor import monitor_graph
    from mn_molecular_design_studio.pipeline_history import read_history, with_history

    directory = Path(row["run_dir"])
    reference = _job_details_reference(row)
    key = "run-monitor-" + reference
    live = row.get("status") not in TERMINAL
    linked = row.get("children") or []

    @st.dialog("Step details", width="large")
    def inspect(step_id):
        execution = read_json_raw(directory / "graph_execution.json")
        execution = with_history(execution, read_history(row, execution, directory))
        view = pipeline_run_results.project_steps(reference, row, graph, execution, linked, run_dir=directory,
                                                  step_id=step_id)
        if not view.get("step"):
            st.info("This step is unavailable in the recorded run.")
            return
        inputs = pipeline_run_results.saved_input_steps(graph, execution)
        render_step_details(view["step"], reference, graph, execution, directory, user_id, key, inputs)
        if st.session_state.get("page") == "Job details":
            st.rerun(scope="app")

    @st.fragment(run_every=5 if live else None)
    def progress():
        execution = read_json_raw(directory / "graph_execution.json")
        current = read_json_raw(directory / "metadata.json").get("status") or row.get("status")
        # The header and graph live outside this fragment. Refresh them on transitions,
        # including a controller that only writes its graph after the monitor opens.
        if current != row.get("status") or (not graph.get("nodes") and
                                           read_json_raw(directory / "graph_snapshot.json").get("nodes")):
            st.rerun(scope="app")
        display = with_history(execution, read_history(row, execution, directory))
        monitor = monitor_graph(reference, {**row, "status": current}, graph, display, linked)
        if st.session_state.get("pipeline-recovery-notice") == row.get("run_id") and row.get("run_id"):
            st.session_state.pop("pipeline-recovery-notice")
            st.success("Recovery queued. Successful work stays with this run.")
        recovery_controls({**row, "status": current}, graph, execution, user_id, submit_api, can_submit=can_submit)
        _campaign_card(display, current)
        if not monitor["cards"]:
            if current in TERMINAL:
                st.info("No steps were recorded for this run. Open results to review its files and logs.")
            else:
                st.info("Waiting for the controller to record the submitted steps.")
            return
        with st.container(horizontal=True, vertical_alignment="center"):
            st.caption(monitor["summary"])
            if live:
                st.badge("Updating every 5 seconds", color="blue")
            st.space("stretch")
            issues = [c for c in monitor["cards"] if c["tone"] == "issue"]
            if issues and current in {"completed", "succeeded"}:
                st.caption(_review_count(issues, monitor["cards"]))
            jump = issues and st.button("Inspect first issue", key=key + "-first")
        event = component(monitor=monitor, key=key + "-canvas", default=None) or {}
        st.caption("Select a step to see its inputs, outputs, workers and batches.")
        choice = None
        if len(monitor["cards"]) > 10:
            cards = {card["id"]: card for card in monitor["cards"]}
            choice = st.selectbox("Find a step", list(cards), index=None, key=key + "-find",
                                  placeholder="Search by step name or status",
                                  format_func=lambda k: cards[k]["label"] + " · " + cards[k]["status"])
        if jump:
            inspect(issues[0]["id"])
        elif choice and choice != st.session_state.get(key + "-last-choice"):
            inspect(choice)
        elif (event.get("event") and event["event"] != st.session_state.get(key + "-event")
              and event.get("step") in {card["id"] for card in monitor["cards"]}):
            st.session_state[key + "-event"] = event["event"]
            inspect(event["step"])
        st.session_state[key + "-last-choice"] = choice
        if execution.get("nodes"):
            panel = st.expander("Execution details", key=key + "-details", on_change="rerun")
            if panel.open:
                with panel:
                    diagnostics(directory, graph)
    progress()
