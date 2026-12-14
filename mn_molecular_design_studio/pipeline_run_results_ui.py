"""Render pipeline steps and navigate to their tool and batch results."""

import pandas as pd
import streamlit as st

from mn_molecular_design_studio import pipeline_run_results
from mn_molecular_design_studio.cluster import config
from mn_molecular_design_studio.result_details_ui import render_result_details, result_field_label


def _status(value):
    return str(value or "unknown").replace("_", " ").capitalize()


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
    try:
        preview = pd.read_csv(path, usecols=lambda name: name in columns, nrows=pipeline_run_results.PREVIEW_LIMIT)
    except (OSError, ValueError, UnicodeError) as exc:
        st.warning(f"Could not read the shortlist preview. {exc}")
    else:
        visible = preview[[name for name in columns if name in preview]].rename(columns=columns)
        st.dataframe(visible, hide_index=True, width="stretch")
        if len(preview) == pipeline_run_results.PREVIEW_LIMIT:
            st.caption(f"Showing the first {len(preview)} ranked poses. The CSV includes all poses and structure references.")
    st.download_button("Download all ranked poses (CSV)", data=path.read_bytes, file_name=path.name,
                       mime="text/csv", key=key)


def _select_step(click_key, state_key, order):
    index = (st.session_state.get(click_key) or {}).get("row")
    if isinstance(index, int) and 0 <= index < len(order):
        st.session_state[state_key] = order[index]
        st.session_state[state_key + "-open"] = order[index]


def open_step_job(reference, parent_ref, step_label):
    st.session_state["pipeline-step-return"] = {"parent": parent_ref, "child": reference, "step": step_label}
    st.session_state["pipeline-final-results-reference"] = None
    st.session_state["selected-job-reference"] = reference
    st.session_state["page"] = "Job details"


def _open_batch(click_key, references, parent_ref, step_label):
    index = (st.session_state.get(click_key) or {}).get("row")
    if isinstance(index, int) and 0 <= index < len(references) and references[index]:
        open_step_job(references[index], parent_ref, step_label)


def _render_batches(batches, key, parent_ref, step_label, user_id):
    workstations = {node["id"]: node.get("name") or node["id"]
                    for node in st.session_state.get(f"cluster-nodes-snapshot:{user_id}", [])
                    if isinstance(node, dict) and node.get("id")}
    rows = []
    references = [row["result_reference"] for row in batches]
    for row in batches:
        node = row["workstation_id"]
        name = row["workstation_name"] or workstations.get(node) or node
        rows.append({
            "Batch": row["number"], "Results": "Open" if row["result_reference"] else "",
            "Status": _status(row["status"]), "Outputs": row["output_count"], "Inputs": row["input_count"],
            "Workstation": config.display_name(name) if name else "—",
            "Attempts": row["attempt_count"], "Detail": row["detail"],
        })
    st.dataframe(rows, hide_index=True, width="stretch",
                 column_config={"Results": st.column_config.ButtonColumn(
                     "Results", type="tertiary", key=key, pinned=True,
                     on_click=_open_batch, args=(key, references, parent_ref, step_label),
                 )})
    if not any(references):
        st.caption("No worker job is linked to the recorded batches.")


def _render_candidate_preview(run_dir, execution, step_id, key):
    panel = st.expander("Collected candidate preview", key=key + "-collected", on_change="rerun")
    if not panel.open:
        return
    with panel:
        preview = pipeline_run_results.candidate_preview(run_dir, execution, step_id)
        if preview is None:
            st.caption("The collected candidate file is unavailable.")
        elif preview.get("error"):
            st.caption(preview["error"])
        elif preview["rows"]:
            rows = [{"Candidate": row["candidate_id"], "Method": row["source_tool"],
                     **{result_field_label(name): value for name, value in row["metrics"].items()}}
                    for row in preview["rows"]]
            st.dataframe(rows, hide_index=True, width="stretch")
        else:
            st.caption("The collected file contains no candidate rows in the preview.")
        if preview and preview["truncated"]:
            st.caption(f"Showing a preview of up to {pipeline_run_results.PREVIEW_LIMIT} collected candidates.")


def render_pipeline_steps(parent_ref, parent, graph, execution, linked, *, run_dir=None, user_id=None):
    key = f"pipeline-run-step-{parent_ref}"
    view = pipeline_run_results.project_steps(parent_ref, parent, graph, execution, linked,
                                              run_dir=run_dir, step_id=st.session_state.get(key))
    steps = view["steps"]
    if not steps:
        st.caption("Step execution has not been recorded for this run.")
        return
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
    rows = [{"Step": step["label"], "Status": _status(step["status"]),
             "Outputs": step["ensemble_count"] or step["candidate_count"],
             "Batches": " · ".join(f"{count} {status.replace('_', ' ')}"
                                   for status, count in step["worker_batch_statuses"].items())}
            for step in steps]
    errors = sum(row["Status"] == "Failed" for row in rows)
    if errors:
        st.warning(f"{errors} {'step failed' if errors == 1 else 'steps failed'}. Select a failed step for its recorded error.")
    click_key = key + "-click"
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch",
                 column_config={"Step": st.column_config.ButtonColumn(
                     "Step", type="tertiary", alignment="left", key=click_key,
                     on_click=_select_step, args=(click_key, key, [step["id"] for step in steps]),
                 )})
    st.caption("Select a step to open its tool results or view its batches and execution details.")

    request = st.session_state.pop(key + "-open", None)
    step = view.get("step")
    if not step or active_group and step.get("target_group") != active_group:
        return
    selected, label, direct = step["id"], step["label"], step["result_reference"]
    if direct and request == selected:
        open_step_job(direct, parent_ref, label)
        st.rerun(scope="app")

    st.subheader(label)
    caption = _status(step["status"])
    if ensemble_count := step["ensemble_count"]:
        caption += f" · {ensemble_count:,} {'ensemble' if ensemble_count == 1 else 'ensembles'}"
    elif step["candidate_count"] is not None:
        caption += f" · {step['candidate_count']:,} collected candidate outputs"
    st.caption(caption)
    if selection := step.get("refold_selection"):
        st.caption(f"{selection['selected_models']:,} of {selection['input_models']:,} models sent downstream.")
        if selection["unranked_inputs"]:
            st.warning(f"{selection['unranked_inputs']:,} inputs had several models with no rank or confidence score.")
        if selection["missing_structure_inputs"]:
            st.warning(f"{selection['missing_structure_inputs']:,} inputs had no available structure.")
    if step["error"]:
        st.error(str(step["error"]))
    if direct:
        st.button("Open tool results", key=key + "-tool-" + selected, on_click=open_step_job,
                  args=(direct, parent_ref, label))
    if step["batches"]:
        _render_batches(step["batches"], key + "-batch-" + selected, parent_ref, label, user_id)
    if step["candidate_preview_available"]:
        _render_candidate_preview(run_dir, execution, selected, key + "-" + selected)
    if not (step["candidate_preview_available"] or step["batches"] or direct or step["error"]):
        st.caption("This step has no separate tool result.")
        graph_node = next((node for node in graph.get("nodes", []) if node.get("id") == selected), {})
        params = (graph_node.get("data") or {}).get("params")
        if params:
            with st.expander("Recorded step settings"):
                render_result_details(st, params)
