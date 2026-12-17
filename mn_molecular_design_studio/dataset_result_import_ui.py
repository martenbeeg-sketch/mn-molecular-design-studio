"""Pick accessible saved outputs from the Data browser inside Datasets import."""
from __future__ import annotations

from collections import Counter
import hashlib

import streamlit as st

from mn_molecular_design_studio import data_browser, data_browser_ui, database_ui, datasets
from mn_molecular_design_studio.database_actions_ui import ERRORS, _chosen_files, selection_summary
from mn_molecular_design_studio.database_browser_labels import run_label, tool_label
from mn_molecular_design_studio.dataset_import_ui import _footer, _go
from mn_molecular_design_studio.navigation import discard_import


def _runs(database, user, projects):
    """Use the same saved outcomes and campaign grouping as the Data browser."""
    if not database.path.is_file():
        return [], {}
    cache = data_browser_ui._cache(database)
    index = cache.get_index(database, user, scope="all", collection="library",
                            hide_smoke_test=False, include_related=True, hide_pipeline_batches=True)
    index["project_names"] = {p["id"]: p["name"] for p in projects}
    if not index["runs"]:
        return [], {}
    groups = set().union(*(run["group_ids"] for run in index["runs"].values()))
    subject = data_browser._subject(index, groups)
    outcomes = [o for o in cache.get_saved_results(database, index, subject)
                if o["outcome_kind"] not in {"Imported molecule", "Reference molecule"}]
    available = {r["run_key"]: r for o in outcomes for r in o["originals"] if r["run_key"]}
    runs = {}
    families = cache.get_subjects(index, combine_campaigns=True)
    for family in sorted(families, key=lambda f: f["updated_at"], reverse=True):
        keys = family["run_keys"] & available.keys()
        if not keys:
            continue
        run = index["runs"][min(keys)]
        project = index["project_names"].get(run["project_id"])
        station = ", ".join(sorted(family["workstations"] - {"local"}))
        name = " · ".join(filter(None, (run_label(family["name"]), project, station)))
        runs[family["id"]] = (name, keys)
        for key in keys:
            del available[key]
    for key, row in available.items():
        runs[key] = (row["run_id"] or row["collection"], {key})
    repeated = Counter(name for name, _ in runs.values())
    for key, (name, keys) in runs.items():
        if repeated[name] > 1:
            run_id = index["runs"].get(min(keys), {}).get("run_id")
            runs[key] = (f"{name} · {run_label(run_id)} · {key[:6]}", keys)
    return outcomes, runs


def _entries(outcomes, keys):
    """One row per exact file, or one row for a result without coordinates."""
    selection = {"run_keys": keys}
    rows = data_browser.listed_results(outcomes, selection=selection, structures=True)
    represented = {e["outcome"]["id"] for e in rows}
    rows.extend(e for e in data_browser.listed_results(outcomes, selection=selection)
                if e["outcome"]["id"] not in represented)
    # A row index alone must never re-target a selection when the library changes.
    return {(e["id"], e["result"]["id"], e["result"]["group_id"], e["result"]["molecule_id"], e["structure_id"]): e
            for e in rows}


def _rows(entries, *, show_run=True):
    rows = []
    for entry in entries:
        result = entry["result"]
        sid = entry["structure_id"]
        model = result.get("model")
        role = result.get("receipt", {}).get("representation_role")
        label = {"generated_design": "Generated", "refolded_validation": "Refolded"}.get(role)
        if not label:
            label = f"Model {model}" if model is not None and str(model) else "Structure"
        rows.append({"Name": result["name"], "Result": entry["outcome"]["outcome_kind"],
                     "Tool": tool_label(result["tool"]), "Structure": f"{label} · {sid[-6:]}" if sid else "No coordinates",
                     **({"Run": run_label(result["run_id"])} if show_run else {})})
    return rows


def _inspect(database, user, entries, *, show_run):
    from mn_molecular_design_studio.datasets_ui import render_components

    if not entries:
        raise ValueError("No outputs remain in this run. Go back and choose a different run.")
    ids = list(entries)
    signature = hashlib.sha256(repr(ids).encode()).hexdigest()[:16]
    previous = set(st.session_state.get("molecular-import-result-ids", []))
    st.caption("Select one or more rows. Each structure is listed separately.")
    table = st.dataframe(_rows(entries.values(), show_run=show_run), hide_index=True, width="stretch",
        height=min(286, 40 + 36 * len(entries)), selection_mode="multi-row", on_select="rerun",
        selection_default={"selection": {"rows": [i for i, key in enumerate(ids) if key in previous]}},
        key="molecular-import-result-table-" + signature)
    selected = [ids[pos] for pos in table.selection.rows if 0 <= pos < len(ids)]
    st.session_state["molecular-import-result-ids"] = selected
    if selected:
        entry = entries[selected[-1]]
        record = data_browser.load_saved_record(database, user, entry["result"])
        sid = entry["structure_id"]
        if not record or (sid and sid not in {s["id"] for s in record["structures"]}):
            raise ValueError("This result is no longer available. Go back and choose a run again.")
        st.caption(f"{len(selected):,} selected · Previewing {entry['result']['name']}")
        if sid:
            data_browser_ui._render_structure(database, user, record, sid, select_structure=False,
                                              preview_key="molecular-import-result-view-")
        else:
            render_components(record, compact=True)
    if _footer(1).button("Review issues", type="primary", key="molecular-import-review", disabled=not selected):
        _go(2)


def _save(database, user, projects, project, sources, files):
    name = st.text_input("New dataset name", key="molecular-import-result-name", persist_state="session").strip()
    reference = database_ui._projects(projects, "molecular-import-result-project", default=project,
                                     label="Project reference (optional)", persist_state="session")
    st.caption("Find this selection in Datasets → From results. A project reference keeps access unchanged.")
    if _footer(3).button("Create dataset", type="primary", key="molecular-import-commit", disabled=not name):
        try:
            group = datasets.create_dataset(database, user, name, molecule_ids=list(sources), source_groups=sources,
                source_structures=files, project_ids=[reference] if reference else [], from_results=True)
        except ERRORS as exc:
            st.error(str(exc))
            st.caption("Your selection is still here. Check the destination or go back to review the results.")
            return
        st.session_state["molecular-database-flash"] = f"Saved {name} · {selection_summary(sources, files)}"
        st.session_state["datasets-open-group"] = group["id"]
        database_ui._reset_import()


def render_result_import(database, user, projects, project, step):
    outcomes, runs = _runs(database, user, projects)
    if step == 0:
        if not runs:
            st.info("No saved run outputs are available to import. Check the Data browser or choose another source.")
            if _footer(0).button("Browse results", key="molecular-import-results"):
                discard_import(st.session_state)
                st.session_state.update({"page": "Data Browser", "data-browser-view": "Results"})
                st.rerun(scope="app")
            return
        st.caption("Choose saved run or pipeline outputs. Scores and analyses stay with the original results.")
        if st.session_state.get("molecular-import-result-run") not in runs:
            st.session_state.pop("molecular-import-result-run", None)
        run = st.selectbox("Run or pipeline", list(runs), format_func=lambda key: runs[key][0],
                           key="molecular-import-result-run", persist_state="session")
        if _footer(0).button("Inspect data", key="molecular-import-inspect", type="primary"):
            if run != st.session_state.get("molecular-import-active-run"):
                st.session_state.pop("molecular-import-result-ids", None)
            st.session_state["molecular-import-active-run"] = run
            _go(1)
        return
    run = st.session_state["molecular-import-active-run"]
    if run not in runs:
        raise ValueError("This run is no longer available. Go back and choose another source.")
    name, keys = runs[run]
    entries = _entries(outcomes, keys)
    run_ids = {run_label(e["result"]["run_id"]) for e in entries.values()}
    st.text(f"{name} · {next(iter(run_ids))}" if len(run_ids) == 1 and name not in run_ids else name)
    if step == 1:
        _inspect(database, user, entries, show_run=len(run_ids) > 1)
        return
    ids = st.session_state["molecular-import-result-ids"]
    if not ids or not all(key in entries for key in ids):
        raise ValueError("Some selected results changed. Go back to inspect the available rows again.")
    selected = [entries[key] for key in ids]
    sources = {}
    for entry in selected:
        row = entry["result"]
        sources.setdefault(row["molecule_id"], row["group_id"])
    files, _ = _chosen_files(database, user, selected, choose=False)
    st.markdown("**" + selection_summary(sources, files) + "**")
    if step == 2:
        if len(sources) < len(selected):
            st.info("Repeated molecules are saved once with the first selected name and all selected structures.")
        if not files:
            st.info("No coordinates are attached. Only the molecular identities will be saved.")
        st.dataframe(_rows(selected, show_run=len(run_ids) > 1), hide_index=True, width="stretch",
                     height=min(286, 40 + 36 * len(selected)))
        st.caption("Scores and analyses stay with the original results.")
        if _footer(2).button("Choose destination", type="primary", key="molecular-import-next"):
            _go(3)
    else:
        _save(database, user, projects, project, sources, files)
