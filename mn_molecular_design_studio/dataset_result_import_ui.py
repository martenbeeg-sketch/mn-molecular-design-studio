"""Pick accessible saved outputs from the Data browser inside Datasets import."""
from __future__ import annotations

from collections import Counter, defaultdict
import hashlib

import streamlit as st

from mn_molecular_design_studio import data_browser, data_browser_ui, database_ui, datasets
from mn_molecular_design_studio.database_actions_ui import ERRORS, _chosen_files, selection_summary
from mn_molecular_design_studio.database_browser_labels import run_label, tool_label
from mn_molecular_design_studio.dataset_import_ui import _footer, _go
from mn_molecular_design_studio.navigation import discard_import, open_project_results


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
    available = defaultdict(list)
    for outcome in outcomes:
        for original in outcome["originals"]:
            if original["run_key"]:
                available[original["run_key"]].append((original, outcome))
    runs = {}
    families = cache.get_subjects(index, combine_campaigns=True)
    for family in sorted(families, key=lambda f: f["updated_at"], reverse=True):
        keys = family["run_keys"] & available.keys()
        if keys:
            runs[family["id"]] = _source(index, family["name"], keys, available)
            for key in keys:
                del available[key]
    for key, items in available.items():
        row = items[0][0]
        runs[key] = _source(index, row["run_id"] or row["collection"], {key}, available)
    repeated = Counter(run["label"] for run in runs.values())
    for key, run in runs.items():
        if repeated[run["label"]] > 1:
            run["label"] += f" · {run['ids'][0]} · {key[:6]}"
    return outcomes, runs


def _source(index, name, keys, available):
    # Derive search text from eligible outputs only. A campaign may also
    # contain hidden child batches and unrelated reference inputs.
    rows = [item for key in keys for item in available[key]]
    runs = [index["runs"][key] for key in keys]
    projects = sorted({index["project_names"].get(run["project_id"]) for run in runs} - {None, ""})
    stations = sorted({station for run in runs for station in run["workstations"]} - {"", "local", index.get("local_node")})
    tools = sorted({tool_label(row["tool"]) for row, _ in rows if row["tool"]})
    kinds = sorted({outcome["outcome_kind"] for _, outcome in rows})
    targets = {outcome.get("target_name") for _, outcome in rows}
    ids = sorted({r["run_id"] for r in runs})
    label = " · ".join(filter(None, (run_label(name), ", ".join(projects), ", ".join(stations))))
    updated = max(run["updated_at"] for run in runs)[:16].replace("T", " ")
    search = " ".join(filter(None, [label, updated, *ids, *tools, *kinds, *targets,
                                    *(r["name"] for r in runs), *(r["collection"] for r, _ in rows)]))
    return dict(label=label, keys=keys, ids=ids, tools=tools, kinds=kinds, updated=updated,
                search=search.casefold(), name=run_label(name))


def _other_sources(project):
    st.caption("This list uses saved outputs in Data browser. A completed job can still have no saved molecules. "
               "Open My results to review the job and save eligible outputs. Designs need a recorded pass or an "
               "explicit selection. Scores and analyses stay with the original results.")
    with st.container(horizontal=True):
        if st.button("Open My results", key="molecular-import-jobs", icon=":material/query_stats:"):
            discard_import(st.session_state)
            open_project_results(st.session_state, project or "")
            st.rerun(scope="app")
        if st.button("Browse results", key="molecular-import-results", icon=":material/folder_copy:"):
            discard_import(st.session_state)
            st.session_state.update({"page": "Data Browser", "data-browser-view": "Results"})
            st.rerun(scope="app")


def _choose_run(outcomes, runs, project):
    if not runs:
        st.info("No saved run outputs are available to import.")
        _other_sources(project)
        _footer(0)
        return
    query = st.text_input("Find a run or pipeline", placeholder="Name, run ID, project, tool, target or workstation",
                          key="molecular-import-result-search", persist_state="session").casefold().split()
    matches = {key: run for key, run in runs.items() if all(term in run["search"] for term in query)}
    run_id = None
    if not matches:
        st.info("No saved runs match this search. Clear the search or try a tool or project name.")
    else:
        # A selectbox can retain a previous label at the same numeric position.
        # Bind the widget to this list and keep only the chosen ID across searches.
        options = list(matches)
        previous = st.session_state.get("molecular-import-chosen-run")
        token = hashlib.sha256(repr([(key, matches[key]["label"]) for key in options]).encode()).hexdigest()[:16]
        run_id = st.selectbox("Run or pipeline", options, format_func=lambda key: matches[key]["label"],
                              key="molecular-import-result-run-" + token,
                              index=options.index(previous) if previous in matches else 0)
        st.session_state["molecular-import-chosen-run"] = run_id
        run = matches[run_id]
        rows = _entries(outcomes, run["keys"]).values()
        molecules = {r["result"]["molecule_id"] for r in rows}
        files = {(None, r["result"]["molecule_id"], r["structure_id"]) for r in rows if r["structure_id"]}
        with st.container(border=True, gap="xxsmall"):
            st.markdown("**" + selection_summary(molecules, files) + "**")
            st.text(" · ".join(filter(None, (", ".join(run["kinds"]), ", ".join(run["tools"]), run["updated"]))))
            identifiers = run["ids"]
            st.caption(("Run ID · " + identifiers[0]) if len(identifiers) == 1
                       else f"{len(identifiers):,} runs in this pipeline")
    with st.expander("Missing a run?"):
        _other_sources(project)
    if _footer(0).button("Choose outputs", key="molecular-import-inspect", type="primary", disabled=not matches):
        if run_id != st.session_state.get("molecular-import-active-run"):
            _set_selection([])
            for part in ("filter", "query", "page", "focus", "include", "name"):
                st.session_state.pop(_PICK + part, None)
        st.session_state["molecular-import-active-run"] = run_id
        _go(1)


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


_PAGE_SIZE = 50
_PICK = "molecular-import-result-"
_SELECTION = _PICK + "ids"


def _model(entry):
    if not entry["structure_id"]:
        return "No coordinates"
    result = entry["result"]
    model = result.get("model")
    role = result.get("receipt", {}).get("representation_role")
    label = {"generated_design": "Generated", "refolded_validation": "Refolded"}.get(role)
    if model is not None and str(model):
        return f"{label} · {model}" if label else f"Model {model}"
    return label or "Structure"


def _rows(entries, *, show_run):
    rows = []
    for entry in entries:
        result = entry["result"]
        rows.append({"Name": result["name"], "Structure": _model(entry), "Tool": tool_label(result["tool"]),
                     "Result": entry["outcome"]["outcome_kind"],
                     **({"Run": run_label(result["run_id"])} if show_run else {})})
    # Keep similar models distinguishable without showing opaque IDs on every row.
    repeated = Counter((row["Name"], row["Structure"]) for row in rows)
    for row, entry in zip(rows, entries):
        if repeated[row["Name"], row["Structure"]] > 1:
            row["Structure"] += " · " + (entry["structure_id"] or entry["id"])[-8:]
    return rows


def _matches(entry, terms):
    result = entry["result"]
    text = " ".join(str(item) for item in (result["name"], result["molecule_id"], result.get("candidate"),
                    tool_label(result["tool"]), result["run_id"], entry["outcome"].get("target_name"),
                    entry["structure_id"], _model(entry), entry["outcome"]["outcome_kind"]) if item).casefold()
    return all(term in text for term in terms)


def _set_selection(keys):
    st.session_state[_SELECTION] = keys
    # Recreate the table with the new checkmarks after a bulk or preview action.
    st.session_state[_PICK + "revision"] = st.session_state.get(_PICK + "revision", 0) + 1


def _checked(table_key, page):
    """Apply changes only to this snapshot, preserving selection order across pages."""
    positions = st.session_state[table_key]["selection"]["rows"]
    checked = [page[i] for i in positions if 0 <= i < len(page)]
    removed = set(page).difference(checked)
    previous = dict.fromkeys(st.session_state[_SELECTION])
    added = [key for key in checked if key not in previous]
    if added:
        st.session_state[_PICK + "focus"] = added[-1]
        st.session_state[_PICK + "follow-check"] = True
    st.session_state[_SELECTION] = [key for key in previous if key not in removed] + added


def _preview(database, user, entry):
    from mn_molecular_design_studio.datasets_ui import render_components

    result = entry["result"]
    record = data_browser.load_saved_record(database, user, result)
    sid = entry["structure_id"]
    if not record or (sid and sid not in {s["id"] for s in record["structures"]}):
        raise ValueError("This result is no longer available. Go back and choose a run again.")
    if sid:
        data_browser_ui._render_structure(database, user, record, sid, select_structure=False,
                                          preview_key=_PICK + "view-")
    render_components(record, compact=True)
    with st.expander("Output details"):
        st.text(" · ".join(filter(None, (tool_label(result["tool"]), entry["outcome"]["outcome_kind"],
                                         entry["outcome"].get("target_name")))))
        st.caption("Run ID · " + result["run_id"])
        if result.get("candidate"):
            st.text(f"Candidate · {result['candidate']}")
        if sid:
            structure = next(s for s in record["structures"] if s["id"] == sid)
            st.text(structure["label"])
            st.caption("Structure ID · " + sid)
        evaluation = record.get("selected_evaluation") or {}
        if record["scores"] and (not sid or evaluation.get("representation_id") == sid):
            st.caption("Scores stay with the original result.")
            st.dataframe([{"Score": k, "Value": str(v)} for k, v in record["scores"].items()],
                         hide_index=True, width="stretch")


def _page_of_outputs(matches):
    count = len(matches)
    if count <= _PAGE_SIZE:
        return matches
    pages = (count + _PAGE_SIZE - 1) // _PAGE_SIZE
    page = st.selectbox("Page", range(pages),
        format_func=lambda i: f"{i*_PAGE_SIZE+1:,}–{min(count, (i+1)*_PAGE_SIZE):,} of {count:,}",
        label_visibility="collapsed", key=_PICK + "page", persist_state="session")
    return matches[page*_PAGE_SIZE:(page+1)*_PAGE_SIZE]


def _first_page():
    st.session_state.pop(_PICK + "page", None)


def _inspect(database, user, entries, *, show_run):
    if not entries:
        raise ValueError("No outputs remain in this run. Go back and choose a different run.")
    previous = st.session_state.get(_SELECTION, [])
    selected = [key for key in previous if key in entries]
    if len(previous) != len(selected):
        st.warning("Some outputs are no longer available and were removed. Check your selection before continuing.")
    st.session_state[_SELECTION] = selected
    chosen = set(selected)
    left, right = st.columns([3, 2], gap="medium")
    with left:
        search, filters = st.columns([3, 2])
        terms = search.text_input("Find outputs", placeholder="Name, target, tool or ID", on_change=_first_page,
                                  key=_PICK + "query", persist_state="session").casefold().split()
        mode = filters.selectbox("Show", ["All outputs", "With coordinates", "Without coordinates", "Selected only"],
                                 key=_PICK + "filter", on_change=_first_page, persist_state="session")
        matches = [key for key, entry in entries.items() if
                   (mode == "All outputs" or (mode == "Selected only" and key in chosen)
                    or (mode == "With coordinates" and key[-1]) or (mode == "Without coordinates" and not key[-1]))
                   and (not terms or _matches(entry, terms))]
        page = _page_of_outputs(matches)
        if not matches:
            st.info("No matching outputs. Clear the search or choose All outputs.")
        else:
            with st.container(horizontal=True, vertical_alignment="center"):
                st.caption(f"{len(matches):,} of {len(entries):,} outputs")
                st.button("Select all matches" if len(matches) > len(page) else "Select all", type="tertiary",
                          key=_PICK + "all", on_click=_set_selection, disabled=chosen.issuperset(matches),
                          args=(list(dict.fromkeys([*selected, *matches])),))
                if len(matches) > len(page):
                    st.button("Select page", type="tertiary", key=_PICK + "select-page", on_click=_set_selection,
                              disabled=chosen.issuperset(page), args=(list(dict.fromkeys([*selected, *page])),))
            rows = _rows([entries[key] for key in page], show_run=show_run)
            signature = hashlib.sha256(repr(page).encode()).hexdigest()[:16]
            table_key = f"{_PICK}table-{signature}-{st.session_state.get(_PICK + 'revision', 0)}"
            st.dataframe(rows, hide_index=True, width="stretch", height=min(325, 40 + 36 * len(page)),
                         selection_mode="multi-row", on_select=lambda: _checked(table_key, page),
                         selection_default={"selection": {"rows": [i for i, key in enumerate(page) if key in chosen]}},
                         key=table_key)
        if selected:
            hidden = len(chosen.difference(page))
            with st.container(horizontal=True, vertical_alignment="center"):
                st.markdown(f"**{len(selected):,} selected**" + (f" · {hidden:,} outside this page" if hidden else ""))
                st.button("Clear selection", key=_PICK + "clear", type="tertiary", on_click=_set_selection, args=([],))
            st.caption(selection_summary({key[3] for key in selected},
                                         {(None, key[3], key[4]) for key in selected if key[4]}))
        else:
            st.caption("Check rows to include them. Each model has its own row. Previewing leaves the selection unchanged.")
    if page:
        with right:
            focus = st.session_state.get(_PICK + "focus")
            preview_key = _PICK + "preview-" + signature
            follow = st.session_state.pop(_PICK + "follow-check", False)
            if focus in page and (follow or preview_key not in st.session_state):
                st.session_state[preview_key] = page.index(focus)
            pos = st.selectbox("Preview", range(len(page)), key=preview_key,
                               format_func=lambda i: rows[i]["Name"] + " · " + rows[i]["Structure"])
            # Follow new checks, while allowing independent browsing from the preview.
            st.session_state[_PICK + "focus"] = key = page[pos]
            if key in chosen:
                st.button("Remove from selection", key=_PICK + "remove", on_click=_set_selection,
                          args=([item for item in selected if item != key],))
            else:
                st.button("Add to selection", key=_PICK + "add", on_click=_set_selection, args=([*selected, key],))
            _preview(database, user, entries[key])
    if _footer(1).button("Review selection", type="primary", key="molecular-import-review", disabled=not selected):
        _go(2)


def _members(selected, files):
    """Show one row per saved membership with exactly the retained versions."""
    retained = {sid for _, _, sid in files}
    models = defaultdict(dict)
    labels = _rows(selected, show_run=False)
    members = {}
    tools = defaultdict(dict)
    for entry, label in zip(selected, labels):
        result = entry["result"]
        mid = result["molecule_id"]
        members.setdefault(mid, result["name"])
        tools[mid][label["Tool"]] = None
        if entry["structure_id"] in retained:
            models[mid].setdefault(entry["structure_id"], label["Structure"])
    return [{"Molecule": name, "Structures": len(models[mid]),
             "Models to save": ", ".join(models[mid].values()) or "No coordinates",
             "Source tool": ", ".join(tools[mid])} for mid, name in members.items()]


def _review(selected, rows, files, *, show_run, snapshot):
    if len(rows) < len(selected):
        st.caption(f"{len(selected):,} outputs share {len(rows):,} unique molecule{'s' if len(rows) != 1 else ''}. "
                   "Repeated molecules keep the first selected name and metadata."
                   + (" Each selected file is saved once." if files else ""))
    if not files:
        st.caption("This dataset will contain the molecular identities only. Tools that need a 3D structure "
                   "will need coordinates from another source.")
    elif any(not row["Structures"] for row in rows):
        st.caption("Rows marked No coordinates keep their molecular identity. They cannot supply a 3D structure.")
    st.dataframe(rows, hide_index=True, width="stretch", height=min(325, 40 + 36 * len(rows)),
                 key=_PICK + "members")
    with st.expander("Selected outputs and sources"):
        st.dataframe(_rows(selected, show_run=show_run), hide_index=True, width="stretch",
                     height=min(286, 40 + 36 * len(selected)))
    st.caption("Scores and analyses stay with the original results. Use Back to change the selected models.")
    reviewed = st.session_state.get(_PICK + "reviewed")
    st.session_state[_PICK + "reviewed"] = snapshot
    if _footer(2).button("Continue to save", type="primary", key="molecular-import-next"):
        if reviewed == snapshot:
            _go(3)
        st.warning("The selection changed. Check the updated list before continuing.")


def _unavailable(message, step, back_to):
    st.error(message)
    if _footer(step, back=False).button("Choose run" if back_to == 0 else "Choose outputs",
                                        key="molecular-import-back", icon=":material/arrow_back:"):
        _go(back_to)


def _use_name(suggestion):
    st.session_state[_PICK + "name"] = suggestion


def _save(database, user, projects, project, sources, files, run_name, selected):
    from mn_molecular_design_studio.dataset_import_ui import library_matches

    library_matches(database, user, set(sources), by_id=True)
    suggestion = run_name[:220] + " · Selected outputs"
    field, action = st.columns([3, 1], vertical_alignment="bottom")
    name = field.text_input("New dataset name", key=_PICK + "name", persist_state="session",
                            placeholder=suggestion, max_chars=250).strip()
    action.button("Use suggested name", key=_PICK + "suggest", on_click=_use_name, args=(suggestion,),
                  disabled=name == suggestion, width="stretch")
    reference = database_ui._projects(projects, "molecular-import-result-project", default=project,
                                     label="Project reference (optional)", persist_state="session")
    st.caption("This personal dataset will open in Datasets → From results. Choose Sharing there to give others access. "
               "Project links leave access unchanged. The original results stay in Data browser.")
    if name and any(g["name"].casefold() == name.casefold()
                    for g in datasets.catalog(database, user, source="results",
                                              summary_cache=st.session_state.setdefault("saved-selection-summary-cache", {}))):
        st.warning("A saved selection already has this name. Saving creates a separate dataset. "
                   "Use a different name to tell them apart.")
    if _footer(3).button("Create dataset", type="primary", key="molecular-import-commit", disabled=not name):
        try:
            from mn_molecular_design_studio.dataset_inventory import OUTCOME_ORIGINS

            origins = {(entry["result"]["run_key"], entry["result"]["group_id"]) for entry in selected}
            member_origins = defaultdict(set)
            for entry in selected:
                kind = entry["outcome"]["outcome_kind"]
                member_origins[entry["result"]["molecule_id"]].add(OUTCOME_ORIGINS.get(kind, "Saved result"))
            group = datasets.create_dataset(database, user, name, molecule_ids=list(sources), source_groups=sources,
                result_sources=origins, member_origins=member_origins,
                source_structures=files, project_ids=[reference] if reference else [], from_results=True)
        except ERRORS as exc:
            st.error(str(exc))
            st.caption("Your selection is still here. If a file is unavailable, go Back to exclude the "
                       "structures or choose other outputs.")
            return
        st.session_state["molecular-database-flash"] = f"Saved {name} · {selection_summary(sources, files)}"
        st.session_state["datasets-open-group"] = group["id"]
        database_ui._reset_import()


def render_result_import(database, user, projects, project, step):
    outcomes, runs = _runs(database, user, projects)
    if step == 0:
        _choose_run(outcomes, runs, project)
        return
    run = st.session_state["molecular-import-active-run"]
    if run not in runs:
        _unavailable("This run is no longer available. Choose another source.", step, 0)
        return
    name, keys = runs[run]["label"], runs[run]["keys"]
    entries = _entries(outcomes, keys)
    run_ids = {run_label(e["result"]["run_id"]) for e in entries.values()}
    st.text(f"{name} · {next(iter(run_ids))}" if len(run_ids) == 1 and name not in run_ids else name)
    if step == 1:
        _inspect(database, user, entries, show_run=len(run_ids) > 1)
        return
    ids = st.session_state[_SELECTION]
    if not ids or not all(key in entries for key in ids):
        _unavailable("Some selected results changed. Check the remaining outputs again.", step, 1)
        return
    selected = [entries[key] for key in ids]
    sources = {}
    for entry in selected:
        row = entry["result"]
        sources.setdefault(row["molecule_id"], row["group_id"])
    include_key = _PICK + "include"
    has_files = any(entry["structure_id"] for entry in selected)
    if step == 2 and has_files:
        summary, choice = st.columns([3, 2])
        choice.checkbox("Include selected 3D structures", value=True, key=include_key, persist_state="session",
                        help="Clear this to save just the molecules, including their sequences or chemical identities.")
    else:
        summary = st.container()
    include = has_files and st.session_state.get(include_key, True)
    # Never infer a different model for a result with no selected coordinates.
    with_files = [entry for entry in selected if include and entry["structure_id"]]
    try:
        files, records = _chosen_files(database, user, with_files, choose=False)
    except ERRORS as exc:
        st.error(str(exc))
        st.caption("Go back to check the selected models or clear Include selected 3D structures on review.")
        _footer(step)
        return
    summary.markdown("**" + selection_summary(sources, files) + "**")
    # Require another review if the source membership, model or its file
    # metadata changes between the review page and the final button click.
    rows = _members(selected, files)
    digest = hashlib.sha256(repr((ids, rows, files)).encode())
    for versions in records.values():
        for version in versions:
            digest.update(repr((version["label"], version["path"], version["context"])).encode())
    snapshot = digest.hexdigest()
    if step == 2:
        _review(selected, rows, files, show_run=len(run_ids) > 1, snapshot=snapshot)
    elif st.session_state.get(_PICK + "reviewed") != snapshot:
        st.error("The selected outputs changed since review. Go back and check the dataset before saving.")
        _footer(step)
    else:
        _save(database, user, projects, project, sources, files, runs[run]["name"], selected)
