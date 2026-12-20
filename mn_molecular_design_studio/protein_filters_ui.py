"""Edit ProteinScope list and saved-run filters without altering the underlying collections."""
from __future__ import annotations

import csv

import streamlit as st

from .browser_home_ui import _plain
from .browser_selection import coordinate_role
from .data_browser import listed_results
from .protein_filters import (
    ANY, EVERY, FIRST, NAMES, SEQUENCES, STRUCTURES, assignment_label, filter_runs, list_matches,
    parse_list, saved_runs,
)

STATE = "data-browser-protein-filter"


def clear():
    st.session_state.pop(STATE, None)


def _list_controls(active):
    if not st.checkbox("Match a list of structures, names or sequences", value=bool(active.get("values")), key="protein-match-list"):
        return "", []
    kind = st.radio("Match by", [STRUCTURES, NAMES, SEQUENCES], horizontal=True,
                    index=[STRUCTURES, NAMES, SEQUENCES].index(active.get("kind") or STRUCTURES), key="protein-match-kind")
    hint = {STRUCTURES: "Use exact Structure IDs from the browser CSV. Each model is matched separately.",
            NAMES: "Use full result names, candidate IDs or molecule IDs. Exact matches ignore case.",
            SEQUENCES: "Match a complete saved protein chain, including chains in complexes. Multiline FASTA is supported."}
    st.caption(hint[kind])
    text = st.text_area("One value per line", "\n".join(active.get("values", [])), height=100,
                        key="protein-match-text")
    file = st.file_uploader("Or add a list file", type=["txt", "csv", "tsv", "fasta", "fa", "faa"],
                            max_upload_size=2, key="protein-match-file")
    try:
        values = parse_list(text, kind)
        if file:
            values = list(dict.fromkeys(values + parse_list(file.getvalue().decode("utf-8-sig"), kind)))
        return kind, values
    except (UnicodeError, csv.Error):
        st.warning("Use a UTF-8 text file with one value per line, FASTA or a CSV with a matching column heading.")
        return kind, []
    except ValueError as exc:
        st.warning(str(exc))
        return kind, []


def _run_controls(runs, active):
    st.markdown("**Saved Foldseek runs**")
    if not runs:
        st.caption("No Foldseek assignments linked to models in this folder. Only registered results are shown.")
        return {}, ANY
    summary = []
    for run in runs.values():
        values = list(run["assignments"].values())
        summary.append({"Run": run["label"], "Models": len(values), "Clusters": len({v[0] for v in values}),
                        "Representatives": sum(v[1] is True for v in values),
                        "Unresolved": len(run["conflicts"]) + len(run["missing"]),
                        "Recorded settings": " · ".join(sorted(run["settings"])) or "—", "Date": run["date"][:10]})
    st.dataframe(summary, width="stretch", hide_index=True, height=min(220, 38 + 36 * len(summary)))
    st.caption("Counts cover this folder. Unresolved or conflicting assignments are excluded. Cluster numbers belong to one run.")
    previous = active.get("rules", {})
    chosen = st.multiselect("Compare up to four runs", list(runs), default=[k for k in previous if k in runs],
                            format_func=lambda key: runs[key]["label"], key="protein-runs", max_selections=4,
                            placeholder="Choose runs to filter structures")
    combine = ANY
    if len(chosen) > 1:
        modes = [ANY, EVERY, FIRST]
        combine = st.radio("Keep models matching", modes, index=modes.index(active.get("combine", ANY)),
                           horizontal=True, key="protein-combine", help="First run only excludes matches from the other selected runs.")
    rules = {}
    for letter, key in zip("ABCD", chosen):
        run = runs[key]
        rule = previous.get(key, {})
        clusters = sorted({v[0] for v in run["assignments"].values()}, key=lambda x: (len(x), x))
        st.markdown(f"**{letter}** · " + _plain(run["label"]))
        left, right = st.columns([3, 2], vertical_alignment="center")
        selected = left.multiselect("Clusters in " + letter, clusters, key="protein-clusters-" + key,
                                    default=[c for c in rule.get("clusters", []) if c in clusters],
                                    label_visibility="collapsed", placeholder="All clusters")
        representatives = right.checkbox("Representatives only", value=rule.get("representatives", False),
                                         key="protein-reps-" + key)
        rules[key] = {"clusters": selected, "representatives": representatives}
    return rules, combine


def exact_structures(active):
    return bool(active.get("rules")) or active.get("kind") == STRUCTURES


def apply(index, entries, active, runs):
    missing = []
    if active.get("kind"):
        entries, missing = list_matches(index, entries, active["kind"], active["values"])
    if active.get("rules"):
        entries = filter_runs(entries, runs, active["rules"], active["combine"])
    return entries, missing


@st.dialog("Lists & Foldseek", width="large")
def edit(database, user, index, cache, index_filters, inventory, selection, listing, active):
    if cache.get_index(database, user, **index_filters) is not index:
        st.warning("The available results changed. Reopen this filter to refresh the models.")
        return
    models = listed_results(inventory, selection=selection, structures=True)
    runs = saved_runs(database, index, models)
    kind, values = _list_controls(active)
    rules, combine = _run_controls(runs, active)
    draft = dict(kind=kind, values=values, rules=rules, combine=combine)
    structures = listing == "All saved structures" or exact_structures(draft)
    entries = models if structures else listed_results(inventory, selection=selection)
    matches, missing = apply(index, entries, draft, runs)
    if missing:
        with st.expander(f"{len(missing):,} of {len(values):,} list entries not found in this folder"):
            st.text("\n".join(missing[:20]))
            if len(missing) > 20:
                st.caption("Showing the first 20 unmatched values.")
    unit = "structures" if structures else "results"
    if len(rules) > 1:
        any_run, _ = apply(index, entries, {**draft, "combine": ANY}, runs)
        shared, _ = apply(index, entries, {**draft, "combine": EVERY}, runs)
        st.caption(f"{len(any_run):,} match at least one run · {len(shared):,} match every run")
    st.info(f"{len(matches):,} of {len(entries):,} {unit} in this folder match before other filters.")
    if exact_structures(draft):
        st.caption("The table will show individual saved models. Clear this filter to return to your previous listing.")
    if (st.session_state.get("data-browser-page-selection") or {}).get("selected"):
        if listing != "All saved structures" and exact_structures(draft) != exact_structures(active):
            st.caption("Changing between results and individual models clears the current checks.")
        else:
            st.caption("Checked rows stay selected even when hidden by these filters.")
    with st.container(horizontal=True):
        if st.button("Apply filters", type="primary", key="protein-apply", disabled=bool(kind and not values) or not (kind or rules)):
            st.session_state[STATE] = draft
            st.rerun()
        if st.button("Clear filters", key="protein-clear-dialog", disabled=not active):
            clear()
            st.rerun()


def filtered(database, index, entries, active):
    rules = active.get("rules", {})
    runs = saved_runs(database, index, entries) if rules else {}
    selected = [runs[key] for key in rules if key in runs]
    with st.container(horizontal=True, vertical_alignment="center"):
        details = []
        if active.get("kind"):
            details.append(f"{active['kind']} · {len(active['values']):,} listed")
        if selected:
            details.append(f"{len(selected)} Foldseek runs · " + active["combine"] if len(selected) > 1 else "Foldseek")
        if exact_structures(active):
            details.append("Individual models")
        st.caption(" · ".join(details))
        st.button("Clear filters", key="protein-clear", on_click=clear)
    if len(selected) != len(rules):
        st.warning("A selected Foldseek run is unavailable. Edit or clear Lists & Foldseek.")
        return [], []
    legend = []
    for letter, run, rule in zip("ABCD", selected, rules.values()):
        label = "Representatives" if rule["representatives"] else "All members"
        clusters = rule["clusters"]
        if clusters:
            label += " · clusters " + ", ".join(clusters[:5]) + ("…" if len(clusters) > 5 else "")
        legend.append(f"**{letter}** · " + _plain(run["label"] + " · " + label))
    if legend:
        st.caption("   /   ".join(legend))
    matches, _ = apply(index, entries, active, runs)
    return matches, selected


def model_name(name, entry):
    row = entry["result"]
    role = coordinate_role(row)
    model = role.split()[0] if role else (f"Model {row['model']}" if row.get("model") else "")
    return f"{model} · {name}" if model else name


def assignment_caption(entry, selected):
    st.caption("   /   ".join(f"**{letter}** · " + _plain(assignment_label(run, entry["structure_id"]))
                             for letter, run in zip("ABCD", selected)))


def decorate_table(rows, columns, entries, selected):
    """Only decorate the display copies. Cached result rows keep their original names."""
    config = {f"Foldseek {letter}": st.column_config.TextColumn(
        "Foldseek " + letter, width=124,
        help=run["label"] + " · Cluster, role (Rep = representative) and saved size in parentheses. A dash means no linked record.")
        for letter, run in zip("ABCD", selected)}
    position = columns.index("Name") + 1 if "Name" in columns else 0
    columns[position:position] = list(config)
    for row, entry in zip(rows, entries):
        if "Name" in row:
            row["Name"] = model_name(row["Name"], entry)
        for label, run in zip(config, selected):
            row[label] = assignment_label(run, entry["structure_id"])
    return config
