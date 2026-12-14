"""One review editor for draft labels, recorded run steps and saved import reports."""
from __future__ import annotations

from collections import Counter
from dataclasses import asdict

import streamlit as st

from mn_molecular_design_studio import review_rules as rules
from mn_molecular_design_studio.data_browser_table import table_csv


def _defaults():
    return [asdict(step) for step in (
        rules.Rule(10, "If", "Name", "is blank", otherwise="Trim name"),
        rules.Rule(20, "While", "Name", "has extra spaces", then="Reduce spaces"),
        rules.Rule(30, "If", "Issues", "at least", "1", "Review", "Ready"),
        rules.Rule(40, "If", "Name", "is blank"),
    )]


def _editor(owner, key):
    programs = rules.load_programs(owner)
    current_key = key + "-current"
    if next_name := st.session_state.pop(key + "-load", None):
        st.session_state[key + "-program"] = next_name
    choose, load = st.columns([4, 1], vertical_alignment="bottom")
    selected = choose.selectbox("My review rules", ["", *sorted(programs, key=str.casefold)],
        format_func=lambda value: value or "Start with cleanup and review", key=key + "-program")
    reload = load.button("Load", key=key + "-reload", width="stretch", help="Replace the rules below with this selection.")
    if reload or current_key not in st.session_state:
        current = programs.get(selected) or {"name": "", "revision": None, "rules": _defaults()}
        edit = st.session_state.get(current_key, {}).get("edit", 0) + 1
        st.session_state[current_key] = {**current, "edit": edit}
    current = st.session_state[current_key]
    if selected != current["name"]:
        st.info("Choose Load to replace the current edits with your selection.")
    widget = key + "-edit-" + str(current["revision"]) + "-" + str(current["edit"])
    if notice := st.session_state.pop(key + "-notice", None):
        st.success(notice)
    st.caption("Rules run in order on each row. Then and Else rejoin at the next rule. "
               "While repeats a cleanup until its test is false. Matching is case-sensitive.")
    column = st.column_config
    def select(label, options, default):
        return column.SelectboxColumn(label, options=list(options), default=default, required=True)

    edited = st.data_editor(current["rules"], hide_index=True, num_rows="dynamic", width="stretch",
        column_config={
            "order": column.NumberColumn("Order", min_value=1, max_value=999, step=1, required=True, width=70),
            "mode": select("Rule", ["If", "While"], "If"),
            "field": select("Field", rules.FIELDS, "Status"),
            "test": select("Test", rules.TESTS, "is"),
            "value": column.TextColumn("Value", max_chars=100),
            "then": select("Then / Do", rules.ACTIONS, "Review"),
            "otherwise": select("Else", rules.ACTIONS, "Continue"),
            "limit": column.NumberColumn("Limit", min_value=1, max_value=rules.MAX_REPEAT, step=1,
                                          default=8, required=True, width=70),
        }, key=widget)
    for row in edited:
        if row.get("value") is None:
            row["value"] = ""
    with st.expander("How to edit the rules"):
        st.write("Use the last row to add a rule. Change Order to move it. Select rows to delete them. "
                 "Use an empty Value for is blank or has extra spaces. Issues is a whole number.")
        st.write("Ready, Review and Skip are labels. Continue leaves the row as it is. "
                 "Trim name removes outer whitespace. Reduce spaces replaces each pair of spaces with one. "
                 "Strip prefix removes the matching prefix once. To remove repeated prefixes, use While with "
                 "Name starts with and set Else to Continue. A stalled or unfinished loop stops the row for review.")
    try:
        compiled = rules.compile_rules(edited)
    except ValueError as exc:
        st.warning(str(exc))
        return
    left, right = st.columns([4, 1], vertical_alignment="bottom")
    name = left.text_input("Rule set name", value=current["name"], max_chars=80,
        placeholder="Save for reuse on this workstation", key=widget + "-name").strip()
    if right.button("Save rules", disabled=not name, key=key + "-save", width="stretch"):
        expected = current["revision"] if name.casefold() == current["name"].casefold() else None
        try:
            stored = rules.save_program(owner, name, edited, expected)
        except (ValueError, OSError) as exc:
            st.error(str(exc))
        else:
            st.session_state[current_key] = {**stored, "edit": 0}
            st.session_state[key + "-load"] = name
            st.session_state[key + "-notice"] = "Review rules saved."
            st.rerun()
    return compiled


def render_review(owner, key, rows):
    try:
        compiled = _editor(str(owner), key)
    except OSError:
        st.error("Could not read the saved review rules. Check workstation storage.")
        return
    if not compiled:
        return
    output = [rules.review(compiled, **row) for row in rows]
    if not output:
        st.info("No rows to preview.")
        return
    counts = Counter(row["Decision"] for row in output)
    st.subheader("Review preview")
    st.caption(" · ".join(f"{key} {count:,}" for key, count in sorted(counts.items())))
    st.dataframe(output, hide_index=True, width="stretch",
        column_order=["Decision", "Name", "Original name", "ID", "Status", "Issues", "Trace"])
    st.download_button("Download review CSV", table_csv(output), file_name="review.csv",
                       mime="text/csv", key=key + "-csv", on_click="ignore")
    return output


def review_draft(owner, key, drafts):
    st.subheader("Row cleanup")
    st.caption("Try a rule on step names or reuse these rules in import history. "
               "The preview changes no records and starts no jobs.")
    options = {draft["graph"]["id"]: draft["graph"] for draft in drafts}
    source = st.selectbox("Preview source", ["", *options],
        format_func=lambda value: f"{options[value]['name']} · {value[:8]}" if value else "Example rows",
        key=key + "-source")
    if not source:
        rows = [dict(name="  Table    A  ", identifier="001", status="valid", issues=0),
                dict(name="Table A", identifier="002", status="duplicate", issues=1),
                dict(name="", identifier="003", status="empty", issues=1)]
        render_review(owner, key, rows)
        return
    graph = options[source]
    names = Counter(node["data"]["label"].strip().casefold() for node in graph["nodes"])
    connected = {edge[end] for edge in graph["edges"] for end in ("source", "target")}
    rows = []
    for node in graph["nodes"]:
        name = node["data"]["label"]
        issues = [label for condition, label in ((node["id"] not in connected, "isolated"),
            (names[name.strip().casefold()] > 1, "duplicate"), (not name.strip(), "blank")) if condition]
        rows.append(dict(name=name, identifier=node["id"], status=", ".join(issues) or "connected", issues=len(issues)))
    st.caption("Issues count isolated steps, duplicate labels and blank labels. "
               "Only changed names marked Ready can be applied to a copy.")
    output = render_review(owner, key, rows)
    if not output:
        return
    changes = {row["ID"]: row["Name"] for row in output if row["Decision"] == "Ready"
               and row["Original name"] != row["Name"] and row["Name"].strip()}
    if changes and st.button(f"Edit a copy with {len(changes)} updated labels", key=key + "-copy"):
        return {**graph, "nodes": [{**node, "data": {**node["data"], "label": changes[node["id"]]}}
            if node["id"] in changes else node for node in graph["nodes"]]}
