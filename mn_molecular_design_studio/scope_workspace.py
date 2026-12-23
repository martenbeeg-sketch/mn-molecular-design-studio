"""One compound and its exact poses stay in view while analysis panels change."""
from __future__ import annotations

import sqlite3

import streamlit as st

from . import scope_batch_ui as batch, scope_compound_list_ui, scope_interactions as sx
from . import scope_interactions_ui as maps, small_molecule_scope as scope, small_molecule_scope_ui as ui
from . import screening_index as screening
from .browser_home import _directory
from .browser_home_ui import _plain
from .ligand_pose_interactions_ui import PosePanels
from .md_atom_interactions import INTERACTIONS


def _layout():
    # Use the space left by the sidebar, including in the narrow in-app browser.
    st.html("""<style>
    .st-key-scope-navigation,.st-key-scope-controls,.st-key-scope-workbench {
        container-type:inline-size;
    }
    @container (min-width:840px) {
        .st-key-scope-workbench > div > .stHorizontalBlock > .stColumn:first-child {max-width:298px}
    }
    @container (max-width:960px) {
        .st-key-scope-controls > div > .stHorizontalBlock > .stColumn {flex:1 1 43%}
        .st-key-scope-controls > div > .stHorizontalBlock > .stColumn:nth-child(3) {flex:2 1 270px}
        .st-key-scope-controls > div > .stHorizontalBlock > .stColumn:last-child {flex:1 1 120px}
    }
    @container (max-width:839px) {
        :is(.st-key-scope-workbench,.st-key-scope-navigation) > div > .stHorizontalBlock > .stColumn {flex:1 1 100%}
    }
    @container (max-width:600px) {
        .st-key-scope-workbench .stHorizontalBlock > .stColumn {flex:1 1 100%}
    }
    </style>""")


def _score(row):
    return f"{row['Score']:.2f} {row['unit']}".strip() if row["Score"] is not None else "No score"


def _pose_picker(parent, candidates, reports, site, kind, region, key, linked=None):
    """No implicit substitution of another engine or target, even on a missing result."""
    if not candidates:
        return None
    if len(candidates) == 1:
        return candidates[0]
    preferred = scope.representative(candidates)
    initial = preferred if not (site or kind or region) else None
    initial = initial or sx.matching_pose(candidates, reports, site, kind, region) or preferred or candidates[0]
    options = {sx.row_id(r): r for r in candidates}
    widget = key+"-pose-"+scope.digest([list(options), sx.row_id(initial)])
    if linked is not None:
        st.session_state[widget] = sx.row_id(linked)

    def label(identifier):
        r = options[identifier]
        rep = f"Replicate {r['replicate']:g}" if r["replicate"] is not None else r["candidate"]
        if r.get("attempt"):
            rep = "Attempt " + r["attempt"][:8] + " · " + rep
        return rep + " · " + _score(r) + (" ★" if r is preferred else "")

    chosen = parent.selectbox("Pose", list(options), index=candidates.index(initial), format_func=label,
                              key=widget)
    return options[chosen]


def _pose_panel(parent, row, report, site, kind, region, mode, pairs, original, prefix):
    """Keep the original coordinates and the exact coordinates from a report distinguishable."""
    if row is None:
        parent.info("No pose of this compound in this run.")
        return
    engine = scope.ENGINES.get(row["engine"], row["engine"])
    heading = parent.container(horizontal=True, vertical_alignment="center", gap="small")
    title = f"**{_plain(row['identity'][0])}** · {_plain(engine)} · {_plain(_score(row))}"
    if mode != "Inspect":
        target = " · ".join(row["target"].split(" · ")[:2])
        title = f"**{_plain(engine)} · {_plain(target)}**  \n{_plain(row['identity'][0])} · {_plain(_score(row))}"
    heading.markdown(title, width="stretch")
    options = heading.popover("View")
    options.text(row["target"])
    options.code(row["identity"][1], language=None)
    status = parent.container(gap=None)
    if mode == "Inspect":
        structure, diagram = parent.columns(2, gap="small")
    else:
        structure = parent if mode == "Compare 3D" else None
        diagram = parent if mode == "Compare 2D" else None
    if structure is not None:
        structure = structure.container(border=True, gap=None)
    if diagram is not None:
        diagram = diagram.container(border=True, gap=None)
    if report:
        with pairs.expander(f"Atom pairs & downloads · {_plain(engine)} · {_plain(row['target'])}"):
            detail = st.container()
        panels = PosePanels(options, status, diagram, structure, detail)
        try:
            maps.show_report(report, row, site, kind, region, prefix=prefix, panels=panels)
        except (OSError, ValueError, KeyError, sqlite3.Error):
            status.warning("The saved map or its coordinates could not be verified. Check the original under Analyze.")
        return
    if row.get("saved_reports"):
        status.caption("Original pose · Open Saved analyses below to inspect the recorded checks.")
    else:
        status.caption("No contact map for this source. Showing available original data.")
    if structure is not None:
        with structure:
            try:
                original(row, prefix)
            except (OSError, ValueError, sqlite3.Error, StopIteration):
                st.warning("The original pose could not be verified.")
    if diagram is not None:
        image = ui._thumbnail(row["identity"][1])
        if image:
            diagram.image(image, width="stretch")
        diagram.caption("Compound from SMILES · no measured contacts shown."
                        if row.get("saved_reports") else
                        "Compound from SMILES · no measured contacts shown. Use Analyze to check available analyses.")


def _checks(compounds, identity, primary, names, group, observations, *, quality):
    """Keep imported metrics and later evaluations distinct, including zeros and failures."""
    metric = "PoseBusters" if quality else "Pharmit (%)"
    method = "posebusters" if quality else "pharmit_pose_match"
    extra = {sx.row_id(r): r["details"] for r in screening.comparison(group, identity)} if group else {}
    records = []
    for lane, entries in sorted(compounds[identity].items(), key=lambda item: item[0] != primary):
        for row in entries:
            ref = sx.row_id(row)
            measurements = [("Imported", row[metric], extra.get(ref, row.get("saved_checks", {})))]
            for report in observations.get(ref, ()):
                if report["method"].removeprefix("analysis.") == method:
                    fields = report["metrics"]
                    measurements.append((report["run"], scope.measures(fields)[metric], fields))
            for source, value, fields in measurements:
                entry = {"Run": names[lane], "Pose": row["candidate"], "Source": source, metric: value}
                if quality:
                    entry.update({"Passed tests": scope.number(fields.get("posebusters_passed_test_count")),
                                  "Failed tests": scope.number(fields.get("posebusters_failed_test_count")),
                                  "Issue": row.get("issue") if source == "Imported" else None})
                else:
                    entry.update({"Matched": scope.number(fields.get("pharmit_features_matched")),
                                  "Required": scope.number(fields.get("pharmit_features_required"))})
                records.append(entry)
    st.markdown("**" + ("PoseBusters checks" if quality else "Pharmit feature matches") + " · " + _plain(identity[0]) + "**")
    results = [r[metric] for r in records if r[metric] is not None]
    if not results:
        st.info("No overall result recorded. Open Analyze to check whether the original poses support this analysis.")
    elif quality:
        st.markdown(f":green-badge[{results.count('Pass')} passed]  :red-badge[{results.count('Fail')} failed]  "
                    f":gray-badge[{len(records)-len(results)} unreported]")
    if not quality:
        st.caption("Compare percentages only for the same query and receptor frame.")
    config = {} if quality else {metric: st.column_config.ProgressColumn(min_value=0, max_value=100, format="%.1f%%")}
    st.dataframe(records, column_config=config, hide_index=True, width="stretch", placeholder="—")


def _history(identity, series, names, reports, observations, history):
    st.markdown("**Saved sources · " + _plain(identity[0]) + "**")
    st.code(identity[1], language=None)
    records = []
    for lane, entries in series.items():
        for row in entries:
            ref = sx.row_id(row)
            records.append({"Run": names[lane], "Source ID": row["run"], "Pose": row["candidate"],
                            "Status": row["status"], "Map in selected source": ref in reports})
            for result in observations.get(ref, ()):
                records.append({"Run": result["method"], "Source ID": result["run"], "Pose": row["candidate"],
                                "Status": "Additional analysis", "Map in selected source": None})
    st.dataframe(records, hide_index=True, width="stretch", placeholder="—")
    history(identity)


def _clear_contacts(key):
    st.session_state[key+"-type"] = ""
    st.session_state[key+"-part"] = ""
    st.session_state[key+"-residue"] = None


def _filters(key, site, kind, region, workspace):
    if not (site or kind or region):
        return
    text = [maps._label(site) if site else "", INTERACTIONS[kind][0] if kind else "",
            {"BB": "Backbone", "SC": "Side chain"}.get(region), workspace.contact_group]
    if workspace.other_site and workspace.other_site != site:
        text.append("compared with " + maps._label(workspace.other_site))
    with st.container(horizontal=True, vertical_alignment="center"):
        st.markdown("**Contact filter** · " + _plain(" · ".join(filter(None, text))))
        st.button("Clear", icon=":material/close:", key=key+"-reset", on_click=_clear_contacts,
                  args=(workspace.filter_key,))


def _reset_plot(key):
    st.session_state[key+"-revision"] = st.session_state.get(key+"-revision", 0) + 1
    st.session_state.pop(key+"-plotted", None)


def _score_selection(rows, focus, other, chart_key, key, panel, bar):
    # Keep a selected plot mounted when switching tabs. Streamlit discards the
    # state of unmounted widgets, which would otherwise widen a batch silently.
    token = key+"-plotted"
    if not panel.open and st.session_state.get(token) != chart_key:
        return rows
    with panel:
        mask = ui._plot(rows, focus, other, chart_key + str(st.session_state.get(key+"-revision", 0)))
    if not mask:
        st.session_state.pop(token, None)
        return rows
    st.session_state[token] = chart_key
    with bar.container(horizontal=True, vertical_alignment="center"):
        st.markdown(f"**Score selection** · {len(mask):,} of {len(rows):,} compounds")
        st.button("Clear score selection", icon=":material/close:", key=key+"-clear-plot",
                  on_click=_reset_plot, args=(key,))
    return {i: r for i, r in rows.items() if i in mask}


def render(database, user, compounds, cohort, flags, group, workflow_schema, submit, *, original, inspect, history, linked=None):
    _layout()
    key = "screen-scope-" + scope.digest(cohort)
    folder = _directory(database, user) / key
    saved = ui._selections(folder)
    lanes, names = ui._series(compounds)
    runs = sorted(lanes, key=lambda lane: (lane[0] not in ("unidock_pro", "rosetta_ligand"), names[lane]))
    if linked is not None:
        st.session_state[key+"-primary"] = (linked["engine"], linked["run"])
        st.session_state[key+"-active"] = linked["identity"]
    toolbar = st.container(key="scope-controls")
    a, b, views, menu = toolbar.columns([3, 3, 3.2, 1.4], vertical_alignment="bottom")
    primary = a.selectbox("Focus run", runs, format_func=names.get, key=key+"-primary")
    alternatives = sorted((s for s in runs if s != primary), key=lambda s: s[0] != primary[0])
    other = b.selectbox("Compare with", [*alternatives, None],
                        format_func=lambda s: names.get(s, "No comparison"), key=key+"-other-"+scope.digest(primary))
    if other:
        mode = views.segmented_control("View", ["Inspect", "Compare 3D", "Compare 2D"], required=True,
                                       default="Inspect", width="stretch", key=key+"-mode")
    else:
        mode = "Inspect"
        views.caption("Choose another run to compare." if alternatives else "One run in this collection.")
    options = menu.popover("Filters", icon=":material/tune:", width="stretch")
    workspace_bar = st.container(gap=None)
    main = st.container(key="scope-workbench")
    rail, science = main.columns([1, 3], gap="small")
    rows, filters = ui.filter_compounds(compounds, lanes, primary, other, flags, saved, key, rail, options)
    if not rows:
        st.info("No compounds match. Change the search, saved list or filters.")
        return
    order = options.selectbox("Sort compounds by", ["Compound", "Score", "Interactions", "H-bonds", "Pharmit (%)"],
                              key=key+"-sort")
    descending = options.toggle("Descending", key=key+"-descending")
    imported, additional, observations = maps.evidence(database, user, group, lanes)
    with options.expander("Analysis coverage"):
        maps.overview(lanes, names, rows, imported, additional, observations)
    tabs = ["Interactions", "Quality", "Scores", "Pharmacophore", "History", "Table", "Analyze"]
    panels = dict(zip(tabs, st.tabs(tabs, key=key+"-analysis-view", on_change="rerun")))
    workspace = maps.ContactView()
    site_key = key + scope.digest([primary, filters])
    with panels["Interactions"]:
        rows, reports, site, kind, region = maps.filter_contacts(
            rows, lanes, names, primary, other, imported, additional, site_key, workspace=workspace)
        pairs = st.container()
    with workspace_bar:
        _filters(key, site, kind, region, workspace)
    if not rows:
        science.info("No matches for this contact filter.")
        return
    chart_key = key + scope.digest([primary, other, filters, site, kind, region, list(rows)])
    with panels["Scores"]:
        if other:
            paired = sum(v["Score"] is not None and v["Compare"] is not None for v in rows.values())
            st.caption(f"{paired:,} scored in both runs · {len(rows)-paired:,} missing a score. Engine scales can differ.")
        scores = st.container()
    rows = _score_selection(rows, names[primary], names.get(other), chart_key, key, panels["Scores"], workspace_bar)
    chart_key += scope.digest(list(rows))
    with panels["Table"]:
        ui._table(rows, chart_key, folder, saved, key, drawings=panels["Table"].open)
        if selected := st.session_state.get(key + "-picked"):
            from . import browser_shortlist, browser_shortlist_ui

            checks = [f for f in filters[2] if f not in flags]
            picks = list(browser_shortlist.table_poses(compounds, selected, primary, checks=checks,
                                                       contacts=workspace.matching_poses))
            with st.container(horizontal=True, vertical_alignment="center"):
                browser_shortlist_ui.add_checked(st, picks)
                st.caption(f"{len(picks):,} matching poses in the focus run · Each replicate stays separate.")
    with rail:
        identity = scope_compound_list_ui.render(rows, key, order, descending)
    series = compounds[identity]
    targets = [primary] if mode == "Inspect" else [primary, other]
    destinations = [science] if mode == "Inspect" else science.columns(2, gap="small")
    chosen = None
    for lane, panel in zip(targets, destinations):
        focus = site if lane == primary else workspace.other_site
        prefix = "screen-panel-" + scope.digest([cohort, lane, identity])
        pose = _pose_picker(panel, series.get(lane, []), reports, focus, kind, region, prefix,
                            linked=linked if lane == primary else None)
        if lane == primary:
            chosen = pose
            from .browser_connections_ui import pose_button

            pose_button(rail, pose)
        elif pose and site and not focus and sx.row_id(pose) in reports:
            panel.caption("No equivalent residue selected. Choose a site under Interactions to compare contacts.")
        _pose_panel(panel, pose, reports.get(sx.row_id(pose)) if pose else None, focus, kind, region,
                    mode, pairs, original, prefix)
        if pose and pose.get("compound_form"):
            from .compound_forms_ui import pose_details
            with panel:
                pose_details(database, user, pose, prefix)
        if pose and pose.get("saved_reports"):
            from .campaign_evidence_ui import render as show_reports
            with panel:
                show_reports(database, user, pose["candidate"], pose["saved_reports"], prefix)
    with scores:
        st.markdown("**Scores by pose · " + _plain(identity[0]) + "**")
        ui.pose_scores(compounds, identity, primary)
        rescored = [{"Run": names[lane], "Pose": row["candidate"], "Analysis": result["run"],
                     "Interface (REU)": scope.measures(result["metrics"])["Interface (REU)"]}
                    for lane, entries in series.items() for row in entries
                    for result in observations.get(sx.row_id(row), ())
                    if result["method"].removeprefix("analysis.") == "rosetta_fastrelax"]
        if rescored:
            st.markdown("**Additional FastRelax rescoring**")
            st.dataframe(rescored, hide_index=True, width="stretch", placeholder="—")
    for name in ("Quality", "Pharmacophore"):
        if panels[name].open:
            with panels[name]:
                _checks(compounds, identity, primary, names, group, observations, quality=name == "Quality")
    if panels["History"].open:
        with panels["History"]:
            _history(identity, series, names, reports, observations, history)
    if panels["Analyze"].open:
        with panels["Analyze"]:
            view = st.segmented_control("Analysis scope", ["Current pose", "Batch"], required=True,
                                        default="Current pose", key=key+"-analysis-scope")
            if view == "Batch":
                batch.render(database, user, group, lanes[primary], rows, observations, {**additional, **imported},
                             workflow_schema, submit, st.session_state.get(key+"-picked", []), chart_key)
            elif chosen:
                inspect(chosen)
            else:
                st.info("Choose a compound with a pose in the focus run.")
