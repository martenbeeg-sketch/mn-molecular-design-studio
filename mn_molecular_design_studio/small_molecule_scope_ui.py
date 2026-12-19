"""Explore the collection, then resolve only the pose the reader opens."""
from __future__ import annotations

import base64
from collections import defaultdict
import io
import json
import sqlite3

import streamlit as st

from . import small_molecule_scope as scope
from .browser_home import _directory
from .browser_home_ui import _plain
from .database_actions_ui import read_only_workspace


@st.cache_data(show_spinner=False, max_entries=1024)
def _thumbnail(smiles):
    from rdkit import Chem
    from rdkit.Chem import Draw

    if not smiles or len(smiles) > 4000:
        return None
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or mol.GetNumAtoms() > 250:
            return None
        image = Draw.MolToImage(mol, size=(240, 136))
        output = io.BytesIO()
        image.save(output, format="PNG")
        return "data:image/png;base64," + base64.b64encode(output.getvalue()).decode()
    except (ValueError, RuntimeError, OSError):
        return None


def _selections(folder):
    saved = {}
    for path in folder.glob("*.json"):
        try:
            item = json.loads(path.read_text())
            if scope.digest(item["name"]) == path.stem:
                saved[item["name"]] = set(item["members"])
        except (ValueError, KeyError, TypeError, OSError):
            continue
    return saved


def _save(folder, name, keys):
    from .cluster.config import atomic_json

    folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    atomic_json(folder / (scope.digest(name) + ".json"),
                {"name": name, "members": [scope.digest(key) for key in keys]})


def _plot(rows, primary_name, compare_name, key):
    import plotly.graph_objects as go

    numeric = ["Compare", "Interface (REU)", "Pharmit (%)", "Interactions", "H-bonds"]
    choices = [m for m in numeric if any(r.get(m) is not None and r["Score"] is not None for r in rows.values())]
    choices.append("Distribution")
    def label(m):
        return compare_name if m == "Compare" else m

    choice = st.radio("Plot against", choices, horizontal=True, key=key + "-metric", format_func=label,
                      label_visibility="collapsed")
    points = [k for k, r in rows.items() if r["Score"] is not None and
              (choice == "Distribution" or r.get(choice) is not None)]
    if not points:
        st.caption("No reported scores in this selection.")
        return None
    xs = [rows[k]["Score"] for k in points]
    if choice == "Distribution":
        low, high = min(xs), max(xs)
        step = (high - low) / 24 or 1
        buckets = defaultdict(list)
        for k, x in zip(points, xs):
            buckets[min(23, int((x-low)/step))].append(k)
        active = sorted(buckets)
        groups = [buckets[i] for i in active]
        trace = go.Bar(x=[low + step*(i + 0.5) for i in active], y=list(map(len, groups)),
                       width=step * .94, marker_color="#28745d",
                       hovertemplate="%{y} compounds<extra></extra>")
        yaxis = "Compounds"
    else:
        groups = [[k] for k in points]
        trace = go.Scattergl(x=xs, y=[rows[k][choice] for k in points], mode="markers",
                             text=[k[0] for k in points], marker=dict(size=7, color="#24775c", opacity=.65),
                             hovertemplate="%{text}<br>%{x:.3f} · %{y:.3f}<extra></extra>")
        yaxis = label(choice)
    fig = go.Figure(trace)
    fig.update_layout(height=282, margin=dict(t=10, l=0, b=0, r=8), dragmode="select",
                      xaxis_title=primary_name, yaxis_title=yaxis, clickmode="event+select")
    event = st.plotly_chart(fig, width="stretch", on_select="rerun",
                            key=key + "-plot-" + choice, config={"displaylogo": False})
    indices = event.selection.point_indices
    st.caption(f"{len(points):,} plotted · Click or drag to filter the table. Double-click to clear.")
    if indices:
        return {k for i in indices if 0 <= i < len(groups) for k in groups[i]}


def _table(rows, key, folder, saved, list_key, *, inspector=None):
    if not rows:
        st.info("No compounds match. Clear a filter or change the selected run.")
        return None
    metrics = ["Score", "Compare", "Focus contact", "Other contact", "Review", "PoseBusters", *scope.MEASURES]
    if any(r["Poses"] != 1 for r in rows.values()):
        metrics.append("Poses")
    columns = ["Compound"] + [m for m in metrics if any(r.get(m) is not None for r in rows.values())]
    sort, direction, page = st.columns([3, 2, 2], vertical_alignment="bottom")
    metric = sort.selectbox("Sort all compounds by", columns, key=key + "-sort")
    descending = direction.selectbox("Order", ["Ascending", "Descending"], key=key + "-order") == "Descending"
    ordered = scope.ordered(rows, metric, descending)
    size = 25
    page_idx = page.selectbox("Page", range((len(ordered)+size-1)//size),
                              format_func=lambda i: f"{i*size+1}–{min((i+1)*size,len(ordered))} of {len(ordered):,}",
                              key=key + "-page-" + metric + str(descending))
    keys = ordered[size*page_idx:size*(page_idx+1)]
    records = [{"2D": _thumbnail(k[1]), "Compound": k[0], **{col: rows[k][col] for col in columns[1:]}} for k in keys]
    st.caption("Score and Compare follow the two runs above. Select a row for Mol* or multiple rows to save. "
               "Header sorting applies to this page.")
    event = st.dataframe(records, hide_index=True, width="stretch", height=min(408, 39+72*len(records)),
        row_height=72, on_select="rerun", selection_mode="multi-row", placeholder="—",
        column_config={"2D": st.column_config.ImageColumn(width=125),
                       "Compound": st.column_config.TextColumn(width="medium")},
        key=key + "-grid-" + scope.digest(keys))
    selected = [keys[i] for i in event.selection.rows if 0 <= i < len(keys)]
    with st.expander("Save selection"):
        choices = {"all": f"All {len(rows):,} filtered compounds"}
        if selected:
            choices = {"selected": f"{len(selected)} selected rows", **choices}
        st.caption("Private on this workstation. Reopening a list checks your current access to this collection.")
        pick, field, action = st.columns([3, 3, 2], vertical_alignment="bottom")
        choice = pick.selectbox("Include", list(choices), format_func=choices.get,
                                key=key + "-include-" + scope.digest(selected))
        name = field.text_input("List name", max_chars=80, key=key + "-save-name").strip()
        if name in saved:
            st.caption("This name is in use. Choose another name.")
        to_save = selected if choice == "selected" else ordered
        label = "Save 1 compound" if len(to_save) == 1 else f"Save {len(to_save):,} compounds"
        if action.button(label, disabled=not name or name in saved or read_only_workspace(), key=key + "-save"):
            try:
                _save(folder, name, to_save)
                st.session_state[list_key + "-open-list"] = name
                st.rerun()
            except OSError:
                st.error("Could not save this list.")
    st.session_state[list_key + "-picked"] = selected
    candidates = selected or (ordered if inspector is not None else keys)
    if len(candidates) == 1:
        return candidates[0]
    return (st if inspector is None else inspector).selectbox(
        "Inspect compound", candidates, format_func=lambda k: k[0] + " · " + k[1],
        key=key + "-inspect-" + scope.digest(candidates))


def _series(compounds):
    series = defaultdict(list)
    for by_run in compounds.values():
        for lane, rows in by_run.items():
            series[lane].extend(rows)
    def title(lane):
        engine, run = lane
        records = series[lane]
        target = " · ".join(records[0]["target"].split(" · ")[:2])
        units = {r["unit"] for r in records if r["Score"] is not None}
        return f"{scope.ENGINES.get(engine, engine)} · {target}" + (f" ({next(iter(units))})" if len(units) == 1 else "")
    names = {lane: title(lane) for lane in series}
    labels = {lane: label if list(names.values()).count(label) == 1 else label + " · " + lane[1]
              for lane, label in names.items()}
    return series, labels


def explore(database, user, compounds, cohort, flags, *, group=None, workflow_schema=None, submit=None):
    from . import scope_interactions_ui as maps, scope_batch_ui as batch
    lanes, names = _series(compounds)
    key = "screen-scope-" + scope.digest(cohort)
    folder = _directory(database, user) / key
    saved = _selections(folder)
    sort = sorted(lanes, key=lambda lane: (lane[0] not in ("unidock_pro", "rosetta_ligand"), names[lane]))
    section = st.segmented_control("Workspace", ["Overview", "Compounds", "Interactions", "Compare", "Analyze"],
                                   default="Overview", selection_mode="single", required=True, width="stretch",
                                   label_visibility="collapsed", key=key+"-section")
    exploring = section == "Interactions"
    a, b, c = st.columns([4, 4, 2], vertical_alignment="bottom")
    primary = a.selectbox("Focus run", sort, format_func=names.get, key=key + "-primary")
    alternatives = sorted((s for s in sort if s != primary), key=lambda s: s[0] != primary[0])
    other = b.selectbox("Compare with", [*alternatives, None],
                        format_func=lambda s: names.get(s, "No comparison"), key=key + "-other-" + scope.digest(primary))
    loaded = st.session_state.pop(key + "-open-list", None)
    if loaded in saved:
        st.session_state[key + "-saved"] = loaded
        st.success(f"Saved {_plain(loaded)} · {len(saved[loaded]):,} selected")
    if exploring:
        c = c.popover("Filters", icon=":material/tune:", width="stretch")
    selection = c.selectbox("Saved list", ["", *sorted(saved)], format_func=lambda s: s or "All compounds",
                            key=key + "-saved")
    subset = scope.selection_keys(compounds, saved[selection]) if selection else None
    focus = lanes[primary]
    search, filter_col = (c, c) if exploring else st.columns([2, 3])
    query = search.text_input("Find a compound", placeholder="ID, name or SMILES fragment",
                              key="screen-query", icon=":material/search:").strip()
    options = ["Has contacts", "Has H-bonds", "PoseBusters Pass", "PoseBusters Fail",
               *("Missing " + name for name in scope.CHECKS), *flags]
    if any(r.get("issue") for r in focus):
        options.insert(0, "Assessment error")
    filters = filter_col.multiselect("Filter compounds", options, key=key + "-filters-" + scope.digest(primary),
                                      placeholder="Contacts, quality or missing analyses")
    for flag in filters:
        if flag in flags:
            matches = {identity for identity, states in flags[flag].items() if "Pass" in states}
            subset = matches if subset is None else subset & matches
    rows = scope.project_rows(compounds, primary, other, query=query, filters=[f for f in filters if f not in flags],
                              subset=subset)
    count = sum(r["Poses"] > 0 for r in rows.values())
    stats, plots, more = (c, c, c) if exploring else st.columns([5, 2, 2], vertical_alignment="center")
    if exploring and (selection or query or filters):
        st.caption("Active filters · " + _plain(" · ".join(filter(None, [selection, query, *filters]))))
    noun = "compound" if len(rows) == 1 else "compounds"
    stats.markdown(f"**{len(rows):,} {noun}** · {count:,} in focus · {len(focus):,} poses in run")
    show_plots = section == "Compare" or (section in ("Compounds", "Overview") and
                                          plots.toggle("Score plots", key=key + "-plots"))
    notes = c if exploring else st
    if other and other[0] != primary[0]:
        notes.caption("The two engines use different scoring methods. Their numerical scales may differ.")
    if any(r["Poses"] > 1 for r in rows.values()):
        notes.caption("Scores use the unique representative when recorded, otherwise the median. Filters match one pose.")
    if flags:
        notes.caption("Earlier filters refer to side-chain H-bonds on original poses. Other filters apply to the focus run.")
    with (more.expander("Coverage") if exploring else more.popover("Coverage", width="stretch")):
        st.markdown("**Imported analyses · focus run**")
        coverage = []
        for field in scope.CHECKS:
            n = sum(row[field] is not None for row in focus)
            coverage.append({"Analysis": field, "Recorded": n, "Not reported": len(focus) - n})
        st.dataframe(coverage, hide_index=True, width="stretch")
        st.caption("Zero contacts and failed checks count as recorded. A dash means no value was reported.")
        if errors := sum(bool(r.get("issue")) for r in focus):
            st.caption(f"{errors:,} assessment errors. Filter by Assessment error to review those poses.")
    chart_key = key + scope.digest([primary, other, query, filters, selection, list(rows)])
    report_set, residue, kind, region = {}, None, "", ""
    if rows:
        saved_reports, new_reports, observations = maps.evidence(database, user, group, lanes)
        report_set = {**new_reports, **saved_reports}
        if section == "Overview":
            maps.overview(lanes, names, rows, saved_reports, new_reports, observations)
            if not query and not filters and not selection:
                return
        if section == "Interactions":
            # Keep the selected site and interaction type when switching the comparison target.
            site_key = key + scope.digest([primary, query, filters, selection])
            rows, report_set, residue, kind, region = maps.filter_contacts(
                rows, lanes, names, primary, other, saved_reports, new_reports, site_key)
        if section == "Analyze":
            batch.render(database, user, group, focus, rows, observations, report_set, workflow_schema, submit,
                         st.session_state.get(key+"-picked", []), chart_key,
                         st.session_state.get(key+"-interaction-selection", []))
            return
    if section == "Interactions":
        st.session_state[key+"-interaction-selection"] = list(rows)
    if rows and show_plots:
        if section == "Compare" and other:
            paired = sum(v["Score"] is not None and v["Compare"] is not None for v in rows.values())
            st.caption(f"{paired:,} compounds scored in both runs · {len(rows)-paired:,} without paired scores")
        mask = _plot(rows, names[primary], names.get(other), chart_key)
        if mask is not None:
            rows = {k: v for k, v in rows.items() if k in mask}
            st.markdown(f"**{len(rows):,} compounds in the plot selection**")
    if exploring and rows:
        table = st.expander(f"Compound table · {len(rows):,} matches · sort or save a list")
        inspector = st.empty()
        with table:
            identity = _table(rows, chart_key + scope.digest(list(rows)), folder, saved, key, inspector=inspector)
    else:
        identity = _table(rows, chart_key + scope.digest(list(rows)), folder, saved, key)
    if identity:
        return identity, primary, section, report_set, residue, kind, region


def inspect_pose(compounds, identity, primary, *, focus_pose=None):
    series = compounds[identity]
    rows = []
    for lane in sorted(series, key=lambda lane: (lane != primary, lane[0] != primary[0], lane)):
        group = series[lane]
        preferred = scope.representative(group)
        for r in sorted(group, key=lambda r: (r != preferred, r["replicate"] or 0, r["candidate"])):
            rows.append((r, len(group) > 1 and r == preferred))
    st.divider()
    st.subheader(_plain(identity[0]))
    st.caption(identity[1])
    labels, records = [], []
    for row, preferred in rows:
        target = " · ".join(row["target"].split(" · ")[:2])
        engine = scope.ENGINES.get(row["engine"], row["engine"])
        rep = f"{row['replicate']:g}" if row["replicate"] is not None else ""
        label = f"{target} · {engine}" + (f" · replicate {rep}" if rep else "")
        if preferred:
            label += " · representative"
        labels.append(label)
        records.append({"Target": target, "Engine": engine, "Replicate": rep + (" ★" if preferred else ""),
                        "Score": row["Score"], "Units": row["unit"], **{m: row[m] for m in (*scope.MEASURES, "PoseBusters")},
                        "Status": "Error" if row.get("issue") else row["status"], "Shortlist": row.get("shortlist")})
    if len(set(labels)) != len(labels):
        labels = [label + " · " + r["candidate"] for label, (r, _) in zip(labels, rows)]
    if primary not in series:
        st.info("No result in the focus run. The available poses are listed below.")
    for col in ("Replicate", "Shortlist", "Interactions", "H-bonds", "Pharmit (%)", "Interface (REU)", "PoseBusters"):
        if all(r[col] in (None, "") for r in records):
            for r in records:
                r.pop(col)
    if focus_pose:
        with st.expander("Scores and checks for all poses"):
            st.dataframe(records, hide_index=True, width="stretch", placeholder="—")
    else:
        st.dataframe(records, hide_index=True, width="stretch", height=min(324, 37+35*len(records)), placeholder="—")
    if any(len(group) > 1 for group in series.values()):
        st.caption("★ marks the unique saved representative. No star means there was no unique choice.")
        with st.expander("Replicate distributions"):
            import plotly.graph_objects as go

            for lane, group in series.items():
                scores = [r["Score"] for r in group if r["Score"] is not None]
                if len(scores) > 1:
                    fig = go.Figure(go.Box(x=scores, boxpoints="all", pointpos=0, jitter=.25, marker_color="#28745d"))
                    fig.update_layout(height=108, xaxis_title=scope.ENGINES.get(lane[0], lane[0]) + " · " + group[0]["unit"],
                                      margin=dict(t=5, b=5, l=5, r=5), showlegend=False, yaxis_visible=False)
                    st.plotly_chart(fig, width="stretch", key="screen-reps-" + scope.digest([lane, identity]))
    start = next((i for i, (row, _) in enumerate(rows) if row is focus_pose), 0)
    choice = st.selectbox("Inspect a pose", range(len(rows)), format_func=labels.__getitem__, index=start,
                          key="screen-choice-" + scope.digest([identity, primary, labels, start]))
    return rows[choice][0]


def viewer(data, name, key, receptor=None):
    from .docking_results import pose_visualizations
    from .engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component

    structures = pose_visualizations(data.decode("utf-8"), name,
                                    receptor_text=receptor.read_text() if receptor else None,
                                    receptor_name=receptor.name if receptor else "")
    molstar_custom_component(structures, key="screen-structure-" + key, height=440,
                             show_controls=False, show_structure_tools=False)
    is_complex = any(s.representation_type == "cartoon" for s in structures)
    title = name if len(name) <= 52 else name[:13] + "…" + name[-24:]
    st.caption("Verified coordinates · " + _plain(title) + ("" if is_complex else " · Ligand coordinates only"))
    return data, name, receptor, is_complex


def _measurement(field, value):
    if isinstance(value, float):
        value = f"{value:.2f}" if value % 1 else f"{value:g}"
        value += {"Pharmit (%)": "%", "Interface (REU)": " REU"}.get(field, " residues")
    return value if value is not None else "Not reported"


def analysis_panel(database, user, project, chosen, pose, workflow_schema, submit, contacts, details=None):
    from . import scope_analysis as analysis
    from .runtime import app_home


    st.markdown("**Analysis for this pose**")
    if chosen.get("issue"):
        st.warning("The imported assessment reported an error.")
        st.text(str(chosen["issue"])[:500])
    imported = [{"Analysis": label, "At import": _measurement(field, chosen[field])}
                for label, field in analysis.METHODS.values()]
    details = details or {}
    passed = scope.number(details.get("posebusters_passed_test_count"))
    failed = scope.number(details.get("posebusters_failed_test_count"))
    matched = scope.number(details.get("pharmit_features_matched"))
    required = scope.number(details.get("pharmit_features_required"))
    for entry in imported:
        if entry["Analysis"] == "PoseBusters" and passed is not None and failed is not None:
            entry["At import"] += f" · {passed:g} passed, {failed:g} failed"
        if entry["Analysis"] == "Pharmit" and matched is not None and required is not None:
            entry["At import"] += f" · {matched:g}/{required:g} features"
    st.dataframe(imported, hide_index=True, width="stretch")
    if not pose:
        return
    data, name, receptor, is_complex = pose
    ref = analysis.source_ref(chosen, data)
    key = "screen-analysis-" + ref
    followups = analysis.followups(database, user, project, ref) if database.path.is_file() else []
    for result in followups:
        workflow = "analysis." + result["method"].removeprefix("analysis.")
        label, metric = analysis.METHODS.get(workflow, (result["method"], "Score"))
        value = _measurement(metric, scope.measures(result["metrics"])[metric])
        with st.expander("Additional · " + _plain(label) + " · " + value):
            st.text(result["run"])
            if result["refined"] and st.toggle("Show refined pose", key=key + "-refined-" + result["refined"]):
                from .analysis_files import checksum

                refined = database.structure_file(user, result["refined"])
                if checksum(refined) != result["refined_digest"]:
                    raise ValueError("Refined coordinates could not be verified.")
                viewer(refined.read_bytes(), "refined.pdb", result["refined"])
            st.json(result["metrics"], expanded=False)
    if not is_complex:
        st.caption("Only the ligand is available. To add analysis, choose a pose with a verified receptor.")
        return
    if not st.toggle("Inspect or add analysis", key=key + "-open"):
        return
    if name.lower().endswith(".pdbqt") and data.count(b"ENDMDL") > 1:
        st.caption("Mol* and analysis use the first docking model in this replicate.")
    actions = {"inspect": "Inspect contacts now", **{m: v[0] for m, v in analysis.METHODS.items()}}
    method = st.selectbox("Analysis method", list(actions), format_func=actions.get, key=key + "-method",
                          index=None, placeholder="Interactions, PoseBusters, Pharmit or rescoring")
    if method is None:
        return
    if method == "inspect":
        from .selected_pose_interactions_ui import _show_pose_contacts

        first = data.split(b"ENDMDL", 1)[0] + b"ENDMDL\n" if name.endswith(".pdbqt") and b"ENDMDL" in data else data
        st.caption("Interactive inspection only. Choose Interactions to queue and retain a measurement.")
        with contacts:
            _show_pose_contacts(name, first, {"smiles": chosen["identity"][1]}, key + "-contacts",
                                receptor_name=receptor.name if receptor else "",
                                receptor_bytes=receptor.read_bytes() if receptor else None)
        return
    if chosen[analysis.METHODS[method][1]] is not None or any(
            row["method"] in (method, method.removeprefix("analysis.")) for row in followups):
        st.info("A result is already available. New measurements are kept separately.")
    if not project and chosen["owner"] != user["id"]:
        st.caption("Only the owner can queue analyses in this personal library.")
        return
    if (read_only_workspace() or database.root.resolve() != (app_home() / "database").resolve()
            or not workflow_schema or not submit):
        st.caption("Queueing is unavailable in this read-only view.")
        return
    try:
        prepared = analysis.prepared_pose(data, name, receptor, chosen["identity"][1])
    except (OSError, ValueError, RuntimeError, ImportError) as exc:
        st.warning("Cannot verify this analysis input. " + str(exc))
        st.caption("Review the original pose and ligand identity or select a different replicate.")
        return
    parameters = {}
    if method == "analysis.rosetta_fastrelax":
        st.caption("FastRelax refines the ligand before scoring. The imported pose stays unchanged.")
        a, b = st.columns(2)
        parameters["relax_repeats"] = a.number_input("Relax repeats", 1, 5, 1, key=key + "-repeats")
        parameters["pocket_radius"] = b.number_input("Pocket radius (Å)", 0., 12., 0., key=key + "-radius",
                                                     help="Zero keeps the receptor fixed.")
    try:
        if method == "analysis.pharmit_pose_match":
            from .engine.workflow_engine.workflows.pharmit_pose import parse_reference, stage_reference

            st.caption("Required receptor frame · SHA-256")
            st.code(prepared[3], language=None)
            query = st.file_uploader("Pharmit query in the same receptor frame", type=["json"], key=key + "-query")
            if not query:
                return
            if parse_reference(query.getvalue())["frame"]["receptor_sha256"] != prepared[3]:
                st.warning("This query belongs to a different receptor frame.")
                return
        st.caption("Save a verified complex in Evaluated structures and queue one job in the same project or personal library. "
                   "The saved input remains available if submission fails.")
        if st.button("Save input and queue analysis", type="primary", key=key + "-queue"):
            if method == "analysis.pharmit_pose_match":
                parameters["pharmacophore_query"] = str(stage_reference(user["id"], query.getvalue()))
            parameters["database_source"] = analysis.save_input(database, user, project, chosen, data, prepared)
            submit(workflow_schema(method), method, parameters, project, {}, actions[method])
    except (OSError, sqlite3.Error, ValueError, RuntimeError, ImportError) as exc:
        st.error(f"Could not prepare or queue this analysis. {exc}")
