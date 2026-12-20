"""Read the normalized endpoint observations. Never average distinct calculations."""
from __future__ import annotations

import csv
import io

import streamlit as st

from . import md_browser_ui
from .browser_home_ui import _plain
from .md_artifacts import safe_relative_parts
from .md_browser import endpoint_segments, study_observations
from .md_results_ui import _finite, _render_endpoint_details

METHODS = {"md.mmgbsa.gb": "MM/GBSA", "md.mmgbsa.pb": "MM/PBSA"}
TERMS = {"delta_g_bind_kcal_mol": "Binding ΔG", "delta_mm_kcal_mol": "Mechanical",
         "delta_solvation_kcal_mol": "Solvation", "delta_nonpolar_kcal_mol": "Nonpolar"}


def energy_rows(observations, study=""):
    rows = []
    for row in observations:
        if row["namespace"] not in METHODS:
            continue
        ctx = row["context"]
        params = ctx.get("sampling_parameters") or {}
        start, end = (_finite(params.get(k, params.get("mmgbsa_" + k))) for k in ("start_pct", "end_pct"))
        window = f"{start:g}–{end:g}%" if start is not None and end is not None and 0 <= start <= end <= 100 else "Unknown"
        history = bool(ctx.get("endpoint_superseded_by_run_id"))
        mismatch = ctx.get("trajectory_snapshot_matches") is False
        segments = endpoint_segments(ctx) or ((ctx["source_production_run_id"],) if ctx.get("source_production_run_id") else ())
        rows.append({"Study": study, "Replica": str(ctx.get("replica_index") or "Unknown"),
                     "Method": METHODS[row["namespace"]], "Window": window, "Segments": len(segments),
                     "Recorded": str(ctx.get("source_completed_at") or row["created_at"])[:16].replace("T", " "),
                     "Calculation": str(ctx.get("endpoint_run_id") or row["id"]),
                     "Status": "Superseded" if history else "Source mismatch" if mismatch else "Current",
                     "id": row["id"], **{k: _finite(row["metrics"].get(k)) for k in TERMS}})
    return sorted(rows, key=lambda r: (r["Recorded"], r["id"]), reverse=True)


def linked_segment(endpoint, observations):
    ctx = endpoint["context"]
    replica = ctx.get("replica_index")
    run = ctx.get("source_production_run_id")
    if not run or replica is None or ctx.get("trajectory_snapshot_matches") is False:
        return None
    segments = endpoint_segments(ctx)
    if segments and run not in segments:
        return None
    found = [row for row in observations if row["namespace"] == "md.production"
             and row["context"].get("source_production_run_id") == run
             and str(row["context"].get("replica_index")) == str(replica)
             and row["context"].get("study_id") == ctx.get("study_id")]
    return found[0] if len(found) == 1 else None


def _explore(rows, key):
    if not rows:
        st.info("No endpoint measurements are saved here.")
        return []
    history = sum(r["Status"] != "Current" for r in rows)
    left, right = st.columns(2, vertical_alignment="bottom")
    terms = [k for k in TERMS if any(r[k] is not None for r in rows)]
    with left:
        term = md_browser_ui._study_choice("Energy term", terms or list(TERMS), format_func=TERMS.get,
                                           key=key + "-term")
    include = history and right.checkbox(f"Include {history} historical or flagged measurements",
                                         key=key + "-history")
    selected = [r for r in rows if include or r["Status"] == "Current"]
    if not selected:
        st.info("Only historical or flagged measurements are available. Include them to review the records.")
        return []
    points = []
    for row in sorted(selected, key=lambda r: (r["Study"], r["Replica"], r["Method"])):
        if row[term] is not None:
            label = f"{row['Study']}  R{row['Replica']}".strip()
            points.append({**row, "Source": label, "Energy": row[term]})
    if points:
        st.vega_lite_chart(points, {
            "height": min(560, 160 + len({r["Source"] for r in points}) * 42),
            "mark": {"type": "point", "filled": True, "size": 125},
            "encoding": {
                "x": {"field": "Energy", "type": "quantitative", "title": TERMS[term] + " (kcal/mol)",
                      "scale": {"zero": False}},
                "y": {"field": "Source", "type": "nominal", "title": None, "sort": None,
                      "axis": {"grid": True, "labelOverlap": False}},
                "color": {"field": "Method", "type": "nominal", "legend": {"orient": "top", "title": None},
                          "scale": {"domain": list(METHODS.values()), "range": ["#147969", "#526cc5"]}},
                "shape": {"field": "Status", "type": "nominal", "legend": {"orient": "top", "title": None}
                          if include else None},
                "tooltip": [{"field": k, "type": "quantitative" if k == "Energy" else "nominal"}
                            for k in ("Source", "Method", "Energy", "Window", "Status", "Recorded", "Calculation")],
            }}, width="stretch")
        st.caption(f"{len(points)} of {len(selected)} measurements have this term. Each point is one saved calculation. "
                   "Windows are fractions of the source trajectory. Methods and windows may differ.")
    else:
        st.info("This term is missing from the selected records.")
    with st.expander("All terms and source calculations"):
        st.dataframe([{**{k: r[k] for k in ("Study", "Replica", "Method", "Window", "Segments", "Status", "Recorded", "Calculation") if r[k] != ""},
                       **{label + " (kcal/mol)": r[k] for k, label in TERMS.items()}} for r in selected],
                     hide_index=True, width="stretch")
    return selected


def _contributions(reader, report):
    payload = report.get("mmgbsa") or report
    if not isinstance(payload, dict) or payload.get("status") not in {None, "success", "completed"}:
        raise ValueError("Invalid endpoint payload.")
    artifacts = payload.get("artifacts") or {}
    if not isinstance(artifacts, dict):
        raise ValueError("Invalid endpoint artifacts.")
    path = artifacts.get("residue_decomposition_csv") or artifacts.get("per_residue_energies")
    if not path:
        st.caption("This report has no linked per-residue energy table.")
        return
    parts = safe_relative_parts(path)
    if parts[0] != "artifacts" or not parts[-1].endswith(".csv"):
        raise ValueError("Invalid contribution table reference.")
    text = reader.text(path, "Saved per-residue energy table")
    if text is None:
        st.caption("The linked per-residue energy table is loading or unavailable.")
        return
    records = csv.DictReader(io.StringIO(text))
    if not records.fieldnames or len(set(records.fieldnames)) != len(records.fieldnames):
        raise ValueError("Ambiguous contribution table headers.")
    data = list(records)
    if not data or any(None in r or None in r.values() for r in data):
        raise ValueError("Incomplete contribution table.")
    st.markdown("**Per-residue contributions**")
    st.dataframe(data, hide_index=True, width="stretch")
    st.caption("Original report labels and units. These rows are separate from contact occupancies.")


def detail(database, user, index, outcome, observations, prefix):
    rows = _explore(energy_rows(observations), prefix + "-energy")
    if not rows:
        return
    labels = {row["id"]: f"R{row['Replica']} · {row['Method']} · {row['Window']} · {row['Recorded']} · "
                         f"{row['Calculation']} · {row['Status']}" for row in rows}
    chosen = md_browser_ui._study_choice("Inspect calculation", list(labels), format_func=labels.get,
                                         key=prefix + "-energy-source")
    endpoint = next(o for o in observations if o["id"] == chosen)
    ctx = endpoint["context"]
    production = linked_segment(endpoint, observations)
    if ctx.get("trajectory_snapshot_matches") is False:
        st.warning("The archived trajectory differs from the original calculation source.")
    if ctx.get("endpoint_superseded_by_run_id"):
        st.warning("This calculation has been superseded.")
    if not production:
        st.caption("No unique source segment is available for structure linking.")
    elif len(endpoint_segments(ctx)) > 1:
        st.caption("This calculation spans several segments. The structure follows its recorded source segment.")
    if production:
        origin = st.session_state.get("ensemble-energy-origin", {})
        if origin.get("production") == production["id"] and origin.get("prefix") == prefix:
            st.button("Return to report", key=prefix + "-energy-back", on_click=_return, args=(origin,))
        else:
            md_browser_ui._report_links(observations, [], ctx["replica_index"], ctx["source_production_run_id"],
                                        prefix, contacts=False)
    if ctx.get("source_summary_relative_path"):
        try:
            reader = md_browser_ui._reader(database, user, index, outcome, endpoint)
            report = reader.report()
            if report is None:
                st.caption("The source report is loading or unavailable.")
            elif (report.get("success") is False or report.get("source_production_run_id")
                  and report["source_production_run_id"] != ctx.get("source_production_run_id")):
                st.warning("The report does not verify this calculation's source.")
            else:
                with st.expander("Method, sampling and source provenance"):
                    _render_endpoint_details(st, report, ctx)
                _contributions(reader, report)
        except (OSError, ValueError, csv.Error):
            st.warning("The report or its contribution table could not be verified. Saved measurements remain visible.")
    return production


def _return(origin):
    prefix, report = origin["prefix"], origin["report"]
    md_browser_ui._open_report(prefix, report, origin["replica"])
    st.session_state[prefix + "-report-view-" + report] = origin["view"]
    st.session_state.update(origin["filters"])
    if origin["site"]:
        st.session_state[origin["pick"]] = origin["site"]


def _to_energy(prefix, identifier, origin):
    st.session_state["ensemble-energy-origin"] = origin
    st.session_state[prefix + "-section"] = "Endpoint energy"
    md_browser_ui._remember(prefix + "-energy-source", identifier)


def report_link(observations, production, prefix, report, view, selection):
    """Offer the newest current endpoint for this exact source, never a residue-level energy."""
    linked = [row for row in observations if row["namespace"] in METHODS
              and linked_segment(row, observations) is production]
    current = [r for r in energy_rows(linked) if r["Status"] == "Current"]
    if not current:
        return
    chart = prefix + "-matrix-" + report
    origin = dict(prefix=prefix, report=report, view=view, production=production["id"],
                  replica=production["context"]["replica_index"],
                  site=selection.selected if selection else "", pick=selection.key + "-pick" if selection else "",
                  filters={chart + suffix: st.session_state[chart + suffix]
                           for suffix in ("-type", "-region", "-band", "-cutoff") if chart + suffix in st.session_state})
    st.button(f"Energy for replica {origin['replica']}", key=prefix + "-linked-energy",
              help="Open the latest current calculation linked to this segment. Energies apply to the whole system.",
              icon=":material/arrow_forward:", on_click=_to_energy, args=(prefix, current[0]["id"], origin))


def compare(database, user, state, studies, outcomes):
    rows = []
    for letter, study in zip("ABCD", studies):
        observations = study_observations(database, user, outcomes[study.id])
        group = energy_rows(observations, letter)
        st.button(letter + " · " + _plain(study.name), icon=":material/chevron_right:", type="tertiary",
                  key="ensemble-detail-" + study.id, on_click=_open, args=(state, study.id, bool(group)))
        if not group:
            st.caption("No endpoint measurements for this study.")
        rows.extend(group)
    _explore(rows, "ensemble-energy")


def _open(state, identifier, available):
    if available:
        st.session_state["md-browser-" + identifier + "-section"] = "Endpoint energy"
    state["focus"] = identifier
