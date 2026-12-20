"""EnsembleScope controls for the existing MD occupancy chart and Mol* viewer."""
from __future__ import annotations

import streamlit as st

from .browser_home_ui import _plain
from .ensemble_interactions import REGIONS, InteractionSelection, distance_traces, frequency_band, snapshot_atoms, snapshot_links
from .ensemble_plots_ui import _chart, curve_points
from .md_atom_interactions import INTERACTIONS
from .md_plot_matrix import contact_rows
from . import residue_charts


def _show_structure():
    st.session_state["ensemble-structure"] = True


def _frequency_filter(key, ordered, replicas, kind):
    filter_box, percent = st.columns([2, 1], gap="small")
    cutoff = percent.number_input("Cutoff (%)", 1, 100, 50, key=key + "-cutoff")
    groups = {site: frequency_band([data.get(site, {}).get(kind) for data in replicas.values()], cutoff / 100)
              for site in ordered}
    labels = {"All": "All residues", "Frequent": "Frequent · every replica at or above cutoff",
              "Mixed": "Mixed · only some replicas reach cutoff", "Occasional": "Occasional · below cutoff",
              "Zero": "Zero in every replica", "Incomplete": "Missing replica values"}
    band = filter_box.selectbox("Frequency across replicas", list(labels), key=key + "-band",
                                format_func=labels.get,
                                help="Occupancy is the fraction of recorded frames. It does not measure continuous "
                                     "contact time. The cutoff only filters this view. Zero and missing values stay separate.")
    return [site for site in ordered if band == "All" or groups[site] == band]


def overview(report, series, linked, focus, prefix, key):
    recent = st.session_state.get("ensemble-interaction-filters", {})
    if recent.get("chart") == key:
        for suffix, value in recent["values"].items():
            st.session_state.setdefault(key + suffix, value)
    entries = report["contact_consensus"]
    limit = len(entries) if isinstance(entries, list) else 0
    controls = st.columns([1.2, 1, 1.35], gap="small")
    available = {}
    for region in REGIONS:
        rows = contact_rows(report, limit=limit, region=region)
        matrix = {i: contact_rows(report, i, limit=limit, region=region) for i in sorted(linked)}
        if any(r["occupancies"] for group in [rows, *matrix.values()] for r in group):
            available[region] = rows, matrix
    if not available:
        st.info("No verified interaction occupancies are available in this report.")
        return
    region = controls[1].selectbox("Protein region", list(available), key=key + "-region",
                                   format_func=REGIONS.get, disabled=len(available) == 1)
    kinds = {kind for entries, replicas in available.values() for group in [entries, *replicas.values()]
             for row in group for kind in row["occupancies"]}
    rows, matrix = available[region]
    sites = []
    selection = residue_charts.trajectory_chart(
        rows, key, matrix, follow_key=prefix + "-report-replica", controls=(controls[0], controls[2]),
        visible_sites=sites, report_kinds=[k for k in INTERACTIONS if k in kinds],
        filter_sites=lambda *args: _frequency_filter(key, *args))
    if not selection:
        return
    st.session_state["ensemble-interaction-filters"] = {
        "chart": key, "values": {suffix: st.session_state[key + suffix]
                                 for suffix in ("-type", "-region", "-band", "-cutoff") if key + suffix in st.session_state}}
    kind, site = selection
    if site:
        from .ensemble_dynamics_ui import site_values

        values = {i: next((r["occupancies"].get(kind) for r in group if r["residue"] == site), None)
                  for i, group in matrix.items()}
        rates = "  ·  ".join(f"R{i} {v:.1%}" if v is not None else f"R{i} —" for i, v in values.items())
        with st.container(horizontal=True, vertical_alignment="center"):
            st.write(f"**{_plain(site)}**  ·  {rates}")
            if not st.session_state.get("ensemble-structure"):
                st.button("Show in 3D", key=key + "-show", on_click=_show_structure)
        fluctuations = site_values(series, site)
        if fluctuations:
            st.caption("Cα RMSF · " + " · ".join(f"R{i} {v:.2f} Å" for i, v in fluctuations.items()))
        points = curve_points(distance_traces(series, site))
        if points:
            st.markdown("**Recorded minimum distance to ligand**")
            shown = {point["Series"] for point in points}
            missing = [str(i) for i in linked if f"Replica {i}" not in shown]
            st.caption("Whole-residue distances are independent of the selected interaction type and protein region."
                       + (" No trace for replica " + ", ".join(missing) + "." if missing else ""))
            _chart(points, "Distance (Å)", focus=f"Replica {focus}")
        else:
            st.caption("No distance trace was recorded for this residue.")
    return InteractionSelection(key, tuple(sites), site, series.get(focus, {}).get("protein_rmsf_residues"))


def snapshot_viewer(structures, name, key, height, selection):
    from .engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component
    from .ligand_pose_interactions_ui import _residue_selection, _viewer_pick

    model = structures[0]
    links = snapshot_links(model.pdb, name, selection.sites, selection.axis)
    matches = links.matches
    label = matches.get(selection.selected)
    if label:
        model.highlighted_selections = _residue_selection(label)
        ids = snapshot_atoms(model.pdb, label)
        if ids:
            model.pocket_atoms = ids
            model.interaction_focus = {"atoms": ids}
        st.caption(f"Selected in report · {_plain(selection.selected)}  |  Snapshot · {_plain(label)}")
    elif selection.selected and not links.error and selection.selected not in links.repeated:
        st.caption("The selected residue could not be matched reliably to this snapshot.")
    if links.error:
        st.warning(links.error)
    elif links.repeated:
        st.caption("Repeated labels have no unique position in 3D · " + ", ".join(map(_plain, links.repeated)))
    if matches:
        st.caption("Pick a listed residue in Mol* to select it in the chart. The snapshot shows structure only.")
    elif selection.sites and not links.error and not links.repeated:
        st.caption("Residue linking is unavailable for this snapshot. The saved interaction data remains accessible.")
    value = molstar_custom_component(structures, key=key if matches else key + "-unlinked", height=height, show_controls=False,
                                     show_structure_tools=False, pick_residue=bool(matches))
    picked = _viewer_pick(value)
    if not matches or not picked or st.session_state.get(key + "-handled") == picked[0]:
        return
    st.session_state[key + "-handled"] = picked[0]
    inverse = {v: k for k, v in matches.items()}
    site = inverse.get(picked[1])
    if not site:
        st.caption("This site has no measurement in the current selection. Try another residue or filter.")
    elif site != selection.selected:
        st.session_state[selection.key + "-pick"] = site
        st.rerun()
