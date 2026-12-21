"""Plot the saved trajectory diagnostics behind the MD Analysis viewer."""
from __future__ import annotations

import json
from collections import Counter
from dataclasses import dataclass, field
from itertools import repeat
from math import ceil

from mn_molecular_design_studio.engine.workflow_engine.tools.md_analysis import (
    SITE_DISPLACEMENT_CUTOFF_ANGSTROM, kabsch_align,
)
from mn_molecular_design_studio.engine.workflow_engine.tools.md_contact_frames import (
    frame_coordinates, frame_pdb,
)
from mn_molecular_design_studio.ligand_pose_contacts import (
    PROTEIN_REGIONS, pose_atoms, pose_contacts, protein_atom_region,
)
from mn_molecular_design_studio.md_artifacts import safe_relative_parts
from mn_molecular_design_studio.md_atom_interactions import INTERACTIONS, interaction_residues
from mn_molecular_design_studio.md_occupancy_ui import (
    METHOD_NAMES, render_occupancy_comparison, trajectory_interaction_filters,
)
from mn_molecular_design_studio.md_results_ui import _csv_rows, _finite


_NATIVE = "native_ligand_interactions"
_RESIDUE_LIMIT = 16
_REGION_COLORS = {"BB": "#2563eb", "SC": "#0f766e", "unassigned": "#94a3b8"}
_TIME_PLOTS = {
    "RMSD over time": ("RMSD (Å)", {
        "Protein backbone": ("protein_aligned_backbone_rmsd_angstrom", "backbone_rmsd_angstrom"),
        "Ligand": ("ligand_rmsd_angstrom",),
    }),
    "Radius of gyration": ("Radius of gyration (Å)", {
        "Protein": ("protein_rg_angstrom",), "Ligand": ("ligand_rg_angstrom",), "Complex": ("complex_rg_angstrom",),
    }),
    "Minimum protein–ligand distance": ("Distance (Å)", {
        "Minimum distance": ("protein_ligand_minimum_distance_angstrom",),
    }),
}
_RMSF_SELECTIONS = {"Protein Cα RMSF": "protein_ca", "Ligand heavy-atom RMSF": "ligand_heavy"}
_INTERACTION_PLOTS = {"Interaction occupancy comparison", "Occupancy by residue", "Classified contacts over time",
                      "Backbone and side-chain fractions", "Contact persistence over time"}


@dataclass
class ContactTimeBin:
    start: float
    end: float
    frame_count: int = 0
    scored: int = 0
    counts: Counter = field(default_factory=Counter)


def _archive_available(archive):
    return (not archive.get("error") and bool(archive.get("directory"))
            and all(type(archive.get(key)) is int and archive[key] > 0 for key in ("count", "frames_per_chunk")))


def _archive_chunks(load_text, archive, directory):
    safe_relative_parts(directory)
    group = archive["frames_per_chunk"]
    count = archive["count"]
    previous_source = -1
    previous_time = float("-inf")
    # Keep requesting the other chunks when a remote read is pending, so a
    # single refresh can pick up the completed reads.
    for offset in range(0, count, group):
        raw = load_text(f"{directory}/{offset // group:06d}.json", "saved trajectory plot frames")
        if raw is None:
            yield None
            continue
        frames = json.loads(raw)
        if not isinstance(frames, list) or len(frames) != min(group, count - offset):
            raise ValueError("The archived frame count disagrees with the analysis summary.")
        for frame in frames:
            source = frame.get("source_index")
            time = _finite(frame.get("time_ns"))
            if type(source) is not int or source <= previous_source or time is None or time <= previous_time:
                raise ValueError("The archived frames are out of trajectory order.")
            previous_source, previous_time = source, time
        yield frames


def trajectory_events(load_text, archive, method, report, directory):
    """Accumulate frame-level contact events with a bounded time axis."""
    from mn_molecular_design_studio.md_trajectory_interactions import contact_csv

    safe_relative_parts(archive["directory"])
    template = load_text(archive["directory"] + "/complex.pdb", "saved trajectory topology")
    if not template:
        return None
    atoms = tuple(pose_atoms(template).values())
    if not atoms:
        raise ValueError("The saved trajectory topology cannot be read.")
    labels = archive.get("author_labels") or {}
    by_serial = {atom.serial: atom for atom in atoms}
    plip = method == "plip"
    coordinate_chunks = _archive_chunks(load_text, archive, archive["directory"]) if plip else repeat(None)
    bins = []
    bin_size = ceil(archive["count"] / 200)
    regions = Counter()
    pending = False
    for frames, coordinates in zip(_archive_chunks(load_text, archive, directory), coordinate_chunks, strict=plip):
        if frames is None or (plip and coordinates is None):
            pending = True
        if pending:
            continue
        for index, frame in enumerate(frames):
            time = frame["time_ns"]
            if plip and (frame["source_index"], time) != (coordinates[index]["source_index"], coordinates[index]["time_ns"]):
                raise ValueError("PLIP contacts do not match the saved trajectory frames.")
            if not bins or bins[-1].frame_count == bin_size:
                bins.append(ContactTimeBin(time, time))
            window = bins[-1]
            window.end = time
            window.frame_count += 1
            if "error" in frame:
                continue
            if method == _NATIVE:
                hits = set()
                for kind, protein, _ligand, _evidence, _distance in frame["contacts"]:
                    if type(protein) is not int or not 0 <= protein < len(atoms) or atoms[protein].ligand:
                        raise ValueError("A saved contact points outside the protein selection.")
                    atom = atoms[protein]
                    hits.add((labels.get(atom.residue, atom.residue), kind, protein_atom_region(atom.name)))
            else:
                pose = pose_atoms(frame_pdb(template, coordinates[index])) if plip else by_serial
                contacts = pose_contacts(method, contact_csv(frame["contacts"]), pose, plip_archive_order=plip)
                hits = {(labels.get(hit.residue, hit.residue), hit.kind, hit.protein_region) for hit in contacts}
            regions.update(hits)
            window.scored += 1
            window.counts.update({(residue, kind) for residue, kind, _ in hits})
    if pending:
        return None
    scored = sum(window.scored for window in bins)
    if scored != report["analysis_window"]["analyzed_frames"]:
        raise ValueError("The saved frames disagree with the reported number of scored frames.")
    return scored, regions, bins


def _saved_displacements(load_text, archive, timeseries, cutoff):
    import numpy as np

    directory = archive["directory"]
    safe_relative_parts(directory)
    template = load_text(directory + "/complex.pdb", "saved trajectory topology")
    if not template:
        return None
    atoms = tuple(pose_atoms(template).values())
    ligand = [i for i, atom in enumerate(atoms) if atom.ligand]
    backbone = [i for i, atom in enumerate(atoms) if not atom.ligand and atom.name in {"N", "CA", "C", "O"}]
    if not ligand or len(backbone) < 3:
        raise ValueError("The saved topology does not identify a ligand and a protein backbone.")
    reference = None
    placement = []
    pending = False
    for chunk in _archive_chunks(load_text, archive, directory):
        if chunk is None:
            pending = True
        if pending:
            continue
        for frame in chunk:
            row = timeseries[len(placement)]
            time = frame["time_ns"]
            minimum = _finite(row.get("protein_ligand_minimum_distance_angstrom"))
            if time != _finite(row.get("time_ns")) or minimum is None or minimum < 0:
                raise ValueError("The archived frames do not match the recorded distance series.")
            xyz = frame_coordinates(frame, len(atoms)).astype(float)
            if reference is None:
                reference = xyz
                center = reference[ligand].mean(axis=0)
            aligned, _ = kabsch_align(xyz, reference, backbone)
            displacement = float(np.linalg.norm(aligned[ligand].mean(axis=0) - center))
            placement.append((time, displacement, displacement <= SITE_DISPLACEMENT_CUTOFF_ANGSTROM and minimum <= cutoff))
    return None if pending else placement


def _ranked_residues(report, kinds):
    rows = interaction_residues(report)
    values = {row["residue"]: row["occupancies"] for row in rows
              if any(row["occupancies"].get(kind, 0) > 0 for kind in kinds)}
    return sorted(values, key=lambda residue: (-max(values[residue].get(kind, 0) for kind in kinds), residue))[:_RESIDUE_LIMIT], values


def _occupancy_figure(residues, occupancies, kinds):
    import plotly.graph_objects as go

    figure = go.Figure()
    for kind in kinds:
        name, _, color = INTERACTIONS[kind]
        values = [occupancies[residue].get(kind) for residue in residues]
        figure.add_bar(y=residues, x=[100 * value if value is not None else None for value in values],
                       orientation="h", name=name, marker_color=color,
                       hovertemplate="%{y} · %{x:.2f}% of scored frames<extra>%{fullData.name}</extra>")
    figure.update_layout(barmode="group", xaxis={"title": "Occupancy", "range": [0, 100], "ticksuffix": "%"})
    return figure


def _region_figure(scored, counts, residues, kind):
    import plotly.graph_objects as go

    totals = {residue: sum(counts[residue, kind, region] for region in PROTEIN_REGIONS) for residue in residues}
    figure = go.Figure()
    for region, name in PROTEIN_REGIONS.items():
        values = [counts[residue, kind, region] for residue in residues]
        if any(values):
            figure.add_bar(y=residues, x=[100 * count / totals[residue] if totals[residue] else None
                                         for residue, count in zip(residues, values)], orientation="h", name=name,
                           marker_color=_REGION_COLORS[region], customdata=[100 * count / scored for count in values],
                           hovertemplate="%{y} · %{x:.1f}% of region events<br>%{customdata:.2f}% of scored frames"
                                         "<extra>%{fullData.name}</extra>")
    figure.update_layout(barmode="stack", xaxis={"title": "Share of region events", "range": [0, 100], "ticksuffix": "%"})
    return figure


def _timeline_figure(bins, residues, kind):
    import plotly.graph_objects as go

    times = [(window.start + window.end) / 2 for window in bins]
    cells = [[100 * window.counts[residue, kind] / window.scored if window.scored else None for window in bins]
             for residue in residues]
    notes = [f"{window.start:.5g}–{window.end:.5g} ns · {window.scored}/{window.frame_count} frames scored" for window in bins]
    figure = go.Figure(go.Heatmap(
        x=times, y=residues, z=cells, customdata=[notes] * len(residues), colorscale="Blues",
        zmin=0, zmax=100, colorbar={"ticksuffix": "%"}, hoverongaps=False,
        hovertemplate="%{y} · %{z:.1f}%<br>%{customdata}<extra></extra>",
    ))
    figure.update_layout(xaxis_title="Time (ns)", plot_bgcolor="#e2e8f0")
    return figure


def _persistence_figure(contacts):
    import plotly.graph_objects as go

    points = []
    for row in contacts:
        distance = _finite(row.get("mean_minimum_distance_angstrom"))
        occupancy = _finite(row.get("contact_occupancy_fraction"))
        if row.get("residue") and distance is not None and distance >= 0 and occupancy is not None and 0 <= occupancy <= 1:
            points.append((row["residue"], distance, 100 * occupancy))
    if not points:
        return None
    residues, distances, occupancies = zip(*points)
    figure = go.Figure(go.Scatter(x=distances, y=occupancies, text=residues, mode="markers",
        hovertemplate="%{text} · %{x:.2f} Å · %{y:.2f}%<extra></extra>"))
    figure.update_layout(xaxis_title="Mean minimum heavy-atom distance (Å)",
                         yaxis={"title": "Geometric contact occupancy", "range": [-2, 102], "ticksuffix": "%"})
    return figure


def _render_placement(st, placement, cutoff, key):
    import plotly.graph_objects as go

    retained = sum(flag for _, _, flag in placement)
    st.metric("Frames retained at reference site", f"{retained / len(placement):.1%}")
    st.caption(f"Reference is the first analyzed frame after protein backbone alignment. A frame is retained when the "
               f"ligand centroid moves ≤ {SITE_DISPLACEMENT_CUTOFF_ANGSTROM:g} Å and minimum protein–ligand distance is ≤ {cutoff:g} Å.")
    times, distances, flags = zip(*placement)
    figure = go.Figure(go.Scatter(x=times, y=distances, mode="lines+markers", marker={"size": 4},
        customdata=["Retained" if flag else "Outside reference-site criteria" for flag in flags],
        hovertemplate="%{x:.5g} ns · %{y:.2f} Å<br>%{customdata}<extra></extra>"))
    figure.add_hline(y=SITE_DISPLACEMENT_CUTOFF_ANGSTROM, line_dash="dash", line_color="#94a3b8")
    figure.update_layout(xaxis_title="Time (ns)", yaxis_title="Ligand centroid displacement (Å)")
    st.plotly_chart(figure, width="stretch", key=key)


def _time_points(rows, columns):
    points = []
    for row in rows:
        time = _finite(row.get("time_ns"))
        if time is None:
            continue
        values = {label: next((value for field in fields if (value := _finite(row.get(field))) is not None), None)
                  for label, fields in columns.items()}
        if any(value is not None for value in values.values()):
            points.append({"Time (ns)": time, **values})
    return points


def _render_contact_counts(st, method, summary, timeseries, kinds, load_text):
    if not kinds:
        st.info("Select an interaction type recorded by this method.")
        return
    columns = {INTERACTIONS[kind][0]: (kind,) for kind in kinds}
    if method == _NATIVE:
        columns = {INTERACTIONS[kind][0]: ("geometric_residue_contacts" if kind == "contact" else f"{kind}_residues",)
                   for kind in kinds}
    else:
        directory = summary["additional_interaction_methods"][method]["directory"]
        try:
            timeseries = _csv_rows(load_text(directory + "/timeseries.csv", f"{METHOD_NAMES[method]} contact counts over time"))
        except (OSError, ValueError) as exc:
            st.warning(f"Contact counts are unavailable. {exc}")
            return
    if points := _time_points(timeseries, columns):
        st.caption(f"{METHOD_NAMES[method]} · residues with each interaction type per scored frame.")
        st.line_chart(points, x="Time (ns)", y=list(columns), y_label="Residues",
                      color=[INTERACTIONS[kind][2] for kind in kinds])
    else:
        st.info("Contact counts for the selected interaction types are loading or unavailable.")


def _rmsf_points(summary, load_text):
    path = (summary.get("artifacts") or {}).get("rmsf_csv")
    if not path:
        return {}
    try:
        rows = _csv_rows(load_text(path, "MD RMSF CSV"))
    except (OSError, ValueError):
        return {}
    return {title: points for title, selection in _RMSF_SELECTIONS.items() if (points := [
        {"Atom": " · ".join(str(row.get(field, "")) for field in ("residue", "atom", "atom_index")), "RMSF (Å)": value}
        for row in rows if row.get("selection") == selection and (value := _finite(row.get("rmsf_angstrom"))) is not None
    ])}


def _linked_samples(timeseries, archive, columns, count):
    """Match the analysis CSV to the archive by analyzed position, not raw trajectory index."""
    if (not _archive_available(archive) or archive["count"] != count
            or len(timeseries) != min(20_000, archive["count"])):
        return []
    samples = []
    previous = float("-inf")
    for pos, row in enumerate(timeseries):
        time = _finite(row.get("time_ns"))
        if time is None or time <= previous or _finite(row.get("frame_index_after_stride")) != pos:
            return []
        values = {label: next((value for field in fields if (value := _finite(row.get(field))) is not None), None)
                  for label, fields in columns.items()}
        samples.append({"Frame": pos + 1, "Time (ns)": time, **values})
        previous = time
    return samples


def _pick_frame(state, widget, key_prefix, length, *, plot):
    from .specialist_results_ui import source_index

    index = source_index(state.get(widget), range(length), plot=plot)
    if index is not None:
        state[key_prefix + "-inspect-frame"] = True
        state[key_prefix + "-frame-number"] = index + 1


def _frame_comparison(st, samples, measured, y_title, key_prefix, plot):
    import plotly.graph_objects as go
    from .specialist_results_ui import sync_table

    selected = (st.session_state.get(key_prefix + "-frame-number", 1)
                if st.session_state.get(key_prefix + "-inspect-frame") else None)
    if selected and selected > len(samples):
        selected = None
    times = [s["Time (ns)"] for s in samples]
    widget = f"{key_prefix}-samples-{plot}-{selected}"
    st.caption("Select a point or a frame to inspect its saved structure and contacts.")
    chart, table = st.columns([1.45, 1])
    figure = go.Figure()
    for name, color in zip(measured, ("#24836c", "#426eac", "#9659a3")):
        figure.add_scatter(x=times, y=[s.get(name) for s in samples], mode="lines+markers",
                           marker={"size": 6 if len(times) <= 500 else 3}, name=name,
                           line={"color": color, "width": 1.6}, connectgaps=False,
                           hovertemplate=name + " · %{y:.5g} Å<br>%{x:.6g} ns<extra></extra>")
    if selected:
        figure.add_vline(x=times[selected - 1], line_color="#d36c29", line_dash="dot")
    figure.update_layout(
        xaxis_title="Time (ns)", yaxis_title=y_title, height=266,
        legend={"orientation": "h", "y": 1.02, "yanchor": "bottom"},
        margin={"l": 8, "r": 14, "b": 8, "t": 8}, clickmode="event+select", dragmode=False,
    )
    chart.plotly_chart(figure, width="stretch", key=widget, selection_mode="points",
                       on_select=lambda: _pick_frame(st.session_state, widget, key_prefix, len(samples), plot=True),
                       config={"displayModeBar": False, "scrollZoom": False})
    table_key = f"{key_prefix}-samples-{plot}-rows"
    table.dataframe(samples, key=table_key, width="stretch", hide_index=True, height=266,
                    column_order=["Frame", "Time (ns)", *measured],
                    column_config={name: st.column_config.NumberColumn(format="%.4f") for name in measured},
                    selection_default=sync_table(st.session_state, table_key, selected - 1 if selected else None),
                    selection_mode="single-row",
                    on_select=lambda: _pick_frame(st.session_state, table_key, key_prefix, len(samples), plot=False))
    table.caption(f"{y_title} · {len(samples):,} analyzed frames")


def _evaluate_samples(timeseries, controls, key, *, linked, default, y_title):
    """Use one set across trajectory charts, keeping the original analyzed positions."""
    from .specialist_results_ui import select_record

    columns = {f"{value} · {name}": fields
               for value, names in _TIME_PLOTS.values() for name, fields in names.items()}
    rows, labels = [], []
    for pos, entry in enumerate(timeseries, 1):
        time = _finite(entry.get("time_ns"))
        row = {"Frame" if linked else "Sample": pos, "Time (ns)": time}
        for name, fields in columns.items():
            value = next((v for field in fields if (v := _finite(entry.get(field))) is not None), None)
            if value is not None:
                row[name] = value
        rows.append(row)
        labels.append(f"{pos:,} · {time:.6g} ns" if time is not None else f"{pos:,} · time unavailable")
    measures = [name for name in columns if name.startswith(y_title + " · ")]
    selected = select_record("Analyzed frame" if linked else "Sample", labels, rows, key=key,
                             measures=measures, evaluation=controls, horizontal="Time (ns)", default=default)
    # Zero suppresses the independent frame viewer for an empty or unlinked evaluation.
    return selected + 1 if linked and selected is not None else 0


def render_trajectory_plots(st, summary, reports, method, timeseries, contacts, *, load_text, run_root, key_prefix):
    """Show one trajectory plot while preserving the shared interaction filters."""
    archive = summary.get("interaction_frames") or {}
    has_frames = _archive_available(archive)
    report = reports.get(method) or {}
    supported = report.get("methods") or {}
    recorded_kinds = [kind for kind in INTERACTIONS if supported.get(kind)]
    has_occupancies = bool(_ranked_residues(report, recorded_kinds)[0])
    cutoff = _finite((summary.get("parameters") or {}).get("contact_cutoff_angstrom"))
    placement = [(time, displacement, bool(flag)) for row in timeseries
                 if (time := _finite(row.get("time_ns"))) is not None
                 and (displacement := _finite(row.get("ligand_centroid_displacement_angstrom"))) is not None
                 and (flag := _finite(row.get("reference_site_retained"))) in {0, 1}]
    count = summary.get("selected_frame_count")
    placement = placement if len(placement) == count else []
    archived_placement = has_frames and len(timeseries) == archive["count"] == count and all(
        _finite(row.get("protein_ligand_minimum_distance_angstrom")) is not None for row in timeseries)
    persistence = _persistence_figure(contacts)
    dynamics = {title: points for title, (_, columns) in _TIME_PLOTS.items()
                if (points := _time_points(timeseries, columns))}
    rmsf = _rmsf_points(summary, load_text)
    has_interactions = any(report.get("methods") for report in reports.values())
    options = ["Interaction occupancy comparison"] if len(reports) > 1 and has_interactions else []
    options.extend(dynamics)
    options.extend(rmsf)
    if has_occupancies:
        options.append("Occupancy by residue")
        if has_frames:
            options.extend(("Backbone and side-chain fractions", "Contact persistence over time"))
    if recorded_kinds and (method != _NATIVE or timeseries):
        options.append("Classified contacts over time")
    if persistence is not None:
        options.append("Persistence versus distance")
    if cutoff and (placement or archived_placement):
        options.append("Binding-site retention")
    if not options:
        return

    st.markdown("**Trajectory plots**")
    plot = st.selectbox("Trajectory plot", options, key=f"{key_prefix}-trajectory-plot", persist_state="session")
    chart_key = f"{key_prefix}-trajectory-plot-chart"
    enabled = []
    if has_interactions and plot in _INTERACTION_PLOTS:
        with st.expander("Interaction types", expanded=True):
            enabled = trajectory_interaction_filters(st, reports, key_prefix=key_prefix)
    kinds = [kind for kind in recorded_kinds if kind in enabled]
    if plot == "Interaction occupancy comparison":
        render_occupancy_comparison(st, reports, enabled, selected_frames=count, key_prefix=key_prefix)
        return
    if plot in dynamics:
        if plot == "Radius of gyration" and (semantics := summary.get("radius_of_gyration_semantics")):
            st.caption(semantics)
        y_title, columns = _TIME_PLOTS[plot]
        samples = dynamics[plot]
        measured = [label for label in columns if any(row[label] is not None for row in samples)]
        linked = _linked_samples(timeseries, archive, columns, count) if has_frames else []
        from .result_evaluation_ui import evaluation_controls

        key = key_prefix + "-evaluated-samples"
        controls = evaluation_controls(key)
        can_link = bool(linked) and summary.get("ligand_present") is not False
        if controls:
            if not can_link:
                st.caption("Reviewing time series only. No matching 3D frame archive is available.")
            return _evaluate_samples(timeseries, controls, key, linked=can_link, y_title=y_title,
                                     default=st.session_state.get(key_prefix + "-frame-number", 1) - 1)
        if can_link:
            _frame_comparison(st, linked, measured, y_title, key_prefix, plot)
        else:
            st.line_chart(samples, x="Time (ns)", y=measured, y_label=y_title)
            if has_frames:
                st.caption("The frame list could not be matched to the time series. Use the frame number below.")
        return
    if plot in rmsf:
        if semantics := summary.get("rmsf_semantics"):
            st.caption(semantics)
        st.bar_chart(rmsf[plot], x="Atom", y="RMSF (Å)")
        st.dataframe(rmsf[plot], width="stretch", hide_index=True)
        return
    if plot == "Classified contacts over time":
        _render_contact_counts(st, method, summary, timeseries, kinds, load_text)
        return
    if plot == "Persistence versus distance":
        st.caption("Geometric contacts from the analyzed trajectory. Each point is one protein residue.")
        st.plotly_chart(persistence, width="stretch", key=chart_key)
        return

    cache_key = f"{key_prefix}-fetch-trajectory-plot-data"
    if plot == "Binding-site retention":
        if not placement:
            placement = _cached_archive_plot(st, cache_key, (run_root, summary, "placement"),
                lambda: _saved_displacements(load_text, archive, timeseries, cutoff))
        if placement:
            _render_placement(st, placement, cutoff, chart_key)
        return

    residues, occupancies = _ranked_residues(report, kinds)
    if not residues:
        st.info("No residues had an interaction of the selected types for this method.")
        return
    st.caption(f"{METHOD_NAMES[method]} · up to {_RESIDUE_LIMIT} residues ranked by highest displayed occupancy.")
    if plot == "Occupancy by residue":
        figure = _occupancy_figure(residues, occupancies, kinds)
    else:
        choices = [kind for kind in kinds if any(values.get(kind, 0) > 0 for values in occupancies.values())]
        kind = st.selectbox("Interaction type for this plot", choices, format_func=lambda value: INTERACTIONS[value][0],
                            key=f"{key_prefix}-trajectory-plot-kind")
        directory = archive["directory"] if method == _NATIVE else summary["additional_interaction_methods"][method]["directory"]
        data = _cached_archive_plot(st, cache_key, (run_root, summary, method, report["analysis_window"]),
            lambda: trajectory_events(load_text, archive, method, report, directory))
        if data is None:
            return
        scored, regions, bins = data
        residues, _ = _ranked_residues(report, [kind])
        if plot == "Backbone and side-chain fractions":
            st.caption("Each frame counts once per residue and region. A frame with both backbone and side-chain contacts counts in both regions.")
            figure = _region_figure(scored, regions, residues, kind)
        else:
            st.caption("Colors show the percentage of scored frames with a contact in each time bin. Gray indicates no scored frames.")
            figure = _timeline_figure(bins, residues, kind)
    figure.update_yaxes(autorange="reversed", automargin=True)
    figure.update_layout(height=max(340, 140 + 29 * len(residues)), margin={"t": 35, "b": 60},
                         legend={"orientation": "h", "y": 1.02, "yanchor": "bottom"})
    st.plotly_chart(figure, width="stretch", key=chart_key)


def _cached_archive_plot(st, key, identity, load):
    previous = st.session_state.get(key)
    if previous is not None and previous[0] == identity:
        return previous[1]
    try:
        with st.spinner("Reading saved trajectory frames…"):
            data = load()
    except (OSError, ValueError, TypeError, KeyError, IndexError, AttributeError) as exc:
        st.warning(f"This trajectory plot is unavailable. {exc}")
        return None
    if data is None:
        st.info("Saved frames are still loading or unavailable.")
    else:
        st.session_state[key] = (identity, data)
    return data
