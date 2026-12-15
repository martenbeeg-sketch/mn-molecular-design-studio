"""Compare residue occupancies from the interaction methods in an MD Analysis result."""
from __future__ import annotations

import re

from mn_molecular_design_studio.md_atom_interactions import INTERACTIONS, interaction_residues


METHOD_NAMES = {"native_ligand_interactions": "Native", "plip": "PLIP", "pandamap": "PandaMap"}
_DRY_METHOD_TYPES = {"hydrogen_bond", "hydrophobic", "salt_bridge", "halogen_bond", "pi", "other"}
_AXIS_LABELS = {
    "contact": "Contact",
    "hydrogen_bond": "H-bond",
    "hydrophobic": "Hydroph.",
    "water_bridge": "Water",
    "salt_bridge": "Salt",
    "halogen_bond": "Halogen",
    "pi": "π",
    "other": "Other",
}


def _residue_order(label):
    match = re.fullmatch(r"([^:]*):(-?\d+)([^:]*):(.+)", label)
    if match is None:
        return (label, 0, "", "")
    chain, position, insertion, residue = match.groups()
    return (chain, int(position), insertion, residue)


def _scored_frames(report):
    count = (report.get("analysis_window") or {}).get("analyzed_frames")
    return count if type(count) is int and count > 0 else None


def occupancy_matrices(reports, kinds):
    """Use a common residue axis and distinguish unsupported cells from recorded zeros."""
    by_method = {
        method: {row["residue"]: row["occupancies"] for row in interaction_residues(report)}
        for method, report in reports.items()
    }
    residues = sorted({residue for rows in by_method.values() for residue, occupancy in rows.items()
                       if any(occupancy.get(kind, 0) > 0 for kind in kinds)}, key=_residue_order)
    matrices = {}
    for method, rows in by_method.items():
        # Dry-engine reports omit pairs with zero events. Native records its full residue axis.
        missing_zero = _DRY_METHOD_TYPES if method in {"plip", "pandamap"} and _scored_frames(reports[method]) else set()
        grid = []
        for residue in residues:
            values = rows.get(residue, {})
            fractions = [values.get(kind, 0.0 if kind in missing_zero else None) for kind in kinds]
            grid.append([100 * value if value is not None else None for value in fractions])
        matrices[method] = grid
    return residues, matrices


def _comparison_figure(reports, kinds, residues, matrices):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    titles = []
    for method, report in reports.items():
        title = METHOD_NAMES[method]
        if count := _scored_frames(report):
            title += f" · {count} frames"
        titles.append(title)
    figure = make_subplots(rows=1, cols=len(reports), shared_yaxes=True, subplot_titles=titles,
                           horizontal_spacing=0.035)
    for index, (method, cells) in enumerate(matrices.items(), start=1):
        names = [_AXIS_LABELS[kind] for kind in kinds]
        text = [[f"{value:.3g}" if value else "" for value in row] for row in cells]
        figure.add_trace(go.Heatmap(
            x=names, y=residues, z=cells, text=text, texttemplate="%{text}",
            customdata=[[INTERACTIONS[kind][0] for kind in kinds] for _ in residues],
            coloraxis="coloraxis", xgap=1, ygap=1, hoverongaps=False,
            hovertemplate="%{y} · %{customdata}<br>Occupancy %{z:.3f}%<extra>%{fullData.name}</extra>",
            name=METHOD_NAMES[method],
        ), row=1, col=index)
        figure.update_xaxes(type="category", tickangle=-55, tickfont_size=10, automargin=True, row=1, col=index)
    figure.update_yaxes(type="category", categoryorder="array", categoryarray=residues,
                        autorange="reversed", automargin=True)
    figure.update_layout(
        height=min(1190, max(320, 125 + 23 * len(residues))),
        margin={"l": 12, "r": 45, "t": 35, "b": 64},
        plot_bgcolor="#e2e8f0", dragmode="zoom",
        coloraxis={"cmin": 0, "cmax": 100, "colorscale": "Blues",
                   "colorbar": {"ticksuffix": "%", "len": 0.88, "thickness": 10}},
    )
    return figure


def render_occupancy_comparison(st, reports, *, selected_frames, key_prefix):
    if len(reports) < 2:
        return
    supported = {kind for report in reports.values() for kind, method in (report.get("methods") or {}).items() if method}
    kinds = [kind for kind in INTERACTIONS if kind in supported]
    if not kinds:
        return
    st.markdown("**Interaction occupancy comparison**")
    st.caption("Occupancy is the percentage of scored frames with at least one interaction of that type at the residue. "
               "The plots share a 0–100% scale. Gray means unavailable.")
    if any(_scored_frames(report) != selected_frames for report in reports.values()):
        st.caption("Each panel uses the frames its method scored. Check the frame counts above the plots when comparing occupancies.")
    slots = st.columns(min(4, len(kinds)))
    enabled = [kind for index, kind in enumerate(kinds) if slots[index % len(slots)].checkbox(
        "Water bridges" if kind == "water_bridge" else INTERACTIONS[kind][0],
        value=kind != "water_bridge", key=f"{key_prefix}-occupancy-type-{kind}")]
    if not enabled:
        st.info("Select an interaction type to show the occupancy plots.")
        return
    residues, matrices = occupancy_matrices(reports, enabled)
    if not residues:
        st.info("No residues had an interaction of the selected types.")
        return
    figure = _comparison_figure(reports, enabled, residues, matrices)
    st.plotly_chart(figure, width="stretch", key=key_prefix + "-occupancy-comparison")
    if "pi" in enabled:
        st.caption("π occupancy groups the subtypes each method reports, including PandaMap’s alkyl–π contacts when present.")
