"""Results view for aggregate and legacy molecular-dynamics analyses."""
from __future__ import annotations

import json
import math
import csv
import io
from pathlib import Path, PurePosixPath
from typing import Any, Callable

from mn_molecular_design_studio.md_artifacts import (
    OPENGBSA_SUMMARY_PATH, OPENGBSA_VIEW_PATH,
    load_md_study_manifest, read_json_artifact, run_root as resolve_run_root, safe_artifact_path, safe_relative_parts,
)
from mn_molecular_design_studio.result_details_ui import render_result_details


def _finite(value: Any) -> float | None:
    if isinstance(value, bool):
        return None
    try:
        converted = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return converted if math.isfinite(converted) else None


def _finite_series(values: Any) -> list[float | None]:
    if not isinstance(values, list):
        return []
    return [_finite(value) for value in values]


def _finite_pairs(x_values: Any, y_values: Any) -> list[tuple[float, float]]:
    xs, ys = _finite_series(x_values), _finite_series(y_values)
    return [(x, y) for x, y in zip(xs, ys) if x is not None and y is not None]


def _study_label(study: dict[str, Any], index: int) -> str:
    study_id = str(study.get("study_id") or f"study-{index + 1}")
    compound = str(study.get("compound_name") or study.get("compound_id") or "compound unknown")
    target = str(study.get("target_pdb_id") or "target unknown")
    engine = str(study.get("md_engine") or "engine unknown")
    return f"{study_id} · {compound} · {target} · {engine}"


def _field_rows(study: dict[str, Any]) -> list[dict[str, str]]:
    return [
        {"Field": "Compound ID", "Value": str(study.get("compound_id") or "—")},
        {"Field": "Compound", "Value": str(study.get("compound_name") or "—")},
        {"Field": "Target PDB", "Value": str(study.get("target_pdb_id") or "—")},
        {"Field": "Target receptor", "Value": str(study.get("target_receptor") or "—")},
        {"Field": "MD engine", "Value": str(study.get("md_engine") or "—")},
        {"Field": "Source pose ID", "Value": str(study.get("source_pose_id") or "—")},
        {"Field": "Source tool", "Value": str(study.get("source_tool") or "—")},
        {"Field": "Source pose rank", "Value": str(study.get("source_pose_rank") if study.get("source_pose_rank") is not None else "—")},
        {"Field": "Selection", "Value": str(study.get("selection_status") or "—")},
        {"Field": "Selected complex run", "Value": str(study.get("selected_complex_run_id") or "—")},
    ]


def _rows(value: Any) -> list[dict[str, Any]]:
    return [row for row in value if isinstance(row, dict)] if isinstance(value, list) else []


def _safe_optional_json(st, run_root: Path, relative_path: Any, description: str, *, json_loader=None) -> dict[str, Any] | None:
    if not relative_path:
        st.warning(f"{description} result path is missing.")
        return None
    try:
        return read_json_artifact(run_root, relative_path, json_loader=json_loader, description=description)
    except (OSError, ValueError) as exc:
        st.warning(f"{description} result is unavailable: {exc}")
        return None


def _line_chart(st, series: list[dict[str, Any]], *, label: str = "Replica") -> None:
    for index, row in enumerate(series):
        replica = row.get("replica", index + 1)
        time = _finite_series(row.get("time_ns"))
        backbone = _finite_series(row.get("backbone_rmsd_angstrom"))
        ligand = _finite_series(row.get("ligand_rmsd_angstrom"))
        points = []
        for frame, t in enumerate(time):
            bb = backbone[frame] if frame < len(backbone) else None
            lig = ligand[frame] if frame < len(ligand) else None
            if t is not None and (bb is not None or lig is not None):
                points.append({"time_ns": t, "backbone_rmsd_angstrom": bb, "ligand_rmsd_angstrom": lig})
        if points:
            st.caption(f"{label} {replica}: RMSD (Å) over time")
            st.line_chart(points, x="time_ns", y=["backbone_rmsd_angstrom", "ligand_rmsd_angstrom"])


def _recorded_occupancy_rows(structural: dict[str, Any]) -> list[dict[str, Any]]:
    from mn_molecular_design_studio.md_atom_interactions import INTERACTIONS, interaction_residues

    residues = [row for row in interaction_residues(structural) if row["occupancies"]]
    kinds = [kind for kind in INTERACTIONS if any(kind in row["occupancies"] for row in residues)]
    return [{"Residue": row["residue"], "Ligand atom (representative)": row["ligand_atom"] or None,
        **{INTERACTIONS[kind][0] + " (%)": 100 * row["occupancies"][kind] if kind in row["occupancies"] else None
            for kind in kinds}} for row in residues]


def _render_recorded_occupancies(st, structural: dict[str, Any]) -> None:
    from streamlit import column_config

    rows = _recorded_occupancy_rows(structural)
    if not rows:
        return
    with st.expander("Saved interaction occupancies (%) · all recorded residues"):
        st.caption("Original saved values for this selected report; no recalculation. This table is not limited by the diagram's interaction type, threshold or residue count. "
            "Blank means not recorded / invalid; 0% is a recorded zero. Percentages are residue-level occupancies; ligand atoms are recorded representatives, not exact atom-pair assignments.")
        st.dataframe(rows, hide_index=True, width="stretch",
            column_config={column: column_config.NumberColumn(format="%.2f%%") for column in rows[0] if column.endswith(" (%)")})


def _render_structural_dynamics(st, structural: dict[str, Any], rmsd: dict[str, Any], *, label: str,
                                key_prefix: str | None = None, focus_residue: str = "") -> None:
    """Show only stored OpenMM structural-dynamics outputs; perform no analysis."""
    time_ps = _finite_series(structural.get("time_ps"))
    time_ns = [value / 1000.0 if value is not None else None for value in time_ps]
    rmsd_time = _finite_series(rmsd.get("time_ps"))
    rmsd_time_ns = [value / 1000.0 if value is not None else None for value in rmsd_time] if rmsd_time else time_ns
    series = [{
        "replica": label,
        "time_ns": rmsd_time_ns,
        "backbone_rmsd_angstrom": rmsd.get("backbone_rmsd_angstrom"),
        "ligand_rmsd_angstrom": rmsd.get("ligand_rmsd_angstrom"),
    }]
    _line_chart(st, series, label="Production")

    rmsf = structural.get("rmsf") if isinstance(structural.get("rmsf"), dict) else {}
    residues = rmsf.get("residues")
    ca_values = rmsf.get("ca_rmsf_angstrom")
    if isinstance(residues, list) and isinstance(ca_values, list) and residues:
        st.markdown("**Protein Cα RMSF (Å)**")
        st.bar_chart([{"Residue": str(residue), "Cα RMSF (Å)": _finite(value)}
            for residue, value in zip(residues, ca_values)], x="Residue", y="Cα RMSF (Å)")
        st.dataframe([
            {"Residue": str(residue), "Cα RMSF (Å)": _finite(value)}
            for residue, value in zip(residues, ca_values)
        ], use_container_width=True, hide_index=True)

    ligand_rmsf = structural.get("ligand_rmsf") if isinstance(structural.get("ligand_rmsf"), dict) else {}
    atoms = ligand_rmsf.get("atoms")
    atom_values = ligand_rmsf.get("rmsf_angstrom")
    if isinstance(atoms, list) and isinstance(atom_values, list) and atoms:
        st.markdown("**Ligand atom RMSF (Å)**")
        st.bar_chart([{"Atom": str(atom), "RMSF (Å)": _finite(value)}
            for atom, value in zip(atoms, atom_values)], x="Atom", y="RMSF (Å)")
        st.dataframe([
            {"Atom": str(atom), "RMSF (Å)": _finite(value)}
            for atom, value in zip(atoms, atom_values)
        ], use_container_width=True, hide_index=True)

    gyration = structural.get("radius_of_gyration")
    if isinstance(gyration, dict):
        columns = {key: _finite_series(gyration.get(key)) for key in (
            "protein_angstrom", "ligand_angstrom", "complex_angstrom",
        )}
        points = []
        for index, time in enumerate(time_ns):
            if time is None:
                continue
            row = {"time_ns": time}
            for key, values in columns.items():
                if index < len(values) and values[index] is not None:
                    row[key.removesuffix("_angstrom").replace("_", " ") + " Rg (Å)"] = values[index]
            if len(row) > 1:
                points.append(row)
        if points:
            st.markdown("**Radius of gyration (Å)**")
            st.line_chart(points, x="time_ns")

    secondary = structural.get("secondary_structure")
    if isinstance(secondary, dict):
        points = []
        for index, time in enumerate(time_ns):
            if time is None:
                continue
            row = {"time_ns": time}
            for key, values in secondary.items():
                if not isinstance(values, list) or index >= len(values):
                    continue
                value = _finite(values[index])
                if value is not None:
                    row[key.replace("_", " ")] = value
            if len(row) > 1:
                points.append(row)
        if points:
            st.markdown("**Secondary-structure fractions (recorded)**")
            st.line_chart(points, x="time_ns")

    pocket = structural.get("pocket") if isinstance(structural.get("pocket"), dict) else {}
    pocket_details = {key: pocket.get(key) for key in (
        "retained_fraction", "site_displacement_cutoff_angstrom", "contact_cutoff_angstrom",
    ) if key in pocket}
    if pocket_details:
        st.markdown("**Reference-site retention**")
        render_result_details(st, pocket_details)
    displacement = _finite_series(pocket.get("ligand_centroid_displacement_angstrom"))
    retained = pocket.get("reference_site_retained")
    if time_ns and (any(value is not None for value in displacement) or isinstance(retained, list)):
        points = []
        for index, time in enumerate(time_ns):
            if time is None:
                continue
            row = {"time_ns": time}
            if index < len(displacement) and displacement[index] is not None:
                row["centroid displacement (Å)"] = displacement[index]
            if isinstance(retained, list) and index < len(retained) and isinstance(retained[index], bool):
                row["reference site retained"] = float(retained[index])
            if len(row) > 1:
                points.append(row)
        if points:
            st.line_chart(points, x="time_ns")

    contacts = structural.get("contacts") if isinstance(structural.get("contacts"), dict) else {}
    contact_rows = _rows(contacts.get("residues"))
    hotspot = contacts.get("interaction_hotspot_score")
    _render_recorded_occupancies(st, structural)
    if contact_rows:
        with st.expander("Original protein–ligand contact data"):
            st.caption("Occupancies and scores are the values stored by the source analytics.")
            st.dataframe(contact_rows, use_container_width=True, hide_index=True)
    if isinstance(hotspot, dict) and hotspot:
        st.caption(str(hotspot.get("description") or "Recorded interaction score metadata"))
        render_result_details(st, hotspot)
    distance_series = contacts.get("distance_series")
    if isinstance(distance_series, dict) and distance_series:
        labels = list(distance_series)
        if focus_residue:
            residue = focus_residue
            if residue in labels:
                st.text(f"Recorded contact distance · {residue}")
            else:
                st.caption("No distance series was recorded for the selected residue.")
        else:
            residue = st.selectbox(f"Recorded contact distance series · {label}", labels,
                                   key=f"md-contact-distance-{key_prefix or label}")
        distances = _finite_series(distance_series.get(residue))
        points = [{"time_ns": time_ns[index], "minimum distance (Å)": distances[index]}
                  for index in range(min(len(time_ns), len(distances)))
                  if time_ns[index] is not None and distances[index] is not None]
        if points:
            st.line_chart(points, x="time_ns")

    for section, title in (("water_bridges", "Water bridges"), ("salt_bridges", "Salt bridges")):
        payload = structural.get(section)
        if not isinstance(payload, dict):
            continue
        st.markdown(f"**{title}**")
        meta = {key: value for key, value in payload.items() if key != "residues" and value not in (None, [], {})}
        if meta:
            render_result_details(st, meta)
        rows = _rows(payload.get("residues"))
        if rows:
            st.dataframe(rows, use_container_width=True, hide_index=True)

    network = structural.get("interaction_network")
    if isinstance(network, dict):
        nodes, edges = _rows(network.get("nodes")), _rows(network.get("edges"))
        if nodes or edges:
            st.markdown("**Recorded interaction network**")
            if nodes:
                st.caption("Network nodes")
                st.dataframe(nodes, use_container_width=True, hide_index=True)
            if edges:
                st.caption("Network edges")
                st.dataframe(edges, use_container_width=True, hide_index=True)

    interface = structural.get("interface_rin")
    if isinstance(interface, dict) and (interface.get("applicable") or interface.get("interfaces") or interface.get("residue_pairs")):
        st.markdown("**Recorded interface residue interaction network**")
        render_result_details(st, {key: value for key, value in interface.items() if key not in {"interfaces", "residue_pairs", "nodes"}})
        for key, title in (("interfaces", "Interfaces"), ("residue_pairs", "Residue pairs"), ("nodes", "Nodes")):
            rows = _rows(interface.get(key))
            if rows:
                st.caption(title)
                st.dataframe(rows, use_container_width=True, hide_index=True)

    warnings = structural.get("warnings")
    if warnings:
        for warning in warnings if isinstance(warnings, list) else [warnings]:
            st.warning(str(warning))


def _render_aggregate_analysis(st, run_root: Path, study: dict[str, Any], *, json_loader=None, text_loader=None, key_prefix="md-results") -> None:
    analyses = [item for item in _rows(study.get("analysis_runs")) if item.get("result_path")]
    if not analyses:
        st.info("No aggregate analysis runs are listed for this study.")
        return
    analyses.sort(key=lambda item: (
        item.get("status") in {"completed", "success"},
        str(item.get("source_completed_at") or item.get("source_created_at") or ""),
    ), reverse=True)
    labels = [
        f"{item.get('run_id') or 'analysis'} · {item.get('status') or 'status unknown'}"
        for item in analyses
    ]
    selected_label = st.selectbox("Analysis result", labels, key=f"{key_prefix}-analysis-{study.get('study_id', 'study')}")
    analysis_record = analyses[labels.index(selected_label)]
    st.caption(f"Analysis run status: {analysis_record.get('status') or 'unknown'}")
    report = _safe_optional_json(st, run_root, analysis_record.get("result_path"), "Analysis", json_loader=json_loader)
    if report is None:
        return
    if report.get("replicas") and all(row.get("run_id") for row in _rows(report.get("replicas"))):
        from mn_molecular_design_studio.md_plot_matrix import validate_report_sources

        try:
            validate_report_sources(report, {str(row.get("run_id") or ""): row.get("repeat_index")
                for row in _rows(study.get("production_runs"))})
        except ValueError as exc:
            st.warning("The overview cannot be linked to this study: " + str(exc))
            return
    _render_analysis_report(st, report, run_root=run_root, text_loader=text_loader, key_prefix=key_prefix)


def _render_analysis_report(st, report: dict[str, Any], *, run_root: Path | None = None, text_loader=None, key_prefix="md-results") -> None:
    if report.get("schema_version") == 1 and "source" in report and "units" in report:
        _render_md_analysis_summary(st, report, run_root=run_root, text_loader=text_loader, key_prefix=key_prefix)
        return
    from mn_molecular_design_studio.md_plot_matrix import render_plot_matrix

    if render_plot_matrix(st, report, key_prefix=key_prefix + "-matrix"):
        with st.expander("Original report tables and numerical values"):
            _render_analysis_tables(st, report, show_series=False)
        return
    _render_analysis_tables(st, report)


def _render_analysis_tables(st, report: dict[str, Any], *, show_series=True) -> None:
    replicas = _rows(report.get("replicas"))
    if replicas:
        st.markdown("**Per-replica summary**")
        st.dataframe(replicas, use_container_width=True, hide_index=True)
        failed = [row for row in replicas if row.get("status") not in {"completed", "success"}]
        if failed:
            st.warning(f"{len(failed)} production replica(s) did not report a completed status.")
    series = _rows(report.get("replica_series"))
    if series and show_series:
        st.markdown("**RMSD time series**")
        _line_chart(st, series)
    consensus = _rows(report.get("contact_consensus"))
    if consensus:
        st.markdown("**Contact occupancy consensus**")
        st.dataframe(consensus, use_container_width=True, hide_index=True)
    matrix = report.get("contact_matrix")
    if isinstance(matrix, dict):
        residues = matrix.get("residues")
        replicas_axis = matrix.get("replicas")
        occupancy = matrix.get("contact_occupancy")
        if isinstance(residues, list) and isinstance(replicas_axis, list) and isinstance(occupancy, list):
            rows = []
            for residue, values in zip(residues, occupancy):
                if not isinstance(values, list):
                    continue
                row = {"Residue": str(residue)}
                for index, replica in enumerate(replicas_axis):
                    value = _finite(values[index]) if index < len(values) else None
                    row[f"Replica {replica}"] = value
                rows.append(row)
            if rows:
                st.markdown("**Contact occupancy by replica**")
                st.dataframe(rows, use_container_width=True, hide_index=True)
    aggregate = report.get("aggregate")
    if isinstance(aggregate, dict) and aggregate:
        st.markdown("**Available scalar summaries**")
        render_result_details(st, aggregate)
    if not any((replicas, series, consensus, isinstance(matrix, dict), isinstance(aggregate, dict) and aggregate)):
        st.info("The analysis result contains no supported RMSD, contact, or scalar summary fields.")


def _artifact_text(run_root: Path | None, relative_path: str, *, text_loader=None, description="artifact") -> str | None:
    parts = safe_relative_parts(relative_path)
    safe_relative = PurePosixPath(*parts).as_posix()
    if text_loader is not None:
        return text_loader(safe_relative, description)
    if run_root is None:
        return None
    path = safe_artifact_path(run_root, safe_relative)
    return path.read_text(encoding="utf-8")


def _csv_rows(text: str | None, *, limit: int = 20000) -> list[dict[str, str]]:
    if not text:
        return []
    try:
        return [row for _, row in zip(range(limit), csv.DictReader(io.StringIO(text)))]
    except (csv.Error, UnicodeError):
        return []


def render_classified_interactions(st, report, *, pairs_csv="", ligand_pdb="", ligand_smiles="", key_prefix):
    from mn_molecular_design_studio.md_atom_interactions import INTERACTIONS, render_interaction_diagram

    pose = report.get("input_type") == "pose"
    scope = "Selected structure" if pose else "Selected trajectory frames"
    st.markdown("**Native Ligand Interactions**")
    render_interaction_diagram(st, report, ligand_smiles=ligand_smiles or report.get("ligand_smiles", ""),
        ligand_pdb=ligand_pdb, key_prefix=key_prefix, scope=scope)
    if not pose:
        _render_recorded_occupancies(st, report)
    pairs = _csv_rows(pairs_csv)
    if pairs:
        records = [{
            "Interaction": INTERACTIONS.get(row["interaction"], (row["interaction"],))[0],
            "Residue": row["protein_residue"], "Protein atom": row["protein_atom"],
            "Ligand atom": row["ligand_atom"],
            "Evidence": row["evidence"].replace("_", " "),
            "Minimum distance (Å)": _finite(row["minimum_distance_angstrom"]),
            **({} if pose else {"Frames": int(row["frames"]), "Occupancy (%)": _finite(row["occupancy_percent"])}),
        } for row in pairs]
        with st.expander("Protein–ligand atom pairs", expanded=pose):
            st.caption("Water bridges report the longer of the two water–partner distances for each event.")
            st.dataframe(records, hide_index=True, use_container_width=True)
            st.download_button("Download atom pairs CSV", pairs_csv, file_name="ligand_atom_pairs.csv",
                               mime="text/csv", key=key_prefix + "-pairs-csv")
    with st.expander("Interaction methods and input chemistry"):
        st.dataframe([{"Interaction": INTERACTIONS.get(kind, (kind,))[0],
                       "Method": method or "Unavailable for this input"}
                      for kind, method in (report.get("methods") or {}).items()],
                     hide_index=True, use_container_width=True)
        if source := report.get("formal_charge_source"):
            st.caption(source)


def _render_trajectory_frame_view(st, summary, run_root, *, text_loader, key_prefix,
                                  method="native_ligand_interactions", timeseries=(), evaluated_frame=None):
    from mn_molecular_design_studio.engine.workflow_engine.tools.md_contact_frames import frame_pose
    from mn_molecular_design_studio.ligand_pose_interactions_ui import render_pose_interactions

    frames = summary.get("interaction_frames")
    if not isinstance(frames, dict):
        return
    if frames.get("error"):
        st.caption(f"Per-frame interaction view unavailable. {frames['error']}")
        return
    count, group = frames.get("count"), frames.get("frames_per_chunk")
    if type(count) is not int or count < 1 or type(group) is not int or group < 1:
        return
    if evaluated_frame is not None:
        if not 1 <= evaluated_frame <= min(count, len(timeseries)):
            return
        index = evaluated_frame - 1
        st.session_state[key_prefix + "-frame-number"] = evaluated_frame
    else:
        if not st.toggle("Inspect an analyzed frame", key=key_prefix + "-inspect-frame", persist_state="session"):
            return
        index = st.number_input("Analyzed frame", min_value=1, max_value=count, step=1,
                                key=key_prefix + "-frame-number", persist_state="session") - 1
    directory = frames.get("directory") or ""
    try:
        safe_relative_parts(directory)
        template = _artifact_text(run_root, directory + "/complex.pdb", text_loader=text_loader,
                                  description="MD interaction-view complex topology")
        raw = _artifact_text(run_root, f"{directory}/{index // group:06d}.json", text_loader=text_loader,
                             description="Analyzed trajectory frames")
        if template is None or raw is None:
            return
        frame = json.loads(raw)[index % group]
        if index < len(timeseries):
            time = _finite(timeseries[index].get("time_ns"))
            stamp = _finite(frame.get("time_ns"))
            if time is None or stamp is None or not math.isclose(stamp, time, rel_tol=1e-10, abs_tol=1e-9):
                st.warning("The archived frame time does not match the saved time series. No structure is shown.")
                return
        pdb, contacts = frame_pose(template, frame)
        st.caption(f"Analyzed frame {index + 1:,} of {count:,} · {frame['time_ns']:.6g} ns · "
                   f"Original trajectory index {frame['source_index']} (zero-based)")
        if method != "native_ligand_interactions":
            from mn_molecular_design_studio.md_trajectory_interactions import contact_csv

            relative = summary["additional_interaction_methods"][method]["directory"]
            scored = _artifact_text(run_root, f"{relative}/{index // group:06d}.json", text_loader=text_loader,
                                    description="Frame interactions")
            if scored is None:
                return
            measured = json.loads(scored)[index % group]
            if measured["source_index"] != frame["source_index"]:
                raise ValueError("The method output does not match the selected trajectory frame.")
            if "error" in measured:
                st.warning(f"This frame could not be scored. {measured['error']}")
                return
            contacts = contact_csv(measured["contacts"])
    except (OSError, ValueError, TypeError, KeyError, IndexError) as exc:
        st.warning(f"The selected trajectory frame is unavailable. {exc}")
        return
    labels = frames.get("author_labels")
    provenance = summary.get("residue_numbering") or {}
    numbering = {"residues": labels, "reference_label": provenance.get("source_label") or "Saved MD source",
                 "reference_sha256": provenance.get("target_reference_sha256") or provenance.get("source_coordinate_sha256") or ""
                 } if labels else None
    if method == "native_ligand_interactions":
        st.caption("The contact table includes any water bridges Native recorded. The structure view shows the dry complex.")
    render_pose_interactions(method, pdb, contacts, numbering=numbering,
                             smiles=summary.get("ligand_smiles", ""), key=f"{key_prefix}-frame-{method}-{index}",
                             contact_filter_key=f"{key_prefix}-frame-contact-types-{method}",
                             plip_archive_order=method == "plip", link_viewer=True)


def _render_additional_trajectory_report(st, summary, method, report, run_root, *, text_loader, key_prefix):
    from mn_molecular_design_studio.ligand_pose_contacts import POSE_METHODS
    from mn_molecular_design_studio.md_atom_interactions import render_interaction_diagram

    window = report["analysis_window"]
    st.markdown(f"**{POSE_METHODS[method]} trajectory interactions**")
    st.caption(f"{window['analyzed_frames']} of {window['requested_frames']} selected frames scored. Occupancy uses scored frames. The input is the dry protein–ligand complex.")
    if report["failed_frames"]:
        with st.expander("Frames the method could not score"):
            st.dataframe(report["failed_frames"], hide_index=True)
    if not report["methods"]:
        st.info("No residue interactions were recorded by this method.")
        return
    ligand_pdb = summary.get("artifacts", {}).get("selected_ligand_pdb")
    render_interaction_diagram(st, report, ligand_smiles=summary.get("ligand_smiles", ""),
        ligand_pdb=(_artifact_text(run_root, ligand_pdb, text_loader=text_loader, description="Selected ligand") or "") if ligand_pdb else "",
        scope="Selected dry trajectory frames", key_prefix=key_prefix + "-" + method)
    _render_recorded_occupancies(st, report)


def _trajectory_interaction_reports(st, summary, run_root, *, text_loader):
    from mn_molecular_design_studio.ligand_pose_contacts import POSE_METHODS

    native = "native_ligand_interactions"
    available = [native]
    paths = {native: (summary.get("artifacts") or {}).get("ligand_interactions_json")}
    additional = summary.get("additional_interaction_methods") or {}
    for method in ("plip", "pandamap"):
        info = additional.get(method)
        if not info:
            continue
        if info.get("error"):
            st.warning(f"{POSE_METHODS[method]} trajectory analysis was unavailable. {info['error']}")
        else:
            available.append(method)
            paths[method] = info["directory"] + "/report.json"
    reports = {}
    for method, path in paths.items():
        if not path:
            continue
        try:
            raw = _artifact_text(run_root, path, text_loader=text_loader,
                                 description=f"{POSE_METHODS[method]} trajectory occupancy")
            if raw:
                report = json.loads(raw)
                if not isinstance(report, dict):
                    raise ValueError("The saved report must be a JSON object.")
                reports[method] = report
        except (OSError, ValueError) as exc:
            st.warning(f"{POSE_METHODS[method]} trajectory occupancy is unavailable. {exc}")
    return available, reports


def _render_md_analysis_summary(st, summary: dict[str, Any], *, run_root: Path | None = None, text_loader=None, key_prefix="md-results") -> None:
    """Render the standalone MDTraj summary and its small CSV outputs."""
    from mn_molecular_design_studio.md_trajectory_plots import render_trajectory_plots

    if summary.get("success") is not True:
        st.warning(f"MD trajectory analysis did not report success: {summary.get('error') or 'status unavailable'}")
        return
    source = summary.get("source") if isinstance(summary.get("source"), dict) else {}
    units = summary.get("units") if isinstance(summary.get("units"), dict) else {}
    parameters = summary.get("parameters") if isinstance(summary.get("parameters"), dict) else {}
    st.subheader("Trajectory analysis")
    with st.expander("Sampling, units and source files"):
        render_result_details(st, {
            "Analysis": summary.get("analysis", "not recorded"),
            "Selected frames": summary.get("selected_frame_count", "not recorded"),
            **({"Native frame workers": summary["native_frame_execution"]["workers"]}
               if summary.get("native_frame_execution", {}).get("workers") else {}),
            "Selected time range (ns)": summary.get("selected_time_range_ns", "not recorded"),
            "Trajectory atoms": summary.get("trajectory_atom_count", "not recorded"),
            "Units": units,
            "Sampling and selections": {key: parameters.get(key) for key in (
                "stride", "chunk_size", "start_ns", "end_ns", "contact_cutoff_angstrom", "pbc_mode_requested",
            ) if key in parameters} | (summary.get("selection") if isinstance(summary.get("selection"), dict) else {}),
            "Source topology": source.get("topology", {}),
            "Source trajectory": source.get("trajectory", {}),
            "Time origin and source": summary.get("source_time", {}),
            "Source segments": summary.get("source_segments", []),
        })
    warnings = summary.get("warnings")
    if warnings:
        for warning in warnings if isinstance(warnings, list) else [warnings]:
            st.warning(str(warning))
    artifacts = summary.get("artifacts") if isinstance(summary.get("artifacts"), dict) else {}
    time_path = artifacts.get("timeseries_csv") or "artifacts/md_analysis/timeseries.csv"
    timeseries = _csv_rows(_artifact_text(run_root, time_path, text_loader=text_loader, description="MD analysis timeseries CSV"))
    if len(timeseries) == 20000:
        st.caption("The inline view reads at most 20,000 recorded rows. The complete numerical output remains in Results files.")

    def load_plot_artifact(path, description):
        return _artifact_text(run_root, path, text_loader=text_loader, description=description)

    if summary.get("ligand_present") is False:
        st.caption("Protein-only analysis. Ligand measurements and protein–ligand contacts were skipped.")
        render_trajectory_plots(st, summary, {}, "", timeseries, [],
                                load_text=load_plot_artifact, run_root=run_root, key_prefix=key_prefix)
        return

    method = "native_ligand_interactions"
    available, reports = _trajectory_interaction_reports(st, summary, run_root, text_loader=text_loader)
    if len(available) > 1:
        from mn_molecular_design_studio.ligand_pose_contacts import POSE_METHODS

        method = st.selectbox("Trajectory interaction method", available, format_func=POSE_METHODS.get,
                              key=key_prefix + "-trajectory-method")
    contacts_path = artifacts.get("residue_contacts_csv") or "artifacts/md_analysis/residue_contacts.csv"
    contacts = _csv_rows(_artifact_text(run_root, contacts_path, text_loader=text_loader, description="MD residue contact CSV"))

    evaluated = render_trajectory_plots(st, summary, reports, method, timeseries, contacts,
                                         load_text=load_plot_artifact, run_root=run_root, key_prefix=key_prefix)
    _render_trajectory_frame_view(st, summary, run_root, text_loader=text_loader, key_prefix=key_prefix, method=method,
                                  timeseries=timeseries, evaluated_frame=evaluated)
    classified_report = reports.get("native_ligand_interactions")
    if classified_report and method == "native_ligand_interactions":
        try:
            def load_artifact(key):
                path = artifacts.get(key)
                return _artifact_text(run_root, path, text_loader=text_loader, description=key) if path else None

            render_classified_interactions(st, classified_report,
                pairs_csv=load_artifact("ligand_atom_pairs_csv") or "",
                ligand_pdb=load_artifact("selected_ligand_pdb") or "",
                ligand_smiles=summary.get("ligand_smiles", ""),
                key_prefix=key_prefix + "-classified-contacts")
        except (OSError, ValueError, KeyError) as exc:
            st.warning(f"Classified interactions are unavailable: {exc}")
    if method != "native_ligand_interactions" and method in reports:
        try:
            _render_additional_trajectory_report(st, summary, method, reports[method], run_root,
                                                 text_loader=text_loader, key_prefix=key_prefix)
        except (OSError, ValueError, KeyError) as exc:
            st.warning(f"The method's trajectory interactions are unavailable. {exc}")
    if contacts and not classified_report:
        from mn_molecular_design_studio.md_atom_interactions import render_interaction_diagram

        structural = {"contacts": {"residues": [
            {"residue": row.get("residue"), "contact_occupancy": row.get("contact_occupancy_fraction")}
            for row in contacts]}, "analysis_window": {"analyzed_frames": summary.get("selected_frame_count"),
                "trajectory_stride": parameters.get("stride")}}
        render_interaction_diagram(st, structural, key_prefix=key_prefix + "-native-contacts",
            scope="Selected trajectory-analysis window; geometric contacts only")
        _render_recorded_occupancies(st, structural)
    if contacts:
        st.markdown("**Geometric ligand contact occupancy**")
        st.caption(str(summary.get("contact_map_semantics") or "Geometric contact occupancy; not hydrogen-bond analysis."))
        st.dataframe(contacts, use_container_width=True, hide_index=True)
    if not timeseries:
        st.info("MD RMSD timeseries CSV is unavailable.")
    if not contacts:
        st.info("MD residue contact occupancy CSV is unavailable.")


def _mmgbsa_payload(result: dict[str, Any]) -> dict[str, Any] | None:
    payload = result.get("mmgbsa")
    return payload if isinstance(payload, dict) else None


def _endpoint_rows(endpoint: dict[str, Any], manifest_row: dict[str, Any]) -> list[dict[str, Any]]:
    mmgbsa = _mmgbsa_payload(endpoint) or endpoint
    gb = mmgbsa.get("gb") if isinstance(mmgbsa.get("gb"), dict) else {}
    pb = mmgbsa.get("pb") if isinstance(mmgbsa.get("pb"), dict) else {}
    gb_delta = gb.get("delta") if isinstance(gb.get("delta"), dict) else mmgbsa.get("delta")
    pb_delta = pb.get("delta") if isinstance(pb.get("delta"), dict) else {}
    fields = (
        ("GB ΔG bind", gb_delta, "delta_g_bind_total_kcal_mol"),
        ("GB ΔMM", gb_delta, "delta_mm_kcal_mol"),
        ("GB ΔGBSA", gb_delta, "delta_gbsa_kcal_mol"),
        ("GB Δ nonpolar", gb_delta, "delta_nonpolar_kcal_mol"),
        ("PB ΔG bind", pb_delta, "delta_g_bind_total_kcal_mol"),
        ("PB ΔMM", pb_delta, "delta_mm_kcal_mol"),
        ("PB ΔPBSA", pb_delta, "delta_gbsa_kcal_mol"),
        ("PB Δ nonpolar", pb_delta, "delta_nonpolar_kcal_mol"),
    )
    row = {
        "Run ID": str(manifest_row.get("run_id") or "—"),
        "Manifest status": str(manifest_row.get("status") or "unknown"),
        "Result status": str(mmgbsa.get("status") or endpoint.get("success") or "unknown"),
        "Superseded by": str(manifest_row.get("superseded_by_run_id") or "—"),
    }
    for label, payload, key in fields:
        row[f"{label} (kcal/mol)"] = _finite(payload.get(key)) if isinstance(payload, dict) else None
    return [row]


def _render_mmgbsa_interaction_view(st, endpoint, run_root, *, text_loader=None, key_prefix, source_label=None):
    view = endpoint.get("interaction_view")
    if not isinstance(view, dict):
        return
    if view.get("error"):
        st.caption(f"3D ligand interactions unavailable. {view['error']}")
        return
    if not view.get("path"):
        return
    try:
        report = _artifact_text(run_root, view["path"], text_loader=text_loader, description="3D ligand interactions")
    except (OSError, ValueError):
        st.caption("The saved 3D ligand interaction view is unavailable.")
        return
    if not report:
        return
    from html import escape
    import streamlit.components.v1 as components
    from mn_molecular_design_studio.pandamap_view import with_interaction_filters

    report = with_interaction_filters(report)
    frame = view.get("source_frame")
    label = source_label or (f"PandaMap · first scored frame (trajectory index {frame})"
                             if isinstance(frame, int) else "PandaMap · first scored frame")
    st.markdown("**3D ligand interactions**")
    st.caption(label)
    # Keep scripts in the report outside the Studio application's origin.
    csp = ('<meta http-equiv="Content-Security-Policy" content="default-src \'none\'; '
           'script-src \'unsafe-inline\' https://ajax.googleapis.com https://3dmol.org https://3dmol.csb.pitt.edu; '
           'style-src \'unsafe-inline\'; img-src data: blob:; worker-src blob:; form-action \'none\'">')
    if "<head>" in report:
        report_document = report.replace("<head>", f"<head>{csp}", 1)
    else:
        report_document = csp + report
    viewer = escape(report_document, quote=True)
    components.html(
        f'<iframe title="PandaMap ligand interactions" sandbox="allow-scripts allow-downloads" '
        f'referrerpolicy="no-referrer" style="border:0;width:100%;height:620px" srcdoc="{viewer}"></iframe>',
        height=630,
        scrolling=False,
    )
    st.download_button("Download interactive HTML", report, "structure_3d.html", "text/html",
                       key=f"{key_prefix}-interaction-html")


def render_opengbsa_interaction_view(st, summary, *, run_root=None, text_loader=None, key_prefix):
    if summary.get("success") is not True:
        return
    path = (summary.get("artifacts") or {}).get("interaction_view")
    if not path:
        if run_root is None:
            if not st.toggle("Show saved 3D ligand interactions", key=f"{key_prefix}-legacy-opengbsa-view"):
                return
        else:
            try:
                safe_artifact_path(run_root, OPENGBSA_VIEW_PATH)
            except (OSError, ValueError):
                st.caption("This OpenGBSA result has no saved 3D ligand interaction view.")
                return
        path = OPENGBSA_VIEW_PATH
    _render_mmgbsa_interaction_view(st, {"interaction_view": {"path": path}}, run_root, text_loader=text_loader,
                                    key_prefix=key_prefix, source_label="PandaMap · OpenGBSA interaction report")


def _render_endpoint_details(st, endpoint: dict[str, Any], record: dict[str, Any], production: dict[str, Any] | None = None) -> None:
    mmgbsa = _mmgbsa_payload(endpoint) or endpoint
    metadata = mmgbsa.get("metadata") if isinstance(mmgbsa.get("metadata"), dict) else {}
    params = record.get("parameters") if isinstance(record.get("parameters"), dict) else (
        record.get("sampling_parameters") if isinstance(record.get("sampling_parameters"), dict) else {})
    details = {
        "Method": mmgbsa.get("method") or record.get("method") or metadata.get("method") or params.get("backend") or "not recorded",
        "Backend": mmgbsa.get("backend") or record.get("backend") or metadata.get("backend") or params.get("backend") or "not recorded",
        "Units": mmgbsa.get("units") or record.get("units") or "kcal/mol (reported terms)",
        "Frames analyzed": metadata.get("n_frames_analyzed", "not recorded"),
        "Frames total": metadata.get("n_frames_total", "not recorded"),
        "Sampling stride": params.get("stride", metadata.get("stride", "not recorded")),
        "Sampling window start (%)": params.get("start_pct", "not recorded"),
        "Sampling window end (%)": params.get("end_pct", "not recorded"),
        "Source production run": record.get("source_production_run_id") or "not recorded",
        "Recorded trajectory SHA-256": record.get("recorded_trajectory_sha256") or "not recorded",
        "Copied trajectory SHA-256": record.get("copied_trajectory_sha256") or "not recorded",
        "Trajectory snapshot matches": record.get("trajectory_snapshot_matches", "not recorded"),
        "Source MD job": record.get("source_md_job") or "not recorded",
        "Legacy source MD job": record.get("legacy_source_md_job") or "not recorded",
        "Source trajectory reference": record.get("source_trajectory_ref") or "not recorded",
    }
    if production:
        details.update({
            "Source production status": production.get("status") or "not recorded",
            "Source segment duration (ns)": _finite(production.get("segment_duration_ns")),
            "Source previous duration (ns)": _finite(production.get("previous_duration_ns")),
            "Source requested total (ns)": _finite(production.get("target_duration_ns")),
        })
    render_result_details(st, details)
    if record.get("trajectory_snapshot_matches") is False:
        st.warning("The endpoint input records a different trajectory snapshot from the copied production trajectory.")
    lineage_warnings = record.get("trajectory_lineage_warnings")
    if lineage_warnings:
        for warning in lineage_warnings if isinstance(lineage_warnings, list) else [lineage_warnings]:
            st.warning(str(warning))
    warnings = mmgbsa.get("warnings")
    if warnings:
        st.warning(str(warnings))


def _render_followup_button(st, job, *, key, remote=False, study=None, production=None):
    if not job or job.get("task_group") != "ligand-md" or job.get("status") not in {"completed", "succeeded"}:
        return
    if production is not None and not production.get("run_id"):
        return
    if st.button("Analyze trajectory", key=key):
        from mn_molecular_design_studio.results_followup_ui import open_followup
        selected = production or {}
        open_followup("md", job, {"study_id": (study or {}).get("study_id"),
            "segment_id": selected.get("run_id"), "trajectory_path": selected.get("trajectory_path"),
            "result_path": selected.get("result_path")}, remote=remote)


def _render_study(st, run_root: Path, study: dict[str, Any], *, json_loader=None, text_loader=None,
                  key_prefix="md-results", remote=False, followup_job=None, user=None) -> None:
    st.markdown("**Study identity and selection**")
    st.dataframe(_field_rows(study), use_container_width=True, hide_index=True)

    production = _rows(study.get("production_runs"))
    if production:
        st.markdown("**Production lineage**")
        lineage = []
        depended_on = {str(row.get("continuation_of_run_id") or "") for row in production}
        for item in production:
            status = str(item.get("status") or "unknown")
            lineage.append({
                "Run ID": item.get("run_id"),
                "Status": status,
                "Replica": item.get("repeat_index"),
                "This segment (ns)": _finite(item.get("segment_duration_ns")),
                "Previous (ns)": _finite(item.get("previous_duration_ns")),
                "Requested total (ns)": _finite(item.get("target_duration_ns")),
                "Trajectory appended": item.get("trajectory_appended", "not recorded"),
                "Continues from": item.get("continuation_of_run_id") or "—",
            })
        st.dataframe(lineage, use_container_width=True, hide_index=True)
        failed = [row for row in production if row.get("status") not in {"completed", "success"}]
        if failed:
            dependency_only = [row for row in failed if str(row.get("run_id") or "") in depended_on]
            if dependency_only:
                st.warning(
                    f"{len(dependency_only)} failed production run(s) are retained as continuation prerequisites; "
                    "their files support lineage only and are not presented as successful production metrics."
                )
            other_failed = len(failed) - len(dependency_only)
            if other_failed:
                st.warning(f"{other_failed} production run(s) have failed or non-completed status.")
    else:
        st.warning("No production runs are recorded for this study.")

    endpoints = [item for item in _rows(study.get("mmgbsa_runs")) if item.get("result_path")]
    if endpoints:
        st.markdown("**Endpoint energy runs**")
        endpoint_tables = []
        loaded_endpoints = []
        selected_endpoints = endpoints
        if remote and len(endpoints) > 1:
            labels = [f"{item.get('run_id') or 'MM/GBSA'} · {item.get('status') or 'status unknown'}" for item in endpoints]
            selected = st.selectbox("Endpoint result", labels, key=f"{key_prefix}-endpoint-{study.get('study_id', 'study')}")
            selected_endpoints = [endpoints[labels.index(selected)]]
        for item in selected_endpoints:
            endpoint_result = _safe_optional_json(st, run_root, item.get("result_path"), f"MM/GBSA {item.get('run_id') or ''}", json_loader=json_loader)
            if endpoint_result is None:
                continue
            loaded_endpoints.append((item, endpoint_result))
            endpoint_tables.extend(_endpoint_rows(endpoint_result, item))
        if endpoint_tables:
            st.dataframe(endpoint_tables, use_container_width=True, hide_index=True)
        for item, endpoint_result in loaded_endpoints:
            label = item.get("run_id") or "MM/GBSA"
            st.caption(f"{label} · endpoint method, units and sampling")
            source_id = str(item.get("source_production_run_id") or "")
            source_production = next((row for row in production if str(row.get("run_id") or "") == source_id), None)
            _render_endpoint_details(st, endpoint_result, item, source_production)
            _render_mmgbsa_interaction_view(
                st, _mmgbsa_payload(endpoint_result) or endpoint_result, run_root, text_loader=text_loader,
                key_prefix=f"{key_prefix}-{study.get('study_id', 'study')}-{item['result_path']}",
            )
        superseded = [item for item in endpoints if item.get("superseded_by_run_id")]
        if superseded:
            st.info(f"{len(superseded)} endpoint result(s) are marked superseded; their original values remain visible above.")
    else:
        st.info("No MM/GBSA endpoint runs are listed for this study.")

    _render_aggregate_analysis(st, run_root, study, json_loader=json_loader, text_loader=text_loader, key_prefix=key_prefix)

    # Show one stored production report per selection. This remains available
    # when an aggregate report exists because aggregates omit rich per-run maps.
    production_with_results = [item for item in production if item.get("result_path") or
                               (followup_job and item.get("trajectory_path"))]
    history = study.get("source_history")
    if isinstance(history, dict) and history:
        st.markdown("**Source analysis history**")
        st.caption("History metadata references other source jobs; these paths are shown but are not opened here.")
        render_result_details(st, history, table_fields=("production_runs", "analysis_runs", "mmgbsa_runs"))
    if production_with_results:
        production_with_results.sort(key=lambda item: (
            item.get("status") in {"completed", "success"},
            str(item.get("source_completed_at") or item.get("source_created_at") or ""),
        ), reverse=True)
        labels = [
            f"{item.get('run_id') or 'production'} · {item.get('status') or 'status unknown'}"
            + (f" · {item.get('source_completed_at')}" if item.get("source_completed_at") else "")
            for item in production_with_results
        ]
        st.markdown("**Production analysis details**")
        selected = st.selectbox("Production result", labels, key=f"{key_prefix}-production-{study.get('study_id', 'study')}")
        item = production_with_results[labels.index(selected)]
        st.caption(f"Production {item.get('run_id') or ''} · status {item.get('status') or 'unknown'}")
        if item.get("status") not in {"completed", "success"}:
            st.warning("This production run is not marked completed; its stored analytics are not shown as successful results.")
        else:
            _render_followup_button(st, followup_job, key=f"{key_prefix}-analyze-{study.get('study_id', 'study')}",
                                    remote=remote, study=study, production=item)
            production_result = _safe_optional_json(
                st, run_root, item.get("result_path"),
                f"Production {item.get('run_id') or ''}", json_loader=json_loader,
            )
            if production_result is not None:
                md_result = production_result.get("md_result") if isinstance(production_result.get("md_result"), dict) else {}
                if production_result.get("success") is not True or md_result.get("status") in {"failed", "cancelled", "error"}:
                    st.warning("The source result does not report successful production; stored values are not rendered as successful analysis.")
                else:
                    analytics = md_result.get("analytics") if isinstance(md_result.get("analytics"), dict) else {}
                    rmsd = analytics.get("rmsd") if isinstance(analytics.get("rmsd"), dict) else {}
                    structural = analytics.get("structural_dynamics") if isinstance(analytics.get("structural_dynamics"), dict) else {}
                    from mn_molecular_design_studio.md_target_numbering import display_md_labels

                    structural = display_md_labels(structural, study.get("target_provenance"), user=user)
                    if structural or rmsd:
                        if structural.get("contacts") or structural.get("interaction_network"):
                            from mn_molecular_design_studio.md_atom_interactions import render_interaction_diagram

                            render_interaction_diagram(st, structural,
                                ligand_smiles=study.get("ligand_smiles") or study.get("identity_smiles") or "",
                                ligand_pdb=production_result.get("ligand_pdb") or "",
                                ligand_label=study.get("compound_name") or study.get("compound_id") or "Ligand",
                                key_prefix=key_prefix + "-interactions-" + str(study.get("study_id") or "study"),
                                scope="Production " + str(item.get("run_id") or "not recorded"))
                        _render_structural_dynamics(
                            st, structural, rmsd,
                            label=str(item.get("repeat_index") or item.get("run_id") or "production"),
                        )
                    if analytics.get("error"):
                        st.warning(f"Production analytics reported: {analytics['error']}")
                    if not structural and not rmsd and not analytics.get("error"):
                        st.info("This production result has no recorded structural-dynamics or RMSD fields.")


def _render_legacy_result(st, run_root: Path | None, result: dict[str, Any], *, text_loader=None, key_prefix="md-results") -> None:
    """Render direct result JSONs used by non-aggregate MD jobs."""
    candidates = [result]
    if run_root is not None:
        try:
            md_payload = read_json_artifact(run_root, "artifacts/md/result.json")
            if isinstance(md_payload, dict):
                candidates.insert(0, md_payload)
        except (OSError, ValueError, TypeError):
            pass
    rendered = False
    for index, candidate in enumerate(candidates):
        md_result = candidate.get("md_result") if isinstance(candidate.get("md_result"), dict) else {}
        analytics = md_result.get("analytics") if isinstance(md_result.get("analytics"), dict) else {}
        if analytics:
            st.markdown("**Production analytics**")
            rmsd = analytics.get("rmsd") if isinstance(analytics.get("rmsd"), dict) else {}
            structural = analytics.get("structural_dynamics") if isinstance(analytics.get("structural_dynamics"), dict) else {}
            times_ps = structural.get("time_ps") or rmsd.get("time_ps") or []
            series = [{
                "replica": candidate.get("run_id") or "production",
                "time_ns": [(_finite(value) / 1000.0) if _finite(value) is not None else None for value in times_ps] if isinstance(times_ps, list) else [],
                "backbone_rmsd_angstrom": rmsd.get("backbone_rmsd_angstrom"),
                "ligand_rmsd_angstrom": rmsd.get("ligand_rmsd_angstrom"),
            }]
            _line_chart(st, series, label="Production")
            _render_recorded_occupancies(st, structural)
            if analytics.get("error"):
                st.warning(f"Production analytics reported: {analytics['error']}")
            rendered = True
        mmgbsa = _mmgbsa_payload(candidate) or _mmgbsa_payload(md_result)
        if mmgbsa:
            st.markdown("**MM/GBSA endpoint**")
            st.caption(f"Status: {mmgbsa.get('status') or 'unknown'}")
            _render_endpoint_details(st, candidate, {})
            st.dataframe(_endpoint_rows(candidate, {"run_id": candidate.get("run_id"), "status": mmgbsa.get("status")}), use_container_width=True, hide_index=True)
            _render_mmgbsa_interaction_view(st, mmgbsa, run_root, text_loader=text_loader,
                                           key_prefix=f"{key_prefix}-{index}")
            rendered = True
    if not rendered:
        st.info("No MD analysis or endpoint values are available in this result.")


def render_md_batch_results(st, items, *, run_root=None, json_loader=None, text_loader=None, key_prefix):
    """Open one completed report from a managed trajectory batch."""
    completed = [item for item in _rows(items) if item.get("status") == "completed"]
    if not completed:
        st.info("No trajectory analyses have completed in this batch.")
        return
    index = st.selectbox("Completed trajectory analysis", range(len(completed)),
        format_func=lambda i: f"{i + 1}. {completed[i].get('name') or completed[i].get('id')}",
        key=f"{key_prefix}-batch-item")
    item = completed[index]
    try:
        name = PurePosixPath(str(item.get("run_dir") or "")).name
        if not item.get("id") or not name.endswith("_" + item["id"]):
            raise ValueError("The batch report has an invalid artifact path.")
        prefix = f"artifacts/batch_items/{name}/"
        summary_path = "artifacts/md_analysis/summary.json"
        if json_loader is None:
            root = safe_artifact_path(run_root, prefix + "result.json").parent
            summary = read_json_artifact(root, summary_path)
            load_text = None
        else:
            root = None
            summary = json_loader(prefix + summary_path, "MD analysis summary")
            def load_text(path, label):
                return text_loader(prefix + PurePosixPath(*safe_relative_parts(path)).as_posix(), label)
        if summary:
            _render_md_analysis_summary(st, summary, run_root=root, text_loader=load_text,
                                        key_prefix=f"{key_prefix}-{index}")
        else:
            st.info("The selected trajectory analysis is still loading.")
    except (OSError, ValueError) as exc:
        st.warning(f"Could not load the completed trajectory analysis: {exc}")


def render_md_results(
    st,
    run_dir: str | Path | None = None,
    result: dict[str, Any] | None = None,
    *,
    manifest: dict[str, Any] | None = None,
    json_loader: Callable[[str, str], dict[str, Any] | None] | None = None,
    text_loader: Callable[[str, str], str | None] | None = None,
    key_prefix: str | None = None,
    remote: bool = False,
    followup_job: dict[str, Any] | None = None,
    user=None,
) -> None:
    """Render one selected MD study or the direct legacy MD result payload."""
    try:
        root = resolve_run_root(run_dir) if run_dir is not None else Path(".").resolve()
        batch_items = (result or {}).get("outputs", {}).get("batch_items")
        if isinstance(batch_items, list):
            render_md_batch_results(st, batch_items, run_root=root, json_loader=json_loader, text_loader=text_loader,
                                    key_prefix=key_prefix or f"md-results-{root.name}")
            return
        if run_dir is not None and json_loader is None and (root / OPENGBSA_SUMMARY_PATH).is_file():
            summary = read_json_artifact(root, OPENGBSA_SUMMARY_PATH)
            render_opengbsa_interaction_view(st, summary, run_root=root, text_loader=text_loader,
                                             key_prefix=key_prefix or f"md-results-{root.name}")
            return
        manifest = load_md_study_manifest(run_dir, preloaded=manifest, json_loader=json_loader)
    except (OSError, ValueError) as exc:
        st.warning(f"MD analysis metadata is unavailable: {exc}")
        if run_dir is not None and json_loader is None:
            _render_legacy_result(st, Path(run_dir).expanduser().resolve(strict=False), result if isinstance(result, dict) else {})
        return

    if manifest is None:
        if run_dir is not None and json_loader is None:
            try:
                safe_artifact_path(root, "artifacts/md_analysis/summary.json")
                summary = read_json_artifact(root, "artifacts/md_analysis/summary.json")
            except (OSError, ValueError):
                summary = None
            if summary is not None:
                _render_md_analysis_summary(st, summary, run_root=root, text_loader=text_loader, key_prefix=key_prefix or f"md-results-{root.name}")
                return
        if run_dir is not None and json_loader is None:
            _render_followup_button(st, followup_job, key=f"{key_prefix or root.name}-analyze-native")
            _render_legacy_result(st, root, result if isinstance(result, dict) else {})
        else:
            st.info("No MD study manifest is available.")
        return
    studies = _rows(manifest.get("studies"))
    if not studies:
        st.info("The MD study manifest contains no studies.")
        return
    labels = [_study_label(study, index) for index, study in enumerate(studies)]
    prefix = key_prefix or f"md-results-{root.name}"
    selected = st.selectbox("MD study", labels, key=f"{prefix}-study")
    _render_study(st, root, studies[labels.index(selected)], json_loader=json_loader, text_loader=text_loader,
                  key_prefix=prefix, remote=remote, followup_job=followup_job, user=user)
