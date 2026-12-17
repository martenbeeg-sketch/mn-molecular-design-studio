"""Shared inspection for the import wizard, saved versions and preparation preview."""
from __future__ import annotations

import streamlit as st

from mn_molecular_design_studio.coordinate_coverage import MAX_PREVIEW_BYTES
from mn_molecular_design_studio.structure_health import inspect_structure


@st.cache_data(scope="session", max_entries=8, show_spinner=False)
def health_report(data, filename, annotation_source=None, ranges=None):
    return inspect_structure(data, filename, annotation_source=annotation_source, ranges=ranges)


KINDS = {"unobserved": "Unobserved", "zero_occupancy": "Zero occupancy", "numbering_jump": "Numbering jump"}
POSITIONS = {"internal": "Internal", "before_observed": "Before observed region",
             "after_observed": "After observed region", "undetermined": "Undetermined"}
CHECKS = {
    "invalid": ("Invalid coordinates", "Check the source file before using this version."),
    "backbone": ("Incomplete backbone", "Missing atoms can interrupt the ribbon. Inspect the site before considering PDBFixer."),
    "break": ("Possible backbone break", "The C–N distance exceeds 2.2 Å. Check chain continuity against the source."),
    "modified": ("Modified or nonstandard", "Some tools expect standard amino acids. Review mapping before running repair."),
    "alternate": ("Alternate positions", "The file describes more than one conformation. Check which positions your tool uses."),
    "components": ("Other components", "Check which ligands or ions to retain. Their presence alone is not an error."),
}


def _span(row):
    return row["first"] if row["first"] == row["last"] else f"{row['first']}–{row['last']}"


def _locations(labels):
    return " · ".join(labels[:4]) + (f" · +{len(labels)-4} more" if len(labels) > 4 else "")


def render_health(report, *, preparing=False):
    findings, segments = report["findings"], report["segments"]
    attention = bool(segments or set(findings) - {"components", "alternate"} or report["models"] > 1)
    status = "Review recommended" if attention else "No warnings in these checks"
    st.markdown(f"**Structure health** · {status}")
    if report["models"] > 1:
        st.warning(f"{report['models']} models. This inspection and preparation use the first model.")
    for kind, title in KINDS.items():
        labels = [f"{row['chain']} · {_span(row)}" for row in segments if row["kind"] == kind]
        if labels:
            st.write(f":orange[**{title}**]  {_locations(labels)}")
    for key in ("invalid", "backbone", "break", "modified"):
        if labels := findings.get(key):
            color = "violet" if key == "modified" else "orange"
            st.write(f":{color}[**{CHECKS[key][0]}**]  {_locations(labels)}")
    if attention and not preparing:
        st.caption("Use Prepare structure to inspect the sequence and 3D view together. Saving an import runs no repair.")
    with st.expander("Findings and suggested actions"):
        st.caption(f"Model {report['model_number']} · {len(report['sites']):,} polymer residues with records · "
                   "Author numbering. These checks do not establish compatibility with a specific tool.")
        if segments:
            kinds = {row["kind"] for row in segments}
            if "unobserved" in kinds:
                st.write("Unobserved residues have no coordinates to display. Compare with the expected sequence "
                         "before considering a separate modelling job.")
                from mn_molecular_design_studio.protein_modelling import MAX_MODELED_GAP

                if any(row["position"] == "internal" and (row["count"] or 0) > MAX_MODELED_GAP for row in segments):
                    st.caption(f"The MODELLER gap tool handles internal gaps of up to {MAX_MODELED_GAP} residues.")
            if "numbering_jump" in kinds:
                st.write("A numbering jump alone does not establish missing residues. Check the source numbering.")
            if "zero_occupancy" in kinds:
                st.write("Zero occupancy means these positions lack observed support. Check the deposited model.")
            st.dataframe([{"Chain": row["chain"], "Residues": _span(row), "Location": POSITIONS[row["position"]],
                           "Finding": KINDS[row["kind"]], **({"Missing sequence": row.get("sequence", ""),
                           "Evidence": row["source"]} if preparing else {})}
                          for row in segments], hide_index=True, width="stretch")
            if not preparing:
                st.caption(" · ".join(sorted({row["source"] for row in segments})))
        for key, (title, advice) in CHECKS.items():
            if labels := findings.get(key):
                st.markdown(f"**{title}** · {len(labels)}")
                st.caption(advice)
                if len(labels) > 4:
                    st.dataframe({"Location": labels}, hide_index=True, width="stretch", height=160)
                else:
                    st.text("  ·  ".join(labels))


def saved_structure_health(view, user, structure):
    from mn_molecular_design_studio.dataset_preparation_ui import _annotation_source, _coverage_ranges
    from mn_molecular_design_studio.molecular_preparation import coordinate_chain_ranges

    try:
        path = view.structure_file(user, structure["id"])
        if path.stat().st_size > MAX_PREVIEW_BYTES:
            st.caption("Structure health unavailable for files over 50 MB.")
            return
        data = path.read_bytes()
        history = (structure.get("context") or {}).get("preparation_history") or {}
        annotations = _annotation_source(view, user, structure["id"], history)
        scope = None
        if history:
            bounds = coordinate_chain_ranges(data, path.name)
            scope = _coverage_ranges(bounds, bounds, history)
        report = health_report(data, path.name, annotations, scope)
    except (OSError, ValueError, KeyError, TypeError, IndexError, StopIteration) as exc:
        st.warning(f"Structure inspection unavailable. {exc}")
        return
    render_health(report)
