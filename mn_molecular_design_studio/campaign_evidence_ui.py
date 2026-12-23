"""Inspect a retained report without applying another model's checks to the focused pose."""
from collections import Counter
import json
from pathlib import Path

import streamlit as st

from . import campaign_evidence
from .browser_home_ui import _plain


def render(database, user, observation, count, prefix):
    if not count:
        return
    label = "1 report" if count == 1 else f"{count} reports"
    with st.expander(f"Saved analyses · {label}", on_change="rerun",
                     key=f"{prefix}-reports-{observation}") as section:
        if not section.open:
            return
        try:
            path, reports = campaign_evidence.load(database, user, observation)
            _show(path, reports, prefix + "-" + observation)
        except (ValueError, KeyError, OSError):
            st.warning("These reports are unavailable or could not be verified on this workstation.")


def _show(path, reports, key):
    methods = sorted({r["method"] for r in reports})
    method = st.selectbox("Analysis", methods, key=key+"-method")
    candidates = sorted((r for r in reports if r["method"] == method), key=lambda r: not r["matched"])

    def label(i):
        item = candidates[i]
        pose = "Selected pose" if item["matched"] else "Related model"
        return f"{pose} · {item['summary']['prediction']} · {item['attempt'][:8]}"

    index = st.selectbox("Analyzed coordinates", range(len(candidates)), format_func=label, key=key+method)
    report = candidates[index]
    summary = report["summary"]
    if report["matched"]:
        st.caption("The coordinates match the saved structure byte for byte.")
    else:
        st.info("Same compound, attempt and replicate. These checks belong to the analyzed file below. "
                "Its coordinates could not be verified as identical to the displayed structure.")
    st.caption(f"{_plain(summary['compound_id'])} · Replicate {summary['replicate']} · "
               f"Source {report['parent'][:8]} · Analysis {report['attempt'][:8]}")
    if method == "PoseBusters":
        status = {"true": "Passed", "false": "Failed"}.get(summary["passed_all"].lower(), "Incomplete")
        st.markdown(f"**{status}** · {summary['passed_test_count']} checks passed · "
                    f"{summary['failed_test_count']} failed")
        for field in ("failed_checks", "input_preparation_error"):
            if summary.get(field):
                st.text(summary[field])
    elif summary.get("success", "").lower() != "true":
        st.warning("Analysis failed for this pose. See the saved report for details.")
    else:
        hits = report["contacts"]
        st.markdown(f"**{len(hits)} interactions** · {summary.get('contacted_residue_count', '—')} residues")
        if hits:
            counts = Counter(hit["interaction_type"] for hit in hits)
            st.bar_chart(dict(Interaction=list(counts), Count=list(counts.values())),
                         x="Interaction", y="Count", horizontal=True, height=max(140, len(counts)*32))
            st.dataframe([{"Chain": h["protein_chain"], "Residue": h["protein_residue_name"] +
                           h["protein_residue_number"], "Interaction": h["interaction_type"],
                           "Distance (Å)": h.get("distance_angstrom")} for h in hits],
                         hide_index=True, width="stretch", height="auto")
    with st.container(horizontal=True):
        st.download_button("Report", json.dumps(report, ensure_ascii=False, indent=2),
                           file_name="analysis.json", mime="application/json", key=key+"-json")
        st.download_button("Analyzed coordinates", campaign_evidence.coordinate(path, report),
                           file_name="analyzed" + Path(report["coordinate"]).suffix, key=key+"-coordinates")
