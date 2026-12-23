"""An on-demand check across the entire compound dataset, independent of the current page."""
import sqlite3

import streamlit as st

from .dataset_coverage import coverage, overview, pose_breakdown, storage
from .navigation import open_dataset_results


@st.dialog("Dataset coverage", width="large")
def coverage_dialog(database, user, group):
    try:
        items = coverage(database, user, group["id"])
    except (PermissionError, ValueError, sqlite3.Error):
        st.warning("Unable to read this dataset. Refresh the library and check your access.")
        return
    if not items:
        st.info("There are no small molecules in this dataset.")
        return
    render(items, group, database.root)


def render(items, group, root=None):
    key = "coverage-" + group["id"]
    st.text(group["name"])
    methods = sorted({o["engine"] for _, observations in items for o in observations})
    with st.container(horizontal=True, vertical_alignment="bottom"):
        query = st.text_input("Find compound", key=key+"-search", placeholder="Name or ID")
        engine = st.selectbox("Docking engine", [None, *methods], format_func=lambda value: value or "All engines",
                              key=key+"-engine", disabled=not methods)
        filters = {
            "All compounds": lambda r: True,
            "No linked score": lambda r: not r["Scores"],
            "No saved pose": lambda r: r["Scores"] and not r["Poses"],
            "No campaign report": lambda r: r["Scores"] and not r["Analysed"] and not r["Pending"],
            "Reports pending": lambda r: r["Pending"],
            "Extra poses per replicate": lambda r: r["Extra"],
            "Same compound only": lambda r: r["Link"] == "Same compound",
        }
        mode = st.selectbox("Show", list(filters), key=key+"-filter")
    rows = overview(items, engine)
    metrics = st.columns(4)
    for slot, title, field in zip(metrics, ["Input 3D", "Docked", "With poses", "With reports"],
                                 ["Input 3D", "Scores", "Poses", "Analysed"]):
        slot.metric(title, f"{sum(bool(r[field]) for r in rows):,} / {len(rows):,}")
    poses = sum(r["Poses"] for r in rows)
    extras = sum(r["Extra"] for r in rows)
    counts = pose_breakdown(items, engine)
    if len(counts) == 1 and not extras:
        repeats, attempts = next(iter(counts.items()))
        if repeats > 1:
            st.markdown(f"**{attempts:,} compound–attempt pairs × {repeats} replicates = {poses:,} poses**")
    st.caption(f"{poses:,} indexed docking poses · {extras:,} extra within replicates. "
               "Each replicate can have one pose. Input 3D counts structures in this dataset.")
    if methods:
        st.caption("Reports cover saved MN-Ligand campaign analyses. A missing link does not establish that a job failed.")
    if poses and root and st.button("Check local storage", key=key+"-storage", icon=":material/hard_drive:"):
        with st.spinner("Checking saved pose files…"):
            totals = storage(root, items, engine)
        st.text(f"{totals['local']:,} verified pose files · {totals['bytes']/1e6:,.2f} MB\n"
                f"{totals['archives']:,} linked report bundles · {totals['archive_bytes']/1e6:,.2f} MB")
        st.caption("Includes each file once for the selected engine. Bundles may also contain other compounds. "
                   "Excludes My Results, receptors and database tables.")
        if totals["multi"]:
            st.info(f"{totals['multi']:,} PDBQT files contain {totals['extra_models']:,} additional models. "
                    f"Data after the first model occupies {totals['after_first']/1e6:,.2f} MB.")
        if totals["unverified"] or totals["unavailable"]:
            st.warning(f"{totals['unverified']:,} pose files could not be verified locally. "
                       f"{totals['unavailable']:,} report bundles are unavailable locally.")
    notes = sorted({o["note"] for _, observations in items for o in observations
                    if o.get("note") and (not engine or engine == o["engine"])})
    if notes:
        with st.expander("Original compound selection", expanded=any(r["Link"] == "No link" for r in rows)):
            for note in notes:
                st.text(note)
    if any("Same compound" in r["Link"] for r in rows):
        st.info("Same compound means an identical molecule and supplier ID in this project. "
                "These counts include those matches. The original source dataset could not be confirmed.")
    if not methods:
        st.caption("No accessible docking records link to this dataset. Jobs may still exist in My Results.")
    q = query.strip().casefold()
    shown = [r for r in rows if filters[mode](r) and q in (r["Compound"]+" "+r["Name"]).casefold()]
    if shown:
        fields = ["Compound", "Link", "Scores", "Poses", "Analysed", "Input 3D", "Attempts", "Engines", "Name"]
        fields += [field for field in ("Extra", "Pending") if any(r[field] for r in shown)]
        st.dataframe([{k: r[k] for k in fields} for r in shown], hide_index=True, width="stretch",
                     column_config={
                         "Scores": st.column_config.NumberColumn(help="Scored calculations, including replicates."),
                         "Poses": st.column_config.NumberColumn(help="Distinct indexed docking structures per replicate."),
                         "Analysed": st.column_config.NumberColumn(help="Calculations with locally saved campaign reports. "
                             "A report can refer to a related model. This count does not imply a passed check."),
                         "Pending": st.column_config.NumberColumn(help="Registered reports waiting for local files."),
                         "Attempts": st.column_config.NumberColumn(help="Engine, run and receptor preparation before repeats."),
                     })
    else:
        st.info("No compounds match these filters.")
    st.caption(f"Showing {len(shown):,} of {len(rows):,} compounds. Totals cover the selected engine across all pages.")
    if st.button("View dataset results", key=key+"-results", icon=":material/open_in_new:"):
        open_dataset_results(st.session_state, group["id"])
        st.rerun()
