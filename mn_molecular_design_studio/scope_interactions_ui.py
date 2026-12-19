"""Shared run coverage, saved contact fingerprints and interaction inspection."""
from __future__ import annotations

from collections import Counter
import json

import streamlit as st

from . import analysis_files as files, scope_analysis as analysis, scope_reports as reports
from . import scope_interactions as interactions, small_molecule_scope as scope
from .browser_home_ui import _plain
from .md_atom_interactions import INTERACTIONS


def _fingerprint_grid(**kwargs):
    # Register with the active Streamlit runtime, including isolated AppTest sessions.
    return st.components.v2.component(
        "studio_scope_fingerprints",
        html='<div class="fingerprints"></div>',
        css="""
        .fingerprints {overflow-x:auto; padding-bottom:.4rem}
        .grid {display:grid; grid-gap:3px; align-items:stretch; font-size:12px}
        .res {writing-mode:vertical-rl; transform:rotate(180deg); margin:auto; white-space:nowrap; padding:.3rem}
        .compound {overflow:hidden; text-overflow:ellipsis; white-space:nowrap; padding:.2rem .3rem}
        .grid .cell {border-radius:3px; border:0; background:#e6edea; min-height:20px}
        .grid button.cell {background:#257958; cursor:pointer}
        .grid button.cell:hover,.grid button.cell:focus-visible {outline:2px solid #d99320; outline-offset:0}
        """,
        js="""
        export default function({data,parentElement,setTriggerValue}) {
            const root=parentElement.querySelector('.fingerprints')
            const grid=document.createElement('div')
            grid.className='grid'
            grid.style.gridTemplateColumns='minmax(114px,200px) repeat('+data.residues.length+', minmax(27px,1fr))'
            const add=(name,text,tag='div')=>{
                const element=document.createElement(tag)
                element.className=name
                element.textContent=text
                element.title=text
                grid.appendChild(element)
                return element
            }
            add('compound','')
            data.residues.forEach(name=>add('res',name))
            data.poses.forEach((name,i)=>{
                add('compound',name)
                data.residues.forEach((residue,j)=>{
                    const hit=data.values[i][j]
                    const cell=add('cell','',hit?'button':'div')
                    cell.title=name+' · '+residue+' · '+(hit?'Present':'Absent')
                    if(hit){
                        cell.setAttribute('aria-label',cell.title)
                        cell.onclick=()=>setTriggerValue('pick',[i,j])
                    }
                })
            })
            root.replaceChildren(grid)
        }
        """,
    )(**kwargs)



@st.cache_resource(show_spinner=False, max_entries=18)
def _load(path, digest):
    if (files.receipt(path) or {}).get("sha256") != digest:
        raise ValueError("The report archive changed")
    return json.loads(files.read(path, "reports.json"))


def evidence(database, user, group, lanes):
    from .cluster import config

    local = config.identity()
    rows = [r for lane in lanes.values() for r in lane]
    project = rows[0]["project"]
    results = analysis.followups(database, user, project) if database.path.is_file() else []
    new, observations = interactions.additional(rows, results, database.root, local)
    saved = interactions.saved_reports(group or [], database.root, local, _load)
    return saved, new, observations


def overview(lanes, names, identities, saved, additional, observations):
    table = []
    for lane, entries in lanes.items():
        rows = [r for r in entries if r["identity"] in identities]
        if not rows:
            continue
        table.append({"Run": names[lane], "Poses": len(rows),
                      "Contact maps": sum(interactions.row_id(r) in saved or interactions.row_id(r) in additional for r in rows),
                      **{label: sum(interactions.recorded(r, method, observations) for r in rows)
                         for method, (label, _) in analysis.METHODS.items()},
                      "Errors": sum(bool(r.get("issue")) for r in rows)})
    st.markdown("**Analysis coverage**")
    st.caption("Poses with a recorded measurement in this selection. Failed checks and zero contacts count as measured. "
               "Contact maps include the atom pairs and their analyzed coordinates.")
    if table:
        st.dataframe(table, hide_index=True, width="stretch", column_config={
            "Run": st.column_config.TextColumn(width="large")})
    st.caption("Open Interactions to inspect saved maps, Compare to explore two runs, or Analyze to fill gaps.")


def _label(residue):
    return residue[2] + (" · model" if residue[0] == "model" else "")


def _matrix(rows, fingerprints, residues, key):
    """Page both axes and keep the selected residue visible."""
    a, b = st.columns(2)
    def window(col, name, values, n):
        if len(values) <= n:
            return values
        page = col.selectbox(name, list(range(0, len(values), n)),
                             format_func=lambda i: f"{i+1}–{min(i+n, len(values))} of {len(values):,}",
                             key=key + "-" + name)
        return values[page:page+n]

    subset = window(a, "Pose range", rows, 16)
    columns = window(b, "Residue range", residues, 20)
    if not subset or not columns:
        return
    labels = [r["identity"][0] for r in subset]
    if len(set(labels)) < len(labels):
        labels = [f"{i+1} · {name}" for i, name in enumerate(labels)]
    values = [[int(res in fingerprints[interactions.row_id(row)]) for res in columns] for row in subset]
    event = _fingerprint_grid(data={"poses": labels, "residues": list(map(_label, columns)), "values": values},
                              key=key+"-map-"+scope.digest([labels, columns]), on_pick_change=lambda: None)
    st.caption("Green indicates a recorded interaction. Select a green cell to inspect the atom pairs. "
               "The residue filter above narrows the compound table.")
    if isinstance(event.pick, list) and len(event.pick) == 2:
        i, j = event.pick
        if type(i) is int and type(j) is int and 0 <= i < len(subset) and 0 <= j < len(columns) and values[i][j]:
            return subset[i], columns[j]


def filter_contacts(rows, lanes, names, primary, other, saved, new, key):
    sources = {"import": "Imported assessment", "additional": "Latest additional analysis"}
    if saved and new:
        source = st.radio("Contact source", sources, horizontal=True, format_func=sources.get, key=key+"-source")
    else:
        source = "additional" if new else "import"
    reports_by_pose = new if source == "additional" else saved
    focus = [r for r in lanes[primary] if r["identity"] in rows]
    available = [r for r in focus if interactions.row_id(r) in reports_by_pose]
    st.markdown(f"**{len(available):,} of {len(focus):,} poses with contact maps** · {sources[source]}")
    if not available:
        n = sum(r["Interactions"] is not None for r in focus)
        st.info(f"{n:,} poses have imported contact counts. Detailed reports are unavailable for this selection. "
                "Check the source run and sync status, or inspect a verified complex below.")
        return rows, reports_by_pose, None, "", ""
    options = {k for r in available for _, k, _ in reports_by_pose[interactions.row_id(r)][1]["hits"]}
    a, b, c = st.columns([3, 2, 3])
    kind = a.selectbox("Interaction type", ["", *[k for k in INTERACTIONS if k in options]],
                       format_func=lambda k: INTERACTIONS[k][0] if k else "Any interaction", key=key+"-type")
    regions = {"": "Any region", "SC": "Side chain", "BB": "Backbone"}
    region = b.selectbox("Protein region", list(regions), format_func=regions.get, key=key+"-part")
    fingerprints, counts = interactions.fingerprints(available, reports_by_pose, kind, region)
    ordered = [res for res, _ in counts.most_common()]
    key += scope.digest([source, kind, region, ordered])
    def frequency(res):
        if not res:
            return "All residues"
        return f"{_label(res)} · {counts[res]:,}/{len(available):,} ({counts[res]/len(available):.1%})"
    residue = c.selectbox("Residue · frequency", [None, *ordered], format_func=frequency, key=key+"-residue")
    st.caption("Frequency counts each assessed pose once. Author labels use the saved residue map. "
               "Model labels use the analyzed coordinates.")
    if not counts:
        st.info("No contacts of this type were recorded in the selected region.")
    selected = {k for k, hits in fingerprints.items() if residue in hits} if residue else set(fingerprints)
    if not residue and (kind or region):
        selected = {k for k, hits in fingerprints.items() if hits}
    matches = {r["identity"] for r in available if interactions.row_id(r) in selected}
    if residue and residue[0] == "author":
        with st.expander("Compare this contact across methods"):
            comparison = []
            for lane, entries in lanes.items():
                sample = [r for r in entries if r["identity"] in rows and interactions.row_id(r) in reports_by_pose
                          and reports_by_pose[interactions.row_id(r)][1]["reference"] == residue[1]]
                if not sample:
                    continue
                fps, _ = interactions.fingerprints(sample, reports_by_pose, kind, region)
                states = interactions.states(sample, fps, residue, reports_by_pose)
                comparison.append({"Run": names[lane], "Assessed": len(states),
                                   "Present": sum(v == "Present" for v in states.values()),
                                   "Absent": sum(v == "Absent" for v in states.values()),
                                   "Mixed": sum(v == "Mixed" for v in states.values())})
            st.caption("Compound counts for the same author reference. Mixed means the replicates disagree.")
            st.dataframe(comparison, hide_index=True, width="stretch")
    if residue and other:
        alternative = [r for r in lanes[other] if r["identity"] in rows]
        second, frequencies = interactions.fingerprints(alternative, reports_by_pose, kind, region)
        if second:
            st.markdown("**Compare a contact**")
            st.caption("Choose the second residue explicitly for a different receptor or numbering reference. "
                       "A comparison does not establish residue equivalence.")
            _, any_type = interactions.fingerprints(alternative, reports_by_pose)
            choices = list(frequencies) + sorted(any_type.keys() - frequencies.keys())
            if residue not in choices and residue[0] == "author" and any(
                    reports_by_pose[k][1]["reference"] == residue[1] for k in second):
                choices.insert(0, residue)
            mapped = st.selectbox("Residue in " + names[other], choices, format_func=_label,
                                  index=choices.index(residue) if residue in choices else None,
                                  placeholder="Choose a corresponding residue", key=key+"-second-"+scope.digest(residue))
            if mapped:
                first_state = interactions.states(available, fingerprints, residue, reports_by_pose)
                second_state = interactions.states(alternative, second, mapped, reports_by_pose)
                pairs = interactions.overlap(first_state, second_state)
                tally = Counter(pairs.values())
                st.caption(f"{len(pairs):,} compounds assessed in both runs · "
                           f"{len(rows)-len(pairs):,} without paired detail. Mixed means replicates disagree.")
                choices = [None, *sorted(tally)]
                combo = st.radio("Focus → comparison", choices, horizontal=True,
                                 format_func=lambda p: f"{p[0]} → {p[1]} ({tally[p]:,})" if p else "Focus hits",
                                 key=key+"-combo-"+scope.digest([residue, mapped]))
                if combo:
                    matches = {k for k, p in pairs.items() if p == combo}
                for k in matches:
                    if k not in pairs:
                        rows[k].update({"Focus contact": first_state.get(k), "Other contact": second_state.get(k)})
                        continue
                    rows[k].update({"Focus contact": pairs[k][0], "Other contact": pairs[k][1]})
    matched = [r for r in available if r["identity"] in matches]
    if counts and matched:
        with st.expander("Interaction fingerprints", expanded=True):
            choice = _matrix(matched, fingerprints, ([residue]+[r for r in ordered if r != residue] if residue else ordered),
                             key+"-fp-"+scope.digest([residue, sorted(matches)]))
            if choice:
                picked, site = choice
                _inspect_cell(reports_by_pose[interactions.row_id(picked)], picked, site, kind, region)
    st.caption(f"{len(matches):,} matching compounds · {len(focus)-len(available):,} poses without maps excluded")
    return {k: v for k, v in rows.items() if k in matches}, reports_by_pose, residue, kind, region


@st.dialog("Interaction detail", width="large")
def _inspect_cell(report, row, site, kind, region):
    st.text(row["identity"][0] + " · " + _label(site) + " · " + row["target"])
    show_report(report, row, site, kind, region, prefix="cell-")


def show_report(report, row, focus=None, kind="", region="", prefix=""):
    from .ligand_pose_interactions_ui import render_pose_interactions

    path, info = report
    pdb, pairs = reports.read_report(path, info)
    key = prefix + "scope-map-" + scope.digest([interactions.row_id(row), info["digest"], info["pairs"], focus, kind, region])
    numbering = {"residues": info["labels"], "reference_label": info["label"]} if info["labels"] else None
    if "evaluation" in info:
        st.caption("Saved additional analysis · " + _plain(info["evaluation"]))
    else:
        st.caption("Imported after FastRelax · Showing the exact complex used to measure these contacts.")
    residue = next((r for r, k, part in info["hits"]
                    if focus and interactions.residue_key(info, r, row["run"]) == focus
                    and (not kind or kind == k) and (not region or region == part)), "")
    if residue and key+"-initialized" not in st.session_state:
        st.session_state[key+"-focus"] = ("residue", residue)
        st.session_state[key+"-initialized"] = True
    if focus and not residue:
        st.caption("The selected contact is absent from this report or uses a different reference.")
    render_pose_interactions(reports.METHOD, pdb, pairs, smiles=info["smiles"], numbering=numbering,
                             key=key, initial_kind=kind, initial_region=region)
    st.download_button("Download analyzed complex", pdb, file_name="analyzed_complex.pdb", key=key+"-pdb")
