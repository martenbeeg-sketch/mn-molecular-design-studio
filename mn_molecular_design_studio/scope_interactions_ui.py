"""Shared run coverage, saved contact fingerprints and interaction inspection."""
from __future__ import annotations

from dataclasses import dataclass
import json
import re

import streamlit as st

from . import analysis_files as files, scope_analysis as analysis, scope_reports as reports
from . import scope_interactions as interactions, small_molecule_scope as scope
from .browser_home_ui import _plain
from .residue_charts import ACCENT, pose_rate, profile_chart, type_columns
from .md_atom_interactions import INTERACTIONS


@dataclass
class ContactView:
    """Controls shared between the interaction filters and the visible pose panels."""
    filter_key: str = ""
    other_site: tuple | None = None
    contact_group: str = ""
    matching_poses: set | None = None


def _fingerprint_grid(**kwargs):
    # Register with the active Streamlit runtime, including isolated AppTest sessions.
    return st.components.v2.component(
        "studio_scope_fingerprints_v2",
        html='<div class="fingerprints"></div>',
        css="""
        .fingerprints {overflow-x:auto; padding-bottom:.4rem}
        .grid {display:grid; grid-gap:3px; align-items:stretch; font-size:12px}
        .head {text-align:center; font-weight:600; overflow-wrap:anywhere; padding:4px}
        .res {writing-mode:vertical-rl; transform:rotate(180deg); margin:auto; white-space:nowrap; padding:.3rem}
        .compound {overflow:hidden; text-overflow:ellipsis; white-space:nowrap; padding:.2rem .3rem}
        .grid .cell {border-radius:4px; border:0; background:color-mix(in srgb,currentColor 7%,transparent); min-height:22px}
        .grid button.cell {cursor:pointer}
        .grid .missing {background:repeating-linear-gradient(135deg,transparent 0 4px,#87989133 4px 6px)}
        .legend {display:flex;flex-wrap:wrap;gap:12px;margin:6px 0 12px;font-size:12px}
        .legend span {border-left:9px solid;padding-left:5px}
        .grid button.cell:hover,.grid button.cell:focus-visible {outline:2px solid #d99320; outline-offset:0}
        """,
        js="""
        export default function({data,parentElement,setTriggerValue}) {
            const root=parentElement.querySelector('.fingerprints')
            const legend=document.createElement('div')
            legend.className='legend'
            for(const [name,color] of data.types) {
                const item=document.createElement('span')
                item.textContent=name
                item.style.borderColor=color
                legend.append(item)
            }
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
            data.residues.forEach(name=>add(data.residues.length<7?'head':'res',name))
            data.poses.forEach((name,i)=>{
                add('compound',name)
                data.residues.forEach((residue,j)=>{
                    const ids=data.values[i][j]
                    const cell=add(ids?'cell':'cell missing','',ids?.length?'button':'div')
                    cell.title=name+' · '+residue+' · '+(!ids?'Unavailable':ids.length?
                        ids.map(k=>data.types[k][0]).join(', '):'Absent')
                    if(ids?.length){
                        cell.style.background=ids.length===1?data.types[ids[0]][1]:
                            'linear-gradient(90deg,'+ids.map((k,p)=>data.types[k][1]+' '+(100*p/ids.length)+'% '+(100*(p+1)/ids.length)+'%').join(',')+')'
                        cell.type='button'
                        cell.setAttribute('aria-label',cell.title)
                        cell.onclick=()=>setTriggerValue('pick',[i,j])
                    }
                })
            })
            root.replaceChildren(legend,grid)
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
    name = residue[2]
    parts = re.fullmatch(r"([^:]+):(-?\d+[A-Za-z]?):([A-Z]{3})", name)
    if parts:
        chain, position, code = parts.groups()
        name = f"{code.title()}{position} · {chain}"
    return name + (" · model" if residue[0] == "model" else "")


def _matrix(rows, profile, residues, key, saved):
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
    columns = residues[:1] + window(b, "Residue range", residues[1:], 19)
    if not subset or not columns:
        return
    labels = [r["identity"][0] for r in subset]
    if len(set(labels)) < len(labels):
        labels = [f"{i+1} · {name}" for i, name in enumerate(labels)]
    present = {kind for row in subset for site, kinds in profile.hits[interactions.row_id(row)].items()
               if site in columns for kind in kinds}
    kinds = [k for k in INTERACTIONS if k in present]
    def cell(row, site):
        hits = profile.hits[interactions.row_id(row)].get(site)
        if not hits and not interactions.states([row], profile.hits, site, saved):
            return None
        return [i for i, k in enumerate(kinds) if hits and k in hits]
    values = [[cell(row, site) for site in columns] for row in subset]
    event = _fingerprint_grid(data={"poses": labels, "residues": list(map(_label, columns)), "values": values,
                                    "types": [[INTERACTIONS[k][0], INTERACTIONS[k][2]] for k in kinds]},
                              key=key+"-map-"+scope.digest([labels, columns]), on_pick_change=lambda: None)
    st.caption("Select a coloured cell for the 2D map and Mol*. Split colours show multiple types. "
               "Pale cells show no match. Stripes mean unavailable.")
    if isinstance(event.pick, list) and len(event.pick) == 2:
        i, j = event.pick
        if type(i) is int and type(j) is int and 0 <= i < len(subset) and 0 <= j < len(columns) and values[i][j]:
            return subset[i], columns[j]


def _profile(rows, lanes, names, primary, saved, profile, ordered, kind, region, residue, key):
    """Keep the original denominator while a residue narrows the compounds below."""
    refs = {r[1] for r in ordered if r[0] == "author"}
    comparable = {lane: [r for r in entries if r["identity"] in rows and interactions.row_id(r) in saved
                         and saved[interactions.row_id(r)][1]["reference"] in refs]
                  for lane, entries in lanes.items() if lane != primary and refs}
    comparable = {lane: entries for lane, entries in comparable.items() if entries}
    modes = ["Interaction types"] if not kind else ["Frequency"]
    if comparable:
        modes.append("Across runs")
    if len(modes) > 1:
        switch, hint = st.columns([3, 5], vertical_alignment="center")
        view = switch.segmented_control("Show", modes, default=modes[0], required=True, label_visibility="collapsed",
                                        key=key+"-view")
    else:
        view, hint = modes[0], st
    color = INTERACTIONS[kind][2] if kind else ACCENT
    kinds = []
    if view == "Across runs":
        profiles = {lane: interactions.ContactProfile(entries, saved, kind, region)
                    for lane, entries in comparable.items()}
        columns = [(_run_label(lane, profiles), names[lane], color) for lane in profiles]
        def cells(site):
            return [pose_rate(*p.frequency(site)) if site[0] == "author" else [None, ""] for p in profiles.values()]
        hint.caption("Each run uses its own assessed poses with the same author reference. A dash means unavailable.")
    else:
        if not kind:
            kinds = [k for k in INTERACTIONS if any(k in hits for hits in profile.by_type.values())]
        columns = type_columns(kinds)
        def cells(site):
            return [pose_rate(*profile.frequency(site, k)) for k in kinds]
        hint.caption("Select a bar to filter compounds or select it again to clear." +
                     (" Coloured cells also select a type." if kinds else ""))
    chart = [(_label(site), pose_rate(*profile.frequency(site)), cells(site)) for site in ordered]
    def pick(i, new_kind):
        if new_kind:
            st.session_state[key+"-type"] = new_kind
        st.session_state[key+"-residue"] = None if ordered[i] == residue and not new_kind else ordered[i]
    metric = scope.ENGINES.get(primary[0], primary[0]) if view == "Across runs" else "Pose frequency"
    profile_chart(chart, columns, metric=metric, color=color, kinds=kinds, pick=pick,
                  active=ordered.index(residue) if residue else -1,
                  key=key+"-bars-"+scope.digest([view, kind, region, ordered, columns]))


def filter_contacts(rows, lanes, names, primary, other, saved, new, key, *, workspace=None):
    sources = {"import": "Imported assessment", "additional": "Latest additional analysis"}
    if saved and new:
        source = st.radio("Contact source", sources, horizontal=True, format_func=sources.get, key=key+"-source")
    else:
        source = "additional" if new else "import"
    reports_by_pose = new if source == "additional" else saved
    focus = [r for r in lanes[primary] if r["identity"] in rows]
    available = [r for r in focus if interactions.row_id(r) in reports_by_pose]
    heading, coverage = st.columns([2, 3], vertical_alignment="center")
    heading.markdown("#### Interaction explorer")
    coverage.caption(f"{sources[source]} · {len(available):,}/{len(focus):,} poses with maps · "
                     f"{len(focus)-len(available):,} unavailable")
    if not available:
        n = sum(r["Interactions"] is not None for r in focus)
        st.info(f"{n:,} poses have imported contact counts. Detailed reports are unavailable for this selection. "
                "Check Sources for missing files or use Analyze to inspect a verified complex.")
        return rows, reports_by_pose, None, "", ""
    key += "-" + source
    if workspace is not None:
        workspace.filter_key = key
    options = {k for r in available for _, k, _ in reports_by_pose[interactions.row_id(r)][1]["hits"]}
    a, b, c = st.columns([3, 2, 3])
    kind = a.selectbox("Interaction type", ["", *[k for k in INTERACTIONS if k in options]],
                       format_func=lambda k: INTERACTIONS[k][0] if k else "Any interaction", key=key+"-type")
    regions = {"": "Any region", "SC": "Side chain", "BB": "Backbone"}
    region = b.selectbox("Protein region", list(regions), format_func=regions.get, key=key+"-part")
    profile = interactions.ContactProfile(available, reports_by_pose, kind, region)
    fingerprints, counts = profile.hits, profile.counts
    def ranking(site):
        n, total = profile.frequency(site)
        return -n / total, -n, site
    ordered = sorted(counts, key=ranking)
    def frequency(res):
        if not res:
            return "All residues"
        n, total = profile.frequency(res)
        return f"{_label(res)} · {n:,}/{total:,} ({n/total:.1%})"
    # Keep an explicit reset until the selectbox has sent it to the browser.
    # Popping the key here lets the previous residue return on the next rerun.
    previous = st.session_state.get(key+"-residue")
    if previous is not None and previous not in counts:
        st.session_state[key+"-residue"] = None
    residue = c.selectbox("Residue · frequency", [None, *ordered], format_func=frequency, key=key+"-residue")
    if counts:
        _profile(rows, lanes, names, primary, reports_by_pose, profile, ordered, kind, region, residue, key)
        st.caption("Each assessable pose counts once per residue. Types can overlap. Model labels apply only to their run.")
    else:
        st.info("No contacts of this type were recorded in the selected region.")
    key += scope.digest([kind, region, ordered, other])
    selected = {k for k, hits in fingerprints.items() if residue in hits} if residue else set(fingerprints)
    if not residue and (kind or region):
        selected = {k for k, hits in fingerprints.items() if hits}
    matches = {r["identity"] for r in available if interactions.row_id(r) in selected}
    if workspace is not None and not (kind or region or residue):
        # A missing contact map shouldn't prevent a reader from inspecting the original pose.
        matches = set(rows)
    if residue:
        if unknown := len(available)-profile.frequency(residue)[1]:
            st.caption(f"{unknown:,} maps lack comparable numbering for this site.")
        if len(lanes) > 1:
            matches = _compare_site(rows, lanes, names, primary, other, reports_by_pose, profile, residue,
                                    kind, region, matches, key + scope.digest(residue), workspace)
    if workspace is not None and (residue or kind or region):
        workspace.matching_poses = selected
        if residue and workspace.contact_group not in {"", "Focus hits"}:
            # Paired groups can explicitly request absences or mixed replicates.
            # Include only assessable focus poses for the selected compounds.
            workspace.matching_poses = {interactions.row_id(r) for r in available if r["identity"] in matches
                                        and interactions.states([r], fingerprints, residue, reports_by_pose)}
    matched = [r for r in available if r["identity"] in matches]
    if counts and matched:
        with st.expander("Compound × residue heatmap", expanded=bool(residue) and workspace is None):
            choice = _matrix(matched, profile, ([residue]+[r for r in ordered if r != residue] if residue else ordered),
                             key+"-fp-"+scope.digest([residue, sorted(matches)]), reports_by_pose)
            if choice:
                picked, site = choice
                _inspect_cell(reports_by_pose[interactions.row_id(picked)], picked, site, kind, region)

    return {k: v for k, v in rows.items() if k in matches}, reports_by_pose, residue, kind, region


@st.dialog("Interaction detail", width="large")
def _inspect_cell(report, row, site, kind, region):
    engine = scope.ENGINES.get(row["engine"], row["engine"])
    st.text(" · ".join([row["identity"][0], engine, row["target"], _label(site)]))
    show_report(report, row, site, kind, region, prefix="cell-")


def show_report(report, row, focus=None, kind="", region="", prefix="", panels=None):
    from .ligand_pose_interactions_ui import render_pose_interactions

    path, info = report
    pdb, pairs = reports.read_report(path, info)
    key = prefix + "scope-map-" + scope.digest([interactions.row_id(row), info["digest"], info["pairs"], focus, kind, region])
    numbering = {"residues": info["labels"], "reference_label": info["label"]} if info["labels"] else None
    source = panels.settings if panels else st
    status = panels.status if panels else st
    if "evaluation" in info:
        source.caption("Saved additional analysis · " + _plain(info["evaluation"]))
    else:
        source.caption("Imported after FastRelax · Showing the exact complex used to measure these contacts.")
    residue = next((r for r, k, part in info["hits"]
                    if focus and interactions.residue_key(info, r, row["run"]) == focus
                    and (not kind or kind == k) and (not region or region == part)), "")
    if residue and key+"-initialized" not in st.session_state:
        st.session_state[key+"-focus"] = ("residue", residue)
        st.session_state[key+"-initialized"] = True
    if focus and not residue:
        evidence = {interactions.row_id(row): report}
        hits = interactions.ContactProfile([row], evidence, kind, region).hits
        assessed = interactions.states([row], hits, focus, evidence)
        if row["identity"] in assessed:
            status.caption(f"No matching contact at {_plain(_label(focus))} in this pose.")
        else:
            status.caption("Residue numbering could not be matched for this pose.")
    render_pose_interactions(reports.METHOD, pdb, pairs, smiles=info["smiles"], numbering=numbering,
                             key=key, initial_kind=kind, initial_region=region, link_viewer=True, panels=panels)
    (panels.pairs if panels else st).download_button("Download analyzed complex", pdb,
                                                    file_name="analyzed_complex.pdb", key=key+"-pdb")


def _run_label(lane, runs):
    engine = scope.ENGINES.get(lane[0], lane[0])
    similar = [r for r in runs if r[0] == lane[0]]
    return engine if len(similar) == 1 else f"{engine} · {similar.index(lane) + 1}"


def _compare_site(rows, lanes, names, primary, other, saved, profile, residue, kind, region, matches, key, workspace=None):
    """Compare only shared numbering, plus one explicit user-selected target mapping."""
    samples = {lane: [r for r in entries if r["identity"] in rows and interactions.row_id(r) in saved]
               for lane, entries in lanes.items()}
    sites = {primary: residue}
    if residue[0] == "author":
        for lane, sample in samples.items():
            if any(saved[interactions.row_id(r)][1]["reference"] == residue[1] for r in sample):
                sites[lane] = residue
    if other and samples[other]:
        options = {interactions.residue_key(saved[interactions.row_id(r)][1], name, r["run"])
                   for r in samples[other] for name, _, _ in saved[interactions.row_id(r)][1]["hits"]}
        if other in sites:
            options.add(residue)
        choices = sorted(options, key=_label)
        mapped = st.selectbox("Compare with · " + names[other], choices, format_func=_label,
                              index=choices.index(residue) if other in sites else None,
                              placeholder="Different reference · choose a corresponding residue",
                              help="Only an exact author reference is matched automatically. Choosing a different "
                                   "site compares the two recorded contacts without establishing equivalence.",
                              key=key+"-second")
        if mapped:
            sites[other] = mapped
    if workspace is not None:
        workspace.other_site = sites.get(other)
    if len(sites) == 1:
        return matches
    states, comparison = {}, []
    for lane, site in sites.items():
        sample = samples[lane]
        hits = profile.hits if lane == primary else interactions.ContactProfile(sample, saved, kind, region).hits
        measured = interactions.states(sample, hits, site, saved)
        states[lane] = measured
        comparison.append({"Run": names[lane], "Site": _label(site), "Assessed": len(measured),
                           **{state: sum(v == state for v in measured.values())
                              for state in ("Present", "Absent", "Mixed")}})
    groups = {"Focus hits": matches}
    if other in states:
        paired_groups = interactions.paired_groups(states[primary], states[other])
        order = ("Both", "Focus only", "Comparison only", "Neither")
        for name in (*order, *sorted(paired_groups.keys() - set(order))):
            if name in paired_groups:
                groups[name] = paired_groups[name]
        paired = len(states[primary].keys() & states[other].keys())
        st.caption(f"{paired:,} compounds assessed in both runs · {len(rows)-paired:,} without paired detail")
    common, unanimous = interactions.consensus(states)
    if len(states) > 2 and common:
        groups[f"All {len(states)} mapped runs"] = unanimous
    def label(group):
        return f"{group} · {len(groups[group]):,}"
    if len(groups) > 1:
        group = st.segmented_control("Contact in", list(groups), default="Focus hits", required=True,
                                     label_visibility="collapsed", format_func=label,
                                     key=key+"-paired-"+scope.digest(list(sites.values())))
        matches = groups[group]
        if workspace is not None:
            workspace.contact_group = group
    with st.expander(f"Contact across runs · {len(unanimous):,} of {len(common):,} in all {len(states)}"):
        st.caption("Counts use compounds. Mixed means the measured replicates disagree. "
                   "Consensus requires a contact in every listed run.")
        st.dataframe(comparison, hide_index=True, width="stretch")
        _run_heatmap(sorted(matches), states, sites, samples, saved, kind, region, key)
    if other in states:
        for identity in matches:
            rows[identity].update({"Focus contact": states[primary].get(identity),
                                   "Other contact": states[other].get(identity)})
    return matches


def _run_heatmap(identities, states, sites, samples, saved, kind, region, key):
    if not identities:
        return
    start = 0
    if len(identities) > 16:
        start = st.selectbox("Compound range", range(0, len(identities), 16),
                             format_func=lambda i: f"{i+1}–{min(i+16,len(identities))} of {len(identities):,}",
                             key=key+"-compounds-"+scope.digest(identities))
    subset = identities[start:start+16]
    lanes = list(states)
    codes = {"Present": [0], "Mixed": [1], "Absent": []}
    values = [[codes.get(states[lane].get(identity)) for lane in lanes] for identity in subset]
    labels = [i[0] for i in subset]
    if len(set(labels)) != len(labels):
        labels = [" · ".join(i) for i in subset]
    captions = [_run_label(lane, lanes) + " · " + _label(sites[lane]) for lane in lanes]
    event = _fingerprint_grid(data={"poses": labels, "residues": captions, "values": values,
                                    "types": [["Present", INTERACTIONS[kind][2] if kind else ACCENT],
                                              ["Mixed", "#d48b28"]]},
                              key=key+"-runs-"+scope.digest([subset, captions]), on_pick_change=lambda: None)
    st.caption("Select a coloured cell to open a matching pose. Pale cells mean absent and stripes mean unavailable.")
    if isinstance(event.pick, list) and len(event.pick) == 2:
        i, j = event.pick
        if type(i) is int and type(j) is int and 0 <= i < len(subset) and 0 <= j < len(lanes) and values[i][j]:
            lane = lanes[j]
            poses = [r for r in samples[lane] if r["identity"] == subset[i]]
            picked = interactions.matching_pose(poses, saved, sites[lane], kind, region)
            _inspect_cell(saved[interactions.row_id(picked)], picked, sites[lane], kind, region)
