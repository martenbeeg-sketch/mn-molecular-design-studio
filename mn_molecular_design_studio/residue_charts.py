"""Shared, keyboard-accessible residue bars and heatmap for saved interaction reports."""
from __future__ import annotations

import streamlit as st

from .md_atom_interactions import INTERACTIONS

ACCENT = "#28745d"
SHORT = {"contact": "Contact", "hydrogen_bond": "H-bond", "hydrophobic": "Hydrophobic",
         "water_bridge": "Water", "salt_bridge": "Salt", "halogen_bond": "Halogen",
         "pi": "π", "other": "Other"}


def type_columns(kinds):
    return [(SHORT[k], INTERACTIONS[k][0], INTERACTIONS[k][2]) for k in kinds]


def pose_rate(count, total):
    return [count / total, f"{count:,}/{total:,}"] if total else [None, ""]


def profile_chart(rows, columns, *, metric, active, key, pick, color=ACCENT, kinds=(),
                  replica_ids=(), followed=None, percentage_points=False):
    """Rows hold a label, a bar and heat cells. Each measure is [fraction or None, count text]."""
    def select():
        event = st.session_state[key].get("pick")
        if not isinstance(event, list) or len(event) != 2:
            return
        i, j = event
        if type(i) is not int or type(j) is not int or not 0 <= i < len(rows) or not -1 <= j < len(columns):
            return
        if j >= 0 and (rows[i][2][j][0] is None or (kinds and not rows[i][2][j][0])):
            return
        kind = (kinds or replica_ids)[j] if j >= 0 and (kinds or replica_ids) else ""
        pick(i, kind)

    st.components.v2.component(
        "studio_residue_profile",
        html='<div class="profile"></div>',
        css="""
        .profile {container-type:inline-size; font-size:13px; font-variant-numeric:tabular-nums}
        .frame {border:1px solid var(--st-border-color,#becac6); border-radius:10px; overflow:hidden}
        .scroll {overflow-x:auto}
        .grid {display:grid; align-items:stretch; gap:3px; padding:6px; min-width:fit-content}
        .line {display:contents}
        button {font:inherit; font-variant-numeric:inherit; color:inherit; cursor:pointer;
                border:0; border-radius:5px; background:transparent; min-height:30px}
        button:focus-visible, button:hover {outline:2px solid var(--st-primary-color,#28745d); outline-offset:-2px}
        .line:has(button:hover) .bar,.bar[aria-pressed=true] {background:color-mix(in srgb,var(--accent) 12%,var(--st-background-color,#fff))}
        .bar[aria-pressed=true] {box-shadow:inset 3px 0 var(--accent)}
        .bar {display:grid; grid-template-columns:minmax(92px,28%) minmax(30px,1fr) 54px auto; align-items:center;
              padding:4px 8px; gap:6px; text-align:left}
        .bar,.head:first-child {position:sticky; left:0; z-index:1; background:var(--st-background-color,#fff)}
        .site {white-space:nowrap; overflow:hidden; text-overflow:ellipsis; font-weight:600}
        .track {height:10px; background:color-mix(in srgb,var(--accent) 11%,transparent); border-radius:3px}
        .fill {background:var(--accent); height:100%; border-radius:3px; min-width:2px}
        .rate {text-align:right; font-weight:600}
        .count {opacity:.78; font-size:12px; min-width:78px; text-align:right}
        .head {display:flex; align-items:center; justify-content:center; padding:5px 1px;
               font-size:12px; line-height:1.15; gap:5px; text-align:center; font-weight:600; overflow-wrap:anywhere}
        .head:first-child {justify-content:space-between; padding:5px 8px}
        .chip {flex:none; width:8px; height:8px; border-radius:50%}
        .tile {padding:2px 4px; font-size:12px; font-weight:550}
        .tile[aria-pressed=true] {box-shadow:inset 0 0 0 2px var(--st-primary-color,#28745d)}
        .head.current {color:var(--st-primary-color,#28745d); background:color-mix(in srgb,currentColor 8%,transparent); border-radius:4px}
        .zero {opacity:.55}
        .none {background:repeating-linear-gradient(135deg,transparent 0 4px,#87989125 4px 6px)}
        .pager {display:flex; gap:8px; align-items:center; padding:3px 8px; justify-content:flex-end; font-size:12px}
        .pager button {padding:0 10px; font-weight:600}
        button:disabled {cursor:default; outline:0}
        .pager button:disabled {opacity:.4}
        @container (max-width:900px) {
           .head:not(:first-child) {flex-direction:column;gap:3px;font-size:11px}
        }
        @container (max-width:760px) {
           .bar {grid-template-columns:105px 1fr 49px; padding:3px 6px; gap:4px}
           .count {display:none}
        }
        @container (max-width:700px) {
           .grid {grid-template-columns:var(--compact) !important}
           .bar {grid-template-columns:minmax(65px,1fr) auto; gap:2px}
           .track {grid-row:2; grid-column:1/-1; height:5px}
           .head:first-child {flex-wrap:wrap}
           .chip {flex:none; width:6px; height:6px}
           .bar,.head,.tile {font-size:12px}
        }
        """,
        js="""
        export default function({data,parentElement,setTriggerValue}) {
            const root=parentElement.querySelector('.profile')
            root.style.setProperty('--accent',data.color)
            const add=(parent,tag,cls,text='')=>{
                const el=document.createElement(tag)
                el.className=cls
                el.textContent=text
                parent.append(el)
                return el
            }
            const percent=n=>n==null?'—':n>0&&n<.001?'<0.1%':n<1&&n>.999?'>99.9%':+(n*100).toFixed(1)+'%'
            const size=10, n=data.rows.length
            const draw=start=>{
                root.replaceChildren()
                const frame=add(root,'div','frame')
                const scroll=add(frame,'div','scroll')
                const grid=add(scroll,'div','grid')
                grid.style.gridTemplateColumns='minmax(245px,1fr)'+(data.cols.length?
                    ' repeat('+data.cols.length+', minmax(74px, .19fr))':'')
                grid.style.setProperty('--compact','minmax(153px,1fr)'+(data.cols.length?
                    ' repeat('+data.cols.length+', minmax(66px,.4fr))':''))
                const head=add(grid,'div','head')
                add(head,'span','','Residue')
                add(head,'span','',data.metric)
                for(const [j,[name,title,color]] of data.cols.entries()){
                    const h=add(grid,'div',j===data.followed?'head current':'head')
                    h.title=title
                    add(h,'span','chip').style.background=color
                    add(h,'span','',name)
                }
                const end=Math.min(start+size,n)
                for(let i=start;i<end;i++){
                    const [label,[value,count],cells]=data.rows[i]
                    const row=add(grid,'div','line')
                    const control=(cls,j,text)=>{
                        const b=add(row,'button',cls)
                        b.type='button'
                        b.title=label+' · '+text
                        b.setAttribute('aria-label',b.title)
                        b.onclick=()=>setTriggerValue('pick',[i,j])
                        return b
                    }
                    const display=data.points?percent(value).replace('%',' pp'):percent(value)
                    const bar=control('bar',-1,data.metric+' · '+display+' '+count)
                    bar.setAttribute('aria-pressed',String(i===data.active))
                    add(bar,'span','site',label)
                    const track=add(bar,'div','track')
                    if(value>0) add(track,'div','fill').style.width=(value*100)+'%'
                    add(bar,'span','rate',display)
                    if(count) add(bar,'span','count',count)
                    cells.forEach(([rate,detail],j)=>{
                        const [,title,color]=data.cols[j]
                        const tile=control('tile',j,title+' · '+(rate==null?'Unavailable':percent(rate)+' '+detail))
                        tile.disabled=rate==null || (data.typed && rate===0)
                        if(data.followed>=0) tile.setAttribute('aria-pressed',String(i===data.active && j===data.followed))
                        tile.textContent=percent(rate)
                        if(rate===0) tile.classList.add('zero')
                        if(rate==null) tile.classList.add('none')
                        else tile.style.background='color-mix(in srgb,'+color+' '+(5+Math.sqrt(rate)*46)+'%, transparent)'
                    })
                }
                if(n>size){
                    const pager=add(frame,'div','pager')
                    add(pager,'span','',(start+1)+'–'+end+' of '+n+' residues')
                    for(const [label,step,disabled] of [['Previous',-size,!start],['Next',size,end===n]]){
                        const b=add(pager,'button','',label)
                        b.type='button'
                        b.disabled=disabled
                        b.onclick=()=>draw(start+step)
                    }
                }
            }
            draw(Math.floor(Math.max(0,data.active)/size)*size)
        }
        """,
    )(data=dict(rows=rows, cols=columns, color=color, metric=metric, active=active, typed=bool(kinds),
                followed=replica_ids.index(followed) if followed in replica_ids else -1, points=percentage_points),
      key=key, on_pick_change=select)


def trajectory_chart(rows, key, replicas=None, *, follow_key=None, controls=None, filter_sites=None,
                     visible_sites=None, report_kinds=None):
    """Use only the saved frame occupancies or recorded means for this report."""
    values = {row["residue"]: row["occupancies"] for row in rows}
    by_replica = {i: {row["residue"]: row["occupancies"] for row in data}
                  for i, data in (replicas or {}).items()}
    options = report_kinds or [k for k in INTERACTIONS if any(k in v for v in values.values())
                               or any(k in v for data in by_replica.values() for v in data.values())]
    if not options:
        return
    if not replicas:
        st.markdown("#### Interaction explorer")
    a, b = controls or st.columns(2)
    kinds = options if replicas else ["all", *options]
    if key+"-type" in st.session_state and st.session_state[key+"-type"] not in kinds:
        st.session_state[key+"-type"] = kinds[0]
        st.caption("The previous interaction type is unavailable here. Showing the available measurements.")
    kind = a.selectbox("Interaction type", kinds, key=key+"-type",
                       format_func=lambda k: "All recorded types" if k == "all" else INTERACTIONS[k][0])
    def value(site):
        recorded = values[site]
        return max(recorded.values(), default=None) if kind == "all" else recorded.get(kind)
    ordered = sorted((s for s in values if value(s) is not None or any(
        kind in data.get(s, {}) for data in by_replica.values())), key=lambda s: (value(s) is None, -(value(s) or 0), s))
    measured_count = len(ordered)
    if filter_sites and ordered:
        ordered = filter_sites(ordered, by_replica, kind)
    if visible_sites is not None:
        visible_sites.extend(ordered)
    picked = st.session_state.pop(key + "-pick", None)
    if picked:
        if picked in ordered:
            st.session_state[key + "-residue"] = picked
        else:
            st.caption("The requested residue has no measurement in this view.")
    if st.session_state.get(key+"-residue") is not None and st.session_state[key+"-residue"] not in ordered:
        st.session_state[key+"-residue"] = None
    focus = b.selectbox("Residue", [None, *ordered], format_func=lambda s: s or "All residues",
                        placeholder="All residues", key=key+"-residue")
    color = ACCENT if kind == "all" else INTERACTIONS[kind][2]
    if replicas:
        columns = [(f"R{i}", f"Replica {i}", color) for i in by_replica]
        chart = [(s, [value(s), ""], [[data.get(s, {}).get(kind), ""] for data in by_replica.values()])
                 for s in ordered]
        if follow_key:
            if chart:
                st.caption(f"{len(chart)} of {measured_count} residues · Bars show the saved mean. "
                           "Pick a cell to follow a replica. A dash means no recorded value.")
        else:
            st.caption("Bars show the saved mean occupancy. Columns show the fraction of frames in each replica. "
                       "Dashes mark unavailable measurements.")
    else:
        columns = type_columns(options)
        chart = [(s, [value(s), ""], [[values[s].get(k), ""] for k in options]) for s in ordered]
        st.caption("Select a residue to highlight it on the ligand map. A coloured cell selects its type. " +
                   ("Bars show the highest recorded occupancy across types. " if kind == "all" else "") +
                   "Each percentage is a fraction of frames. Dashes mark unavailable measurements.")

    def pick(i, new_kind):
        if new_kind and follow_key:
            st.session_state[follow_key] = new_kind
        elif new_kind:
            st.session_state[key+"-type"] = new_kind
        st.session_state[key+"-residue"] = None if ordered[i] == focus and not new_kind else ordered[i]
    if not chart:
        st.info("No residues match this filter. Change the frequency filter or cutoff." if measured_count else
                "This interaction type has no saved values for the selected protein region.")
        return kind, ""
    profile_chart(chart, columns, metric="Mean occupancy" if replicas else "Frame occupancy", color=color,
                  active=ordered.index(focus) if focus else -1, key=key+"-profile-"+kind, pick=pick,
                  kinds=() if replicas else options, replica_ids=list(by_replica) if follow_key else (),
                  followed=st.session_state.get(follow_key) if follow_key else None)
    if focus and replicas and not follow_key:
        st.text(focus + " · " + " · ".join(f"R{i} {v:.1%}" if (v := data.get(focus, {}).get(kind)) is not None
                                          else f"R{i} —" for i, data in by_replica.items()))
    return kind, focus or ""
