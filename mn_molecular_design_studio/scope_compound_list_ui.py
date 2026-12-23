"""A small window on the current result set. Only visible molecules need drawings."""
from __future__ import annotations

import streamlit as st

from . import small_molecule_scope as scope
from .small_molecule_scope_ui import _thumbnail

PAGE = 6


def window(ordered, active):
    if not ordered:
        return [], None, 0
    position = ordered.index(active) if active in ordered else 0
    start = position // PAGE * PAGE
    return ordered[start:start+PAGE], ordered[position], start


def _card(identity, values):
    score, quality = values["Score"], values["PoseBusters"]
    count = values["H-bonds"]
    detail = "No H-bond count"
    if count is not None:
        detail = "1 H-bond" if count == 1 else f"{count:g} H-bonds"
    if not values["Poses"]:
        detail = "No focus pose"
    if values.get("Form"):
        detail = values["Form"] + " · " + detail
    return dict(name=identity[0], image=_thumbnail(identity[1]), smiles=identity[1],
                score=f"{score:.2f}" if score is not None else "—", detail=detail,
                check=values.get("Review") or quality or "")


def render(rows, key, metric, descending):
    ordered = scope.ordered(rows, metric, descending)
    active_key = key+"-active"
    shown, active, start = window(ordered, st.session_state.get(active_key))
    if not shown:
        st.caption("No compounds match.")
        return
    widget = key+"-strip-"+scope.digest([start, shown, metric, descending])

    def choose():
        index = st.session_state[widget].get("choose")
        if type(index) is int and 0 <= index < len(ordered):
            st.session_state[active_key] = ordered[index]

    st.components.v2.component(
        "studio_compound_list_v2",
        html='<div class="rail" role="group" aria-label="Compounds in the current selection"></div>',
        css="""
        .rail{font-size:13px;font-variant-numeric:tabular-nums; container-type:inline-size}
        .nav,.name,.detail{display:flex;align-items:center;gap:6px}
        .nav{margin:0 0 6px;font-size:12px}
        .nav span{flex:1}
        button{font:inherit;color:inherit;cursor:pointer;background:transparent;
            border:1px solid var(--st-border-color,#becac6);border-radius:7px}
        .nav button{width:28px;height:26px;font-size:16px}
        button:disabled{opacity:.35;cursor:default}
        .cards{display:grid;gap:5px}
        .card{width:100%;height:56px;display:grid;grid-template-columns:30% minmax(0,1fr);
              align-items:center;gap:7px;text-align:left;padding:5px 7px;
              background:var(--st-secondary-background-color,#fff)}
        .card[aria-pressed=true]{border-color:var(--st-primary-color,#28745d);
            box-shadow:inset 3px 0 var(--st-primary-color,#28745d);
            background:color-mix(in srgb,var(--st-primary-color,#28745d) 10%,transparent)}
        button:hover:not(:disabled),button:focus-visible{outline:2px solid var(--st-primary-color,#28745d);outline-offset:-2px}
        .drawing{display:flex;align-items:center;justify-content:center;height:42px}
        img{max-width:100%;max-height:42px;border-radius:4px}
        .name,.detail{justify-content:space-between}
        .name{font-weight:600}
        .name span,.detail span{overflow:hidden;text-overflow:ellipsis;white-space:nowrap}
        .detail{font-size:11px;opacity:.82;margin-top:3px}
        .pass{color:var(--st-primary-color,#28745d)}
        .fail{color:var(--st-red-text-color,#b84d38)}
        @container (max-width:195px){.drawing{display:none}.card{grid-template-columns:minmax(0,1fr)}}
        @container (min-width:315px){.cards{grid-template-columns:repeat(2,minmax(0,1fr))}
             .card{grid-template-columns:minmax(0,1fr);height:46px}.drawing{display:none}}
        @container (min-width:510px){.cards{grid-template-columns:repeat(3,minmax(0,1fr))}}
        @container (min-width:685px){.card{grid-template-columns:30% minmax(0,1fr);height:56px}
            .drawing{display:flex}}
        """,
        js="""
        export default function({data,parentElement,setTriggerValue}){
            const rail=parentElement.querySelector('.rail')
            rail.replaceChildren()
            const add=(parent,tag,cls,text='')=>{
                const el=document.createElement(tag)
                el.className=cls
                el.textContent=text
                parent.append(el)
                return el
            }
            const nav=add(rail,'div','nav'),end=data.start+data.items.length
            add(nav,'span','', (data.start+1)+'–'+end+' of '+data.total.toLocaleString()+' compounds')
            for (const [label,text,index] of [['Previous page','‹',data.start-data.size],['Next page','›',end]]){
                const b=add(nav,'button','',text)
                b.type='button'
                b.setAttribute('aria-label',label)
                b.disabled=index<0||index>=data.total
                b.onclick=()=>setTriggerValue('choose',index)
            }
            const cards=add(rail,'div','cards')
            data.items.forEach((v,i)=>{
                const b=add(cards,'button','card')
                b.type='button'
                b.title=v.name+' · '+v.smiles+' · Score '+v.score+(v.check?' · '+v.check:'')
                b.setAttribute('aria-label','Inspect '+v.name+' · '+v.smiles)
                b.setAttribute('aria-pressed',String(i===data.active))
                const drawing=add(b,'div','drawing')
                if(v.image){const img=add(drawing,'img','');img.alt='';img.src=v.image}
                const caption=add(b,'div','')
                const name=add(caption,'div','name')
                add(name,'span','',v.name)
                add(name,'strong','',v.score)
                const detail=add(caption,'div','detail')
                add(detail,'span','',v.detail)
                if(v.check)add(detail,'b',v.check==='Pass'?'pass':v.check==='Mixed'?'':'fail',v.check)
                b.onclick=()=>setTriggerValue('choose',data.start+i)
            })
        }
        """,
    )(data=dict(items=[_card(i, rows[i]) for i in shown], active=shown.index(active),
                start=start, size=PAGE, total=len(ordered)), key=widget, on_choose_change=choose)
    return active
