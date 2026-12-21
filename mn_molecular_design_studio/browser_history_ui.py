"""Visual history in the existing Connections view, with exact routes back to Scope."""
from collections import Counter
from html import escape
import sqlite3

import streamlit as st

from . import browser_history, browser_reviews, browser_reviews_ui
from .browser_home_ui import _open_match, _plain


_STYLE = """
<style>
.record-history {display:flex;flex-direction:column;margin:.1rem 0 .4rem}
.record-history .step {display:grid;grid-template-columns:16px minmax(0,1.3fr) minmax(0,1fr) auto;
    align-items:center;gap:.82rem;position:relative;line-height:1.35;padding:.62rem 0;overflow-wrap:anywhere}
.record-history .step:not(:last-child)::after {content:"";position:absolute;left:6px;top:50%;
    height:100%;border-left:2px solid #87978b55}
.record-history .point {height:14px;width:14px;border:3px solid var(--background-color,white);
    border-radius:50%;background:var(--tone);box-shadow:0 0 0 1px var(--tone);z-index:1}
.record-history strong {font-weight:620;font-size:.95rem}
.record-history small {display:block;opacity:.73;font-size:.8rem;margin-top:.18rem}
.record-history .relation {font-size:.85rem;justify-self:start;padding:.15rem .5rem;
    background:color-mix(in srgb,var(--tone) 11%,transparent);border-radius:5px}
.record-history time {font-variant-numeric:tabular-nums;font-size:.83rem;opacity:.82}
@media (max-width:900px) {
    .record-history .step {grid-template-columns:16px minmax(0,1fr) auto;gap:.28rem .7rem}
    .record-history .relation {grid-column:2;grid-row:2}
    .record-history .point {grid-row:1/3}
}
</style>
"""


def timeline(events):
    parts = ['<div class="record-history" role="list">']
    for event in events:
        color = "#b17c34" if event.other else "#25735a" if event.relation in (
            "Saved result", "Selected result", "Registered pose") else "#566db4"
        n = len(event.metrics)
        amount = f"{n:,} measurement" + ("s" if n != 1 else "") if n else ""
        detail = " · ".join(filter(None, (event.status, amount)))
        parts.append(f'<div class="step" role="listitem" style="--tone:{color}"><div class="point"></div>'
                     f'<div><strong>{escape(event.title)}</strong><small>{escape(detail)}</small></div>'
                     f'<div class="relation">{escape(event.relation)}</div>'
                     f'<time>{escape(event.date[:10] or "Date unknown")}</time></div>')
    return _STYLE + "".join(parts) + "</div>"


def _inspect(events, anchor, token):
    with st.expander("Inspect records and measurements"):
        event = st.selectbox("Saved record", range(len(events)), key="history-record-" + token,
            format_func=lambda i: f"{i+1} · {events[i].title} · {events[i].relation} · {events[i].run or 'No run ID'}")
        entry = events[event]
        if entry.other:
            st.caption("Related evidence only. These values do not describe the selected coordinates.")
        if entry.structure in anchor.evidence.structures and "protein" in anchor.views and entry.relation != "Conflicting source reference":
            st.button("Open this structure in ProteinScope", key="history-structure", icon=":material/arrow_outward:",
                      on_click=_open_match, args=(anchor.key, entry.structure, anchor.views))
        if entry.structure:
            st.caption("Structure · " + _plain(entry.structure))
        if entry.observation:
            st.caption("Observation · " + _plain(entry.observation))
        if entry.metrics:
            st.dataframe([{"Measurement": name, "Recorded value": str(value)}
                          for name, value in sorted(entry.metrics.items())],
                         hide_index=True, width="stretch", height=min(300, 39+len(entry.metrics)*35))
        else:
            st.caption("No measurements stored on this record.")


def render(database, user, filters, groups, anchor, page):
    try:
        pick, events = browser_history.history(database, user, filters, groups, anchor, page)
    except (ValueError, KeyError, OSError, sqlite3.Error):
        st.warning("The history could not be verified in this view. Reopen the exact item or check the project filter.")
        return
    current = [event for event in events if not event.other]
    others = [event for event in events if event.other]
    with st.container(border=True, gap="xsmall", key="connected-history"):
        title = "Analysis history"
        if pick.kind in {"pose", "screen"}:
            title += " · Pose " + _plain((pick.key if pick.kind == "pose" else pick.ref[1])[-8:])
        st.markdown("**" + title + "**")
        st.caption("Dates show when records were saved. Open the Scope above for the full result.")
        replicas = sorted({e.replica for e in current if e.replica}, key=lambda v: (len(v), v))
        selected = ""
        if len(replicas) > 1:
            selected = st.segmented_control("Replica", ["", *replicas], default="", required=True,
                key="history-replica-" + anchor.key, label_visibility="collapsed",
                format_func=lambda r: "All replicas" if not r else "Replica " + r)
            if selected:
                current = [event for event in current if event.replica == selected]
        if len(current) > 5:
            counts = Counter(event.title for event in current)
            st.caption(" · ".join(f"{_plain(method)} × {n}" for method, n in counts.items()))
        st.html(timeline(current[:5]))
        if len(current) > 5:
            with st.expander(f"More records · {len(current)-5:,}"):
                st.html(timeline(current[5:]))
        if others:
            methods = list(dict.fromkeys(e.title for e in others))
            summary = ", ".join(methods[:3]) + ("…" if len(methods) > 3 else "")
            with st.expander(f"Other versions and unverified links · {len(others):,} · {_plain(summary)}"):
                st.caption("These records involve the same molecule. Check the source before comparing measurements.")
                st.html(timeline(others))
        _inspect(current + others, anchor, anchor.key + "-" + selected)
        try:
            reviews = browser_reviews.histories(database, user, [pick]).get(pick)
        except (ValueError, OSError, sqlite3.Error):
            st.caption("Private reviews are unavailable.")
        else:
            if reviews:
                with st.expander("My review · " + reviews[0][1]["decision"]):
                    browser_reviews_ui.previous(reviews)
