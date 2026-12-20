"""Browse direct links from the current Home catalogue without opening files."""
from __future__ import annotations

from collections import Counter
from html import escape

import streamlit as st

from . import browser_connections as links
from .browser_home import FOLDERS
from .browser_home_ui import _launch, _plain

_PAGE = 6
_GROUPS = {
    "collections": ("Datasets", "database", "#677680"),
    "small": ("Docking", "science", "#b36918"),
    "protein": ("Proteins & complexes", "genetics", "#20755d"),
    "ensemble": ("Ensembles", "timeline", "#556db1"),
    "results": ("Other results", "description", "#687589"),
    "sources": ("Folders & runs", "folder_open", "#687589"),
}
_STYLE = """
<style>
.st-key-connection-summary {background:linear-gradient(112deg,rgba(71,156,132,.09),rgba(95,121,201,.04))}
.st-key-connection-summary h3 {padding:0 0 .1rem;overflow-wrap:anywhere}
.st-key-linked-records [data-testid="stHorizontalBlock"] {
    padding:.58rem 0; border-bottom:1px solid rgba(126,139,145,.23)}
.st-key-linked-records .link-row {border-left:3px solid var(--tone);padding:.12rem .75rem;line-height:1.35}
.st-key-linked-records .link-row strong {font-weight:600;overflow-wrap:anywhere}
.st-key-linked-records .link-row .sub {font-size:.84rem;opacity:.76;overflow-wrap:anywhere;margin-top:.22rem}
.st-key-linked-records .link-row .kind {font-size:.78rem;font-weight:600;letter-spacing:.015em}
.st-key-linked-records [data-testid="stCaptionContainer"] p {line-height:1.25}
@media (max-width:760px) {
    .st-key-linked-records [data-testid="stHorizontalBlock"] {gap:.22rem}
}
</style>
"""


def show(key):
    home = st.session_state["data-browser-home"]
    trail = home.setdefault("connections", [])
    if not trail or trail[-1]["key"] != key:
        trail.append({"key": key})
        del trail[:-10]
    st.session_state["data-browser-view"] = "Home"


def _return(all_pages=False):
    home = st.session_state["data-browser-home"]
    trail = home.get("connections", [])
    if all_pages or len(trail) < 2:
        home.pop("connections", None)
    else:
        trail.pop()


def _page(number):
    st.session_state["data-browser-home"]["connections"][-1]["page"] = number


def _group(item):
    if item.category != "results":
        return "collections" if item.category == "collections" else "sources"
    if "ensemble" in item.views:
        return "ensemble"
    if "protein" in item.views:
        return "protein"
    return "small" if item.evidence.kind == "Binding/docking" else "results"


def _kind(item):
    return {"Binding/docking": "Docking", "Dynamics": "MD study"}.get(
        item.evidence.kind, item.evidence.kind or FOLDERS.get(item.category, "Folder"))


def _detail(item):
    detail = item.detail
    if detail.startswith(_kind(item) + " · "):
        detail = detail.split(" · ", 1)[1]
    if item.evidence.reports:
        detail = " · ".join(item.evidence.reports)
    n = len(item.evidence.structures)
    if n:
        detail += f" · {n:,} structure" + ("s" if n != 1 else "")
    return detail


def _open_button(parent, item):
    parent.button("Open", icon=":material/arrow_outward:", width="stretch",
                  key="link-open-" + item.key, on_click=_launch, args=(item.key,),
                  help="Open " + _plain(item.label))


def _row(item, reason):
    _, _, color = _GROUPS[_group(item)]
    main, why, action, follow = st.columns([5, 2.7, 1.65, .65], vertical_alignment="center", gap="small")
    main.html(f'<div class="link-row" style="--tone:{color}">'
              f'<div class="kind">{escape(_kind(item))}</div>'
              f'<strong>{escape(item.label)}</strong>'
              f'<div class="sub">{escape(_detail(item))}</div></div>')
    why.caption(reason)
    _open_button(action, item)
    follow.button("", icon=":material/hub:", type="tertiary", key="link-follow-" + item.key,
                  on_click=show, args=(item.key,), help="Explore connections for " + _plain(item.label))


def render(home, items):
    trail = home["connections"]
    page = trail[-1]
    key = page["key"]
    anchor = items.get(key)
    back = "Back to search" if home.get("query") else "Back to Home"
    with st.container(horizontal=True, vertical_alignment="center"):
        if len(trail) > 1:
            st.button("Previous item", icon=":material/arrow_back:", key="link-previous", on_click=_return)
        st.button(back, icon=":material/search:" if home.get("query") else ":material/home:",
                  key="link-close", on_click=_return, args=(True,), type="tertiary")
    if not anchor:
        st.info("This item is no longer available in the current project or account.")
        return
    matches = links.connections(items, key)
    rows = [items[k] for k in matches]
    st.html(_STYLE)
    with st.container(key="connection-summary", border=True, gap="xsmall"):
        info, action = st.columns([5, 1], vertical_alignment="center")
        info.caption("Connections  /  " + _kind(anchor))
        info.subheader(_plain(anchor.label))
        info.caption(_plain(_detail(anchor)))
        _open_button(action, anchor)
    if not rows:
        st.info("No direct links in this view. Try All projects on Home.")
        return
    counts = Counter(_group(row) for row in rows)
    options = {"all": f"All · {len(rows):,}"}
    options.update({g: f"{title} · {counts[g]:,}" for g, (title, _, _) in _GROUPS.items() if counts[g]})
    current = page.get("section", "all")
    if current not in options:
        current = "all"
    section = st.pills("Connections", list(options), format_func=options.get,
                       default=current, key="link-section-" + key, required=True, label_visibility="collapsed")
    if section != current:
        page["page"] = 0
    page["section"] = section
    if section != "all":
        rows = [r for r in rows if _group(r) == section]
    query = page.get("query", "")
    if query or len(rows) > _PAGE:
        value = st.text_input("Filter connections", value=query, key="link-filter-" + key,
                              placeholder="Filter these connections…", label_visibility="collapsed",
                              icon=":material/search:").strip()
        if value != query:
            page.update(page=0, query=value)
        terms = value.casefold().split()
        rows = [r for r in rows if all(t in r.search for t in terms)]
    if not rows:
        st.info("No matches. Clear the filter to see this section.")
        return
    order = list(_GROUPS)
    rows.sort(key=lambda r: r.date, reverse=True)
    rows.sort(key=lambda r: order.index(_group(r)))
    number = page["page"] = min(page.get("page", 0), (len(rows)-1)//_PAGE)
    start = _PAGE * number
    with st.container(horizontal=True, vertical_alignment="center"):
        st.caption("How they connect · Shared molecules can come from independent calculations.", width="stretch")
        if len(rows) > _PAGE:
            st.caption(f"{start+1}–{min(len(rows), start+_PAGE)} of {len(rows):,}")
            st.button("Previous", key="link-prev-page", on_click=_page, args=(number-1,), disabled=not number)
            st.button("Next", key="link-next-page", on_click=_page, args=(number+1,), disabled=start+_PAGE>=len(rows))
    with st.container(key="linked-records", gap=None):
        for row in rows[start:start+_PAGE]:
            _row(row, matches[row.key])
