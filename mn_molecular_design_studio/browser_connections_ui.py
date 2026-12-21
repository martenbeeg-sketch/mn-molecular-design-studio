"""Browse direct links from the current Home catalogue without opening files."""
from __future__ import annotations

from collections import Counter
from html import escape
import sqlite3

import streamlit as st

from . import browser_connections as links
from . import browser_shortlist as lists, browser_shortlist_ui as shortlist
from .browser_home import FOLDERS
from .browser_home_ui import _launch, _plain

_PAGE = 6
_GROUPS = {
    "collections": ("Datasets", "#677680"),
    "small": ("Docking", "#b36918"),
    "protein": ("Proteins & complexes", "#20755d"),
    "ensemble": ("Ensembles", "#556db1"),
    "results": ("Other results", "#687589"),
    "sources": ("Folders & runs", "#687589"),
}
_STYLE = """
<style>
.st-key-connection-summary {background:linear-gradient(112deg,rgba(71,156,132,.09),rgba(95,121,201,.04))}
.st-key-connection-summary h3 {padding:0 0 .1rem;overflow-wrap:anywhere}
.st-key-linked-records,.st-key-connection-summary {container-type:inline-size}
.st-key-linked-records [data-testid="stHorizontalBlock"],
.st-key-connection-summary [data-testid="stHorizontalBlock"] {
    display:grid;grid-template-columns:minmax(0,1fr) 194px}
.st-key-linked-records [data-testid="stColumn"],
.st-key-connection-summary [data-testid="stColumn"] {min-width:0!important;width:100%}
.st-key-linked-records [data-testid="stHorizontalBlock"] {
    grid-template-columns:minmax(0,2fr) minmax(0,1fr) 194px 34px;
    padding:.58rem 0; border-bottom:1px solid rgba(126,139,145,.23)}
.st-key-linked-records .link-row {border-left:3px solid var(--tone);padding:.12rem .75rem;line-height:1.35}
.st-key-linked-records .link-row strong {font-weight:600;overflow-wrap:anywhere}
.st-key-linked-records .link-row .sub {font-size:.84rem;opacity:.76;overflow-wrap:anywhere;margin-top:.22rem}
.st-key-linked-records .link-row .kind {font-size:.78rem;font-weight:600;letter-spacing:.015em}
.st-key-linked-records [data-testid="stCaptionContainer"] p {line-height:1.25}
@container (max-width:700px) {
    .st-key-linked-records [data-testid="stHorizontalBlock"] {grid-template-columns:minmax(0,1fr) 194px 34px;gap:.22rem}
    .st-key-linked-records [data-testid="stColumn"]:nth-child(2) {grid-column:1;grid-row:2;padding-left:.9rem}
    .st-key-linked-records [data-testid="stColumn"]:nth-child(3) {grid-column:2;grid-row:1/3}
    .st-key-linked-records [data-testid="stColumn"]:last-child {grid-column:3;grid-row:1/3}
}
@container (max-width:465px) {
    .st-key-connection-summary [data-testid="stHorizontalBlock"] {grid-template-columns:1fr}
    .st-key-linked-records [data-testid="stHorizontalBlock"] {grid-template-columns:minmax(0,1fr) 36px}
    .st-key-linked-records [data-testid="stColumn"]:nth-child(3) {grid-column:1;grid-row:3}
    .st-key-linked-records [data-testid="stColumn"]:last-child {grid-column:2;grid-row:1/3}
}
</style>
"""


def _visit(home, key, **values):
    trail = home.setdefault("connections", [])
    if not trail or trail[-1]["key"] != key:
        trail.append({"key": key})
        del trail[:-10]
    trail[-1].update(reference=None, pose=None, screen=None, pick=None)
    trail[-1].update(values)


def show(key, reference=None, screen=None):
    st.session_state.pop("browser-shortlist-return", None)
    _visit(st.session_state["data-browser-home"], key, reference=reference, screen=screen)
    st.session_state["data-browser-view"] = "Home"


def from_shortlist(key, pick, route):
    home = st.session_state["data-browser-home"]
    home.pop("connections", None)
    _, view, _, pose, _ = route
    _visit(home, key, pick=pick, reference=pick.ref if pick.kind == "model" else None,
           pose=pose if view == "docking" else None, screen=pose if view == "screen" else None,
           from_shortlist=True)
    st.session_state["data-browser-view"] = "Home"


def _back_to_list():
    st.session_state["data-browser-home"].pop("connections", None)
    shortlist.show()


def _show_pose(pose):
    st.session_state.pop("browser-shortlist-return", None)
    st.session_state["data-browser-home"]["pose"] = pose
    st.session_state["data-browser-view"] = "Home"


def resolve_pose(home, items, pose):
    if key := links.observation_key(items, pose[2]):
        _visit(home, key, pose=pose)
    else:
        st.info("This pose has no unique result in the current library. Its saved reports are in History.")


def pose_button(parent, row):
    if row and ((row.get("molecule_id") and row.get("group_id")) or (row.get("owner") and row.get("checksum"))):
        parent = parent.container(horizontal=True, gap="xsmall")
        shortlist.toggle(parent, lists.pose(row))
    if row and row.get("molecule_id") and row.get("group_id"):
        parent.button("History & connections", key="scope-links-pose", type="tertiary", icon=":material/hub:",
                      on_click=_show_pose, args=((row["molecule_id"], row["group_id"], row["candidate"]),))
    elif row and row.get("owner") and row.get("checksum"):
        from .browser_screen_links import key_for, reference

        ref = reference(row)
        parent.button("History & connections", key="scope-links-pose", type="tertiary", icon=":material/hub:",
                      on_click=show, args=(key_for(ref), None, ref))


def result_button(parent, identifier, reference=None):
    if parent is st:
        parent = parent.container(horizontal=True, gap="xsmall")
    shortlist.toggle(parent, lists.result(identifier, reference))
    parent.button("History & connections", key="scope-links-result", type="tertiary", icon=":material/hub:",
                  on_click=show, args=("result:" + identifier, reference))


def _open(key, view, model, pose, selected):
    state = st.session_state
    if view in {"docking", "screen"}:
        from .screening_browser_ui import launch

        launch()
        state["screen-registered-link" if view == "screen" else "screen-link"] = pose
    elif view == "ensemble":
        _launch(view)
        identifier = key.removeprefix("result:")
        state["data-browser-ensemble"] = {"focus": identifier, "from_connections": identifier}
    elif view == "protein":
        _launch(view)
        state["data-browser-model-link"] = model
        if model[0] != key.removeprefix("result:"):
            state["data-browser-listing"] = "All saved structures"
    else:
        _launch(key)
        state["data-browser-layout"] = "Split"
        if model and model[1]:
            state["data-browser-model-link"] = model
            if model[0] != key.removeprefix("result:"):
                state["data-browser-listing"] = "All saved structures"
    if selected:
        state["data-browser-requested-model"] = (key, selected)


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
    home = st.session_state["data-browser-home"]
    page = home["connections"][-1]
    same = page["key"] == item.key
    model = page.get("reference") if same else None
    pose = page.get("pose") if same else None
    evidence = item.evidence
    model = model or evidence.reference
    view = "ensemble" if "ensemble" in item.views else "protein" if "protein" in item.views else ""
    selected = ""
    if same and not (page.get("reference") or pose):
        selected = next((sid for sid in evidence.structures if sid in home.get("query", "").split()), "")
    if evidence.docking and not selected:
        view = "docking"
        pose = pose or (model[2], model[3], model[5])
    if evidence.screen:
        pose, view = evidence.screen, "screen"
    title = {"ensemble": "EnsembleScope", "protein": "ProteinScope", "docking": "Small Molecule Scope",
             "screen": "Small Molecule Scope"}.get(view)
    parent.button(title or "Open", icon=":material/arrow_outward:", width="stretch",
                  key="link-open-" + item.key, on_click=_open, args=(item.key, view, model, pose, selected),
                  help="Open " + _plain(item.label))


def _row(item, reason):
    _, color = _GROUPS[_group(item)]
    subtitle = _kind(item)
    if item.category == "results" and item.date:
        subtitle += " · " + item.date[:10]
    main, why, action, follow = st.columns([4.7, 2.3, 2.7, .55], vertical_alignment="center", gap="small")
    main.html(f'<div class="link-row" style="--tone:{color}">'
              f'<div class="kind">{escape(subtitle)}</div>'
              f'<strong>{escape(item.label)}</strong>'
              f'<div class="sub">{escape(_detail(item))}</div></div>')
    why.caption(reason)
    _open_button(action, item)
    icon = ":material/history:" if item.category == "results" else ":material/hub:"
    follow.button("", icon=icon, type="tertiary", key="link-follow-" + item.key,
                  on_click=show, args=(item.key, None, item.evidence.screen),
                  help="Inspect history and connections for " + _plain(item.label))


def render(database, user, home, items, groups):
    from . import browser_screen_links

    trail = home["connections"]
    page = trail[-1]
    key = page["key"]
    compounds = {page["screen"][0]} if page.get("screen") else (
        items[key].evidence.compounds if key in items else ())
    if groups and compounds:
        try:
            items = {**items, **browser_screen_links.shortcuts(groups, compounds)}
        except (OSError, sqlite3.Error, ValueError, KeyError):
            st.warning("Registered poses could not be verified. Refresh Home to try again.")
    anchor = items.get(key)
    back = "Back to search" if home.get("query") else "Back to Home"
    with st.container(horizontal=True, vertical_alignment="center"):
        if trail[0].get("from_shortlist"):
            st.button("Back to shortlist", icon=":material/arrow_back:", key="link-list", on_click=_back_to_list)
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
        info, action = st.columns([3, 1], vertical_alignment="center")
        info.caption("Connections  /  " + _kind(anchor))
        info.subheader(_plain(anchor.label))
        detail = _detail(anchor)
        if (ref := page.get("reference")) and ref[1] in anchor.evidence.versions:
            versions = anchor.evidence.versions
            detail += f" · Viewing structure {versions.index(ref[1])+1} of {len(versions)}"
        info.caption(_plain(detail))
        _open_button(action, anchor)
    if anchor.category == "results":
        from . import browser_history_ui
        project = home.get("project", "")
        filters = {"scope": "mine" if project == "mine" else "all",
                   "project_id": project.removeprefix("project:") if project.startswith("project:") else ""}
        browser_history_ui.render(database, user, filters, groups or {}, anchor, page)
    if not rows:
        st.info("No direct links in this view. Try All projects on Home.")
        return
    compound = anchor.category == "ligands"
    st.markdown("**Experiments with this compound**" if compound else "**Related data**")
    counts = Counter(_group(row) for row in rows)
    options = {"all": f"All · {len(rows):,}"}
    options.update({g: f"{title} · {counts[g]:,}" for g, (title, _) in _GROUPS.items() if counts[g]})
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
    # Keep independently recorded experiments date-ordered, apart from
    # the folders and datasets where this molecule also appears.
    rows.sort(key=lambda r: (r.category != "results", not r.date, r.date))
    number = page["page"] = min(page.get("page", 0), (len(rows)-1)//_PAGE)
    start = _PAGE * number
    with st.container(horizontal=True, vertical_alignment="center"):
        st.caption("Sorted by date saved. Experiments on the same molecule can be independent.", width="stretch")
        if len(rows) > _PAGE:
            st.caption(f"{start+1}–{min(len(rows), start+_PAGE)} of {len(rows):,}")
            st.button("Previous", key="link-prev-page", on_click=_page, args=(number-1,), disabled=not number)
            st.button("Next", key="link-next-page", on_click=_page, args=(number+1,), disabled=start+_PAGE>=len(rows))
    with st.container(key="linked-records", gap=None):
        for row in rows[start:start+_PAGE]:
            _row(row, matches[row.key])
