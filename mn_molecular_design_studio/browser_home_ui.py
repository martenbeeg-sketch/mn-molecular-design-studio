"""Entry points to the Data Browser. All destinations resolve in the current snapshot."""
from __future__ import annotations

import re

import streamlit as st

from mn_molecular_design_studio.browser_home import (
    FOLDERS, VIEWS, directory, favourite_keys, search_sections, set_favourite, view_scope,
)
from . import browser_home_style
from mn_molecular_design_studio.data_browser import scope_path


_PAGE = 7
_ICONS = {"targets": "track_changes", "ligands": "science", "projects": "folder", "collections": "database",
          "campaigns": "experiment", "results": "description"}


def _plain(value):
    """Keep stored names literal in Streamlit controls that interpret Markdown."""
    return re.sub(r"([\\*_\[\]<>$])", r"\\\1", value.replace("\n", " "))


def _reset_explorer():
    state = st.session_state
    for key in list(state):
        if str(key).startswith(("screen-", "scope-join-", "ensemble-", "data-browser-activity-", "data-browser-construct-")) or key in {
            "data-browser-ensemble", "data-browser-requested-model", "browser-shortlist-return",
            "data-browser-folder", "data-browser-scope", "data-browser-entry-v2", "data-browser-scope-path",
            "data-browser-expanded", "data-browser-source-group", "data-browser-foldseek-selection",
            "data-browser-protein-filter", "data-browser-protein-charts",
            "data-browser-dataset-context", "data-browser-page-selection", "data-browser-back-stack",
            "data-browser-current-view", "data-browser-focus-molecule", "data-browser-model-choice",
            "data-browser-recent-pages", "data-browser-listing", "binderscope-browser-preflight",
            "data-browser-home-root", "data-browser-home-origin", "data-browser-home-request", "data-browser-screening",
            "data-browser-model-link", "data-browser-protein-method", "data-browser-protein-focus", "data-browser-protein-tab",
        }:
            state.pop(key, None)
    state.update({"data-browser-result-query": "", "data-browser-folder-query": "",
                  "data-browser-type": "", "data-browser-coordinates": False})


def _launch(key):
    _reset_explorer()
    if key == "protein":
        st.session_state["data-browser-pin-folders"] = False
        st.session_state["data-browser-layout"] = "Split"
    st.session_state.update({"data-browser-home-request": key, "data-browser-view": "Results",
                             "data-browser-home-origin": True})


def open_partner_scope(key, reference=None, listing="Saved results", molecule_type="protein_ligand"):
    from .browser_selection import push_view

    state = st.session_state
    if reference:
        push_view(state)
    history = state.get("data-browser-back-stack", []) if reference else []
    _launch(key)
    state.update({"data-browser-type": molecule_type, "data-browser-back-stack": history,
                  "data-browser-listing": listing, "data-browser-model-link": reference})


def home_filters(projects, home, project_control):
    state = st.session_state
    options = {"": "All projects", "mine": "Personal only"}
    options.update({"project:" + p["id"]: p["name"] for p in projects})
    if home.get("project", "") not in options:
        home["project"] = ""
        home.pop("connections", None)
        _reset_explorer()
    if project_control is not None:
        state.setdefault("home-project", home.get("project", ""))
        selected = project_control.selectbox("Filter by project", list(options), format_func=options.get,
                                            label_visibility="collapsed", key="home-project")
        if selected != home.get("project", ""):
            _reset_explorer()
            home.pop("connections", None)
            home["page"] = 0
        home["project"] = selected
    project = home.get("project", "")
    if project and project_control is None:
        st.caption("Browsing · " + _plain(options[project]) + " · Change project on Home")
    return {"scope": "mine" if project == "mine" else "all",
            "project_id": project.removeprefix("project:") if project.startswith("project:") else ""}


def _pin(database, user, key, enable):
    try:
        set_favourite(database, user, key, enable)
    except OSError:
        st.session_state["home-pin-error"] = True


def _change_page(page):
    st.session_state["data-browser-home"]["page"] = page


def _open_match(key, sid, views):
    _launch("protein" if sid and "protein" in views else key)
    if sid:
        st.session_state["data-browser-requested-model"] = (key, sid)
        st.session_state["data-browser-layout"] = "Split"


def render_home(database, user, home, items, counts, groups=None, *, has_docking=False, projects=None):
    from . import browser_connections_ui
    from .screening_browser_ui import launch, shortcuts

    st.html(browser_home_style.home_style())
    if pose := home.pop("pose", None):
        browser_connections_ui.resolve_pose(home, items, pose)
    if home.get("connections"):
        browser_connections_ui.render(database, user, home, items, groups)
        return
    for col, (key, (name, description)) in zip(st.columns(3), VIEWS.items()):
        n = counts[key]
        total = f"{n:,} result" + ("s" if n != 1 else "")
        screening = key == "small" and (groups or has_docking)
        if key == "small" and groups:
            total = f"{len(groups):,} redocking set" + ("s" if len(groups) != 1 else "")
            if has_docking:
                total += " + imported docking"
        col.button(f"*{total}* **{name}**  \n{description}", key="home-card-" + key,
                   width="stretch", on_click=launch if screening else _launch, args=() if screening else (key,),
                   help=f"Open {name} for this project filter.")
        if screening:
            shared = sum("protein" in item.views and "small" in item.views for item in items.values())
            if shared:
                col.button(f"Protein–ligand complexes · {shared:,}", key="home-shared-complexes",
                           on_click=open_partner_scope, args=("small",), width="stretch")
    if not items and not any(counts.values()) and not groups and not has_docking and not home.get("connections"):
        from .getting_started_ui import empty_browser
        empty_browser()
        return
    pins = favourite_keys(database, user, items)
    if st.session_state.pop("home-pin-error", False):
        st.warning("Could not save this favourite on this workstation.")
    st.session_state.setdefault("home-search", home.get("query", ""))
    query = st.text_input("Search saved data", icon=":material/search:",
        placeholder="Search names, projects, compounds, sequences, PDB or structure IDs…",
        label_visibility="collapsed", key="home-search").strip()
    if query != home.get("query", ""):
        home.update(query=query, category="all" if query else "results", page=0)
        st.session_state.pop("home-category", None)
    recent = [key for key in home.get("recent", []) if key in items]
    options = {"results": "Latest results", "recent": "Recent", "favourites": "★ Favourites", **FOLDERS}
    if query:
        sections = search_sections(items, query, pins)
        labels = {"all": "All matches", "results": "Results", "protein": "ProteinScope", "small": "Small molecules",
                  "ensemble": "Ensembles", "structures": "With structures", **FOLDERS, "favourites": "★ Favourites"}
        options = {k: (f"{label} · {len(sections[k]):,}" if k != "all" else label)
                   for k, label in labels.items() if k == "all" or sections[k]}
    current = home.get("category")
    if current not in options:
        current = next(iter(options))
    if st.session_state.get("home-category") not in options:
        st.session_state.pop("home-category", None)
    st.session_state.setdefault("home-category", current)
    category = st.pills("Browse by", list(options), format_func=options.get,
                        key="home-category", required=True, label_visibility="collapsed")
    if category != current:
        home["page"] = 0
    home["category"] = category
    rows = sections[category] if query else directory(items, category, query, recent, pins)
    if groups and category in {"all", "results", "campaigns", "ligands", "small"}:
        if shortcuts(groups, query, projects=projects) and not rows:
            return
    if not rows:
        if category == "recent":
            st.info("Open a folder or result from Home to find it here again during this session.")
        elif category == "favourites" and not query:
            st.info("Use the star beside a result or folder to save it here for your account on this workstation.")
        elif query:
            st.info("No matches here. Try a shorter search, All matches or a different project.")
        else:
            st.info("No saved data here yet. Try another category or project, or import data in Datasets.")
        return
    page = home["page"] = min(home.get("page", 0), (len(rows) - 1) // _PAGE)
    start = page * _PAGE
    heading = labels[category] if query else "Recently opened" if category == "recent" else options[category]
    with st.container(horizontal=True, vertical_alignment="center"):
        st.caption(f"{heading}  ·  {start+1}–{min(start+_PAGE, len(rows))} of {len(rows):,}", width="stretch")
        if len(rows) > _PAGE:
            st.button("Previous", key="home-previous", disabled=page == 0, on_click=_change_page, args=(page-1,))
            st.button("Next", key="home-next", disabled=start+_PAGE >= len(rows), on_click=_change_page, args=(page+1,))
    with st.container(key="home-directory"):
        for item in rows[start:start+_PAGE]:
            name, detail, related, star = st.columns([4.3, 4.2, 1.65, .55], vertical_alignment="center", gap="small")
            pinned = item.key in pins
            label = _plain(item.label)
            sid = next((s for s in item.evidence.structures if s in query.split()), "") if item.evidence else ""
            name.button(label, type="tertiary", width="stretch", key="home-open-" + item.key,
                        icon=f":material/{_ICONS[item.category]}:", on_click=_open_match, args=(item.key, sid, item.views),
                        help=label + " · " + _plain(item.detail))
            kind = FOLDERS.get(item.category, "")
            count = len(item.evidence.structures) if item.evidence else 0
            models = f"{count:,} structure" + ("s" if count != 1 else "") if count else ""
            detail.caption(" · ".join(filter(None, [kind if category != item.category else "",
                                                    _plain(item.detail), models])))
            related.button("History" if item.category in {"results", "ligands"} else "Connections",
                           type="tertiary", key="home-links-" + item.key,
                           icon=":material/hub:", on_click=browser_connections_ui.show, args=(item.key,),
                           help="See saved analyses, related datasets, results and runs")
            star.button("★" if pinned else "☆", type="tertiary", key="home-star-" + item.key,
                        help="Remove from favourites" if pinned else "Add to favourites on this workstation",
                        on_click=_pin, args=(database, user, item.key, not pinned))


def resolve_home(database, user, home, show, cache, index, scopes, scopes_key, groups=None, *, shortlist=False):
    state = st.session_state
    request = state.pop("data-browser-home-request", "")
    root = request or state.get("data-browser-home-root", "")
    if not show and not root and not shortlist:
        return
    cached = state.get("data-browser-home-catalogue")
    subject = scopes["projects"]["subject"]
    if not cached or cached[0] != scopes_key:
        with st.spinner("Finding saved data…"):
            items, counts = cache.home_catalogue(database, index, scopes)
            state["data-browser-home-catalogue"] = (scopes_key, items, counts)
    else:
        _, items, counts = cached
    if shortlist:
        return items
    if show:
        has_docking = any(row.get("task_group") == "docking" and str(row.get("run_id")).startswith("mnligand-")
                          for row in index["runs"].values())
        render_home(database, user, home, items, counts, groups, has_docking=has_docking,
                    projects=index.get("project_names", {}))
        return
    if root not in VIEWS and root not in items:
        _reset_explorer()
        st.warning("This item is no longer available here. Return to Home to choose another.")
        st.stop()
    if root not in scopes:
        scopes[root] = view_scope(root, items, subject)
    if scopes[root].get("home_view"):
        state["data-browser-home-root"] = root
    if request:
        if request.startswith("collection:"):
            group_id = scopes[request]["entity"]["group_id"]
            st.session_state["data-browser-dataset-context"] = {"group_id": group_id}
        path = scope_path(scopes, request)
        state.update({"data-browser-entry-v2": path[0], "data-browser-scope": request,
                      "data-browser-folder": request, "data-browser-scope-path": path})
        if request in items:
            home["recent"] = [request, *(key for key in home.get("recent", []) if key != request)][:25]
