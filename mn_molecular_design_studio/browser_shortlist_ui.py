"""One private working list across the three Data Browser scopes."""
from collections import Counter
from html import escape
import sqlite3

import streamlit as st

from . import browser_shortlist as lists
from .browser_home_ui import _plain
from .browser_selection import model_options, model_reference

_KEY = "browser-shortlist"
_RETURN = "browser-shortlist-return"
_PAGE = 8


def reset():
    for key in list(st.session_state):
        if str(key).startswith("browser-shortlist"):
            st.session_state.pop(key, None)


def show():
    st.session_state.update({"data-browser-view": "Saved selections", "browser-shortlist-tab": "Shortlists"})
    st.session_state.pop(_RETURN, None)


def heading():
    count = len(st.session_state.get(_KEY, ()))
    st.button(f"Shortlist · {count:,}" if count else "Shortlist", key="browser-shortlist-open",
              icon=":material/bookmarks:", on_click=show, help="Review and save picks from all three Scopes.")


def _set(picks):
    st.session_state[_KEY] = list(dict.fromkeys(picks))
    for field in ("page", "checked", "filters", "scope", "query"):
        st.session_state.pop(_KEY + "-" + field, None)


def _remove(pick):
    st.session_state[_KEY].remove(pick)
    if pick in st.session_state.get("browser-shortlist-checked", []):
        st.session_state["browser-shortlist-checked"].remove(pick)


def _check(pick):
    checked = st.session_state.setdefault("browser-shortlist-checked", [])
    if pick in checked:
        checked.remove(pick)
    else:
        checked.append(pick)


def toggle(parent, pick):
    current = st.session_state.get(_KEY, [])
    active = pick in current
    parent.button("Shortlisted" if active else "Add to shortlist", type="tertiary",
                  icon=":material/bookmark_added:" if active else ":material/bookmark_add:",
                  key="scope-shortlist", on_click=_remove if active else _set,
                  args=(pick,) if active else ([*current, pick],),
                  help="Remove this item from your working list." if active else "Keep this item while you browse.")


def add_checked(parent, picks):
    current = st.session_state.get(_KEY, [])
    new = list(dict.fromkeys([*current, *picks]))
    parent.button("Add checked to shortlist", key="browser-shortlist-add", on_click=_set, args=(new,),
                  disabled=len(new) == len(current), icon=":material/bookmark_add:")


def add_entries(entries):
    picks = []
    for row in entries:
        outcome = row["outcome"]
        if outcome["outcome_kind"] == "Dynamics":
            picks.append(lists.result(outcome["id"]))
            continue
        sid = row["structure_id"]
        if not sid and len(options := model_options(row)) == 1 and row["result"].get("structure_ids"):
            sid = next(iter(options))
        picks.append(lists.result(outcome["id"], model_reference(row, sid)))
    add_checked(st, picks)


def _open(route):
    from .browser_connections_ui import _open as open_item

    open_item(*route)
    st.session_state[_RETURN] = True


def _saved(database, user, picks, items):
    saved, invalid, identities = lists.snapshots(database, user)
    if invalid:
        st.warning("Some shortlists could not be read. The original results are unchanged.")
    if saved:
        options = {identities.get(n, n): n for n in sorted(saved, key=str.casefold)}
        if saved_name := st.session_state.pop("browser-shortlist-saved", ""):
            st.session_state["browser-shortlist-name"] = identities.get(saved_name, saved_name)
        if st.session_state.get("browser-shortlist-name") not in options:
            # Explicitly update the displayed text when a peer deletes the
            # current choice. The browser can otherwise retain the old label.
            st.session_state["browser-shortlist-name"] = next(iter(options))
        with st.container(horizontal=True, vertical_alignment="bottom"):
            choice = st.selectbox("Saved shortlists", list(options),
                                  format_func=lambda k: f"{options[k]} · {len(saved[options[k]]):,}",
                                  key="browser-shortlist-name")
            name = options[choice]
            links = lists.sync.local_models(saved[name], items) if identities else saved[name]
            additions = set(links).difference(picks)
            label = f"Add {len(additions):,} new" if additions else "Already added"
            st.button(label if picks else "Load", on_click=_set, args=([*picks, *links],),
                      key="browser-shortlist-load", icon=":material/playlist_add:", disabled=not additions,
                      help="Combine without duplicating exact picks. Saved shortlists stay unchanged.")
            with st.popover("Delete", icon=":material/delete:"):
                identity = identities.get(name)
                where = " on all your workstations" if identity else ""
                st.write("Delete **" + _plain(name) + "**" + where + "? The results and working list stay unchanged.")
                token = identity.rsplit(":", 1)[-1] if identity else lists._file(database, user, name).stem
                if st.button("Delete shortlist", key="browser-shortlist-delete-" + token):
                    try:
                        lists.delete(database, user, name, expected=identity)
                        st.rerun()
                    except ValueError as exc:
                        st.warning(str(exc))
                    except (OSError, sqlite3.Error):
                        st.error("Could not delete the shortlist.")


def _filter(rows):
    state = st.session_state
    counts = Counter(row.scope for row in rows.values())
    names = {"protein": "Proteins", "small": "Poses", "ensemble": "Ensembles", "other": "Other"}
    options = {"all": f"All · {len(rows):,}"}
    options.update({k: f"{v} · {counts[k]:,}" for k, v in names.items() if counts[k]})
    last = state.get("browser-shortlist-filters", ("all", ""))
    category = "all"
    with st.container(horizontal=True, vertical_alignment="center"):
        if len(counts) > 1:
            if state.get("browser-shortlist-scope") not in options:
                state["browser-shortlist-scope"] = last[0] if last[0] in options else "all"
            category = st.segmented_control("Item type", list(options), format_func=options.get,
                                            key="browser-shortlist-scope", required=True, label_visibility="collapsed")
        state.setdefault("browser-shortlist-query", last[1])
        query = st.text_input("Search shortlist", placeholder="Search shortlist", icon=":material/search:",
                              key="browser-shortlist-query", label_visibility="collapsed")
    if (category, query) != last:
        state["browser-shortlist-page"] = 0
        state["browser-shortlist-checked"] = []
    state["browser-shortlist-filters"] = (category, query)
    return lists.matching(rows, category, query)


def render(database, user, filters, items, groups, projects=()):
    from . import browser_shortlist_compare, browser_shortlist_reuse
    from .browser_home import VIEWS

    picks = st.session_state.get(_KEY, [])
    if lists.sync.enabled(database):
        sharing = lists.config.load().get("share_molecular_database", True)
        message = ("Saved shortlists sync privately across your workstations when connected." if sharing
                   else "Shortlist sync is paused while database sharing is off.")
        st.caption(message + " Your working list stays here. Project filters and access still apply.")
    else:
        st.caption("Private on this workstation · Shortlists keep links to saved data. Project filters and access still apply.")
    try:
        _saved(database, user, picks, items)
    except (OSError, sqlite3.Error, ValueError):
        st.warning("Could not open your saved shortlists. Your working list is unchanged.")
    browser_shortlist_reuse.created(database, user, projects)
    if message := st.session_state.pop("browser-shortlist-notice", ""):
        st.success(message)
    if not picks:
        st.info("Open a pose, model or study and choose Add to shortlist. You can combine picks from different Scopes here.")
        return
    try:
        rows = lists.resolve(picks, items, groups, database, user, filters)
    except (OSError, sqlite3.Error, KeyError, ValueError):
        st.warning("Could not verify the current shortlist. Try refreshing the library.")
        return
    if len(rows) < len(picks):
        st.caption(f"{len(picks) - len(rows):,} unavailable or outside this project. Try All projects on Home.")
    matches = _filter(rows)
    checked = st.session_state.get("browser-shortlist-checked", [])
    if any(pick not in matches for pick in checked):
        st.caption("One of the checked items is unavailable. Check the items you want to use again.")
        st.session_state["browser-shortlist-checked"] = checked = []
    with st.container(horizontal=True, vertical_alignment="center"):
        st.markdown(f"**Working list** · {len(matches):,} of {len(rows):,} available", width="stretch")
        kind = browser_shortlist_compare.actions(database, user, filters, items, rows, checked)
        if checked:
            st.button(f"Uncheck {len(checked):,}", key="browser-shortlist-uncheck", type="tertiary",
                      on_click=st.session_state.update, args=({"browser-shortlist-checked": []},))
        selected = checked or list(matches)
        browser_shortlist_reuse.action(database, user, filters, items, matches, selected, bool(checked))
        with st.popover("Save checked" if checked else "Save shortlist", icon=":material/bookmark_add:", disabled=not matches):
            unit = "item" if len(selected) == 1 else "items"
            st.caption(f"Save {len(selected):,} {'checked' if checked else 'matching'} {unit} under a new name.")
            name = st.text_input("Shortlist name", max_chars=80, key="browser-shortlist-new")
            if st.button("Save", type="primary", key="browser-shortlist-save"):
                try:
                    lists.save(database, user, name, selected)
                    st.session_state["browser-shortlist-saved"] = name.strip()
                    st.session_state["browser-shortlist-notice"] = "Saved **" + _plain(name.strip()) + "**."
                    st.rerun()
                except FileExistsError:
                    st.warning("That name is already in use. Choose another name.")
                except ValueError as exc:
                    st.warning(str(exc))
                except (OSError, sqlite3.Error):
                    st.error("Could not save this shortlist. The working list is unchanged.")
        st.button("Clear list", on_click=_set, args=([],), key="browser-shortlist-clear",
                  type="tertiary", help="Empty the working list. Saved shortlists stay unchanged.")
    if not matches:
        if rows:
            st.info("No matches. Clear the search or choose a different type.")
        return
    if not kind and len(matches) > 1:
        if len(checked) > 1:
            st.caption("Compare 2–4 distinct protein structures, docking poses or MD studies of the same type. "
                       "For a result with several models, open and shortlist the specific structure.")
        else:
            st.caption("Check 2–4 items of the same type to compare models, poses or MD studies.")
    page = min(st.session_state.get("browser-shortlist-page", 0), (len(matches)-1)//_PAGE)
    with st.container(key="shortlist-rows", gap="xsmall"):
        for i, (pick, row) in enumerate(list(matches.items())[page*_PAGE:page*_PAGE+_PAGE], page*_PAGE):
            select, info, action, remove = st.columns([.4, 6, 2.5, .5], vertical_alignment="center")
            view = row.scope
            widget = f"browser-shortlist-check-{i}"
            st.session_state[widget] = pick in checked
            select.checkbox(f"Select {_plain(row.label)} · {_plain(row.detail)}", key=widget, label_visibility="collapsed",
                            on_change=_check, args=(pick,))
            info.html(f'<div class="shortlist-info {view}"><div>'
                      f'<strong>{escape(row.label)}</strong><div class="detail">{escape(row.detail)}</div>'
                      '</div></div>')
            action.button(VIEWS[view][0] if view in VIEWS else "Open result", key=f"shortlist-view-{i}",
                          icon=":material/arrow_outward:", on_click=_open, args=(row.route,), width="stretch",
                          help=_plain(pick.ref[1] if pick.kind in {"model", "screen"} and pick.ref[1] else pick.key))
            remove.button("", icon=":material/close:", key=f"shortlist-remove-{i}", type="tertiary",
                          on_click=_remove, args=(pick,), help="Remove " + _plain(row.label))
    if len(matches) > _PAGE:
        with st.container(horizontal=True, vertical_alignment="center"):
            for title, offset in (("Previous", -1), ("Next", 1)):
                st.button(title, key="shortlist-" + title, disabled=not 0 <= (page + offset)*_PAGE < len(matches),
                          on_click=st.session_state.update, args=({"browser-shortlist-page": page + offset},))
            st.caption(f"Page {page+1} of {(len(matches)+_PAGE-1)//_PAGE}")
