"""One private working list across the three Data Browser scopes."""
from html import escape
import sqlite3

import streamlit as st

from . import browser_shortlist as lists
from .browser_home_ui import _plain
from .browser_selection import model_reference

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
    st.session_state["browser-shortlist-page"] = 0


def _remove(pick):
    st.session_state[_KEY].remove(pick)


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
    add_checked(st, [lists.result(row["outcome"]["id"], model_reference(row, row["structure_id"]))
                     for row in entries])


def _open(route):
    from .browser_connections_ui import _open as open_item

    open_item(*route)
    st.session_state[_RETURN] = True


def _saved(database, user, picks):
    saved, invalid = lists.load(database, user)
    if invalid:
        st.warning("Some shortlists could not be read. The original results are unchanged.")
    if saved:
        with st.container(horizontal=True, vertical_alignment="center"):
            name = st.selectbox("Saved shortlists", sorted(saved, key=str.casefold),
                                format_func=lambda n: f"{n} · {len(saved[n]):,}", label_visibility="collapsed",
                                key="browser-shortlist-name")
            st.button("Add to list" if picks else "Load", on_click=_set, args=([*picks, *saved[name]],),
                      key="browser-shortlist-load", icon=":material/playlist_add:")
            with st.popover("Delete", icon=":material/delete:"):
                st.write("Delete **" + _plain(name) + "**? The results and working list stay unchanged.")
                if st.button("Delete shortlist", key="browser-shortlist-delete-" + lists._file(database, user, name).stem):
                    try:
                        lists.delete(database, user, name)
                        st.rerun()
                    except OSError:
                        st.error("Could not delete the shortlist.")


def render(database, user, filters, items, groups):
    from .browser_home import VIEWS

    picks = st.session_state.get(_KEY, [])
    st.caption("Shortlists are private to you on this workstation. They store links only. "
               "Project filters and current access still apply.")
    _saved(database, user, picks)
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
    with st.container(horizontal=True, vertical_alignment="center"):
        st.markdown(f"**Working list · {len(rows):,} available**")
        with st.popover("Save shortlist", icon=":material/bookmark_add:", disabled=not rows):
            st.caption("Save the available items under a new name.")
            name = st.text_input("Shortlist name", max_chars=80, key="browser-shortlist-new")
            if st.button("Save", type="primary", key="browser-shortlist-save"):
                try:
                    lists.save(database, user, name, rows)
                    st.session_state["browser-shortlist-notice"] = "Saved **" + _plain(name.strip()) + "**."
                    st.rerun()
                except FileExistsError:
                    st.warning("That name is already in use. Choose another name.")
                except ValueError as exc:
                    st.warning(str(exc))
                except OSError:
                    st.error("Could not save this shortlist. The working list is unchanged.")
        st.button("Clear list", on_click=_set, args=([],), key="browser-shortlist-clear",
                  type="tertiary", help="Empty the working list. Saved shortlists stay unchanged.")
    if len(rows) < len(picks):
        st.caption(f"{len(picks) - len(rows):,} unavailable or outside this project. Try All projects on Home.")
    page = min(st.session_state.get("browser-shortlist-page", 0), max(0, (len(rows)-1)//_PAGE))
    with st.container(key="shortlist-rows", gap="xsmall"):
        for i, (pick, row) in enumerate(list(rows.items())[page*_PAGE:page*_PAGE+_PAGE], page*_PAGE):
            info, action, remove = st.columns([6, 2.5, .5], vertical_alignment="center")
            view = "small" if row.view in {"screen", "docking"} else row.view
            info.html(f'<div class="shortlist-info {view or "other"}"><div>'
                      f'<strong>{escape(row.label)}</strong><div class="detail">{escape(row.detail)}</div>'
                      '</div></div>')
            action.button(VIEWS[view][0] if view else "Open result", key=f"shortlist-view-{i}",
                          icon=":material/arrow_outward:", on_click=_open, args=(row.route,), width="stretch",
                          help=_plain(pick.ref[1] if pick.kind in {"model", "screen"} and pick.ref[1] else pick.key))
            remove.button("", icon=":material/close:", key=f"shortlist-remove-{i}", type="tertiary",
                          on_click=_remove, args=(pick,), help="Remove " + _plain(row.label))
    if len(rows) > _PAGE:
        with st.container(horizontal=True, vertical_alignment="center"):
            for title, offset in (("Previous", -1), ("Next", 1)):
                st.button(title, key="shortlist-" + title, disabled=not 0 <= (page + offset)*_PAGE < len(rows),
                          on_click=st.session_state.update, args=({"browser-shortlist-page": page + offset},))
            st.caption(f"Page {page+1} of {(len(rows)+_PAGE-1)//_PAGE}")
