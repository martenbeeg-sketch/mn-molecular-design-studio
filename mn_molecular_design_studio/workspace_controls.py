"""Shared Studio controls. Each caller keeps its own widget keys, state and access checks."""
import streamlit as st


def header(key):
    return st.container(horizontal=True, vertical_alignment="center", horizontal_alignment="distribute",
                        gap="small", key=key)


def title(panel, name):
    panel.title(name, anchor=False, width="content")


def actions(panel=st):
    return panel.container(horizontal=True, vertical_alignment="center", horizontal_alignment="right",
                           width="content", gap="xsmall")


def primary(label, key, icon, *, panel=st, **options):
    return panel.button(label, key=key, icon=f":material/{icon}:", type="primary", **options)


def refresh(key, target, *, panel=st):
    return panel.button("Refresh", icon=":material/refresh:", key=key,
                        help=f"Refresh {target} without leaving this page.")


def search(label, placeholder, key, *, panel=st, **options):
    return panel.text_input(label, type="search", key=key, placeholder=placeholder, icon=":material/search:",
                            label_visibility="collapsed", persist_state="session", **options).strip()


def filters(number, *, panel=st, key=None):
    return panel.popover(f"Filters ({number})" if number else "Filters", icon=":material/tune:", key=key)


def menu(label, *, panel=st, icon="more_horiz", **options):
    return panel.popover(label, icon=f":material/{icon}:", **options)


def select_page(key, *, label="Select page", **options):
    return st.button(label, key=key, icon=":material/select_all:", type="tertiary",
                     help="Add the rows shown on this page to your selection.", **options)


def clear_selection(key, **options):
    return st.button("Clear selection", key=key, icon=":material/close:", type="tertiary",
                     help="Clear all checks, including rows on other pages or hidden by filters.", **options)


def compact(user):
    """Show the same per-account, per-preset view on each workspace landing page."""
    from . import tool_levels, tool_presets_ui

    if not user or not user.get("id"):
        return False
    return tool_presets_ui.workspace_view(user) == tool_levels.BASIC
