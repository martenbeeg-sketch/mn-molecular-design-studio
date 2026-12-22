"""Shared preset directory and read-only previews using the actual Studio menus."""

from html import escape
import sqlite3

import streamlit as st

from . import auth, tool_levels, tool_links, tool_presets_ui
from .cluster import config, tool_presets as presets
from .settings_ui import open_section


def _terms(text):
    return "".join(c for c in text.casefold() if c not in "-_ .")


def directory(doc, inventory, query=""):
    """Count even hidden presets, without making them available to anyone."""
    tiles, nodes, defaults = inventory
    words = [_terms(word) for word in query.split()]
    for key, entry in (defaults | doc["overrides"]).items():
        levels = presets.minimums(entry)
        included = tool_links.independent(entry, nodes)
        effective, _ = tool_links.merge_nodes(included, tool_links.required(tiles, levels["tiles"]))
        labels = [entry["name"], *(tiles[t]["display_title"] for t in entry["tiles"] if t in tiles),
                  *(nodes[n]["label"] for n in effective if n in nodes)]
        searchable = _terms(" ".join([*labels, *entry["tiles"], *effective]))
        if not all(word in searchable for word in words):
            continue
        audience = ("Hidden" if not entry["enabled"] else
                    "Assignment only" if entry.get("assigned_only") else "Public")
        counts = {tool_levels.view_name(view): (
            len(tool_levels.included(levels["tiles"], view) & tiles.keys()),
            len(tool_levels.included(effective, view) & nodes.keys()),
        ) for view in tool_levels.VIEWS}
        yield key, entry["name"], audience, counts


def _edit(key, source="empty"):
    st.session_state.pop("preset-settings-base", None)
    st.session_state["preset-settings-next"] = key
    st.session_state["preset-settings-source"] = source
    st.session_state["preset-manager-editing"] = True


def _directory(doc, inventory):
    st.subheader("Tool presets")
    st.caption("Shared across workstations. Copy a preset to make a separate menu for teaching or a project.")
    search, filter_col, create = st.columns([2.4, 1.3, 1], vertical_alignment="bottom")
    query = search.text_input("Find a preset", placeholder="Preset, tool or pipeline node",
                              icon=":material/search:", key="preset-directory-search")
    audience = filter_col.selectbox("Visibility", ["All", "Public", "Assignment only", "Hidden"],
                                    key="preset-directory-audience")
    create.button("New preset", type="primary", width="stretch", icon=":material/add:",
                  key="preset-directory-new", on_click=_edit, args=("new",))
    rows = [r for r in directory(doc, inventory, query) if audience in ("All", r[2])]
    default = presets.choices(doc)[doc["default"]]
    st.text(f"{len(rows)} matching preset{'s' if len(rows) != 1 else ''}   ·   Studio default   {default}")
    st.html("""<style>
        [class*="st-key-preset-card-"] {
            background:var(--st-secondary-background-color, light-dark(#fff,#24282d)); border-radius:0.8rem;
        }
    </style>""")
    if not rows:
        st.info("No matching presets. Try a different name or visibility.")
    for start in range(0, len(rows), 2):
        for col, (key, name, visibility, counts) in zip(st.columns(2), rows[start:start+2]):
            with col.container(border=True, gap="small", key="preset-card-" + key):
                with st.container(horizontal=True, gap="small", vertical_alignment="center"):
                    st.html(f'<strong style="font-size:1.04rem;overflow-wrap:anywhere">{escape(name)}</strong>', width="content")
                    st.badge(visibility, color={"Public": "green", "Assignment only": "blue", "Hidden": "gray"}[visibility])
                    if key == doc["default"]:
                        st.badge("Studio default", color="violet")
                    if key in doc["overrides"]:
                        st.badge("Modified" if key in inventory[2] else "Custom", color="gray")
                for level, (tiles, nodes) in counts.items():
                    st.markdown(f"**{level}**　{tiles} tile{'s' if tiles != 1 else ''} · {nodes} node{'s' if nodes != 1 else ''}")
                with st.container(horizontal=True):
                    st.button("Edit", key="preset-directory-edit-" + key, icon=":material/edit:",
                              on_click=_edit, args=(key,), width="stretch")
                    st.button("Copy", key="preset-directory-copy-" + key, icon=":material/content_copy:",
                              on_click=_edit, args=("new", key), width="stretch",
                              help="Start a new assignment-only preset from this one.")


def preview_rows(inventory, doc, menu):
    tiles, nodes, _ = inventory
    cats = tool_links.categories(tiles, nodes, doc.get("categories", {}))
    for key in menu["tiles"]:
        tile = tiles[key]
        yield {"Type": "Tool", "Name": tile["display_title"], "Category": cats["tile:" + key],
               "Linked items": ", ".join(nodes[n]["label"] for n in tile["node_ids"] if n in menu["nodes"])}
    for op in menu["nodes"]:
        node = nodes[op]
        yield {"Type": "Node", "Name": node["label"], "Category": cats["node:" + op],
               "Linked items": ", ".join(tiles[t]["display_title"] for t in node["tile_ids"] if t in menu["tiles"])}


def _assign(uid):
    st.session_state["people-focus"] = uid
    open_section("People & permissions")


def _student_preview(doc, inventory):
    st.subheader("Student preview")
    st.caption("Check saved menus on this computer. The initial selection uses the assigned starting view. "
               "Switching here leaves the student's preferences unchanged.")
    students = {}
    if not auth.is_development_mode():
        try:
            students = {u["id"]: u for u in auth.list_users() if u["role"] == "user" and not u["disabled"]}
        except (OSError, sqlite3.Error):
            st.warning("Student accounts unavailable. Showing the public menu.")
    who, which, how = st.columns([1.5, 1.4, 1])
    uid = who.selectbox("Preview for", ["", *students], format_func=lambda k: (
        f"{students[k]['display_name']} · {students[k]['username']}" if k else "Public menu"),
        key="preset-preview-student")
    user = students.get(uid, {"id": "", "role": "user"})
    assignment = presets.assignment_for(doc, user)
    options = presets.choices_for(doc, user)
    start = assignment["start"] or doc["default"]
    scope = f"menu-preview-{uid}-{presets.revision(doc)}"
    key = which.selectbox("Preset", list(options), format_func=options.get,
                          index=list(options).index(start if start in options else "all"), key=scope + "-preset")
    initial = tool_levels.starting_view(assignment["overrides"].get(key, assignment["level"]))
    level = how.radio("View", tool_levels.VIEWS, format_func=tool_levels.view_name,
                      horizontal=True, index=tool_levels.VIEWS.index(initial), key=scope + "-" + key + "-level")
    menu = tool_levels.view(doc, key, level, user, inventory)
    with st.container(horizontal=True, vertical_alignment="center"):
        st.badge(f"{len(menu['tiles'])} tiles", color="green")
        st.badge(f"{len(menu['nodes'])} nodes", color="blue")
        if "tools" in assignment:
            st.badge("Personal menu", color="violet")
        if uid:
            st.button("Edit this student's access", key="preset-preview-assign", icon=":material/manage_accounts:",
                      on_click=_assign, args=(uid,))
    if not menu["tiles"] and not menu["nodes"]:
        st.info("No tiles or new nodes are visible in this view. Saved work remains available.")
    else:
        query = st.text_input("Search this menu", placeholder="Tool, node or category", icon=":material/search:",
                              key=scope + "-search").casefold().strip()
        rows = [r for r in preview_rows(inventory, doc, menu) if _terms(query) in _terms(" ".join(r.values()))]
        if rows:
            st.dataframe(rows, hide_index=True, width="stretch")
        else:
            st.caption("No matches in this view.")
    st.caption("Decision controls · " + (" · ".join(tool_levels.DECISION_LABELS[k] for k in menu["decisions"]) or "None"))


def render(actor, *, catalog):
    if actor.get("role") != "admin" or actor.get("disabled") or actor.get("mcp_session"):
        return
    if "settings-tools" not in st.session_state:
        st.session_state.pop("preset-manager-editing", None)
    bar = st.empty()
    view = st.session_state.get("settings-tools") or "Tool presets"
    editing = view == "Tool presets" and st.session_state.get("preset-manager-editing")
    with st.container(key="preset-manager-" + ("editor" if editing else view)):
        dirty = _render_view(actor, catalog, view, editing)
    bar.segmented_control("Tool settings", ["Tool presets", "Categories & links", "Student preview", "Tool catalog"],
                          default="Tool presets", key="settings-tools", label_visibility="collapsed",
                          disabled=dirty, required=True, wrap=True)


def _render_view(actor, catalog, view, editing):
    if view == "Tool catalog":
        catalog()
    elif config.is_worker():
        st.info("Manage shared presets on a Studio peer or coordinator.")
    elif view == "Categories & links":
        tool_presets_ui.category_settings(actor)
    elif editing:
        return bool(tool_presets_ui.settings(actor))
    else:
        try:
            doc = presets.read()
        except (OSError, ValueError, RecursionError):
            st.error("Could not read the shared preset settings. Check the settings file before saving.")
        else:
            if view == "Student preview":
                _student_preview(doc, tool_presets_ui._inventory())
            else:
                _directory(doc, tool_presets_ui._inventory())
    return False
