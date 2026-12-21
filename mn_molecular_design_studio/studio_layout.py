"""Layout shared by Studio workspace pages, tool forms and dialogs."""

from html import escape
from pathlib import Path

import streamlit as st


_WIDTHS = {"workspace": "1800px", "form": "960px", "wide": "none"}


def render_studio_style():
    st.html(Path(__file__).with_suffix(".css"))


def render_page_layout(layout="workspace"):
    width = _WIDTHS[layout]
    st.html(f"""
        <style>
        [data-testid="stMainBlockContainer"] {{
            max-width: {width};
            /* Keep first-row controls clear of the fixed Streamlit toolbar. */
            padding: 4rem clamp(1rem, 3vw, 2rem);
        }}
        </style>
    """)


def render_tool_header(title, description, *, eyebrow="", metadata="", links=(), step=False):
    """Return a guide container so each tool can add its own reference material."""
    if step:
        _step_header(title, description, eyebrow, metadata, links)
        return None

    item = None
    if st.session_state.get("page") == "Workflow setup":
        from . import tool_browser_ui, tool_presets_ui

        actor = st.session_state.get("_molecular_database_user") or {}
        preset = tool_presets_ui.current_preset(actor)
        rows, _ = tool_presets_ui.tile_rows(preset)
        item = tool_browser_ui.setup_item(st.session_state, rows)
    # Saved work can still open a setup outside the current menu.
    summary = item["summary"] if item else description
    name = item["title"] if item else title
    with st.container(horizontal=True, vertical_alignment="top", key="tool-setup-heading"):
        st.html(f'<header class="studio-setup-header"><h1>{escape(name)}</h1>'
                f'<p>{escape(summary)}</p></header>')
        guide = st.popover("Tool guide", icon=":material/menu_book:", key="tool-setup-guide")

    parts = [f'<div class="studio-tool-guide"><h3>{escape(name)}</h3>']
    if description and description != summary:
        parts.append(f'<p>{escape(description)}</p>')
    if item:
        parts.append('<dl>')
        for label, values in (("Accepted inputs", item["inputs"]), ("In Pipelines", item["nodes"])):
            if values:
                parts.append(f'<dt>{label}</dt><dd>{escape(" · ".join(values))}</dd>')
        parts.append("</dl>")
    version = item.get("version") if item else None
    if metadata:
        parts.append(f'<p class="studio-tool-meta">{escape(metadata)}</p>')
    if version and version not in str(metadata):
        parts.append(f'<p class="studio-tool-meta">{escape(version)}</p>')
    sources = list(links)
    if item:
        sources.extend((ref.get("title") or ref["short"], ref["url"]) for ref in item["references"])
    if sources:
        parts.append("<strong>Resources</strong>")
        seen = set()
        for label, url in sources:
            if url not in seen:
                parts.append(f'<a href="{escape(url)}" target="_blank" rel="noopener noreferrer">{escape(label)}</a>')
                seen.add(url)
    parts.append("</div>")
    guide.html("".join(parts))
    return guide


def _step_header(title, description, eyebrow, metadata, links):
    parts = ['<header class="studio-tool-header">']
    if eyebrow:
        parts.append(f'<div class="studio-tool-eyebrow">{escape(eyebrow)}</div>')
    parts.append(f"<h2>{escape(title)}</h2><p>{escape(description)}</p>")
    if metadata:
        parts.append(f'<div class="studio-tool-meta">{escape(metadata)}</div>')
    if links:
        anchors = "".join(
            f'<a href="{escape(url)}" target="_blank" rel="noopener noreferrer">{escape(label)}</a>'
            for label, url in links
        )
        parts.append(f'<div class="studio-tool-links">{anchors}</div>')
    st.html("".join([*parts, "</header>"]))
