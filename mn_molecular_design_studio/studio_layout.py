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
    heading = "h2" if step else "h1"
    parts = ['<header class="studio-tool-header">']
    if eyebrow:
        parts.append(f'<div class="studio-tool-eyebrow">{escape(eyebrow)}</div>')
    parts.append(f"<{heading}>{escape(title)}</{heading}><p>{escape(description)}</p>")
    if metadata:
        parts.append(f'<div class="studio-tool-meta">{escape(metadata)}</div>')
    if links:
        anchors = "".join(
            f'<a href="{escape(url)}" target="_blank" rel="noopener noreferrer">{escape(label)}</a>'
            for label, url in links
        )
        parts.append(f'<div class="studio-tool-links">{anchors}</div>')
    st.html("".join([*parts, "</header>"]))
