"""Content widths and gutters shared by the Studio workspace pages."""

import streamlit as st


_WIDTHS = {"workspace": "1800px", "form": "960px", "wide": "none"}


def render_page_layout(layout="workspace"):
    width = _WIDTHS[layout]
    st.html(f"""
        <style>
        [data-testid="stMainBlockContainer"] {{
            max-width: {width};
            padding: 2rem clamp(1rem, 3vw, 2rem) 4rem;
        }}
        </style>
    """)
