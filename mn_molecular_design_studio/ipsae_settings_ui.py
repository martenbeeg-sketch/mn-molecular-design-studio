"""Analysis settings shared by the standalone iPSAE tile and canvas step."""
from __future__ import annotations

import streamlit as st


_GROUPS = (
    ("PAE-based scores", "These scores require saved pairwise PAE.", (
        ("pae_cutoff", "ipSAE PAE cutoff (Å)"),
        ("dist_cutoff", "Directional i_pAE contact distance (Å)"),
        ("ipdae_contact_cutoff", "i_pDAE contact cutoff (Å)"),
    )),
    ("Structure measurements", "Hotspot contacts require target hotspot annotations.", (
        ("structure_contact_cutoff", "Structure contact distance (Å)"),
        ("hotspot_contact_cutoff", "Hotspot contact distance (Å)"),
    )),
)


def render_analysis_cutoffs(initial, *, key, maximum=100.0):
    values = {}
    with st.expander("Analysis cutoffs"):
        for heading, description, fields in _GROUPS:
            st.markdown(f"**{heading}**")
            st.caption(description)
            for column, (name, label) in zip(st.columns(len(fields)), fields):
                values[name] = column.number_input(label, min_value=0.0, max_value=maximum,
                                                   value=float(initial[name]), step=0.5, key=f"{key}-{name}")
    return values
