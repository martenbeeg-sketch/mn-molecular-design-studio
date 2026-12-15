"""Sampling controls shared by RFD4 design and folding forms."""
from __future__ import annotations

import streamlit as st


def render_sample_count(initial, *, key, folding, maximum):
    return st.number_input(
        "Predictions per input" if folding else "Designs per input", 1, maximum, int(initial), key=key,
        help="Independent outputs per input record. GPU batch size is configured separately.",
    )


def render_sampling_steps(initial, *, key):
    return st.number_input("Sampling steps", 60, 120, int(initial), key=key)


def render_seed(initial, *, key, maximum=4_294_967_295):
    return st.number_input("Random seed", min_value=0, max_value=maximum, value=initial,
                           placeholder="Automatic", key=key)
