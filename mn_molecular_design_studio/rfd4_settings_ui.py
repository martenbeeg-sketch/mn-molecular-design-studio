"""Sampling controls shared by RFD4 design and folding forms."""
from __future__ import annotations

import streamlit as st

from mn_molecular_design_studio.rfd4_proteina_input import (
    FOLDING_SAMPLING_DEFAULTS, SAMPLING_EFFORTS, SAMPLING_RANGES,
)


def _retain_pill_choice(key, default):
    if st.session_state.get(key) is None:
        st.session_state[key] = st.session_state.get(key + "-last-choice", default)
    else:
        st.session_state[key + "-last-choice"] = st.session_state[key]


def render_pills(label, choices, default, *, key, labels=None, help=None):
    if st.session_state.get(key) in choices:
        st.session_state[key + "-last-choice"] = st.session_state[key]
    return st.pills(
        label, choices, default=default, key=key, format_func=labels.get if labels else str,
        help=help, label_visibility="collapsed" if label == "File format" else "visible",
        on_change=_retain_pill_choice, args=(key, default),
    ) or default


def render_design_task(initial, labels, *, key):
    return render_pills("Design Task", list(labels), initial, key=key, labels=labels)


def render_length_limits(minimum, maximum, *, keys, binder):
    label = " Binder Length" if binder else " Length"
    lower, upper = st.columns(2)
    return (
        lower.number_input("Minimum" + label, 20, 1024, int(minimum), key=keys[0]),
        upper.number_input("Maximum" + label, 20, 1024, int(maximum), key=keys[1]),
    )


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


def render_sampling_effort(initial, *, key):
    return render_pills(
        "Sampling Effort", SAMPLING_EFFORTS, initial.get("sampling_effort", FOLDING_SAMPLING_DEFAULTS["sampling_effort"]),
        key=key,
    )


def render_sampler_settings(initial, *, key, suffix=""):
    settings = {
        "deterministic": st.checkbox(
            "Deterministic Sampling", value=initial.get("deterministic", False), key=f"{key}-deterministic{suffix}",
        ),
    }
    widget_names = {"backbone_noise": "bbnoise", "latent_noise": "latnoise"}
    for name, (default, minimum, maximum) in SAMPLING_RANGES.items():
        label = name.replace("_", " ").title().replace("Tsr", "TSR").replace(" K", " k")
        settings[name] = st.number_input(
            label, min_value=minimum, max_value=maximum, value=float(initial.get(name, default)),
            key=f"{key}-{widget_names.get(name, name)}{suffix}",
        )
    return settings


def render_save_trajectory(initial, *, key):
    return st.checkbox("Save Trajectory", value=initial.get("save_trajectory", False), key=key)
