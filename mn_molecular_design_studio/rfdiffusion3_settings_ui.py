"""Shared RFdiffusion3 length and sampling settings."""
from __future__ import annotations

import streamlit as st

from mn_molecular_design_studio.design_settings_ui import render_length_bounds


def render_length(minimum, maximum, *, key, scaffold=False, keys=None):
    lower, upper = render_length_bounds(
        minimum, maximum, label="scaffold length" if scaffold else "binder length",
        upper_limit=3000, keys=keys or (key + "-length-min", key + "-length-max"),
    )
    ready = lower <= upper
    if not ready:
        st.error("Maximum length must be at least the minimum length.")
    return lower, upper, ready


def render_sampling(initial, *, key):
    designs, batch = st.columns(2)
    values = {
        "num_designs": designs.number_input("Number of designs", 1, 10000, int(initial.get("num_designs", 8)),
                                            key=key + "-count"),
        "diffusion_batch_size": batch.number_input("Diffusion batch size", 1, 32,
                                                  int(initial.get("diffusion_batch_size", 1)), key=key + "-batch"),
    }
    st.caption("Designs in a batch share a sampled length. Batch size affects GPU memory use.")
    return values


def render_optional_sampling(initial, *, key, non_loopy_key=None, show_non_loopy=True):
    left, right = st.columns(2)
    values = {
        "timesteps": left.number_input("Diffusion timesteps", 1, 1000, int(initial.get("timesteps", 200)),
                                       key=key + "-steps"),
        "step_scale": left.number_input("Step scale", 1.0, 5.0, float(initial.get("step_scale", 1.5)),
                                        step=0.1, key=key + "-scale"),
        "gamma_0": left.number_input("Gamma 0", 0.0, 1.0, float(initial.get("gamma_0", 0.6)),
                                     step=0.05, key=key + "-gamma"),
        "seed": right.number_input("Random seed (0 = random)", 0, 2_147_483_647, int(initial.get("seed", 0)),
                                    key=key + "-seed"),
        "low_memory_mode": right.checkbox(
            "Low memory mode (experimental)", value=initial.get("low_memory_mode", False), key=key + "-lowmem",
            help="The pinned Foundry checkpoint omits some chunked-only weights. Low memory mode may reduce prediction quality.",
        ),
        "classifier_free_guidance": right.checkbox("Classifier-free guidance",
                                                    value=initial.get("classifier_free_guidance", False), key=key + "-cfg"),
    }
    if show_non_loopy:
        values["is_non_loopy"] = left.checkbox("Condition on non-loopy structures",
                                               value=initial.get("is_non_loopy", True),
                                               key=non_loopy_key or key + "-nonloopy")
    values["cfg_scale"] = right.number_input("Guidance scale", 0.0, 10.0, float(initial.get("cfg_scale", 1.5)),
                                             step=0.1, disabled=not values["classifier_free_guidance"], key=key + "-cfgscale")
    return values
