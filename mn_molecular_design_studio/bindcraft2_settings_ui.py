"""Settings controls shared by the standalone tools and their canvas steps."""
from __future__ import annotations

import streamlit as st

from mn_molecular_design_studio.engine.workflow_engine.workflows.bindcraft2 import (
    BC2_BINDER_FORMATS,
    BC2_PRESET_LENGTHS,
    WORKERS_PER_GPU_OPTIONS,
)
from mn_molecular_design_studio.engine.workflow_engine.workflows.design import parse_binder_lengths


_FORMAT_LABELS = {
    "binder": "De novo binder",
    "large_binder": "Large binder",
    "peptide": "Peptide",
    "cyclic_peptide": "Cyclic peptide",
    "VHH": "VHH (single-domain antibody)",
    "scFv": "scFv",
    "Fab": "Fab",
    "ARP": "ARP (ankyrin repeat)",
    "multidomain": "Multidomain",
    "homo_oligomer": "Homo-oligomer",
}


def render_modality(initial, *, key):
    return st.selectbox(
        "Modality", BC2_BINDER_FORMATS,
        index=BC2_BINDER_FORMATS.index(initial) if initial in BC2_BINDER_FORMATS else 0,
        format_func=lambda value: _FORMAT_LABELS.get(value, value), key=key + "-modality",
    )


def render_binder_length(modality, initial, *, key, range_only=False):
    preset = BC2_PRESET_LENGTHS.get(modality)
    if preset is None:
        st.caption("The scaffold sets the framework length. Variable loops can change the final length.")
        return "", None
    value = st.text_input(
        "Binder length", value=initial or f"{preset[0]}-{preset[1]}",
        key=f"{key}-binder-length-{modality}",
        help=("Separate the minimum and maximum with a hyphen." if range_only else
              "Enter a fixed length or separate the minimum and maximum with a hyphen."),
    )
    try:
        lengths = parse_binder_lengths(value)
        if range_only and (len(lengths) != 2 or lengths[-1] > 2000):
            raise ValueError("Enter an increasing binder length range between 1 and 2000.")
    except ValueError as exc:
        return value, str(exc)
    return value, None


def render_design_goal(*, count, attempts, key, generator_only=False, pipeline=False):
    if generator_only:
        trajectories = st.number_input(
            "Number of gradient trajectories", min_value=1, max_value=10_000 if pipeline else 1_000,
            value=attempts, step=1, key=key + "-generator-max-trajectories",
            help="The maximum number of gradient trajectories to attempt.",
        )
        return 1, trajectories
    goal_col, attempt_col = st.columns(2)
    final_designs = goal_col.number_input(
        "Number of designs", min_value=1, max_value=10_000 if pipeline else 100,
        value=count, step=1, key=key + "-final-designs",
        help="The requested number of accepted designs, subject to the attempt limit.",
    )
    max_attempts = attempt_col.number_input(
        "Maximum design attempts", min_value=0 if pipeline else 1, max_value=100_000 if pipeline else 1_000,
        value=attempts, step=1, key=key + "-max-trajectories",
        help="Use 0 to use the design count as the attempt limit." if pipeline else "The native stopping limit.",
    )
    return final_designs, max_attempts


def render_redesign_interface(initial, *, key):
    return st.checkbox(
        "Redesign interface", value=initial, key=key + "-redesign-interface",
        help="Allow ProteinMPNN to change interface residues.",
    )


def render_seed(initial, *, key):
    return st.number_input(
        "Random seed", min_value=0, max_value=2_147_483_647, value=initial, step=1, key=key + "-campaign-seed",
        help="Use 0 for automatic seeding.",
    )


def render_workers(container, initial, *, key):
    return container.selectbox(
        "Workers per GPU", WORKERS_PER_GPU_OPTIONS,
        index=next(i for i, option in enumerate(WORKERS_PER_GPU_OPTIONS) if str(option) == str(initial)),
        format_func=lambda value: "Automatic" if value == "auto" else str(value),
        key=key + "-workers-per-gpu",
        help="Native workers in one invocation. Workstation scheduling is configured separately.",
    )


def render_engine_overrides(initial, *, key):
    return st.text_area(
        "Engine settings JSON", value=initial, placeholder="{}", height=120, key=key + "-engine-overrides",
        help="A JSON object of existing native engine settings.",
    )
