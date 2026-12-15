"""Settings widgets shared by BoltzGen tiles and canvas nodes."""
from __future__ import annotations

import streamlit as st

from mn_molecular_design_studio.design_settings_ui import render_design_task, render_length_bounds
from mn_molecular_design_studio.engine.workflow_engine.workflows.design import parse_binder_lengths


_TASK_LABELS = {
    "protein": "Protein",
    "nanobody": "Nanobody",
    "small_molecule": "Small molecule",
    "peptide": "Peptide",
    "cyclotide": "Cyclotide",
    "redesign": "Protein redesign",
    "yaml": "YAML configuration",
}
_SCAFFOLDS = ("7eow", "7xl0", "8coh", "8z8v")


def render_task(initial, *, key, allowed=None):
    labels = _TASK_LABELS if allowed is None else {task: _TASK_LABELS[task] for task in allowed}
    return render_design_task(labels, initial, key=key)


def render_protein_length(initial, *, key, upper_limit=None):
    """Keep the saved notation when the selected bounds are unchanged."""
    try:
        lengths = parse_binder_lengths(initial)
        minimum, maximum = lengths[0], lengths[-1]
    except ValueError:
        value = st.text_input("Binder length", value=initial, key=key,
                              help="Enter a fixed length or a range separated by a hyphen.")
        try:
            parse_binder_lengths(value)
        except ValueError as exc:
            return value, str(exc)
        return value, None
    lower, upper = render_length_bounds(
        minimum, maximum, label="binder length", keys=(key + "-min", key + "-max"), upper_limit=upper_limit,
    )
    value = initial if (lower, upper) == (minimum, maximum) else f"{lower}-{upper}"
    return value, "Maximum binder length must be at least the minimum binder length." if lower > upper else None


def render_scaffold(initial, *, key):
    return st.selectbox("Bundled BoltzGen scaffold", _SCAFFOLDS, format_func=str.upper,
                        index=_SCAFFOLDS.index(initial) if initial in _SCAFFOLDS else None, key=key)


def render_design_count(initial, *, key, maximum):
    return st.number_input("Number of designs", 1, maximum, int(initial), key=key)


def render_sampling_steps(initial, *, key, maximum=1000):
    return st.number_input("Sampling steps", 1, maximum, int(initial), key=key,
                           help="Diffusion sampling steps used during design.")


def render_diffusion_batch_size(initial, *, key):
    text = st.text_input(
        "Diffusion batch size", value="" if initial is None else str(initial), placeholder="Auto", key=key,
        help="Number of designs generated per GPU pass. Leave blank for the native default.",
    ).strip()
    if not text:
        return None, None
    if text.isdecimal() and int(text) > 0:
        return int(text), None
    return None, "Diffusion batch size must be a positive whole number."


def render_omit_amino_acids(initial, *, key):
    return st.text_input(
        "Omit amino acids", value=initial, key=key,
        help="One-letter codes excluded during inverse folding. Leave blank for the native default.",
    )


def render_binding_site_filter(initial, *, key, disabled=False):
    return st.checkbox(
        "Filter by binding-site adherence", value=initial, key=key, disabled=disabled,
        help="Uses BoltzGen's native adherence filter. Requires selected binding-site residues.",
    )
