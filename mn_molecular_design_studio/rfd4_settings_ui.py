"""Settings controls shared by RFD4 design and folding forms."""
from __future__ import annotations

import json

import streamlit as st

from mn_molecular_design_studio.rfd4_proteina_input import (
    FOLDING_SAMPLING_DEFAULTS, MAX_MODEL_BATCH_SIZE, MAX_SEED, SAMPLING_EFFORTS, SAMPLING_RANGES, parse_task_options,
)

DEFAULT_FOLDING_RECYCLES = 5


def _retain_pill_choice(key, default, on_change=None, args=()):
    if st.session_state.get(key) is None:
        st.session_state[key] = st.session_state.get(key + "-last-choice", default)
    else:
        st.session_state[key + "-last-choice"] = st.session_state[key]
    if on_change is not None:
        on_change(*args)


def render_pills(label, choices, default, *, key, labels=None, help=None, on_change=None, args=()):
    if st.session_state.get(key) in choices:
        st.session_state[key + "-last-choice"] = st.session_state[key]
    return st.pills(
        label, choices, default=default, key=key, format_func=labels.get if labels else str,
        help=help, label_visibility="collapsed" if label == "File format" else "visible",
        on_change=_retain_pill_choice, args=(key, default, on_change, args),
    ) or default


def render_design_task(initial, labels, *, key):
    return render_pills("Design Task", list(labels), initial, key=key, labels=labels)


def render_input_method(initial, choices, *, key, label="Input method"):
    labels = {"guided": "Guided", "annotated_cif": "Annotated CIF", "condition_spec": "Condition File"}
    return render_pills(label, choices, initial if initial in choices else choices[0], key=key, labels=labels)


def render_condition_spec(initial, *, key=None, help_text=None):
    return st.text_area("Condition specification", value=initial, key=key, height=220, help=help_text)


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


def render_folding_recycles(initial=DEFAULT_FOLDING_RECYCLES, *, key, cuda=False, on_change=None, args=()):
    label = "OpenFold3 Recycles" if cuda else "Folding Recycles"
    return st.number_input(label, 1, 100, initial, key=key, on_change=on_change, args=args)


def render_seed(initial, *, key):
    return st.number_input("Random seed", min_value=0, max_value=MAX_SEED, value=initial,
                           placeholder="Automatic", key=key)


def render_gpu_batch_size(initial, *, key, folding):
    outputs = "predictions" if folding else "designs"
    return st.number_input(
        "RFD4 GPU Batch Size", 1, MAX_MODEL_BATCH_SIZE, int(initial), key=key,
        help=f"Number of {outputs} processed together inside one model run. Larger batches use more GPU memory.",
    )


def render_compile_model(initial, *, key):
    return st.checkbox("Compile Model", value=initial, key=key)


def render_sampling_effort(initial, *, key, on_change=None, args=()):
    return render_pills("Sampling Effort", SAMPLING_EFFORTS, initial, key=key, on_change=on_change, args=args)


def render_sampler_overrides(initial, *, key, suffix=""):
    settings = {}
    widget_names = {"backbone_noise": "bbnoise", "latent_noise": "latnoise"}
    for name, (default, minimum, maximum) in SAMPLING_RANGES.items():
        label = name.replace("_", " ").title().replace("Tsr", "TSR").replace(" K", " k")
        settings[name] = st.number_input(
            label, min_value=minimum, max_value=maximum, value=float(initial.get(name, default)),
            key=f"{key}-{widget_names.get(name, name)}{suffix}",
        )
    return settings


def render_deterministic(initial, *, key, on_change=None, args=()):
    return st.checkbox("Deterministic Sampling", value=initial, key=key, on_change=on_change, args=args)


def render_save_trajectory(initial, *, key, on_change=None, args=()):
    return st.checkbox("Save Trajectory", value=initial, key=key, on_change=on_change, args=args)


def render_folding_sampling(initial, *, key, cuda, suffix=""):
    settings = {
        "sampling_effort": render_sampling_effort(
            initial.get("sampling_effort", FOLDING_SAMPLING_DEFAULTS["sampling_effort"]), key=f"{key}-effort{suffix}",
        ),
        "deterministic": render_deterministic(initial.get("deterministic", False), key=f"{key}-deterministic{suffix}"),
    }
    settings.update(render_sampler_overrides(initial, key=key, suffix=suffix))
    if not cuda:
        settings["save_trajectory"] = render_save_trajectory(
            initial.get("save_trajectory", False), key=f"{key}-trajectory{suffix}",
        )
    return settings


def _update_json_option(json_key, option, widget_key):
    try:
        options = parse_task_options(st.session_state[json_key])
    except ValueError:
        return  # Keep a pending JSON edit intact so it can be corrected.
    options[option] = st.session_state[widget_key]
    st.session_state[json_key] = json.dumps(options, indent=2)


def render_design_run_options(options, *, key, cuda, suffix="", json_key=None):
    """Render common run controls and synchronize edits with the canvas JSON."""
    controls = {
        "sampling_effort": ("effort", render_sampling_effort, SAMPLING_EFFORTS),
        "deterministic": ("deterministic", render_deterministic, (False, True)),
    }
    if not cuda:
        controls["save_trajectory"] = ("trajectory", render_save_trajectory, (False, True))
    values = {}
    for option, (widget, render, allowed) in controls.items():
        initial = options.get(option, FOLDING_SAMPLING_DEFAULTS[option])
        if type(initial) is not type(allowed[0]) or initial not in allowed:
            st.error(f"Choose a supported value for the RFD4 option {option}.")
            return {}, False
        if json_key is None:
            values[option] = render(initial, key=f"{key}-{widget}{suffix}")
        else:
            # A manual change to the JSON initializes the control with the new value.
            widget_key = f"{key}-{option}-{allowed.index(initial)}"
            values[option] = render(initial, key=widget_key, on_change=_update_json_option,
                                    args=(json_key, option, widget_key))
    if json_key is not None and options.get("refold"):
        recycles = options.get("folding_recycles", DEFAULT_FOLDING_RECYCLES)
        if type(recycles) is not int or not 1 <= recycles <= 100:
            st.error("Folding recycles must be an integer from 1 to 100.")
            return {}, False
        widget_key = f"{key}-folding_recycles-{recycles}"
        values["folding_recycles"] = render_folding_recycles(
            recycles, key=widget_key, cuda=cuda, on_change=_update_json_option,
            args=(json_key, "folding_recycles", widget_key),
        )
    return values, True
