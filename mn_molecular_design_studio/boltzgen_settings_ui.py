"""Settings widgets shared by BoltzGen tiles and canvas nodes."""
from __future__ import annotations

import math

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
DESIGN_COUNT_DEFAULT = 10
DESIGN_COUNT_MAX = 500_000
PROTEIN_LENGTH_DEFAULT = "60-180"
NATIVE_YAML = (
    "entities:\n  - protein:\n      id: {{DESIGN_CHAIN}}\n      sequence: 60..180\n"
    "  - file:\n      path: {{TARGET_FILE}}\n      include:\n        - chain:\n"
    "            id: {{TARGET_CHAIN}}\n{{BINDING_TYPES}}      structure_groups: all\n"
)


def render_additional_filters(initial, *, key):
    st.markdown("#### Additional filters")
    rows_key = key + "-additional-filter-rows"
    next_key = rows_key + "-next"
    if rows_key not in st.session_state:
        rows = list(enumerate(initial or [""]))
        st.session_state[rows_key] = [row for row, _ in rows]
        st.session_state[next_key] = len(rows)
        for row, value in rows:
            st.session_state[f"{key}-additional-filter-{row}"] = value
    elif next_key not in st.session_state:
        st.session_state[next_key] = max(st.session_state[rows_key], default=-1) + 1

    def remove(row):
        st.session_state[rows_key] = [item for item in st.session_state[rows_key] if item != row]
        st.session_state.pop(f"{key}-additional-filter-{row}", None)

    def add():
        row = st.session_state[next_key]
        st.session_state[rows_key] = [*st.session_state[rows_key], row]
        st.session_state[next_key] += 1

    values = []
    for number, row in enumerate(st.session_state[rows_key], start=1):
        field, action = st.columns([6, 1], vertical_alignment="bottom")
        value = field.text_input(f"Filter {number}", key=f"{key}-additional-filter-{row}",
                                 placeholder="For example, design_ipsae_min>0.5",
                                 help="BoltzGen syntax: metric>threshold or metric<threshold. Every filter must pass.").strip()
        if value:
            values.append(value)
        if len(st.session_state[rows_key]) > 1:
            action.button("Remove", key=f"{key}-remove-filter-{row}", on_click=remove, args=(row,))
    st.button("+ Add filter", key=key + "-add-filter", on_click=add)
    return values


def render_peptide_length(initial, *, key):
    try:
        minimum, _, maximum = initial.partition("..")
        lower, upper = int(minimum), int(maximum or minimum)
    except ValueError:
        return st.text_input("Peptide length or sequence", value=initial, key=key + "-sequence"), None
    lower, upper = render_length_bounds(lower, upper, label="peptide length", keys=(key + "-min", key + "-max"),
                                       upper_limit=max(2000, lower, upper))
    return f"{lower}..{upper}", "Maximum peptide length must be at least the minimum peptide length." if lower > upper else None


def render_ligand(initial, *, key):
    kinds = ("ccd", "smiles")
    preferred = initial.get("ligand_type", "ccd")
    kind = st.radio("Ligand input", kinds, index=kinds.index(preferred), horizontal=True, key=key + "-type",
                    format_func=lambda value: "CCD code" if value == "ccd" else "SMILES")
    default = initial.get("ligand_value", "TSA") if preferred == kind else ""
    value = st.text_input("CCD code" if kind == "ccd" else "SMILES string", value=default, key=f"{key}-{kind}")
    return {"ligand_type": kind, "ligand_value": value.strip()}


def render_task(initial, *, key, allowed=None):
    labels = _TASK_LABELS if allowed is None else {task: _TASK_LABELS[task] for task in allowed}
    return render_design_task(labels, initial, key=key)


def render_protein_length(initial, *, key, upper_limit=2000):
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
        minimum, maximum, label="binder length", keys=(key + "-min", key + "-max"),
        upper_limit=max(upper_limit, maximum) if upper_limit else None,
    )
    value = initial if (lower, upper) == (minimum, maximum) else f"{lower}-{upper}"
    return value, "Maximum binder length must be at least the minimum binder length." if lower > upper else None


def render_scaffold(initial, *, key):
    return st.selectbox("Bundled BoltzGen scaffold", _SCAFFOLDS, format_func=str.upper,
                        index=_SCAFFOLDS.index(initial) if initial in _SCAFFOLDS else None, key=key)


def render_design_count(initial, *, key, maximum):
    return st.number_input("Number of designs", 1, maximum, int(initial), key=key)


def render_mimosa_cutoff(initial=8.0, *, key):
    value = float(initial)
    return st.number_input("Source interface contact cutoff (Å)", min_value=min(1.0, value),
                           max_value=max(20.0, value), value=value, step=0.5, key=key,
                           help="List source partner residues with a heavy atom within this distance of the other chain.")


def render_mimosa_loop(initial="CDR3", *, key):
    labels = {"CDR1": "CDR1", "CDR2": "CDR2", "CDR3": "CDR3", "all_cdrs": "All three CDRs · scattered motifs"}
    labels.setdefault(initial, initial)
    return st.selectbox("Generated VHH region(s) to guide", list(labels), index=list(labels).index(initial),
                        format_func=labels.get, key=key)


def render_mimosa_condition(initial=None, *, key):
    from mn_molecular_design_studio.tool_settings import initial_settings

    options = {
        "geometry_only": "Geometry-only · steer motif geometry and redesign its sequence",
        "sequence_fixed": "Sequence-fixed · steer geometry and keep placed motif identities",
        "unconstrained": "Unconstrained · baseline BoltzGen without MIMOSA guidance",
    }
    default = initial_settings("design.boltzgen_mimosa")["mimosa_condition"]
    st.session_state.setdefault(key, initial if initial in options else default)
    return st.selectbox("Condition", list(options), format_func=options.get, key=key)


def render_sampling_steps(initial, *, key, maximum=1000):
    return st.number_input("Sampling steps", 1, max(maximum, int(initial)) if maximum else None, int(initial), key=key,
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


def render_yaml(initial, *, key):
    protocols = ["protein-anything", "peptide-anything", "protein-small_molecule", "nanobody-anything"]
    return {
        "yaml_protocol": st.selectbox("Protocol", protocols, index=protocols.index(initial["yaml_protocol"]),
                                      key=key + "-yaml-protocol"),
        "design_yaml": st.text_area(
            "Design specification", value=initial["design_yaml"] or NATIVE_YAML,
            height=220, key=key + "-design-yaml",
            help="TARGET_FILE, TARGET_CHAIN, DESIGN_CHAIN, and BINDING_TYPES are replaced from the selected inputs.",
        ),
    }


def filter_settings_error(values):
    omitted = values.get("omit_amino_acids", "")
    if omitted and (set(omitted) - set("ACDEFGHIKLMNPQRSTVWY") or len(set(omitted)) != len(omitted) or len(omitted) == 20):
        return "Omit amino acids must use unique standard codes and leave at least one amino acid available."
    for expression in values.get("additional_filters", []):
        operator = ">" if ">" in expression else "<"
        name, _, threshold = expression.partition(operator)
        try:
            valid = bool(name.strip()) and math.isfinite(float(threshold))
        except ValueError:
            valid = False
        if not valid:
            return f"Invalid BoltzGen filter {expression!r}. Use metric>threshold or metric<threshold."
    return None
