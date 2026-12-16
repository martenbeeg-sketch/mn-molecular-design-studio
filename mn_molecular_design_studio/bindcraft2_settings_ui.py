"""Settings controls shared by the standalone tools and their canvas steps."""
from __future__ import annotations

import math
import re

import streamlit as st

from mn_molecular_design_studio.engine.workflow_engine.workflows.bindcraft2 import (
    BC2_AMINO_ACIDS,
    BC2_BINDER_FORMATS,
    BC2_CONFORMATIONAL_OBJECTIVES,
    BC2_SCAFFOLD_FORMATS,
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


BINDCRAFT2_CONFORMATIONAL_OBJECTIVE_LABELS = {
    "none": "None",
    "induced_fit": "Induced Fit",
    "fold_switch": "Fold Switch",
}
BINDCRAFT2_CONFORMATIONAL_OBJECTIVE_HELP = {
    "none": "No extra objective; use the selected binder format's normal design objective.",
    "induced_fit": "The preset aims for 5 Å of interface movement between free and target-bound predictions.",
    "fold_switch": "The preset aims for a whole-fold change (TM-score ≤0.6) between free and target-bound predictions.",
}
BINDCRAFT2_PROPERTY_LABELS = {
    "humanize": "Humanize",
    "forced_targeting": "Forced Targeting",
    "termini_accessible": "Accessible Termini",
    "termini_together": "Termini Together",
    "disulfide_staple": "Disulfide Staple",
    "protease_stable": "Protease Stable",
    "mixed_topology": "Mixed Topology",
    "bigbang": "Big Bang Start",
    "initial_guess": "Initial Guess",
}
BINDCRAFT2_PROPERTY_HELP = {
    "humanize": "For therapeutic leads. Pushes the sequence toward human germline and away from MHC-II anchor motifs.",
    "forced_targeting": "Forces contact onto your hotspots. Needs hotspots set above, and a structured target.",
    "termini_accessible": "Keeps both chain ends pointing away from the target, so you can add tags or fusions.",
    "termini_together": "Brings the N and C ends close together, within about 10 angstroms.",
    "disulfide_staple": "Allows cysteine and requires at least one real disulfide in the design.",
    "protease_stable": "Selects against protease cleavage sites, exposed loops and exposed ends, so the binder is harder to cut.",
    "mixed_topology": "Pushes for beta sheet instead of an all-helical bundle. At most 50% helix, at least 20% sheet.",
    "bigbang": "Seeds the design from coordinates on hand. Only helps on large complexes, over about 600 residues.",
    "initial_guess": "Re-predicts each candidate from the pose it folded into. Helps on hard interfaces, but raises false positives.",
}
BINDCRAFT2_PROPERTY_ORDER = (
    "humanize",
    "forced_targeting",
    "termini_accessible",
    "termini_together",
    "disulfide_staple",
    "protease_stable",
    "mixed_topology",
    "bigbang",
    "initial_guess",
)
BINDCRAFT2_BASE_QUALITY_FILTERS = {
    "min_interface_iptm": 0.7,
    "min_complex_ptm": 0.55,
    "max_interface_ipae": 0.35,
    "min_unbound_binder_plddt": 0.8,
    "min_interface_residues": 7,
    "max_backbone_clashes": 0,
    "max_binder_rmsd": None,
    "min_plddt_screen": 0.6,
    "min_plddt_refine": 0.6,
    "min_plddt_anneal": 0.65,
    "min_plddt_harden": 0.65,
    "min_plddt_mutate": 0.6,
    "min_plddt_final": 0.7,
    "min_iptm_anneal": 0.5,
    "min_iptm_harden": 0.5,
    "min_iptm_mutate": 0.5,
    "max_interdomain_contact_final": None,
    "min_domain_separation_ratio_final": None,
    "min_scaffold_sequence_retained_final": None,
    "max_scaffold_framework_rmsd_final": None,
}
BINDCRAFT2_MODALITY_QUALITY_FILTERS = {
    "binder": {"min_unbound_binder_plddt": 0.7, "max_binder_rmsd": 3.5},
    "large_binder": {
        "min_unbound_binder_plddt": 0.6,
        "max_binder_rmsd": 3.5,
    },
    "peptide": {
        "min_complex_ptm": None,
        "max_interface_ipae": 0.33,
        "min_unbound_binder_plddt": None,
    },
    "cyclic_peptide": {
        "min_complex_ptm": None,
        "max_interface_ipae": 0.33,
        "min_unbound_binder_plddt": None,
    },
    "homo_oligomer": {"min_unbound_binder_plddt": 0.7, "max_binder_rmsd": 3.5},
    "multidomain": {
        "min_complex_ptm": 0.4,
        "max_interface_ipae": 0.45,
        "min_unbound_binder_plddt": 0.7,
        "min_plddt_final": 0.75,
        "max_interdomain_contact_final": 0.05,
        "min_domain_separation_ratio_final": 1.0,
    },
    "VHH": {
        "min_unbound_binder_plddt": 0.7,
        "min_scaffold_sequence_retained_final": 1.0,
    },
    "ARP": {
        "min_unbound_binder_plddt": 0.7,
        "min_scaffold_sequence_retained_final": 1.0,
        "max_scaffold_framework_rmsd_final": 3.0,
    },
    "scFv": {
        "min_unbound_binder_plddt": 0.7,
        "min_scaffold_sequence_retained_final": 1.0,
        "max_scaffold_framework_rmsd_final": 3.0,
    },
    "Fab": {
        "min_unbound_binder_plddt": 0.7,
        "min_scaffold_sequence_retained_final": 1.0,
        "max_scaffold_framework_rmsd_final": 3.0,
    },
}


def _bindcraft2_quality_filter_defaults(modality: str) -> dict[str, float | int | None]:
    defaults = dict(BINDCRAFT2_BASE_QUALITY_FILTERS)
    defaults.update(BINDCRAFT2_MODALITY_QUALITY_FILTERS.get(modality, {}))
    return defaults


def _parse_amino_acid_bias(text: str) -> dict[str, float]:
    bias: dict[str, float] = {}
    for part in re.split(r"[,;\n]+", text.strip()):
        if not part.strip():
            continue
        amino_acid, separator, raw_weight = part.partition(":")
        if not separator or len(amino_acid.strip()) != 1:
            raise ValueError("Write amino-acid biases as one-letter codes and weights, e.g. W:0.4, F:0.8.")
        code = amino_acid.strip().upper()
        try:
            weight = float(raw_weight.strip())
        except ValueError as exc:
            raise ValueError(f"Bias for {code} must be a number, for example {code}:0.8.") from exc
        if code not in BC2_AMINO_ACIDS or not math.isfinite(weight) or weight < 0:
            raise ValueError(f"Bias for {code} must use a standard amino acid and a finite nonnegative weight.")
        if code in bias:
            raise ValueError(f"Amino-acid bias for {code} is listed more than once.")
        bias[code] = weight
    return bias




def render_quality_filters(initial, modality, conformational_objective, *, key):
    quality_filter_defaults = _bindcraft2_quality_filter_defaults(modality)
    if conformational_objective in BC2_CONFORMATIONAL_OBJECTIVES:
        quality_filter_defaults["max_binder_rmsd"] = None
    names = {
        "i_pTM": "min_interface_iptm", "pTM": "min_complex_ptm", "i_pAE": "max_interface_ipae",
        "Unbound_Binder_pLDDT": "min_unbound_binder_plddt", "Interface_Residues": "min_interface_residues",
        "Backbone_Clashes": "max_backbone_clashes", "Binder_RMSD": "max_binder_rmsd",
    }
    for name in quality_filter_defaults.keys() & initial.keys():
        quality_filter_defaults[name] = initial[name]
    for metric, threshold in initial.get("filters", {}).items():
        if metric in names and isinstance(threshold, dict) and "threshold" in threshold:
            quality_filter_defaults[names[metric]] = threshold["threshold"]
    max_interdomain_contact_final = quality_filter_defaults["max_interdomain_contact_final"]
    min_domain_separation_ratio_final = quality_filter_defaults["min_domain_separation_ratio_final"]
    min_scaffold_sequence_retained_final = quality_filter_defaults["min_scaffold_sequence_retained_final"]
    max_scaffold_framework_rmsd_final = quality_filter_defaults["max_scaffold_framework_rmsd_final"]
    st.markdown("**Candidate quality filters**")
    filter_cols = st.columns(3)
    with filter_cols[0]:
        min_interface_iptm = st.number_input("Min interface i_pTM", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_interface_iptm"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-interface-iptm")
        min_complex_ptm = st.number_input("Min complex pTM", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_complex_ptm"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-complex-ptm", placeholder="Disabled for this modality", help="Minimum confidence for the full target-binder complex. The upstream peptide presets disable this filter.")
        min_interface_residues = st.number_input("Min interface residues", min_value=0, max_value=500, value=quality_filter_defaults["min_interface_residues"], step=1, key=f"{key}-{modality}-min-interface-residues")
    with filter_cols[1]:
        max_interface_ipae = st.number_input("Max interface i_pAE", min_value=0.0, max_value=1.0, value=quality_filter_defaults["max_interface_ipae"], step=0.05, format="%.2f", key=f"{key}-{modality}-max-interface-ipae")
        min_unbound_binder_plddt = st.number_input("Min unbound binder pLDDT", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_unbound_binder_plddt"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-unbound-plddt", placeholder="Disabled for this modality", help="Confidence of the binder on its own. The upstream peptide presets disable this filter.")
        max_backbone_clashes = st.number_input("Max backbone clashes", min_value=0, max_value=10000, value=quality_filter_defaults["max_backbone_clashes"], step=1, key=f"{key}-{modality}-max-backbone-clashes", help="The shared BindCraft2 default is zero backbone clashes.")
    with filter_cols[2]:
        max_binder_rmsd = st.number_input(
            "Max binder RMSD",
            min_value=0.0,
            max_value=100.0,
            value=quality_filter_defaults["max_binder_rmsd"],
            step=0.1,
            format="%.1f",
            key=f"{key}-{modality}-{conformational_objective}-max-binder-rmsd",
            placeholder="No limit",
            help=(
                "The conformational objective presets disable this filter by default. "
                "Without an objective, binder, large-binder, and homo-oligomer presets default to 3.5 Å. Clear to disable."
            ),
        )

    with st.expander("Stage confidence filters", expanded=False):
        plddt_cols = st.columns(3)
        with plddt_cols[0]:
            min_plddt_screen = st.number_input("Min pLDDT · screen", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_plddt_screen"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-plddt-screen")
            min_plddt_refine = st.number_input("Min pLDDT · refine", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_plddt_refine"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-plddt-refine")
        with plddt_cols[1]:
            min_plddt_anneal = st.number_input("Min pLDDT · anneal", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_plddt_anneal"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-plddt-anneal")
            min_plddt_harden = st.number_input("Min pLDDT · harden", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_plddt_harden"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-plddt-harden")
        with plddt_cols[2]:
            min_plddt_mutate = st.number_input("Min pLDDT · mutate", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_plddt_mutate"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-plddt-mutate")
            min_plddt_final = st.number_input("Min pLDDT · final", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_plddt_final"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-plddt-final")
        iptm_cols = st.columns(3)
        with iptm_cols[0]:
            min_iptm_anneal = st.number_input("Min i_pTM · anneal", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_iptm_anneal"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-iptm-anneal")
        with iptm_cols[1]:
            min_iptm_harden = st.number_input("Min i_pTM · harden", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_iptm_harden"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-iptm-harden")
        with iptm_cols[2]:
            min_iptm_mutate = st.number_input("Min i_pTM · mutate", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_iptm_mutate"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-iptm-mutate")

    if modality == "multidomain":
        st.markdown("**Multidomain filters**")
        domain_filter_cols = st.columns(2)
        with domain_filter_cols[0]:
            max_interdomain_contact_final = st.number_input("Max interdomain contacts", min_value=0.0, max_value=1.0, value=quality_filter_defaults["max_interdomain_contact_final"], step=0.01, format="%.2f", key=f"{key}-{modality}-max-interdomain-contact", placeholder="No limit", help="Maximum fraction of contacts between binder domains. Clear to disable.")
        with domain_filter_cols[1]:
            min_domain_separation_ratio_final = st.number_input("Min domain separation ratio", min_value=0.0, max_value=10.0, value=quality_filter_defaults["min_domain_separation_ratio_final"], step=0.1, format="%.1f", key=f"{key}-{modality}-min-domain-separation", placeholder="No limit", help="Minimum separation between the designed binder domains. Clear to disable.")
    elif modality in {"VHH", "ARP", "scFv", "Fab"}:
        st.markdown("**Scaffold filters**")
        scaffold_filter_cols = st.columns(2)
        with scaffold_filter_cols[0]:
            min_scaffold_sequence_retained_final = st.number_input("Min scaffold sequence retained", min_value=0.0, max_value=1.0, value=quality_filter_defaults["min_scaffold_sequence_retained_final"], step=0.05, format="%.2f", key=f"{key}-{modality}-min-scaffold-sequence-retained", placeholder="No limit", help="Minimum fraction of the scaffold sequence retained in the designed binder. Clear to disable.")
        with scaffold_filter_cols[1]:
            max_scaffold_framework_rmsd_final = st.number_input("Max scaffold framework RMSD", min_value=0.0, max_value=20.0, value=quality_filter_defaults["max_scaffold_framework_rmsd_final"], step=0.1, format="%.1f", key=f"{key}-{modality}-max-scaffold-framework-rmsd", placeholder="No limit", help="Maximum structural deviation of the scaffold framework.")

    quality_filters = {
        "filters": {
            "i_pTM": {"threshold": float(min_interface_iptm), "higher": True},
            "pTM": {"threshold": float(min_complex_ptm) if min_complex_ptm is not None else None, "higher": True},
            "i_pAE": {"threshold": float(max_interface_ipae), "higher": False},
            "Unbound_Binder_pLDDT": {
                "threshold": float(min_unbound_binder_plddt) if min_unbound_binder_plddt is not None else None,
                "higher": True,
            },
            "Interface_Residues": {"threshold": int(min_interface_residues), "higher": True},
            "Backbone_Clashes": {"threshold": int(max_backbone_clashes), "higher": False},
            "Binder_RMSD": {
                "threshold": float(max_binder_rmsd) if max_binder_rmsd is not None else None,
                "higher": False,
            },
        },
        "min_plddt_screen": float(min_plddt_screen),
        "min_plddt_refine": float(min_plddt_refine),
        "min_plddt_anneal": float(min_plddt_anneal),
        "min_plddt_harden": float(min_plddt_harden),
        "min_plddt_mutate": float(min_plddt_mutate),
        "min_plddt_final": float(min_plddt_final),
        "min_iptm_anneal": float(min_iptm_anneal),
        "min_iptm_harden": float(min_iptm_harden),
        "min_iptm_mutate": float(min_iptm_mutate),
        "max_interdomain_contact_final": (
            float(max_interdomain_contact_final)
            if max_interdomain_contact_final is not None
            else None
        ),
        "min_domain_separation_ratio_final": (
            float(min_domain_separation_ratio_final)
            if min_domain_separation_ratio_final is not None
            else None
        ),
        "min_scaffold_sequence_retained_final": (
            float(min_scaffold_sequence_retained_final)
            if min_scaffold_sequence_retained_final is not None
            else None
        ),
        "max_scaffold_framework_rmsd_final": (
            float(max_scaffold_framework_rmsd_final)
            if max_scaffold_framework_rmsd_final is not None
            else None
        ),
    }

    return quality_filters


def render_design_options(initial, modality, *, key):
    st.markdown("**Design options**")
    properties = [
        prop for prop in BINDCRAFT2_PROPERTY_ORDER
        if st.checkbox(
            BINDCRAFT2_PROPERTY_LABELS[prop], value=prop in initial.get("design_properties", []),
            key=f"{key}-design-property-{prop}", help=BINDCRAFT2_PROPERTY_HELP[prop],
            disabled=prop == "mixed_topology" and modality in BC2_SCAFFOLD_FORMATS,
        ) and (prop != "mixed_topology" or modality not in BC2_SCAFFOLD_FORMATS)
    ]
    st.markdown("**Sequence composition**")
    excluded = st.multiselect(
        "Exclude amino acids", list(BC2_AMINO_ACIDS), default=initial.get("excluded_amino_acids", []),
        key=key + "-excluded-amino-acids",
        help="Selected amino acids will not be used in the designed binder.",
    )
    bias_text = st.text_input(
        "Amino acid bias", value=", ".join(f"{code}:{weight}" for code, weight in initial.get("amino_acid_bias", {}).items()),
        placeholder="W:0.4, F:0.8", key=key + "-amino-acid-bias",
        help="Use 1.0 for a neutral weight. Lower values reduce use and higher values increase use.",
    )
    try:
        bias = _parse_amino_acid_bias(bias_text)
    except ValueError as exc:
        return properties, excluded, {}, str(exc)
    return properties, excluded, bias, ""


def render_binder_copies(initial, *, key):
    return st.number_input("Binder copies", 1, 24, initial, key=key + "-binder-copies",
                           help="Number of binder copies in the oligomer.")


def render_number_of_domains(initial, *, key):
    return st.number_input("Number of domains", 2, 12, initial, key=key + "-number-of-domains",
                           help="Each domain needs at least 50 residues.")


def render_objective(initial, modality, *, key, second_target=False, single_target_state=True):
    choices = ["none"]
    if single_target_state and not second_target:
        choices.append("induced_fit")
        if modality not in BC2_SCAFFOLD_FORMATS:
            choices.append("fold_switch")
    widget_key = key + "-conformational-objective"
    if st.session_state.get(widget_key) not in choices:
        st.session_state.pop(widget_key, None)
    value = st.selectbox(
        "Optional conformational objective", choices,
        index=choices.index(initial) if initial in choices else 0,
        format_func=BINDCRAFT2_CONFORMATIONAL_OBJECTIVE_LABELS.get, key=widget_key,
    )
    st.caption(BINDCRAFT2_CONFORMATIONAL_OBJECTIVE_HELP[value])
    return value
