"""Tamarind-inspired input page for Biohub ESMFold2 binder design."""
from __future__ import annotations

import re

import streamlit as st

from mn_molecular_design_studio.studio_layout import render_tool_header

from mn_molecular_design_studio.esmfold2_binder_frameworks import (
    get_vhh_framework,
    vhh_framework_choices,
)


PD_L1_EXAMPLE = (
    "AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSSYRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA"
)
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
FRAMEWORKS = {
    "Trastuzumab framework": "trastuzumab_framework_vhvl",
    "Atezolizumab framework": "atezolizumab_framework_vhvl",
    "Ocankitug framework": "ocankitug_framework_vhvl",
}
VHH_FRAMEWORKS = vhh_framework_choices()
VHH_FRAMEWORK_OPTIONS = {
    str(record["display_name"]): str(record["id"])
    for record in VHH_FRAMEWORKS
}
BINDER_TYPES = {"Miniprotein": "miniprotein", "Antibody (scFv)": "scfv", "Nanobody (VHH)": "vhh"}


def render_binder_type(value, *, key, label_visibility="visible"):
    default = next((label for label, kind in BINDER_TYPES.items() if kind == value), "Miniprotein")
    choice = st.pills("Binder type", list(BINDER_TYPES), default=default, selection_mode="single",
                      key=key, label_visibility=label_visibility) or "Miniprotein"
    return BINDER_TYPES[choice]


def render_design_count(value, *, key):
    return st.number_input("Number of designs", min_value=1, max_value=128, value=int(value), step=1, key=key)


def render_sampling_options(values, *, key, step_bounds=(10, 300), step_size=10):
    steps, seed = st.columns(2)
    minimum, maximum = step_bounds
    return {
        "optimization_steps": steps.number_input(
            "Optimization steps", min_value=minimum, max_value=maximum,
            value=int(values.get("optimization_steps", 150)), step=step_size,
            key=key + "-optimization-steps",
        ),
        "seed": seed.number_input(
            "Random seed (0 = random)", min_value=0, max_value=2_147_483_647,
            value=int(values.get("seed", 0)), step=1, key=key + "-seed",
        ),
    }


def _sequence_from_text(text: str) -> str:
    sequence = "".join(
        line.strip() for line in text.splitlines() if line.strip() and not line.lstrip().startswith(">")
    ).upper()
    sequence = re.sub(r"\s+", "", sequence)
    if not sequence:
        raise ValueError("Enter a target protein sequence.")
    invalid = sorted(set(sequence) - STANDARD_AA)
    if invalid:
        raise ValueError(f"Target sequence contains unsupported characters: {', '.join(invalid)}")
    return sequence


def _template_from_text(text: str) -> str:
    template = re.sub(r"\s+", "", text).upper()
    if not template:
        raise ValueError("Paste a VHH framework template and mark its three CDRs with #.")
    if len(re.findall(r"#+", template)) != 3:
        raise ValueError("Mark exactly three CDR runs with #. Keep framework residues as amino-acid letters.")
    invalid = sorted(set(template) - STANDARD_AA - {"#"})
    if invalid:
        raise ValueError(f"VHH template contains unsupported characters: {', '.join(invalid)}")
    return template


def render_binder_shape(binder_type, initial, *, key, show_framework_summary=False):
    if binder_type == "miniprotein":
        length = st.number_input("Binder length", min_value=40, max_value=200,
                                 value=int(initial.get("binder_length", 80)), step=1, key=key + "-binder-length")
        return {"binder_length": length}, ""

    if binder_type == "scfv":
        label, suffix, frameworks = "Antibody framework", "-scfv-framework", FRAMEWORKS
    else:
        label, suffix = "VHH framework", "-vhh-framework"
        frameworks = {**VHH_FRAMEWORK_OPTIONS, "Custom masked template": "custom"}
    current = initial.get("binder_framework")
    selected_index = next((index for index, value in enumerate(frameworks.values()) if value == current), 0)
    choice = st.selectbox(label, list(frameworks), index=selected_index, key=key + suffix)
    framework = frameworks[choice]
    settings = {"binder_framework": framework}
    if framework == "custom":
        template = st.text_area(
            "VHH framework template", value=str(initial.get("binder_template") or ""),
            key=key + "-vhh-template", height=120,
            placeholder="Paste a single-domain VHH sequence and replace its three CDRs with #…",
            help="Mark exactly the three CDR runs to redesign with # characters. Keep framework residues as amino-acid letters.",
        )
        try:
            settings["binder_template"] = _template_from_text(template)
        except ValueError as exc:
            return {**settings, "binder_template": template}, str(exc)
    elif show_framework_summary and binder_type == "vhh":
        record = get_vhh_framework(framework)
        cdr_summary = ", ".join(
            f"{name.upper()}: {bounds['min']}–{bounds['max']} aa"
            for name, bounds in record["cdr_lengths"].items()
        )
        st.caption(f"{record['source_target']} framework · variable CDR lengths: {cdr_summary}.")
    return settings, ""


def render_setup(schema: dict, *, project_selector, submit) -> None:
    with st.container(key="esm2bd-surface"):
        _render_setup_content(schema, project_selector=project_selector, submit=submit)


def _render_setup_content(schema: dict, *, project_selector, submit) -> None:
    if st.button("← Back to All tools", key="esm2bd-back"):
        st.session_state["page"] = "All tools"
        st.session_state.pop("selected_workflow", None)
        st.rerun()

    render_tool_header(
        "ESMFold2 Binder Design",
        "Design protein binders against a target sequence with gradient-guided ESMFold2 optimization.",
    )
    with st.expander("About this workflow", expanded=False):
        st.write("The Biohub method optimizes binder sequences using ESMFold2 structure and interface predictions with ESMC sequence regularization. It runs from sequence alone; no target PDB or MSA is required.")
        st.markdown("[Tamarind workflow reference](https://app.tamarind.bio/tools/esmfold2-binder-design) · [Biohub ESM source](https://github.com/Biohub/esm/tree/main/cookbook/tutorials)")
        st.caption("This tile uses the installed Biohub ESMFold2 experimental fast checkpoint. The upstream protocol provides miniprotein and scFv prompts; the VHH presets come from the local ESMFold2 pipeline framework panel and are passed as masked sequence prompts.")

    job_col, project_col = st.columns([1.1, 1.5])
    with job_col:
        job_name = st.text_input("Job name", "esmfold2-binder-design", key="esm2bd-job-name").strip()
    with project_col:
        project_id = project_selector("esmfold2-binder-design")

    st.markdown("**EXAMPLES**")
    if st.button("PD-L1 target sequence", icon=":material/science:", key="esm2bd-example-pdl1"):
        st.session_state["esm2bd-target-sequence"] = PD_L1_EXAMPLE
        st.session_state["esm2bd-hotspots"] = ""
        st.rerun()

    binder_type = render_binder_type("miniprotein", key="esm2bd-binder-type", label_visibility="collapsed")
    st.caption({
        "miniprotein": "Design a de novo miniprotein binder with a fixed sequence length.",
        "scfv": "Design the six CDR loops on a single-chain VH–VL antibody framework.",
        "vhh": "Design the three CDR loops on a single-domain VHH framework. Framework residues stay fixed.",
    }[binder_type])

    with st.container(key="esm2bd-input-card", border=True):
        st.markdown("**Target sequence**")
        st.session_state.setdefault("esm2bd-target-sequence", "")
        target_text = st.text_area(
            "Target protein sequence",
            key="esm2bd-target-sequence",
            height=150,
            placeholder="Paste a protein sequence or a single-record FASTA here…",
            help="Only the 20 standard amino acids are supported. FASTA headers and line breaks are ignored.",
        )
        target_sequence = ""
        input_error = ""
        try:
            target_sequence = _sequence_from_text(target_text)
            st.caption(f"{len(target_sequence)} target residues")
        except ValueError as exc:
            input_error = str(exc)
        hotspots = st.text_input(
            "Target hotspot residues (optional)",
            key="esm2bd-hotspots",
            placeholder="For example, 28, 45",
            help="Enter 1-based positions in the sequence. The residue letter is inferred and checked automatically.",
        )

        shape = {"binder_length": 80, "binder_framework": "", "binder_template": ""}
        settings, shape_error = render_binder_shape(binder_type, shape, key="esm2bd", show_framework_summary=True)
        shape.update(settings)
        input_error = input_error or shape_error

    with st.container(key="esm2bd-sampling-card", border=True):
        st.markdown("**Design sampling**")
        num_designs = render_design_count(1, key="esm2bd-num-designs")

    with st.expander("Optional settings"):
        sampling = render_sampling_options({}, key="esm2bd")
    prioritize = st.checkbox("Prioritize in scheduler queue", key="esm2bd-prioritize")

    if input_error:
        st.error(input_error)
    can_submit = bool(project_id and target_sequence and not input_error)
    if st.button("Submit", type="primary", use_container_width=True, disabled=not can_submit, key="esm2bd-submit"):
        parameters = {
            "target_sequence": target_sequence,
            "binder_type": binder_type,
            "hotspots": hotspots,
            **shape,
            "num_designs": num_designs,
            "campaign_name": job_name or "esmfold2-binder-design",
            **sampling,
        }
        submit(
            schema,
            "design.esmfold2_binder",
            parameters,
            project_id,
            {"prioritize": prioritize},
            "ESMFold2 Binder Design",
        )
    elif not project_id:
        st.caption("Select a project to submit.")
