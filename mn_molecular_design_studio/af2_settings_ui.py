"""Prediction settings shared by the AlphaFold2 Initial Guess tile and step."""

import streamlit as st


def render_parameter_family(multimer, *, key):
    choices = {"multimer_v3": "AF2 Multimer v3", "ptm": "AF2 monomer (PTM)"}
    selection = st.selectbox(
        "AF2 parameter set", list(choices), index=0 if multimer else 1, format_func=choices.get, key=key,
        help="Multimer v3 is the usual setting for complexes. PTM uses the AF2 monomer parameter family.",
    )
    return selection == "multimer_v3"


def render_model_count(value, *, key):
    return st.number_input("Number of models *", min_value=1, max_value=5, value=int(value), step=1, key=key)


def render_optional_settings(initial, *, key, msa_key=None, max_recycles=20, max_depth=4096, depth_step=32):
    recycles = st.number_input(
        "Number of recycles", min_value=1, max_value=max_recycles,
        value=int(initial.get("num_recycles", 3)), step=1, key=key + "-num-recycles",
    )
    msa_col, depth_col = st.columns(2, gap="large")
    choices = {
        "reference_then_colabfold": "Reference folder, then ColabFold 1.6.1 opt",
        "single_sequence": "Single sequence (no MSA)",
    }
    msa_source = msa_col.selectbox(
        "Protein MSA source", list(choices), index=list(choices).index(initial["msa_source"]),
        format_func=choices.get, key=msa_key or key + "-msa-source",
        help="Exact-sequence reference MSAs are reused first. Missing alignments are generated and saved for later jobs.",
    )
    msa_depth = depth_col.number_input(
        "Maximum MSA rows per chain", min_value=1, max_value=max_depth,
        value=int(initial.get("msa_max_depth", 1024)), step=depth_step,
        key=key + "-msa-depth", disabled=msa_source == "single_sequence",
    )
    return {"num_recycles": recycles, "msa_source": msa_source, "msa_max_depth": msa_depth}
