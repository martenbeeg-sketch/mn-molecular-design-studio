"""Resolve alternate atom positions by author site before saving or running repairs."""
from __future__ import annotations

from collections import defaultdict
from math import isfinite

import streamlit as st

from mn_molecular_design_studio.molecule_imports import read_coordinate_structure
from mn_molecular_design_studio.molecular_preparation import site_id


def alternate_sites(content, filename):
    """Mean occupancy of labelled atoms. Shared atoms do not vote for a conformer."""
    model = next(read_coordinate_structure(content, filename).get_models())
    sites = {}
    for chain in model:
        for residue in chain:
            if not residue.is_disordered():
                continue
            variants = residue.disordered_get_list() if residue.is_disordered() == 2 else [residue]
            observations = defaultdict(list)
            for variant in variants:
                for atom in variant.get_unpacked_list():
                    if label := atom.altloc.strip():
                        value = atom.occupancy
                        observations[label].append(value if value is not None and isfinite(value) else 0)
            if observations:
                key = site_id(residue)
                names = "/".join(variant.resname for variant in variants)
                title = f"{key[0]} · {names} {key[2]}{key[3]}"
                sites[key] = (title, {label: sum(values) / len(values)
                                      for label, values in sorted(observations.items())})
    return sites


def resolve_choices(sites, policy, overrides):
    """Resolve labels independently. A site may use a different set of letters."""
    choices = {}
    for key, (_, occupancies) in sites.items():
        if key in overrides:
            label = overrides[key]
            if label not in occupancies:
                raise ValueError("Select an available conformation for this residue.")
        elif policy == "Keep all":
            continue
        else:
            label = policy if policy in occupancies else max(occupancies, key=occupancies.get)
        choices[key] = label
    return choices


@st.cache_data(scope="session", max_entries=4, show_spinner=False)
def _sites(content, filename):
    return alternate_sites(content, filename)


def conformation_controls(content, filename, key):
    sites = _sites(content, filename)
    if not sites:
        return {}, []
    labels = sorted({label for _, occupancies in sites.values() for label in occupancies})
    st.markdown(f"**Alternative conformations** · {len(sites)} sites")
    policy = st.selectbox("Positions to keep", ["Keep all", "Highest occupancy", *labels],
                          format_func=lambda label: f"Prefer {label}" if label in labels else label,
                          key=key + "-alt-policy")
    if policy == "Keep all":
        st.caption("Keep every position in the saved trim. Repair tools may choose one. "
                   "Choose a single position per site to control which coordinates they use.")
    else:
        st.caption("Each site keeps one position and its shared atoms. "
                   "Missing choices use the highest mean occupancy. Ties use the first label.")
    overrides = {}
    with st.expander("Choose individual sites"):
        individual = st.multiselect("Sites to customize", list(sites), format_func=lambda site: sites[site][0],
                                    placeholder="Search by chain, residue or number", key=key + "-alt-sites")
        defaults = resolve_choices(sites, policy, {})
        for site in individual:
            title, values = sites[site]
            options = list(values)
            initial = defaults.get(site, max(values, key=values.get))
            overrides[site] = st.radio(title, options, index=options.index(initial), horizontal=True,
                format_func=lambda label, values=values: f"{label} · {values[label]:.0%}",
                key=f"{key}-alt-{site}")
    choices = resolve_choices(sites, policy, overrides)
    selected = [{"site": sites[site][0], "label": label, "occupancy": sites[site][1][label]}
                for site, label in choices.items()]
    if selected:
        with st.expander(f"Review {len(selected)} selected positions"):
            st.dataframe([{"Site": row["site"], "Position": row["label"],
                           "Mean occupancy": f"{row['occupancy']:.0%}"} for row in selected],
                         hide_index=True, height="content" if len(selected) < 6 else 200)
    return choices, selected
