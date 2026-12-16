"""Shared RFdiffusion3 length and sampling settings."""
from __future__ import annotations

import json
import math

import pandas as pd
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


def render_design_center(initial, *, key):
    value = st.text_input("Design center (optional [x,y,z])", initial, key=key).strip()
    if not value:
        return [], None
    try:
        coordinates = json.loads(value)
        if (isinstance(coordinates, list) and len(coordinates) == 3
                and all(type(item) in (float, int) and math.isfinite(item) for item in coordinates)):
            return coordinates, None
    except (ValueError, OverflowError):
        pass
    return [], "Design center must be three finite coordinates, e.g. [24,20,10]."


ENZYME_ATOMS = {"A108": ["ND2", "CG"], "A139": ["OG", "CB", "CA"],
                "A152": ["OH", "CZ"], "A156": ["NZ", "CE", "CD"]}

def render_structure_conditions(task, inventory, initial, *, key):
    from mn_molecular_design_studio.rfdiffusion3_input import CONDITIONS

    values = {}
    if task == "nucleic_acid_binder":
        chains = [chain for chain, details in inventory["chains"].items() if details["kind"] in {"dna", "rna"}]
        values["target_chains"] = st.multiselect(
            "DNA / RNA target chains", chains, default=[chain for chain in initial.get("target_chains", chains) if chain in chains],
            key=key + "-chains",
        )
        values["hotspots"] = st.text_input("Hotspot residues (optional)", value=initial.get("hotspots", ""),
                                           placeholder="A3,A7", key=key + "-hotspots")
    ligands = list(inventory["ligands"])
    if ligands:
        default = initial.get("ligands", ligands if task in {"enzyme", "ligand_binder"} else [])
        values["ligands"] = st.multiselect("Ligands to retain", ligands, default=[name for name in default if name in ligands],
                                          key=key + "-ligands")
    elif task == "ligand_binder":
        st.warning("Load a structure containing a small-molecule ligand.")
    if task == "enzyme":
        modes = ["atom", "residue"]
        mode = st.radio("Scaffolding mode", modes, index=modes.index(initial.get("scaffolding_mode", "atom")),
                        format_func=lambda value: "Atom-level motif" if value == "atom" else "Residue-level motif",
                        horizontal=True, key=key + "-mode")
        values["scaffolding_mode"] = mode
        if mode == "atom":
            residues = {label: row for label, row in inventory["residues"].items() if row["kind"] == "protein"}
            initial_atoms = initial.get("fixed_atoms") or ENZYME_ATOMS
            selected = st.multiselect("Catalytic motif residues", list(residues),
                                      default=[residue for residue in initial_atoms if residue in residues], key=key + "-motifs")
            fixed = {}
            for residue in selected:
                options = residues[residue]["atoms"]
                default = initial_atoms.get(residue, options)
                default = default.split(",") if isinstance(default, str) else default
                atoms = st.multiselect(f"Fixed atoms · {residue} ({residues[residue]['name']})", options,
                                       default=[atom for atom in default if atom in options], key=f"{key}-atoms-{residue}")
                fixed[residue] = ",".join(atoms)
            values["fixed_atoms"] = fixed
            values["unindex"] = st.text_input("Unindexed motif residues", initial.get("unindex", "all"), key=key + "-unindex",
                                              help="Use all or enter selected residue IDs.")
        else:
            st.caption("Alternate designed segment lengths with retained motif residues. Use residue numbers from the connected structure.")
            values["motif_contig"] = st.text_input(
                "Scaffold contig", initial.get("motif_contig", "20,A108,20,A139,20,A152,20,A156,20"), key=key + "-contig",
            )
    if values.get("ligands"):
        st.markdown("**Ligand atom conditions**")
        st.caption("Enter comma-separated atom names or ALL. Leave atoms empty for a Fixed condition to allow that ligand to diffuse.")
        table = pd.DataFrame([row for row in initial.get("atom_conditions") or [] if row.get("ligand") in values["ligands"]],
                             columns=["condition", "ligand", "atoms"])
        edited = st.data_editor(
            table, num_rows="dynamic", hide_index=True,
            column_config={
                "condition": st.column_config.SelectboxColumn("Condition", options=list(CONDITIONS), required=True),
                "ligand": st.column_config.SelectboxColumn("Ligand", options=values["ligands"], required=True),
                "atoms": st.column_config.TextColumn("Atom names"),
            }, key=key + "-conditions",
        )
        values["atom_conditions"] = edited.fillna("").to_dict("records")
    return values
