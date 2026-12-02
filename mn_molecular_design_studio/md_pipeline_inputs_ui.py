"""Molecular inputs and Amber settings for MD steps on the pipeline canvas."""

import hashlib

import streamlit as st

from mn_molecular_design_studio.dataset_structure_input import select_dataset_files
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
from mn_molecular_design_studio.engine.workflow_engine.workflows import ligand_tools
from mn_molecular_design_studio.md_settings import (
    AMBER_ENGINES, AMBER_PROTEIN_FORCE_FIELDS, LIGAND_CHARGES, OPENMM_PREPARATION_PROTOCOLS, SOLVENT_BOXES, WATER_MODELS,
)

MOLECULAR_INPUT_FIELDS = {"complex_pdb", "ligand_sdf", "ligand_key"}


def bound_ligand_label(residue):
    insertion = "" if residue["icode"] == "_" else residue["icode"]
    return (f"{residue['resname']} · chain {residue['chain']} · residue {residue['resseq']}{insertion} "
            f"· {residue['heavy_atom_count']} heavy atoms")


def render_openmm_protocol(value, *, key):
    choices = list(OPENMM_PREPARATION_PROTOCOLS)
    protocol = st.selectbox(
        "Preparation protocol", choices, index=choices.index(value) if value in choices else 0,
        format_func=OPENMM_PREPARATION_PROTOCOLS.get, key=key, persist_state="session",
        help="Choose the equilibration preset OpenMM runs before production.",
    )
    if st.toggle("Show protocol stages", key=f"{key}-details", persist_state="session"):
        if protocol == "roe_brooks_2020":
            # The bundled OpenMM runner uses its dedicated Roe–Brooks sequence here.
            st.markdown("""
| Stage | Length | Positional restraints (kcal/mol/Å²) |
|---|---|---|
| 1 · Minimize | Up to 1,000 L-BFGS iterations | 5 on protein and ligand |
| 2 · NVT at the target temperature | 15 ps at 1 fs | 5 on protein and ligand |
| 3 · Minimize | Up to 1,000 L-BFGS iterations | 2 on protein and ligand |
| 4 · Minimize | Up to 1,000 L-BFGS iterations | 0.1 on protein and ligand |
| 5 · Minimize | Up to 1,000 L-BFGS iterations | Released |
| 6 · NPT | 5 ps at 1 fs | 1 on protein and ligand |
| 7 · NPT | 5 ps at 1 fs | 0.5 on protein and ligand |
| 8 · NPT | 10 ps at 1 fs | 0.5 on backbone and ligand |
| 9 · NPT | 10 ps at 2 fs | Released |
| 10 · NPT density stabilization | 1–5 ns at the production timestep | Released |
""")
            st.caption(
                "OpenMM samples density every 4 ps and checks for a plateau every 1 ns. "
                "If density has yet to plateau at 5 ns, the run fails before production."
            )
        else:
            st.markdown("""
| Stage | What OpenMM runs |
|---|---|
| Minimize | Up to 5,000 L-BFGS iterations |
| Heat | 6 stages from 50 K to the target temperature, with 250 steps at 1 fs per stage |
| NVT | 2,500 steps at the target temperature |
| NPT | 2,500 steps with gradual restraint release |
""")
            st.caption("Production follows the fixed NPT stage.")
        st.caption("Stage lengths and restraint schedules are fixed in the presets. Set temperature, pressure, and production duration in the OpenMM settings.")
    return protocol


def _dataset_input(values, field, label, formats, project_id, key):
    previous = values.get(field)
    chosen = select_dataset_files(label, key=f"{key}-{field}", formats=formats, project_id=project_id,
                                  initial_path=previous)
    if chosen:
        values[field] = str(chosen.path)
        return chosen.path
    if previous:
        path = resolve_stored_path(previous, must_exist=True)
        if path is not None and path.is_file():
            st.caption(f"Saved input · {path.name}")
            return path
        st.caption("The saved input is unavailable on this workstation. Choose a replacement from Datasets.")
    return None


def render_inputs(values, sources, *, key, project_id):
    """Keep connected inputs and allow local selection of a verified bound pose."""
    ready = True
    complex_path = ligand_path = None
    with st.container(border=True):
        st.markdown("**Molecular inputs**")
        left, right = st.columns(2)
        with left:
            if "complex_pdb" not in sources:
                complex_path = _dataset_input(values, "complex_pdb", "Protein–ligand complex (PDB)",
                                              ("pdb", "ent"), project_id, key)
        with right:
            if "ligand_sdf" not in sources:
                ligand_path = _dataset_input(values, "ligand_sdf", "Matching ligand (SDF)", ("sdf",), project_id, key)

        if complex_path is not None:
            try:
                residues = {item["key"]: item for item in ligand_tools.bound_ligand_choices(complex_path)}
                keys = list(residues)
                previous = values.get("ligand_key")
                identity = hashlib.sha256(str(complex_path).encode()).hexdigest()[:16]
                selected = st.selectbox(
                    "Bound ligand residue", keys, key=f"{key}-residue-{identity}", persist_state="session",
                    index=keys.index(previous) if previous in residues else 0 if len(residues) == 1 else None,
                    format_func=lambda value: bound_ligand_label(residues[value]), disabled=not keys,
                )
                if selected:
                    values["ligand_key"] = selected
                    if ligand_path is not None:
                        ligand_tools.validate_bound_ligand_sdf(ligand_path, residues[selected])
                        st.caption("The selected ligand and residue have the same heavy-atom element order.")
                else:
                    values.pop("ligand_key", None)
                    if not keys:
                        st.warning("The selected complex has no selectable bound ligand residues.")
            except (OSError, ValueError) as exc:
                st.error(str(exc))
                ready = False
        elif "complex_pdb" in sources or values.get("complex_pdb"):
            residue_key = st.text_input("Bound ligand residue key", value=values.get("ligand_key", ""),
                                        key=f"{key}-connected-residue", placeholder="RES|chain|number|insertion",
                                        help="Use the residue identifier from the upstream or saved complex.")
            if residue_key.strip():
                values["ligand_key"] = residue_key.strip()
            else:
                values.pop("ligand_key", None)
        else:
            st.selectbox("Bound ligand residue", [], index=None, disabled=True, key=f"{key}-no-residue",
                         placeholder="Choose a protein–ligand complex first")
    return ready


def render_amber_parameters(values, defaults, *, key, preferred_engine):
    with st.expander("Amber preparation settings", expanded=True):
        engine = values.get("engine") or preferred_engine or defaults["engine"]
        engine = st.selectbox("Simulation engine", list(AMBER_ENGINES), key=f"{key}-engine", persist_state="session",
                              index=list(AMBER_ENGINES).index(engine) if engine in AMBER_ENGINES else None,
                              format_func=AMBER_ENGINES.get)
        if engine is None:
            return False
        values["engine"] = engine
        gromacs = engine == "gromacs"
        choices = (
            ("forcefield_method", "Ligand force field", {"gaff2": "GAFF2", "gaff": "GAFF"} if gromacs else {"gaff2": "GAFF2"}),
            ("protein_forcefield_method", "Protein force field", {name: name for name in AMBER_PROTEIN_FORCE_FIELDS}),
            ("water_model", "Water model", WATER_MODELS),
            ("box_shape", "Solvent box", {"dodecahedron": SOLVENT_BOXES["dodecahedron"]} if gromacs else SOLVENT_BOXES),
            ("charge_method", "Ligand partial charges", {"am1bcc": LIGAND_CHARGES["am1bcc"]} if gromacs else LIGAND_CHARGES),
        )
        columns = st.columns(2)
        ready = True
        for index, (field, label, labels) in enumerate(choices):
            options = list(labels)
            default = defaults[field] if defaults[field] in labels else options[0]
            value = values.get(field, default)
            selected = columns[index % 2].selectbox(
                label, options, index=options.index(value) if value in labels else None, format_func=labels.get,
                key=f"{key}-{engine}-{field}", persist_state="session",
            )
            if selected is None:
                columns[index % 2].warning(f"Choose a {label.lower()} supported by {AMBER_ENGINES[engine]}.")
                ready = False
            else:
                values[field] = selected
        values["padding_nm"] = columns[1].number_input(
            "Solvent padding (nm)", min_value=0.6, max_value=3.0, step=0.1,
            value=float(values.get("padding_nm", defaults["padding_nm"])), key=f"{key}-padding", persist_state="session",
        )
        values["ionic_strength"] = columns[0].number_input(
            "Ionic strength (M)", min_value=0.0, max_value=2.0, step=0.05,
            value=float(values.get("ionic_strength", defaults["ionic_strength"])), key=f"{key}-ionic", persist_state="session",
        )
        values["cpu_cores"] = columns[1].number_input(
            "CPU cores", min_value=1, max_value=256, step=1,
            value=int(values.get("cpu_cores", defaults["cpu_cores"])), key=f"{key}-cpu", persist_state="session",
        )
    return ready
