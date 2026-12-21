"""Molecular inputs and shared settings for Studio MD workflows."""

import hashlib

import streamlit as st

from mn_molecular_design_studio.dataset_structure_input import readable_input_path, select_dataset_files
from mn_molecular_design_studio.engine.workflow_engine.workflows import ligand_tools
from mn_molecular_design_studio.md_settings import (
    AMBER_ENGINES, AMBER_PROTEIN_FORCE_FIELDS, LIGAND_CHARGES, SOLVENT_BOXES, WATER_MODELS,
)

MOLECULAR_INPUT_FIELDS = {"complex_pdb", "ligand_sdf", "ligand_key"}


def render_simulation_options(initial, *, key, include_solvent=True, widget_keys=None):
    """Render production settings and, when needed, the solvent preparation inputs."""
    fields = ("production_ns", "replicas", "timestep_fs", "temperature", "pressure", "seed",
              "hydrogen_mass_repartitioning", "padding_nm", "ionic_strength")
    keys = {field: f"{key}-{field}" for field in fields}
    keys.update(widget_keys or {})
    widget_options = {"persist_state": "session"} if widget_keys else {}
    production, replicas, integration = st.columns(3)
    duration = production.number_input(
        "Production duration (ns)", min_value=0.001, max_value=1000.0, value=float(initial.get("production_ns", 1.0)),
        step=0.1, key=keys["production_ns"], help="Time simulated in each replica after equilibration.", **widget_options,
    )
    count = replicas.number_input(
        "Replicas", min_value=1, max_value=16, value=int(initial.get("replica_count", 1)), step=1,
        key=keys["replicas"], help="Replicas share one prepared system and one Results entry.", **widget_options,
    )
    timesteps = [2.0, 4.0]
    saved_timestep = initial.get("timestep_fs", 2.0)
    timestep = integration.selectbox(
        "Timestep (fs)", timesteps, index=timesteps.index(saved_timestep) if saved_timestep in timesteps else None,
        key=keys["timestep_fs"], **widget_options,
    )
    environment = st.expander("Environment and solvent") if widget_keys else st
    columns = environment.columns(3)
    temperature = columns[0].number_input(
        "Temperature (K)", min_value=200.0, max_value=400.0, value=float(initial.get("temperature", 300.0)),
        step=1.0, key=keys["temperature"], **widget_options,
    )
    pressure = columns[1].number_input(
        "Pressure (bar)", min_value=0.1, max_value=20.0, value=float(initial.get("pressure", 1.0)),
        step=0.1, key=keys["pressure"], **widget_options,
    )
    seed = columns[2].number_input(
        "Random seed", min_value=1, max_value=2_147_483_646, value=int(initial.get("seed", 42)),
        step=1, key=keys["seed"], **widget_options,
    )
    hmr = st.checkbox(
        "Hydrogen-mass repartitioning for 4 fs", value=initial.get("hydrogen_mass_repartitioning", True),
        disabled=timestep != 4.0, key=keys["hydrogen_mass_repartitioning"], **widget_options,
    )
    values = {"production_ns": duration, "replica_count": count, "timestep_fs": timestep,
              "temperature": temperature, "pressure": pressure, "seed": seed, "hydrogen_mass_repartitioning": hmr}
    if include_solvent:
        padding, salt = environment.columns(2)
        values["padding_nm"] = padding.number_input(
            "Solvent padding (nm)", min_value=0.6, max_value=3.0, value=float(initial.get("padding_nm", 1.0)),
            step=0.1, key=keys["padding_nm"], **widget_options,
        )
        values["ionic_strength"] = salt.number_input(
            "Ionic strength (M)", min_value=0.0, max_value=2.0, value=float(initial.get("ionic_strength", 0.15)),
            step=0.05, key=keys["ionic_strength"], **widget_options,
        )
    if timestep is None:
        st.error("Choose a supported production timestep.")
    elif timestep == 4.0 and not hmr:
        st.error("A 4 fs timestep requires hydrogen-mass repartitioning.")
    return values, timestep is not None and (timestep != 4.0 or hmr)


def render_engine_options(initial, *, workflow, replicas, protocol=None, prepared=False, key=None):
    """Use one set of engine controls. A wired topology owns preparation choices."""
    from mn_molecular_design_studio.md_repetition import OPENMM_MD_WORKFLOWS, OMM_CUDA_WORKFLOW

    engine = workflow.rsplit(".", 1)[-1]
    openmm = workflow in OPENMM_MD_WORKFLOWS
    roe = protocol == "roe_brooks_2020"
    multiple = replicas > 1
    settings = {}

    def widget(name, standalone, suffix=""):
        if key is None:
            return {"key": standalone, "persist_state": "session"}
        return {"key": f"{key}-{name}{suffix}"}

    def choose(container, name, label, options, standalone, suffix="", labels=None):
        choices = list(options)
        saved = initial.get(name)
        # Keep older custom choices visible until the user switches topology.
        if saved and saved not in choices and not suffix:
            choices.append(saved)
        settings[name] = container.selectbox(
            label, choices, index=choices.index(saved) if saved in choices else 0,
            format_func=lambda value: (labels or {}).get(value, value),
            **widget(name, standalone, suffix),
        )

    def number(name, label, minimum, maximum, default, step, standalone, suffix=""):
        value = initial.get(name)
        value = default if value is None else type(default)(value)
        settings[name] = st.number_input(label, min(minimum, value), max(maximum, value), value, step,
                                         **widget(name, standalone, suffix))

    amber = not openmm or prepared
    if openmm:
        if not prepared:
            use_amber = initial.get("mmgbsa_backend", "") == "ambertools_mmpbsa" if "mmgbsa_backend" in initial else roe
            amber = st.checkbox("Use AmberTools topology", value=multiple or use_amber, disabled=multiple,
                                **widget("amber", f"openmm-amber-{protocol}-{multiple}", f"-{protocol}-{multiple}"))
            settings["mmgbsa_backend"] = "ambertools_mmpbsa" if amber else "openmm_gbsa"
        settings["mmgbsa_enabled"] = st.checkbox("Calculate MM/GBSA", value=initial.get("mmgbsa_enabled", False),
                                                 **widget("mmgbsa_enabled", "openmm-mmgbsa"))
        number("replica_equilibration_ns", "Independent replica equilibration (ns)", 0., 10., 1. if roe else 0., 0.1,
               f"openmm-replica-equilibration-{protocol}", f"-{protocol}")
        number("report_interval_ps", "Save production frames every (ps)", 0.1, 1000., 10., 1.,
               "openmm-production-report-interval")
        if not prepared:
            boxes = ["octahedron", "dodecahedron", "cube"] if roe else ["dodecahedron", "octahedron", "cube"]
            choose(st, "box_shape", "Solvent box", boxes, f"openmm-box-{protocol}", f"-{protocol}")
            choose(st, "charge_method", "Ligand partial charges", ["am1bcc", "gasteiger"] if amber else ["gasteiger", "am1bcc"],
                   f"openmm-charges-{amber}", f"-{amber}")
    if not prepared:
        columns = st.columns(3)
        ligands = (["gaff2"] if amber else ["openff-2.2.0", "gaff2"]) if openmm else ["gaff2", "gaff"]
        proteins = AMBER_PROTEIN_FORCE_FIELDS if amber else ("amber14-all", "amber19-all")
        choose(columns[0], "forcefield_method", "Ligand force field", ligands, f"ligand-{engine}-ligand-ff-{amber}", f"-{amber}")
        choose(columns[1], "protein_forcefield_method", "Protein force field", proteins,
               f"ligand-{engine}-protein-ff-{amber}", f"-{amber}")
        choose(columns[2], "water_model", "Water model", WATER_MODELS, f"ligand-{engine}-water", labels=WATER_MODELS)

    settings["use_gpu"] = workflow == OMM_CUDA_WORKFLOW or st.checkbox(
        "Use GPU acceleration", value=initial.get("use_gpu", True), **widget("use_gpu", f"ligand-{engine}-use-gpu"))
    device = initial.get("gpu_device")
    if not device or device == "none":
        device = "auto" if multiple else "0"
    settings["gpu_device"] = (st.text_input("GPU device", value=device,
                                            **widget("gpu_device", f"ligand-{engine}-gpu-{multiple}", f"-{multiple}")).strip()
                              or "0") if settings["use_gpu"] else "none"
    number("cpu_cores", "CPU cores", 1, 256, 8, 1, f"ligand-{engine}-cpu")
    return settings


def bound_ligand_label(residue):
    insertion = "" if residue["icode"] == "_" else residue["icode"]
    return (f"{residue['resname']} · chain {residue['chain']} · residue {residue['resseq']}{insertion} "
            f"· {residue['heavy_atom_count']} heavy atoms")


def select_md_dataset_input(values, field, label, formats, *, project_id, key, help=None):
    previous = values.get(field)
    chosen = select_dataset_files(label, key=f"{key}-{field}", formats=formats, project_id=project_id,
                                  initial_path=previous, help=help)
    if chosen:
        values[field] = str(chosen.path)
        return chosen.path
    if previous:
        path = readable_input_path(previous, formats)
        if path is not None:
            st.caption(f"Saved input · {path.name}")
            return path
        st.caption("The saved input is unavailable on this workstation. Choose a replacement from Datasets.")
    return None


def render_inputs(values, sources, *, key, project_id, prepared_source=None, prepared_complex=None):
    """Keep connected inputs and allow local selection of a verified bound pose."""
    ready = True
    complex_path = ligand_path = None
    with st.container(border=True):
        st.markdown("**Molecular inputs**")
        left, right = st.columns(2)
        with left:
            if "complex_pdb" not in sources:
                complex_path = select_md_dataset_input(
                    values, "complex_pdb", "Protein–ligand complex (PDB)", ("pdb", "ent"), project_id=project_id, key=key)
            elif prepared_complex is not None:
                complex_path = prepared_complex
                st.caption("Residues are listed from the connected preparation step’s saved output.")
            elif prepared_source is not None:
                complex_path = readable_input_path(prepared_source, ("pdb", "ent"))
                if complex_path is not None:
                    st.caption("Residues are listed from the source PDB. The simulation uses the prepared complex.")
                elif not prepared_source:
                    st.caption("Select a PDB in the connected Complex Preparation step first.")
                else:
                    st.caption("The source PDB is unavailable here. Reopen Complex Preparation to choose it from Datasets.")
        with right:
            if "ligand_sdf" not in sources:
                ligand_path = select_md_dataset_input(
                    values, "ligand_sdf", "Matching ligand (SDF)", ("sdf",), project_id=project_id, key=key)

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
        elif prepared_source != "" and ("complex_pdb" in sources or values.get("complex_pdb")):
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
