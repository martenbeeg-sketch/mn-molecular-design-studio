from concurrent.futures import ThreadPoolExecutor
from math import sqrt
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import openmm
from openmm import unit
from openmm.app import AmberPrmtopFile, ForceField as OpenMMForceField, NoCutoff, HBonds, OBC1


ACE_SCALE = "ace_scale"
LCPO_GROUP = 16
AMBER_SALT_MOLAR = 0.15
AMBER_SOLVENT_DIELECTRIC = 78.3
AMBER_RGBMAX_NM = 2.5


def summarize_terms(df, columns):
    rows = []
    for col in columns:
        values = df[col].dropna()
        rows.append({
            "term": col,
            "mean": float(values.mean()),
            "std": float(values.std()),
            "sem": float(values.std() / np.sqrt(len(values))),
            "min": float(values.min()),
            "max": float(values.max()),
            "n_frames": int(len(values)),
        })
    return pd.DataFrame(rows)


def select_frames(traj, start=0, stop=None, stride=1):
    stop = traj.n_frames if stop is None else stop
    return traj[start:stop:stride]


def clone_system(system):
    xml = openmm.XmlSerializer.serialize(system)
    return openmm.XmlSerializer.deserialize(xml)


def find_nonbonded_force(system):
    for i, force in enumerate(system.getForces()):
        if isinstance(force, openmm.NonbondedForce):
            return i, force
    raise RuntimeError("No NonbondedForce found")


def make_nonbonded_component_system(system, component):
    """
    component='vdw'  -> LJ only, charges zeroed
    component='elec' -> Coulomb only, epsilons zeroed
    """
    new_system = clone_system(system)
    nb_index, nb = find_nonbonded_force(new_system)

    if component not in {"vdw", "elec"}:
        raise ValueError("component must be 'vdw' or 'elec'")

    for i in range(nb.getNumParticles()):
        q, sigma, epsilon = nb.getParticleParameters(i)
        if component == "vdw":
            nb.setParticleParameters(i, 0.0 * q.unit, sigma, epsilon)
        else:
            nb.setParticleParameters(i, q, sigma, 0.0 * epsilon.unit)

    for i in range(nb.getNumExceptions()):
        p1, p2, charge_prod, sigma, epsilon = nb.getExceptionParameters(i)
        if component == "vdw":
            nb.setExceptionParameters(i, p1, p2, 0.0 * charge_prod.unit, sigma, epsilon)
        else:
            nb.setExceptionParameters(i, p1, p2, charge_prod, sigma, 0.0 * epsilon.unit)

    for i, force in enumerate(new_system.getForces()):
        force.setForceGroup(i)

    return new_system, nb_index


def build_gbsa_forcefield(ligand=None, ligand_ff="openff-2.2.0"):
    ff = OpenMMForceField("amber14-all.xml", "implicit/obc2.xml")

    if ligand is not None:
        from openmmforcefields.generators import SMIRNOFFTemplateGenerator

        smirnoff = SMIRNOFFTemplateGenerator(forcefield=ligand_ff)
        smirnoff.add_molecules(ligand)
        ff.registerTemplateGenerator(smirnoff.generator)

    return ff


def track_ace_energy(force):
    for index in range(force.getNumEnergyTerms()):
        energy, kind = force.getEnergyTermParameters(index)
        expression, separator, definitions = energy.partition(";")
        if kind == openmm.CustomGBForce.SingleParticle and "(radius/B)^6" in expression.replace(" ", ""):
            # At unit scale, the energy derivative is the ACE contribution.
            force.addGlobalParameter(ACE_SCALE, 1.0)
            force.setEnergyTermParameters(index, f"{ACE_SCALE}*({expression}){separator}{definitions}", kind)
            force.addEnergyParameterDerivative(ACE_SCALE)
            return
    raise RuntimeError("The OpenMM OBC2 force is missing its ACE energy term.")


def create_gbsa_system(topology, ligand=None, ligand_ff="openff-2.2.0", label="system"):
    ff = build_gbsa_forcefield(ligand=ligand, ligand_ff=ligand_ff)

    system = ff.createSystem(
        topology,
        nonbondedMethod=NoCutoff,
        constraints=HBonds,
        rigidWater=False,
        removeCMMotion=False,
    )

    for i, force in enumerate(system.getForces()):
        force.setForceGroup(i)

    gbsa_force_indices = []
    for i, force in enumerate(system.getForces()):
        if isinstance(force, openmm.CustomGBForce):
            # The implicit OBC2 force field includes ACE by default.
            track_ace_energy(force)
            gbsa_force_indices.append(i)

    if not gbsa_force_indices:
        raise RuntimeError(f"No GBSA-like force found in {label}")

    return system, gbsa_force_indices


def amber_lcpo_type(atom, amber_type, neighbors):
    """Choose Amber's LCPO class using the saved type and bond table."""
    element = atom.element.symbol if atom.element is not None else ""
    heavy = sum(other.element is not None and other.element.atomic_number > 1 for other in neighbors)
    if element == "C":
        if len(neighbors) == 4:
            return f"C_sp3_{max(1, heavy)}"
        return f"C_sp2_{heavy}" if heavy in (2, 3) else "C_sp3_1"
    if element == "O":
        if amber_type == "O":
            return "O_sp2_1"
        if amber_type.startswith("O2"):
            return "O_carboxylate"
        return "O_sp3_2" if heavy == 2 else "O_sp3_1"
    if element == "N":
        hybrid = "sp3" if amber_type.startswith("N3") else "sp2"
        return f"N_{hybrid}_{heavy}" if heavy in (1, 2, 3) else "N_sp3_1"
    if element == "S":
        return "S_1" if amber_type.startswith("SH") else "S_2"
    if element == "P":
        return "P_4" if heavy == 4 else "P_3"
    if element == "H" or amber_type.startswith("Z"):
        return "none"
    if amber_type.startswith("MG"):
        return "Mg"
    if amber_type.startswith("F"):
        return "F"
    return "C_sp2_2"


def create_amber_gbsa_system(prmtop):
    try:
        from openmm.app.internal.lcpo import LCPO_PARAMETERS, addLCPOForce
    except ImportError as exc:
        raise RuntimeError("Saved-Amber MM/GBSA requires an OpenMM runtime with LCPO support (8.6.1).") from exc

    # MMPBSA.py's NAB path uses 0.73 times the Debye screening constant.
    kappa = 7.3 * sqrt(0.10806 * AMBER_SALT_MOLAR) / unit.nanometer
    system = prmtop.createSystem(
        nonbondedMethod=NoCutoff, implicitSolvent=OBC1, sasaMethod=None,
        implicitSolventKappa=kappa, solventDielectric=AMBER_SOLVENT_DIELECTRIC,
        rigidWater=False, removeCMMotion=False,
    )
    gb_indices = []
    for index, force in enumerate(system.getForces()):
        force.setForceGroup(index)
        if isinstance(force, openmm.CustomNonbondedForce):
            raise ValueError("This Amber topology has additional pair terms that the MM/GBSA decomposition cannot score.")
        if isinstance(force, openmm.CustomGBForce):
            gb_indices.append(index)
            # Amber caps the Born-radius integral at rgbmax. The energy
            # calculations themselves still include pairs beyond that radius.
            name, integral, kind = force.getComputedValueParameters(0)
            guard = "select(step(r+sr2-or1),"
            upper_bound = "U=r+sr2;"
            if name != "I" or guard not in integral or upper_bound not in integral:
                raise RuntimeError("Expected the OpenMM OBC1 Born-radius integral for Amber MM/GBSA.")
            integral = integral.replace(guard, "select(step(r+sr2-or1)*step(rgbmax-L),", 1)
            integral = integral.replace(upper_bound, "U=min(r+sr2,rgbmax);", 1)
            force.setComputedValueParameters(0, name, f"{integral};rgbmax={AMBER_RGBMAX_NM}", kind)
    if len(gb_indices) != 1:
        raise RuntimeError("Expected one OBC1 force for Amber MM/GBSA.")

    atoms = list(prmtop.topology.atoms())
    atom_types = prmtop._prmtop.getAtomTypes()
    neighbors = [[] for _ in atoms]
    for first, second in prmtop.topology.bonds():
        neighbors[first.index].append(second)
        neighbors[second.index].append(first)
    parameters = []
    for atom, atom_type, bonded in zip(atoms, atom_types, neighbors, strict=True):
        radius, p1, p2, p3, p4 = LCPO_PARAMETERS[amber_lcpo_type(atom, atom_type.strip().upper(), bonded)]
        parameters.append((radius * unit.angstrom, p1, p2, p3, p4 / unit.angstrom**2))
    addLCPOForce(system, parameters, usePeriodic=False,
                 surfaceTension=0.0072 * unit.kilocalorie_per_mole / unit.angstrom**2)
    system.getForce(system.getNumForces() - 1).setForceGroup(LCPO_GROUP)
    return system, gb_indices


def amber_atom_indices(parent, child):
    def residues(topology):
        for residue in topology.residues():
            atoms = tuple(residue.atoms())
            yield (residue.name, tuple(atom.name for atom in atoms)), [atom.index for atom in atoms]

    source = list(residues(parent))
    signatures = [signature for signature, _ in residues(child)]

    def match(source_rows, expected):
        remaining = iter(source_rows)
        matches = []
        for signature in expected:
            for candidate, indices in remaining:
                if candidate == signature:
                    matches.append(indices)
                    break
            else:
                raise ValueError("Saved Amber topologies have inconsistent residue or atom order.")
        return matches

    matches = match(source, signatures)
    if matches != match(reversed(source), reversed(signatures))[::-1]:
        raise ValueError("Saved Amber topologies do not uniquely identify trajectory atoms.")
    return np.array([index for residue in matches for index in residue], dtype=int)


def save_amber_interaction_pose(frame, amber_topologies, output_path):
    """Save the dry complex from the exact first AmberTools scoring frame."""
    import mdtraj as md

    solvated, dry, ligand = (
        AmberPrmtopFile(str(amber_topologies[name])).topology for name in ("complex", "com", "lig")
    )
    ligand_residues = list(ligand.residues())
    if len(ligand_residues) != 1:
        raise ValueError("The PandaMap view requires a single saved ligand residue.")
    if frame.n_atoms != solvated.getNumAtoms():
        raise ValueError("The scoring frame atom count differs from the saved Amber topology.")
    dry_indices = amber_atom_indices(solvated, dry)
    amber_atom_indices(dry, ligand)
    ligand_resname = ligand_residues[0].name
    if dry.getNumAtoms() == solvated.getNumAtoms():
        # Older AmberTools results can use the solvated topology for both files.
        receptor = AmberPrmtopFile(str(amber_topologies["rec"])).topology
        receptor_indices = amber_atom_indices(solvated, receptor)
        ligand_indices = amber_atom_indices(solvated, ligand)
        dry_indices = np.sort(np.concatenate((receptor_indices, ligand_indices)))
        if len(np.unique(dry_indices)) != len(dry_indices):
            raise ValueError("The saved Amber receptor and ligand atom selections overlap.")
        pose = md.Trajectory(frame.xyz, md.Topology.from_openmm(solvated)).atom_slice(dry_indices)
    else:
        pose = md.Trajectory(frame.xyz[:, dry_indices], md.Topology.from_openmm(dry))
    pose.save_pdb(str(output_path))
    return ligand_resname


def load_amber_trajectory(md, production_dcd, amber_topologies, start, stop, stride):
    solvated, complex_topology, receptor, ligand = (
        AmberPrmtopFile(str(amber_topologies[name])) for name in ("complex", "com", "rec", "lig")
    )
    solute_indices = amber_atom_indices(solvated.topology, complex_topology.topology)
    rec_indices = amber_atom_indices(complex_topology.topology, receptor.topology)
    lig_indices = amber_atom_indices(complex_topology.topology, ligand.topology)
    if not np.array_equal(np.sort(np.concatenate((rec_indices, lig_indices))), np.arange(len(solute_indices))):
        raise ValueError("Saved Amber receptor and ligand must partition the dry complex.")

    with md.formats.DCDTrajectoryFile(str(production_dcd)) as handle:
        n_frames_total = len(handle)
        source_frames = range(n_frames_total)[slice(start, stop, stride)]
        if not source_frames:
            raise ValueError("MM/GBSA frame selection is empty.")
        if handle.read(1)[0].shape[1] != solvated.topology.getNumAtoms():
            raise ValueError("Saved solvated Amber topology atom count differs from the DCD.")
        handle.seek(source_frames[0])
        if source_frames.step > 0:
            xyz = handle.read(len(source_frames), stride=source_frames.step, atom_indices=solute_indices)[0]
        else:
            frames = []
            for index in source_frames:
                handle.seek(index)
                frames.append(handle.read(1, atom_indices=solute_indices)[0][0])
            xyz = np.asarray(frames)
    if len(xyz) != len(source_frames):
        raise ValueError("DCD reader did not return all selected MM/GBSA frames.")
    traj = md.Trajectory(xyz * 0.1, md.Topology.from_openmm(complex_topology.topology))
    return (traj, traj.atom_slice(rec_indices), traj.atom_slice(lig_indices)), (
        complex_topology, receptor, ligand
    ), n_frames_total, source_frames


def make_context(system, platform, cpu_threads):
    integrator = openmm.VerletIntegrator(1.0 * unit.femtosecond)
    properties = {"Threads": str(cpu_threads)} if cpu_threads is not None else {}
    return openmm.Context(system, integrator, platform, properties)


def group_mask_from_indices(indices):
    mask = 0
    for i in indices:
        mask |= 1 << i
    return mask


def component_states(contexts, positions, *, parameter_derivatives=False):
    for (context, group_mask), xyz in zip(contexts, positions):
        context.setPositions(xyz * unit.nanometer)
        yield context.getState(getEnergy=True, getParameterDerivatives=parameter_derivatives, groups=group_mask)


def binding_delta(values):
    complex_value, protein_value, ligand_value = values
    return complex_value - protein_value - ligand_value


def component_binding_energy_kjmol(states):
    return binding_delta(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) for state in states)


def frame_energy_terms(contexts, positions, *, lcpo=False):
    gbsa_contexts, vdw_contexts, elec_contexts = contexts
    gbsa_states = tuple(component_states(gbsa_contexts, positions, parameter_derivatives=not lcpo))
    delta_gbsa = component_binding_energy_kjmol(gbsa_states)
    if lcpo:
        delta_surface = component_binding_energy_kjmol(
            context.getState(getEnergy=True, groups=1 << LCPO_GROUP) for context, _ in gbsa_contexts
        )
        delta_gbsa += delta_surface
    else:
        delta_surface = binding_delta(state.getEnergyParameterDerivatives()[ACE_SCALE] for state in gbsa_states)
    delta_vdw = component_binding_energy_kjmol(component_states(vdw_contexts, positions))
    delta_elec = component_binding_energy_kjmol(component_states(elec_contexts, positions))
    return delta_gbsa, delta_surface, delta_vdw, delta_elec


def trajectory_energy_terms(context_sets, coordinates, *, lcpo=False):
    if len(context_sets) == 1:
        for positions in zip(*coordinates):
            yield frame_energy_terms(context_sets[0], positions, lcpo=lcpo)
        return

    batches = np.array_split(np.arange(len(coordinates[0])), len(context_sets))

    def score_batch(contexts, indices):
        return [frame_energy_terms(contexts, tuple(xyz[index] for xyz in coordinates), lcpo=lcpo)
                for index in indices]

    # OpenMM releases Python's GIL while evaluating energy. Each worker
    # exclusively uses its own contexts and reuses them across its frames.
    with ThreadPoolExecutor(max_workers=len(context_sets)) as executor:
        for results in executor.map(score_batch, context_sets, batches):
            yield from results


def load_openff_trajectory(md, production_dcd, topology_pdb, ligand_sdf, ligand_resname, start, stop, stride):
    from openff.toolkit import Molecule

    ligand = Molecule.from_file(str(ligand_sdf), file_format="sdf", allow_undefined_stereo=True)
    ligand.name = ligand_resname
    traj_full = md.load(str(production_dcd), top=str(topology_pdb))
    source_frames = range(traj_full.n_frames)[slice(start, stop, stride)]
    if not source_frames:
        raise ValueError("MM/GBSA frame selection is empty.")
    traj = select_frames(traj_full, start=start, stop=stop, stride=stride)
    selectors = (f"protein or resname {ligand_resname}", "protein", f"resname {ligand_resname}")
    selections = [traj.topology.select(selector) for selector in selectors]
    for selector, indices in zip(selectors, selections):
        if len(indices) == 0:
            raise ValueError(f"No MM/GBSA atoms for selection: {selector}")
    return tuple(traj.atom_slice(indices) for indices in selections), ligand, traj_full.n_frames, source_frames


def run_single_trajectory_mmgbsa_from_files(
    production_dcd,
    topology_pdb,
    ligand_sdf,
    ligand_resname="T3",
    ligand_ff="openff-2.2.0",
    output_prefix="mmgbsa",
    start_frame=0,
    stop_frame=None,
    stride=1,
    timestep_fs=4.0,
    production_report_interval=1000,
    platform_name="CUDA",
    cpu_threads=None,
    amber_topologies=None,
):
    """Score one DCD using saved Amber prmtops or a PDB and ligand SDF."""
    import mdtraj as md

    metadata = {
        "production_dcd": str(production_dcd),
        "ligand_resname": ligand_resname,
        "start_frame": start_frame,
        "stop_frame": stop_frame,
        "stride": stride,
        "timestep_fs": timestep_fs,
        "production_report_interval": production_report_interval,
        "frame_dt_ps_original": timestep_fs * production_report_interval / 1000.0,
        "openmm_version": openmm.version.version,
        "mdtraj_version": md.__version__,
    }
    if topology_pdb is not None:
        metadata["topology_pdb"] = str(topology_pdb)

    print("Loading production trajectory from files...")
    if amber_topologies is not None:
        trajectories, topologies, n_frames_total, source_frames = load_amber_trajectory(
            md, production_dcd, amber_topologies, start_frame, stop_frame, stride
        )
        metadata.update(
            method="single-trajectory OpenMM MM/GBSA from Amber topology",
            topology_source="amber_prmtop",
            amber_topologies={key: str(path) for key, path in amber_topologies.items()},
            gb_model="OBC1",
            sa_model="LCPO",
            lcpo_typing="amber",
            salt_concentration_molar=AMBER_SALT_MOLAR,
            solvent_dielectric=AMBER_SOLVENT_DIELECTRIC,
            rgbmax_angstrom=AMBER_RGBMAX_NM * 10,
        )
        print("Building OBC1 and Amber-typed LCPO systems from saved prmtops...")
        systems = [create_amber_gbsa_system(topology) for topology in topologies]
    else:
        trajectories, ligand, n_frames_total, source_frames = load_openff_trajectory(
            md, production_dcd, topology_pdb, ligand_sdf, ligand_resname, start_frame, stop_frame, stride
        )
        metadata.update(
            method="single-trajectory OpenMM/OpenFF MMGBSA-like",
            ligand_sdf=str(ligand_sdf),
            ligand_forcefield=ligand_ff,
            protein_forcefield="amber14-all.xml",
            gb_model="implicit/obc2.xml",
            sa_model="ACE",
        )
        print("Building GBSA systems...")
        systems = [
            create_gbsa_system(traj.topology.to_openmm(), ligand=mol, ligand_ff=ligand_ff, label=label)
            for traj, mol, label in zip(trajectories, (ligand, None, ligand), ("complex", "protein", "ligand"))
        ]

    n_frames = len(source_frames)
    frame_dt_ps = metadata["frame_dt_ps_original"] * stride
    for label, traj in zip(("complex", "protein", "ligand"), trajectories):
        print(f"{label} atoms: {traj.n_atoms}")
        traj[0].save_pdb(f"{output_prefix}_{label}_frame0.pdb")
    print(f"Selected {n_frames} of {n_frames_total} frames")
    print("Building vdW/electrostatic component systems...")
    component_systems = [systems]
    for component in ("vdw", "elec"):
        gas_systems = [make_nonbonded_component_system(system, component) for system, _ in systems]
        component_systems.append([(system, (group,)) for system, group in gas_systems])

    try:
        platform = openmm.Platform.getPlatformByName(platform_name)
    except Exception:
        platform = openmm.Platform.getPlatformByName("CPU")
    frame_workers = 1
    threads_per_worker = None
    if platform.getName() == "CPU" and cpu_threads is not None:
        cpu_threads = max(1, int(cpu_threads))
        # A second native thread per worker reduces the number of copies of
        # the nine contexts while still distributing frames independently.
        frame_workers = min(cpu_threads, max(2, cpu_threads // 2), n_frames)
        threads_per_worker = cpu_threads // frame_workers
    print(f"Creating contexts for {frame_workers} frame worker(s)...")
    context_sets = [
        [
            [(make_context(system, platform, threads_per_worker), group_mask_from_indices(groups))
             for system, groups in component]
            for component in component_systems
        ]
        for _ in range(frame_workers)
    ]
    print("Using platform:", platform.getName())
    if threads_per_worker is not None:
        print(f"CPU frame scoring: {frame_workers} worker(s) x {threads_per_worker} OpenMM thread(s)")

    print("Evaluating energies...")
    rows = []

    coordinates = tuple(traj.xyz for traj in trajectories)
    for frame_idx, (delta_gbsa, delta_surface, delta_vdw, delta_elec) in enumerate(
        trajectory_energy_terms(context_sets, coordinates, lcpo=amber_topologies is not None)
    ):
        delta_gb = delta_gbsa - delta_surface
        delta_total_kj = delta_vdw + delta_elec + delta_gbsa
        delta_total_kcal = delta_total_kj / 4.184

        rows.append({
            "frame": frame_idx,
            "source_frame": source_frames[frame_idx],
            "time_ps": frame_idx * frame_dt_ps,

            "delta_E_vdw_kjmol": delta_vdw,
            "delta_E_elec_kjmol": delta_elec,
            "delta_G_gbsa_kjmol": delta_gb,
            "delta_G_nonpolar_kjmol": delta_surface,
            "delta_G_mmgbsa_kjmol": delta_total_kj,

            "delta_E_vdw_kcalmol": delta_vdw / 4.184,
            "delta_E_elec_kcalmol": delta_elec / 4.184,
            "delta_G_gbsa_kcalmol": delta_gb / 4.184,
            "delta_G_nonpolar_kcalmol": delta_surface / 4.184,
            "delta_G_mmgbsa_kcalmol": delta_total_kcal,
        })

        if frame_idx % 10 == 0 or frame_idx == n_frames - 1:
            print(
                f"frame {frame_idx+1}/{n_frames}: "
                f"vdW={delta_vdw/4.184:.2f}, "
                f"elec={delta_elec/4.184:.2f}, "
                f"GB={delta_gb/4.184:.2f}, "
                f"{metadata['sa_model']}={delta_surface/4.184:.2f}, "
                f"total={delta_total_kcal:.2f} kcal/mol"
            )

    del context_sets

    per_frame_df = pd.DataFrame(rows)

    summary_cols = [
        "delta_E_vdw_kcalmol",
        "delta_E_elec_kcalmol",
        "delta_G_gbsa_kcalmol",
        "delta_G_nonpolar_kcalmol",
        "delta_G_mmgbsa_kcalmol",
    ]
    summary_df = summarize_terms(per_frame_df, summary_cols)

    metadata["n_frames_total"] = n_frames_total
    metadata["n_frames_analyzed"] = n_frames
    metadata["first_source_frame"] = source_frames[0]
    ligand_residues = list(trajectories[2].topology.residues)
    if len(ligand_residues) == 1:
        metadata["interaction_ligand_resname"] = ligand_residues[0].name
    metadata["complex_atoms"] = trajectories[0].n_atoms
    metadata["protein_atoms"] = trajectories[1].n_atoms
    metadata["ligand_atoms"] = trajectories[2].n_atoms
    metadata["platform"] = platform.getName()
    metadata["frame_workers"] = frame_workers
    if threads_per_worker is not None:
        metadata["openmm_threads_per_worker"] = threads_per_worker

    per_frame_csv = f"{output_prefix}_mmgbsa_per_frame.csv"
    summary_csv = f"{output_prefix}_mmgbsa_summary.csv"
    metadata_json = f"{output_prefix}_mmgbsa_metadata.json"
    plot_png = f"{output_prefix}_mmgbsa_terms.png"

    metadata["outputs"] = {
        "per_frame_csv": per_frame_csv,
        "summary_csv": summary_csv,
        "metadata_json": metadata_json,
        "plot_png": plot_png,
    }

    per_frame_df.to_csv(per_frame_csv, index=False)
    summary_df.to_csv(summary_csv, index=False)
    with open(metadata_json, "w") as f:
        json.dump(metadata, f, indent=2)

    plt.figure(figsize=(9, 5))
    plt.plot(per_frame_df["time_ps"], per_frame_df["delta_E_vdw_kcalmol"], label="ΔE_vdW")
    plt.plot(per_frame_df["time_ps"], per_frame_df["delta_E_elec_kcalmol"], label="ΔE_elec")
    plt.plot(per_frame_df["time_ps"], per_frame_df["delta_G_gbsa_kcalmol"], label="ΔG_GB")
    plt.plot(per_frame_df["time_ps"], per_frame_df["delta_G_nonpolar_kcalmol"], label=f"ΔG_{metadata['sa_model']}")
    plt.plot(per_frame_df["time_ps"], per_frame_df["delta_G_mmgbsa_kcalmol"], label="Total", linewidth=2)
    plt.xlabel("Time (ps)")
    plt.ylabel("Energy (kcal/mol)")
    plt.title("Single-trajectory MM/GBSA-like terms")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(plot_png, dpi=200)
    plt.show()

    print("\nWrote:")
    print(per_frame_csv)
    print(summary_csv)
    print(metadata_json)
    print(plot_png)

    return per_frame_df, summary_df, metadata
