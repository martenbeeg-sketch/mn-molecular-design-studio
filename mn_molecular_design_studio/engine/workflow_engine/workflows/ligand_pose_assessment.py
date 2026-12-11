"""Assess a chemically typed ligand pose without changing its heavy-atom geometry."""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
import re
import subprocess


ROSETTA_METRIC = "rosetta_buried_unsatisfied_polar_atoms"
OPENVS = Path("/opt/conda/envs/openvs/bin")
ROSETTA = Path("/rosetta")
FILTER_NAME = "buns_all_heavy_ball_interface"
PROTOCOL = f"""<ROSETTASCRIPTS>
  <SCOREFXNS><ScoreFunction name="genpot" weights="beta"/></SCOREFXNS>
  <FILTERS>
    <BuriedUnsatHbonds name="{FILTER_NAME}" report_all_heavy_atom_unsats="true"
        scorefxn="genpot" cutoff="4" ignore_surface_res="false" print_out_info_to_pdb="true"
        use_ddG_style="true" is_ligand_residue="1" dalphaball_sasa="1"
        probe_radius="1.1" confidence="0"/>
  </FILTERS>
  <PROTOCOLS><Add filter="{FILTER_NAME}"/></PROTOCOLS>
  <OUTPUT scorefxn="genpot"/>
</ROSETTASCRIPTS>
"""


def validate_options(parameters):
    if not (parameters.get("buried_polar_atoms", True) or parameters.get("torsions", False)):
        raise ValueError("Enable at least one ligand pose assessment.")


def _run(command, logfile, *, env=None):
    with logfile.open("w") as stream:
        result = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, env=env, check=False)
    if result.returncode:
        raise RuntimeError(f"{Path(command[0]).name} exited {result.returncode}. See {logfile.name}.")


def _coordinates(line):
    return tuple(float(line[start:start + 8]) for start in (30, 38, 46))


def _verify_pose_coordinates(molecule, ligand_lines, params):
    """Verify unique Rosetta names and match each typed atom back to the SDF by position."""
    names = {line[12:16].strip() for line in ligand_lines}
    param_atoms = [line.split() for line in params.read_text().splitlines() if line.startswith("ATOM ")]
    param_names = [parts[1] for parts in param_atoms]
    from rdkit import Chem
    partial_charge = sum(float(parts[4]) for parts in param_atoms)
    # The native params file rounds each partial charge to three decimal places.
    if abs(partial_charge - Chem.GetFormalCharge(molecule)) > 0.0005 * len(param_atoms) + 0.001:
        raise ValueError("Rosetta ligand partial charges do not sum to the input formal charge.")
    if len(names) != len(ligand_lines) or len(set(param_names)) != len(param_names) or names != set(param_names):
        raise ValueError("Rosetta ligand atom names are missing or ambiguous.")
    conformer = molecule.GetConformer()
    unmatched = list(molecule.GetAtoms())
    mapping = {}
    for line in ligand_lines:
        name = line[12:16].strip()
        symbol = re.sub(r"[0-9]+", "", name).capitalize()
        position = _coordinates(line)
        matches = [atom for atom in unmatched if atom.GetSymbol() == symbol and
                   math.dist(position, conformer.GetAtomPosition(atom.GetIdx())) < 0.002]
        if len(matches) != 1:
            raise ValueError(f"Cannot map Rosetta ligand atom {name} uniquely to the input SDF coordinates.")
        unmatched.remove(matches[0])
        mapping[name] = matches[0].GetIdx() + 1
    if unmatched:
        raise ValueError("Rosetta parameterization omitted ligand atoms.")
    return mapping


def _buried_atom_details(log, scored_lines, ligand_chain, ligand_map):
    sections = log.split("AFTER SUBTRACTING UNBOUND STATE:")
    if len(sections) < 2:
        raise ValueError("Rosetta did not publish its bound-minus-unbound unsatisfied-polar analysis.")
    section = sections[-1]
    match = re.search(r"all_heavy_atom_unsats\s*=\s*(\d+)", section)
    if match is None:
        raise ValueError("Rosetta did not publish an interface unsatisfied-polar count.")
    # Rosetta emits pose indices. Use its scored PDB to recover the original chain and residue identifier.
    residues = list(dict.fromkeys((line[21:22], line[22:27].strip(), line[17:20].strip())
                                   for line in scored_lines if line.startswith(("ATOM  ", "HETATM"))))
    details = []
    for index, residue, atom in re.findall(r"Unsatisfied HEAVY polar atom at residue\s+(\d+):\s+(\S+)\s+(\S+)", section):
        pose_index = int(index)
        if not 1 <= pose_index <= len(residues) or residues[pose_index - 1][2] != residue:
            raise ValueError("Could not map a Rosetta unsatisfied-polar atom to its scored residue.")
        chain, number, _ = residues[pose_index - 1]
        side = "ligand" if chain == ligand_chain else "receptor"
        details.append({"side": side, "chain": chain, "residue_number": number,
                        "residue_name": residue, "atom_name": atom, "rosetta_pose_index": pose_index,
                        **({"ligand_sdf_atom": ligand_map[atom]} if side == "ligand" else {})})
    count = int(match[1])
    if len(details) != count:
        raise ValueError("Rosetta's per-atom details disagree with its reported polar count.")
    return count, details


def assess_buried_polar_atoms(item, directory):
    from rdkit import Chem

    supplier = Chem.SDMolSupplier(item["ligand_file"], removeHs=False)
    if len(supplier) != 1 or supplier[0] is None:
        raise ValueError("Rosetta requires a single chemically typed ligand SDF.")
    molecule = supplier[0]
    original_hydrogen_count = molecule.GetNumAtoms() - molecule.GetNumHeavyAtoms()
    molecule = Chem.AddHs(molecule, addCoords=True)
    sdf = directory / "ligand_explicit_h.sdf"
    with Chem.SDWriter(str(sdf)) as writer:
        writer.write(molecule)
    env = {**os.environ, "PATH": f"{OPENVS}:{os.environ['PATH']}"}
    _run([OPENVS / "obabel", sdf, "-omol2", "-O", "ligand.mol2", "--partialcharge", "mmff94", "-xl"],
         directory / "obabel.log", env=env)
    _run([OPENVS / "python", ROSETTA / "source/scripts/python/public/generic_potential/mol2genparams.py",
          "-s", "ligand.mol2", "--outdir", ".", "--resname", "LG1", "--typenm", "LG1",
          "--infer_atomtypes"], directory / "parameters.log", env=env)
    params = directory / "ligand.params"
    ligand_lines = [line for line in (directory / "ligand_0001.pdb").read_text().splitlines()
                    if line.startswith("HETATM")]
    ligand_map = _verify_pose_coordinates(molecule, ligand_lines, params)
    receptor = [line for line in Path(item["receptor_file"]).read_text().splitlines()
                if line.startswith(("ATOM  ", "TER"))]
    chains = {line[21:22] for line in receptor if line.startswith("ATOM  ")}
    ligand_chain = next((chain for chain in "LZBCDEFGHIJKLMNOPQRSTUVWXYAabcdefghijklmnopqrstuvwxyz" if chain not in chains), "")
    if not chains or not ligand_chain:
        raise ValueError("Rosetta requires at least one receptor chain and an available ligand chain ID.")
    complex_pdb = directory / "assessment.pdb"
    complex_pdb.write_text("\n".join([*receptor, "TER",
        *(line[:21] + ligand_chain + line[22:] for line in ligand_lines), "END", ""]))
    protocol = directory / "buried_unsats.xml"
    protocol.write_text(PROTOCOL)
    logfile = directory / "rosetta.log"
    _run([ROSETTA / "source/bin/rosetta_scripts.linuxgccrelease",
          "-database", ROSETTA / "database", "-s", complex_pdb, "-in:file:extra_res_fa", params,
          "-holes:dalphaball", ROSETTA / "source/external/DAlpahBall/DAlphaBall.gcc",
          "-gen_potential", "-beta_cart", "-parser:protocol", protocol,
          "-constant_seed", "-jran", "617", "-out:file:scorefile", "rosetta.sc", "-overwrite"],
         logfile)
    scored = directory / "assessment_0001.pdb"
    count, atoms = _buried_atom_details(logfile.read_text(), scored.read_text().splitlines(), ligand_chain, ligand_map)
    return {ROSETTA_METRIC: count,
            "rosetta_buried_unsatisfied_ligand_atoms": sum(atom["side"] == "ligand" for atom in atoms),
            "rosetta_buried_unsatisfied_receptor_atoms": sum(atom["side"] == "receptor" for atom in atoms)}, {
                "method": "Rosetta BuriedUnsatHbonds with DAlphaBall, bound minus separated",
                "probe_radius_angstrom": 1.1, "input_ligand_formal_charge": Chem.GetFormalCharge(molecule),
                "ligand_hydrogens_added": molecule.GetNumAtoms()
                - molecule.GetNumHeavyAtoms() - original_hydrogen_count, "atoms": atoms,
            }


def assess_torsion_preferences(item, _directory):
    if __package__:
        from .ligand_torsions import MAX_PENALTY, assess_torsions
    else:
        from ligand_torsions import MAX_PENALTY, assess_torsions

    details = assess_torsions(item["ligand_file"])
    return {MAX_PENALTY: details["max_penalty"],
            "rdkit_etkdg_profiled_bonds": details["profiled_bonds"],
            "rdkit_etkdg_unmeasured_bonds": details["unmeasured_bonds"]}, details


def assess_pose(item, settings, destination):
    metrics, evidence, errors = {}, {}, {}
    backends = (("buried_polar_atoms", assess_buried_polar_atoms), ("torsions", assess_torsion_preferences))
    for key, run in backends:
        if not settings[key]:
            continue
        try:
            measured, details = run(item, destination)
        except (OSError, RuntimeError, ValueError) as exc:
            errors[key] = str(exc)
            metrics[f"{key}_status"] = "unavailable"
            metrics[f"{key}_error"] = str(exc)
        else:
            metrics.update(measured)
            evidence[key] = details
            status = "measured"
            if key == "torsions" and not details["profiled_bonds"]:
                status = "no_matching_profiles" if details["eligible_bonds"] else "not_applicable"
            metrics[f"{key}_status"] = status
    (destination / "ligand_pose_assessment.json").write_text(json.dumps(
        {"source_candidate_id": item["candidate_id"], "ligand_identity_basis": item.get("ligand_identity_basis"),
         "evidence": evidence, "errors": errors}, indent=2) + "\n")
    if not evidence:
        raise ValueError(" ".join(errors.values()) or "Enable at least one assessment.")
    return metrics
