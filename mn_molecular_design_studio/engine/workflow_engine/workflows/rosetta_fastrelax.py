"""Refine one saved protein–ligand pose with CPU Rosetta FastRelax."""

from collections import defaultdict
import math
from pathlib import Path
import subprocess
import sys


ROSETTA = Path("/rosetta")
RESIDUE = "XLG"
BACKBONE = {"N", "CA", "C", "O", "OXT"}


def protocol_xml(repeats, pocket_radius, ligand_chain):
    selectors = '<ResidueName name="ligand" residue_name3="XLG"/>'
    moves = '<ResidueSelector selector="ligand" chi="true" bb="false"/>'
    if pocket_radius:
        selectors += (f'<Neighborhood name="pocket" selector="ligand" distance="{pocket_radius}" '
                      'include_focus_in_subset="false"/>')
        moves += '<ResidueSelector selector="pocket" chi="true" bb="false"/>'
    return f"""<ROSETTASCRIPTS>
  <SCOREFXNS><ScoreFunction name="score" weights="ref2015"/></SCOREFXNS>
  <RESIDUE_SELECTORS>{selectors}</RESIDUE_SELECTORS>
  <MOVERS>
    <FastRelax name="local" scorefxn="score" repeats="{repeats}" disable_design="true"
               movemap_disables_packing_of_fixed_chi_positions="true">
      <MoveMap bb="false" chi="false" jump="false">{moves}</MoveMap>
    </FastRelax>
    <InterfaceScoreCalculator name="interface" chains="{ligand_chain}" scorefxn="score"/>
  </MOVERS>
  <PROTOCOLS><Add mover="local"/><Add mover="interface"/></PROTOCOLS>
  <OUTPUT scorefxn="score"/>
</ROSETTASCRIPTS>
"""


def _run(arguments, directory, log_name, timeout):
    log = directory / log_name
    with log.open("w") as stream:
        result = subprocess.run(arguments, cwd=directory, stdout=stream, stderr=subprocess.STDOUT, timeout=timeout)
    if result.returncode:
        with log.open("rb") as stream:
            stream.seek(max(0, log.stat().st_size - 4000))
            detail = stream.read().decode(errors="replace").strip()
        raise ValueError(f"{log_name} failed with status {result.returncode}. {detail}")


def _atoms(text, record):
    return [line for line in text.splitlines() if line.startswith(record)]


def _xyz(line):
    return tuple(float(line[start:start + 8]) for start in (30, 38, 46))


def _named_atoms(lines):
    atoms = {}
    for line in lines:
        if line[76:78].strip() in {"H", "D"}:
            continue
        key = line[12:16].strip()
        if key in atoms:
            raise ValueError("Rosetta returned ambiguous ligand atom names.")
        atoms[key] = line
    return atoms


def _protein_key(line):
    return line[12:16].strip(), line[17:27]


def same_backbone_frame(original, refined):
    """Match the unchanged protein backbone to the receptor used by the query."""
    def coordinates(path):
        atoms = {}
        for line in _atoms(path.read_text(), "ATOM  "):
            key = _protein_key(line)
            if key[0] in BACKBONE:
                if key in atoms:
                    return {}
                atoms[key] = _xyz(line)
        return atoms

    reference, current = coordinates(original), coordinates(refined)
    return bool(reference) and reference.keys() == current.keys() and all(
        math.dist(reference[key], current[key]) <= 0.003 for key in reference)


def _final_score(path, field="total_score"):
    header = None
    for line in path.read_text().splitlines():
        if line.startswith("SCORE:"):
            fields = line.split()[1:]
            if "description" in fields:
                if field not in fields:
                    raise ValueError(f"Rosetta score table is missing {field}.")
                header = fields.index(field)
            elif header is not None:
                score = float(fields[header])
                if math.isfinite(score):
                    return score
    raise ValueError("Rosetta did not return a finite FastRelax score.")


def evaluate_pose(item, settings, output):
    from rdkit import Chem

    receptor = Path(item["receptor_file"]).read_text()
    if _atoms(receptor, "HETATM"):
        raise ValueError("FastRelax currently requires a prepared protein receptor without waters, ions, or cofactors.")
    protein = _atoms(receptor, "ATOM  ")
    if not protein or any(line[16:17] != " " for line in protein):
        raise ValueError("Use a prepared protein receptor with one resolved conformation per atom.")
    ligand_chain = next((chain for chain in "LZBCDEFGHIJKLMNOPQRSTUVWXYA"
                         if chain not in {line[21] for line in protein}), None)
    if ligand_chain is None:
        raise ValueError("No unused PDB chain is available for the ligand.")
    ligand = next(iter(Chem.SDMolSupplier(str(item["ligand_file"]), removeHs=False)), None)
    if ligand is None or ligand.GetNumConformers() != 1 or not ligand.GetConformer().Is3D():
        raise ValueError("FastRelax needs one sanitized 3D ligand SDF with its intended protonation and stereochemistry.")
    ligand = Chem.RemoveHs(ligand)
    parameter_input = Chem.AddHs(ligand, addCoords=True)
    with Chem.SDWriter(str(output / "parameter_input.sdf")) as writer:
        writer.SetKekulize(False)
        writer.write(parameter_input)
    _run([sys.executable, str(ROSETTA / "source/scripts/python/public/molfile_to_params.py"),
          "-n", RESIDUE, "-p", "ligand", "--chain=" + ligand_chain, "--clobber",
          "--recharge=" + str(Chem.GetFormalCharge(ligand)), "parameter_input.sdf"], output, "parameterization.log", 60)
    prepared_ligand = _atoms((output / "ligand_0001.pdb").read_text(), "HETATM")
    names = _named_atoms(prepared_ligand)
    coordinates = ligand.GetConformer()
    atom_order = []
    remaining = set(names)
    for position in coordinates.GetPositions():
        matches = [name for name in remaining if math.dist(position, _xyz(names[name])) <= 0.002]
        if len(matches) != 1:
            raise ValueError("Rosetta ligand parameters could not be mapped to the input pose coordinates.")
        atom_order.append(matches[0])
        remaining.remove(matches[0])
    if remaining:
        raise ValueError("Rosetta ligand parameterization changed the heavy-atom count.")

    (output / "input.pdb").write_text("\n".join([*protein, "TER", *prepared_ligand, "END", ""]))
    pocket_radius = settings["pocket_radius"]
    (output / "protocol.xml").write_text(protocol_xml(settings["relax_repeats"], pocket_radius, ligand_chain))
    (output / "scores.sc").unlink(missing_ok=True)
    _run([str(ROSETTA / "source/bin/rosetta_scripts.linuxgccrelease"), "-database", str(ROSETTA / "database"),
          "-s", "input.pdb", "-parser:protocol", "protocol.xml", "-extra_res_fa", "ligand.params",
          "-constant_seed", "-jran", str(13447 + int(item["id"].split("_")[-1])),
          "-nstruct", "1", "-overwrite", "-out:file:scorefile", "scores.sc"], output, "rosetta.log", 1800)
    refined = (output / "input_0001.pdb").read_text()
    relaxed_ligand = _named_atoms([line for line in _atoms(refined, "HETATM")
                                   if line[17:20].strip() == RESIDUE and line[21] == ligand_chain])
    if relaxed_ligand.keys() != names.keys():
        raise ValueError("Rosetta changed the set of ligand heavy atoms.")
    displacements = []
    for index, name in enumerate(atom_order):
        position = _xyz(relaxed_ligand[name])
        displacements.append(math.dist(coordinates.GetAtomPosition(index), position))
        coordinates.SetAtomPosition(index, position)
    observed = Chem.Mol(ligand)
    Chem.AssignStereochemistryFrom3D(observed, replaceExistingTags=True)
    if not observed.HasSubstructMatch(ligand, useChirality=True):
        raise ValueError("FastRelax changed the recorded ligand stereochemistry.")
    with Chem.SDWriter(str(output / "refined_ligand.sdf")) as writer:
        writer.write(ligand)

    input_heavy = [line for line in protein if line[76:78].strip() not in {"H", "D"}]
    by_key = {_protein_key(line): line for line in _atoms(refined, "ATOM  ")}
    if any(_protein_key(line) not in by_key for line in input_heavy):
        raise ValueError("Rosetta did not preserve the prepared receptor’s heavy-atom identities.")
    backbone_shift = max(
        math.dist(_xyz(line), _xyz(by_key[_protein_key(line)]))
        for line in input_heavy if _protein_key(line)[0] in BACKBONE
    )
    if backbone_shift > 0.003:
        raise ValueError(f"FastRelax moved fixed protein backbone atoms by up to {backbone_shift:.3f} Å.")
    if pocket_radius:
        # Keep source residue numbers, atom names, and atom properties.
        residues = defaultdict(list)
        for line in input_heavy:
            residues[line[17:27]].append(line[:30] + by_key[_protein_key(line)][30:54] + line[54:])
        for line in by_key.values():
            if line[76:78].strip() in {"H", "D"} and line[17:27] in residues:
                residues[line[17:27]].append(line)
        refined_protein = [line for residue in residues.values() for line in residue]
        receptor_rows = [line[:6] + f"{index:5d}" + line[11:]
                         for index, line in enumerate(refined_protein, 1)]
        (output / "refined_receptor.pdb").write_text("\n".join([*receptor_rows, "TER", "END", ""]))
    else:
        heavy_shift = max(math.dist(_xyz(line), _xyz(by_key[_protein_key(line)])) for line in input_heavy)
        if heavy_shift > 0.003:
            raise ValueError(f"FastRelax moved fixed receptor atoms by up to {heavy_shift:.3f} Å.")
        refined_protein = protein
        (output / "refined_receptor.pdb").write_text(receptor)
    ligand_pdb = ["HETATM" + line[6:17] + "LIG " + ligand_chain + "   1" + line[26:]
                  for line in _atoms(Chem.MolToPDBBlock(ligand), ("ATOM  ", "HETATM"))]
    complex_rows = [line[:6] + f"{index:5d}" + line[11:]
                    for index, line in enumerate([*refined_protein, *ligand_pdb], 1)]
    (output / "refined_complex.pdb").write_text("\n".join([*complex_rows, "END", ""]))
    return {
        "rosetta_fastrelax_total_reu": _final_score(output / "scores.sc"),
        "rosetta_ligand_interface_reu": _final_score(output / "scores.sc", "interface_delta_" + ligand_chain),
        "rosetta_fastrelax_ligand_rmsd_angstrom": math.sqrt(sum(d*d for d in displacements) / len(displacements)),
        "rosetta_fastrelax_backbone_max_shift_angstrom": backbone_shift,
    }
