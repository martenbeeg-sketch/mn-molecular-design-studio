"""Contact inspection for the pose selected in a Results panel."""
from __future__ import annotations

import csv
import io
import mmap
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import streamlit as st


def _plip_pose_contacts(root, records, ligand_path):
    from rdkit import Chem

    from mn_molecular_design_studio.engine.workflow_engine.core.docker_runner import docker_host_user_args
    from mn_molecular_design_studio.engine.workflow_engine.tools import plip_report
    from mn_molecular_design_studio.md_trajectory_interactions import contact_csv
    from mn_molecular_design_studio.quality_tools import TOOLS

    ligand = Chem.MolFromMolFile(str(ligand_path), removeHs=False)
    if ligand is None:
        raise ValueError("The prepared ligand graph is unavailable.")
    atoms = [line for line in records if line.startswith(("ATOM  ", "HETATM"))]
    ligand_atoms = [line for line in atoms if line.startswith("HETATM") and line[17:20] == "LIG"]
    offset = len(atoms) - ligand.GetNumAtoms()
    if offset < 1 or len(ligand_atoms) != ligand.GetNumAtoms() or ligand_atoms != atoms[offset:]:
        raise ValueError("The prepared ligand does not match the selected complex.")
    bonds = []
    for line in Chem.MolToPDBBlock(ligand).splitlines():
        if line.startswith("CONECT"):
            ids = [int(line[start:start + 5]) + offset for start in range(6, len(line), 5)]
            bonds.append("CONECT" + "".join(f"{serial:5d}" for serial in ids))
    pdb = "\n".join([*atoms, *bonds, "END", ""])
    (root / "pose.pdb").write_text(pdb, encoding="utf-8")
    tool = Path(plip_report.__file__).resolve()
    command = ["docker", "run", "--rm", "--pull=never", "--network=none", "--cpus=1", *docker_host_user_args(),
               "-e", "OPENBLAS_NUM_THREADS=1", "-e", "OMP_NUM_THREADS=1", "-v", f"{root}:/work",
               "-v", f"{tool}:/plip_report.py:ro", "--entrypoint", "python3", TOOLS["plip"]["image"],
               "/plip_report.py", "/work/pose.pdb"]
    try:
        scored = subprocess.run(command, capture_output=True, text=True, timeout=60, check=False)
    except subprocess.TimeoutExpired as exc:
        raise ValueError("PLIP timed out on the selected pose.") from exc
    report = root / "report.xml"
    if scored.returncode or not report.is_file():
        detail = scored.stderr.strip().splitlines()
        raise ValueError(detail[-1] if detail else "PLIP did not produce an interaction report.")
    return pdb, contact_csv(plip_report.read_plip_report(report.read_bytes()))


def _ccd_descriptor(document, code):
    import gemmi

    for block in document:
        rows = block.find("_pdbx_chem_comp_descriptor.", ["comp_id", "type", "descriptor"])
        for row in rows:
            if row[0].upper() == code and row[1] == "SMILES_CANONICAL":
                return gemmi.cif.as_string(row[2])
    return ""


@st.cache_data(show_spinner=False, ttl=900, max_entries=64)
def _reference_ccd_smiles(code):
    import gemmi

    from mn_molecular_design_studio.native_cuda_prediction import CCD_PATH, REFERENCE_SUBDIR
    from mn_molecular_design_studio.runtime import reference_root

    if not re.fullmatch(r"[A-Z0-9]{1,8}", code):
        return ""
    path = reference_root() / REFERENCE_SUBDIR / CCD_PATH
    if not path.is_file():
        return ""
    marker = f"data_{code}\n".encode("ascii")
    with path.open("rb") as handle, mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ) as data:
        start = 0 if data[:len(marker)] == marker else data.find(b"\n" + marker) + 1
        if start == 0 and data[:len(marker)] != marker:
            return ""
        end = data.find(b"\ndata_", start + len(marker))
        text = data[start:end if end >= 0 else len(data)].decode("utf-8")
    return _ccd_descriptor(gemmi.cif.read_string(text), code)


@st.cache_data(show_spinner=False, ttl=900, max_entries=24)
def selected_pose_contacts(pose_name, pose_bytes, ligand_selection, receptor_name="", receptor_bytes=None, *,
                           method="native_ligand_interactions"):
    """Prepare and score only the supplied coordinate model, without saving a new job."""
    from mn_molecular_design_studio.docking_results import pdbqt_to_pdb
    from mn_molecular_design_studio.engine.workflow_engine.tools.ligand_interactions import PAIR_COLUMNS, classify_pose
    from mn_molecular_design_studio.engine.workflow_engine.workflows.quality_ligands import (
        _selected_model_pdb, prepare, prepared_pdbqt_smiles,
    )

    with TemporaryDirectory(prefix="studio-pose-contacts-") as directory:
        root = Path(directory)
        pose = root / Path(pose_name).name
        if pose.suffix.lower() == ".pdbqt" and len(re.findall(rb"(?m)^MODEL[ \t]+", pose_bytes)) > 1:
            raise ValueError("Choose an individually saved docking pose to inspect its contacts.")
        pose.write_bytes(pose_bytes)
        if not ligand_selection.get("smiles") and (code := ligand_selection.get("ccd")):
            import gemmi

            embedded = (_ccd_descriptor(gemmi.cif.read_file(str(pose)), code)
                        if pose.suffix.lower() in {".cif", ".mmcif"} else "")
            ligand_selection = {**ligand_selection, "smiles": embedded or _reference_ccd_smiles(code)}
        if not ligand_selection.get("smiles"):
            raise ValueError("The selected ligand needs saved SMILES or a matching CCD definition.")
        pdbqt = pose.suffix.lower() == ".pdbqt"
        if pdbqt:
            ligand_selection = {**ligand_selection, "smiles": prepared_pdbqt_smiles(pose, ligand_selection["smiles"])}
        candidate = {"complex_pdb": str(pose)}
        if receptor_bytes is not None:
            receptor = root / ("source-receptor" + Path(receptor_name).suffix.lower())
            receptor.write_bytes(receptor_bytes)
            if receptor.suffix == ".pdbqt":
                text = pdbqt_to_pdb(receptor_bytes.decode("utf-8"))
            else:
                text = _selected_model_pdb(receptor, "")
            receptor_pdb = root / "receptor.pdb"
            receptor_pdb.write_text(text, encoding="utf-8")
            candidate["target_pdb"] = str(receptor_pdb)

        item = {"id": "selected", "candidate_id": "selected"}
        ligand, receptor = prepare(item, candidate, root, ligand_selection=ligand_selection,
                                   keep_interaction_context=True, verify_ligand_identity=pdbqt)
        lines, serial = [], 0
        for line in Path(candidate["complex_pdb"]).read_text(encoding="utf-8").splitlines():
            if line.startswith(("ATOM  ", "HETATM")):
                serial += 1
                if serial > 99999:
                    raise ValueError("The selected complex exceeds the PDB atom-serial limit.")
                line = f"{line[:6]}{serial:5d}{line[11:]}"
            lines.append(line)
        if method == "plip":
            pdb, pairs = _plip_pose_contacts(root, lines, ligand)
            return pdb, pairs, item["smiles"]
        occupancy, _counts = classify_pose(receptor, ligand)
        pair_csv = io.StringIO()
        writer = csv.DictWriter(pair_csv, fieldnames=PAIR_COLUMNS)
        writer.writeheader()
        writer.writerows(occupancy.pair_rows())
        return "\n".join([*lines, ""]), pair_csv.getvalue(), item["smiles"]


def _show_pose_contacts(pose_name, pose_bytes, selection, key, *, receptor_name="", receptor_bytes=None):
    from mn_molecular_design_studio.ligand_pose_contacts import POSE_METHODS
    from mn_molecular_design_studio.ligand_pose_interactions_ui import render_pose_interactions

    method = st.selectbox("Interaction method", ("native_ligand_interactions", "plip"),
                          format_func=POSE_METHODS.get, key=key + "-method")
    try:
        with st.spinner("Calculating contacts for the selected pose…"):
            pdb, pairs, smiles = selected_pose_contacts(pose_name, pose_bytes, selection, receptor_name, receptor_bytes, method=method)
    except (ImportError, OSError, ValueError, RuntimeError) as exc:
        st.info(f"Ligand contacts are unavailable for this pose. {exc}")
        return
    render_pose_interactions(method, pdb, pairs, smiles=smiles, key=f"{key}-{method}")


def render_docking_interactions(pose_name, pose_bytes, receptor_name, receptor_bytes, compound_id, load_compounds, *, key):
    if not st.toggle("Inspect ligand interactions", key=key + "-inspect"):
        return
    try:
        compound_set = load_compounds()
        if compound_set is None:
            return
        if not isinstance(compound_set, dict) or compound_set.get("record_type") != "compound_set":
            raise ValueError("The consumed compound set does not identify this ligand.")
        matches = [item.get("smiles") for item in compound_set.get("compounds", [])
                   if isinstance(item, dict) and str(item.get("compound_id") or "") == compound_id]
        if len(matches) != 1 or not matches[0]:
            raise ValueError("The selected pose has no verified ligand identity in its saved compound set.")
    except (OSError, ValueError) as exc:
        st.info(f"Ligand contacts are unavailable for this pose. {exc}")
        return
    _show_pose_contacts(pose_name, pose_bytes, {"smiles": matches[0]}, key,
                        receptor_name=receptor_name, receptor_bytes=receptor_bytes)


def render_cofolding_interactions(pose_name, load_pose, candidate, *, key):
    from mn_molecular_design_studio.cofolding_results import compound_identity
    from mn_molecular_design_studio.complex_analysis_ui import _ligand_selection_for_component

    raw = candidate.get("raw_metadata") or {}
    ligands = [item for item in raw.get("components") or []
               if isinstance(item, dict) and item.get("type") == "small_molecule"]
    compound = compound_identity(candidate)
    if not (ligands or compound["smiles"] or raw.get("ligand_ccd_codes")):
        return
    if not st.toggle("Inspect ligand interactions", key=key + "-inspect"):
        return
    if ligands:
        selections = [_ligand_selection_for_component(ligand, ligands, raw) for ligand in ligands]
    else:
        smiles = compound["smiles"]
        chain = str(raw.get("ligand_chain") or "")
        codes = raw.get("ligand_ccd_codes") or []
        if isinstance(codes, str):
            codes = re.split(r"[,;:\s]+", codes.strip())
        selections = []
        for item in codes:
            code = item.get("code") if isinstance(item, dict) else item
            if isinstance(code, str) and code:
                selections.append({"smiles": "", "chain": str(item.get("id") or "") if isinstance(item, dict) else "",
                                   "residue_key": "", "ccd": code.upper()})
        recorded_smiles = raw.get("ligand_smiles")
        for item in recorded_smiles if isinstance(recorded_smiles, list) else []:
            if isinstance(item, dict) and item.get("smiles"):
                selections.append({"smiles": item["smiles"], "chain": str(item.get("id") or ""),
                                   "residue_key": "", "ccd": ""})
        if smiles and ";" not in smiles and not any(item["smiles"] == smiles for item in selections):
            selections.insert(0, {"smiles": smiles, "chain": chain, "residue_key": "", "ccd": ""})
    if not selections:
        st.info("The selected model needs a recorded ligand identity.")
        return
    selected = 0 if len(selections) == 1 else st.selectbox(
        "Ligand in selected model", list(range(len(selections))), key=key + "-ligand",
        format_func=lambda index: (selections[index]["residue_key"] or selections[index]["chain"]
                                   or selections[index]["ccd"] or f"Ligand {index + 1}"),
    )
    try:
        content = load_pose()
    except OSError as exc:
        st.info(f"Ligand contacts are unavailable for this model. {exc}")
        return
    _show_pose_contacts(pose_name, content, selections[selected], f"{key}-{selected}")
