"""Molecular input preparation shared by HTTP and Streamlit clients."""
from __future__ import annotations

import io
import re
from pathlib import Path

from Bio.PDB.Polypeptide import is_aa, is_nucleic


def _polymer_residue(residue):
    return is_aa(residue) or is_nucleic(residue)


def coordinate_chain_ranges(data, filename):
    """Return author residue bounds for polymer chains, plus non-polymer-only chains."""
    from mn_molecular_design_studio.molecule_imports import read_coordinate_structure

    model = next(read_coordinate_structure(data, filename).get_models())
    ranges = {}
    for chain in model:
        if len(chain):
            positions = [residue.id[1] for residue in chain if _polymer_residue(residue)]
            ranges[chain.id.strip() or "_"] = (min(positions), max(positions)) if positions else None
    return ranges


def cropped_record(record, chains, *, model=None, model_number=None, select_components=True, document=None):
    """Create an exact single-model import and check its saved component identities."""
    from Bio.PDB import PDBIO, MMCIFIO, Select
    from mn_molecular_design_studio import molecule_imports
    from mn_molecular_design_studio.preparation_history import extend_history, sha256

    components = [row for row in record["components"] if row["chain"] in chains]
    if not components:
        raise ValueError("Select at least one chain.")
    if set(chains) - {row["chain"] for row in components}:
        raise ValueError("A selected chain is not part of this molecule.")
    name = record["name"] + " · " + "+".join(chains)
    if not record.get("files"):
        return {**record, "name": name, "components": components, "files": []}

    source = record["files"][0]
    data = source.get("content") or Path(source["path"]).read_bytes()
    filename = source.get("name") or source["path"]
    if model is None:
        structure, document = molecule_imports.read_coordinate_file(data, filename)
        models = list(structure.get_models())
        if len(models) != 1:
            raise ValueError("Select one coordinate model before choosing chains.")
        model = models[0]
    polymers = {row["chain"] for row in components if row["type"] != "small_molecule"}
    ligands = {(row.get("residue_key"), row.get("ccd")) for row in components if row["type"] == "small_molecule"}

    class Selection(Select):
        def accept_model(self, candidate):
            return candidate.id == model.id

        def accept_residue(self, residue):
            if not select_components:
                return True
            chain = residue.parent.id.strip() or "_"
            locator = f"{chain}:{residue.id[1]}{residue.id[2].strip()}"
            return ((chain in polymers and _polymer_residue(residue))
                    or (locator, residue.resname.strip().upper()) in ligands)

    cif = Path(filename).suffix.lower() in {".cif", ".mmcif"}
    writer, buffer = MMCIFIO() if cif else PDBIO(), io.StringIO()
    writer.set_structure(model.get_parent())
    try:
        writer.save(buffer, Selection())
    except (ValueError, TypeError, RuntimeError) as exc:
        raise ValueError(f"Could not export the selected coordinates from {filename}: {exc}") from exc
    content = buffer.getvalue().encode()
    saved, = molecule_imports.parse_structure(content, filename, require_model_selection=True)
    identity = lambda rows: sorted((c["chain"], c["type"], c.get("sequence"), c.get("ccd")) for c in rows)
    if identity(components) != identity(saved["components"]):
        raise ValueError("The exported coordinates differ from the selected components. Review the chain IDs.")
    file = saved["files"][0]
    file.update({key: source[key] for key in ("pdb_id", "source_filename", "source_model_number", "source_sha256",
                                               "archive_member", "source_model_id") if key in source})
    file.setdefault("source_sha256", sha256(data))
    # Bio.PDB exports coordinates without the original missing-residue table.
    # Retain only evidence for the selected polymer chains and file model.
    from mn_molecular_design_studio.coordinate_coverage import deposition_sites

    annotations = source.get("deposited_sites") or deposition_sites(document or {}, filename, model.serial_num or 1)
    retained = [row for row in annotations if row[0] in polymers]
    if retained:
        file["deposited_sites"] = retained
    steps = []
    if model_number is not None:
        file.update(source_model_number=model_number, source_model_id=model.serial_num)
        steps.append({"label": "Select model", "details": {"number": model_number, "file_id": model.serial_num}})
    if select_components:
        steps.append({"label": "Select chains", "details": {"chains": list(chains)}})
    file.update(label="Cropped structure" if select_components else f"Model {model_number}",
                preparation_history=extend_history(source.get("preparation_history"), sha256(data), sha256(content), steps))
    return {**record, "name": name, "components": components, "files": [file], "model_id": saved["model_id"]}


def parse_residue_ranges(text):
    """Parse author-numbered inclusion ranges such as '12-30, 45-60'."""
    ranges = []
    for part in text.split(","):
        match = re.fullmatch(r"\s*(-?\d+)\s*(?:[-–]\s*(-?\d+))?\s*", part)
        if not match:
            raise ValueError("Enter comma-separated residue numbers or ranges, such as 12–30, 45–60.")
        start, end = match.groups()
        ranges.append((int(start), int(end or start)))
    return tuple(ranges)


def site_id(residue):
    chain = residue.parent.id.strip() or "_"
    group, number, insertion = residue.id
    return (chain, group.strip(), number, insertion.strip())


def prepare_coordinate_subset(data, filename, ranges, *, remove_waters=True, remove_nonpolymer=False,
                              output_format=None, conformations=None):
    """Trim polymer ranges and apply water and ligand choices independently."""
    from Bio.PDB import MMCIFIO, PDBIO, Select

    from mn_molecular_design_studio.molecule_imports import read_coordinate_structure

    cif = Path(filename).suffix.lower() in {".cif", ".mmcif"}
    structure = read_coordinate_structure(data, filename)
    segments = {
        chain: () if bounds is None else (bounds,) if bounds and isinstance(bounds[0], int) else bounds
        for chain, bounds in ranges.items()
    }
    if not segments or any(start > end for spans in segments.values() for start, end in spans):
        raise ValueError("Select at least one chain with a valid residue range.")

    class Subset(Select):
        def accept_model(self, model):
            return model.id == 0

        def accept_residue(self, residue):
            chain = residue.parent.id.strip() or "_"
            if chain not in segments:
                return False
            if residue.resname.strip().upper() in {"HOH", "WAT", "DOD"}:
                return not remove_waters
            if _polymer_residue(residue):
                return any(start <= residue.id[1] <= end for start, end in segments[chain])
            return not remove_nonpolymer

        def accept_atom(self, atom):
            if not conformations or not atom.altloc.strip():
                return True
            choice = conformations.get(site_id(atom.parent))
            if choice is None:
                return True
            if atom.altloc.strip() != choice:
                return False
            # This writer owns a fresh parse. A resolved position becomes an ordinary
            # atom so downstream PDB readers will also retain B or C coordinates.
            atom.set_altloc(" ")
            return True

    writer = MMCIFIO() if (output_format == "cif" or (output_format is None and cif)) else PDBIO()
    writer.set_structure(structure)
    buffer = io.StringIO()
    writer.save(buffer, Subset())
    return buffer.getvalue().encode("utf-8")
