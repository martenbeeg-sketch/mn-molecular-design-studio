"""Translate canvas molecule wires to the prediction tiles' shared inputs."""
from __future__ import annotations

import re
from pathlib import Path

from mn_molecular_design_studio.batching import MAX_PREDICTION_ITEMS, sequence_tasks
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path

PROTEIN_PARTNER_TASKS = {"protein_protein", "protein_macrocyclic"}
WIRED_FIELDS = {
    "target": ("target_pdb", "target_chain_id"),
    "sequences": ("sequence_file", "target_protein_sequences"),
    "partners": ("partner_protein_sequences",),
    "compounds": ("compound_set_file", "ligand_ccd_codes", "ligand_smiles", "compound_name", "ligand_input_type"),
}


def sequence_collection(text):
    rows = sequence_tasks(text)
    if len(rows) > MAX_PREDICTION_ITEMS:
        raise ValueError(f"A sequence collection may contain at most {MAX_PREDICTION_ITEMS} records.")
    for row in rows:
        chains = [re.sub(r"\s+", "", chain).upper() for chain in row["protein_sequences"].split(":")]
        if not all(re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWYBXZJUO]+", chain) for chain in chains):
            raise ValueError(f"Sequence {row['name']} must contain amino-acid letters with colons between chains.")
        row["protein_sequences"] = ":".join(chains)
    return rows


def structure_collection(paths, *, require_files):
    from mn_molecular_design_studio.dataset_structure_input import COORDINATE_FORMATS

    if not paths or any(not isinstance(value, str) or Path(value).suffix.lower().lstrip(".") not in COORDINATE_FORMATS
                        for value in paths):
        raise ValueError("Choose one or more PDB or mmCIF structures.")
    if not require_files:
        return paths
    resolved = [resolve_stored_path(value, must_exist=True) for value in paths]
    if any(path is None or not path.is_file() for path in resolved):
        raise ValueError("A structure in this collection is unavailable.")
    return [str(path) for path in resolved]


STRUCTURE_SEQUENCE = "selected chains of the connected structure"


def target_sequence_source(params, ports):
    """The prediction adapter prioritizes wired records, then file records, then explicit text."""
    if "sequences" in ports:
        return "connected sequence collection"
    if params.get("sequence_file"):
        return "sequence file"
    if params.get("target_protein_sequences", "").strip():
        return "sequences entered in this step"
    if "target" in ports:
        return STRUCTURE_SEQUENCE
    return ""


def molecular_task(params, inputs, *, resolve_path):
    """Use a wire for its input field and keep saved settings as disconnected fallbacks."""
    task = dict(params)
    for port in inputs:
        for field in WIRED_FIELDS[port]:
            task[field] = ""
    if "compounds" in inputs:
        task["compound_set_file"] = inputs["compounds"]["tile_artifact"]["path"]
        task["ligand_input_type"] = "smiles"
    if "sequences" in inputs:
        task["target_sequence_records"] = inputs["sequences"]["sequence_set"]
    if "partners" in inputs:
        task["partner_sequence_records"] = inputs["partners"]["sequence_set"]
    if "target" in inputs:
        target = inputs["target"]["target"]
        chains = target["target_chains"]
        selected = [chain for chain in re.split(r"[,;\s]+", chains) if chain] if isinstance(chains, str) else chains
        task.update(target_pdb=target["target_pdb"], target_chain_id=",".join(selected))
        if target_sequence_source(params, inputs) == STRUCTURE_SEQUENCE:
            from mn_molecular_design_studio.engine.workflow_engine.workflows.design import _sequences_by_chain

            target_path = resolve_path(target["target_pdb"])
            sequences = _sequences_by_chain(Path(target_path))
            if not selected or any(not sequences.get(chain) for chain in selected):
                raise ValueError("Select protein chains in the connected Target Structure.")
            task["target_protein_sequences"] = ":".join(sequences[chain] for chain in selected)
    for field in ("target_pdb", "compound_set_file", "sequence_file"):
        value = str(task.get(field) or "").strip()
        task[field] = str(resolve_path(value)) if value else ""
    return task


def target_sequence_records(task):
    if task.get("target_sequence_records"):
        return task["target_sequence_records"]
    if task.get("sequence_file"):
        return sequence_tasks(Path(task["sequence_file"]).read_text())
    return []
