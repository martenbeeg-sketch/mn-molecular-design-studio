"""Translate the common Dataset numbering contract into MD's ordered protein axis."""

import hashlib
from pathlib import Path
import re

from mn_molecular_design_studio.md_residue_numbering import protein_residue_name, validate_residue_mapping
from mn_molecular_design_studio.target_residue_numbering import FIELD, author_labels, protein_residue_inventory


def md_residue_mapping(path: Path, numbering: dict):
    """Build the complete ordered map verified again by the trajectory analyzer."""
    content = path.read_bytes()
    digest = hashlib.sha256(content).hexdigest()
    labels = author_labels(numbering, digest)
    ordered = [label for rows in protein_residue_inventory(content, path.name).values() for label, _ in rows]
    if any(label not in labels for label in ordered):
        raise ValueError("The author reference does not cover the complete simulated protein axis.")
    rows = []
    for index, key in enumerate(ordered, start=1):
        row = {"structure_index": index}
        for prefix, label in (("structure", key), ("native", labels[key])):
            chain, number, name = label.split(":")
            residue = re.fullmatch(r"(-?\d+)([A-Za-z]?)", number)
            if residue is None:
                raise ValueError("The MD adapter cannot represent this insertion code.")
            row.update({
                f"{prefix}_chain": chain, f"{prefix}_residue_number": int(residue[1]),
                f"{prefix}_insertion_code": residue[2], f"{prefix}_residue_name": name,
            })
        rows.append(row)
    return validate_residue_mapping({
        "schema_version": 1, "source_label": numbering["reference_label"],
        "source_coordinate_sha256": digest, "target_reference_sha256": numbering["reference_sha256"],
        "residues": rows,
    })


def mapped_md_input(run, path: Path, *, lookup=None):
    """Load a frozen job map or a registry match scoped to the job owner."""
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json
    from mn_molecular_design_studio.evaluations import file_digest
    from mn_molecular_design_studio.target_residue_numbering_database import numbering_lookup_for_job

    digest = file_digest(path)
    frozen = read_json(run / "metadata.json").get(FIELD)
    numbering = frozen if isinstance(frozen, dict) and frozen.get("model_sha256") == digest else None
    if not numbering:
        lookup = lookup or numbering_lookup_for_job(run)
        numbering = lookup(digest) if lookup else None
    return md_residue_mapping(path, numbering) if numbering else None


def mapped_md_source(source, trajectory, topology, existing, *, lookup):
    """Project legacy production numbering through a verified source snapshot."""
    if existing and existing.get("target_reference_sha256"):
        return existing
    relative = trajectory.relative_to(source).parts
    root = source.joinpath(*relative[:3]) if relative[:2] == ("artifacts", "legacy") and len(relative) >= 4 else source
    # Match the actual topology first. If production renumbered it, the
    # existing ordered map must identify the exact unsolvated protein input.
    for path in (topology, root / "artifacts/input/complex.pdb", root / "input/complex.pdb",
                 root / "prepared_complex.pdb"):
        if not path.is_file() or path.suffix.casefold() not in {".pdb", ".ent"} or not path.resolve().is_relative_to(root):
            continue
        proposed = mapped_md_input(root, path, lookup=lookup)
        if not proposed:
            continue
        if path == topology:
            return proposed
        if not existing:
            continue
        original_rows = validate_residue_mapping(existing)["residues"]
        if len(original_rows) != len(proposed["residues"]):
            continue

        def identity(row, prefix):
            return (row.get(prefix + "_chain") or "_", row[prefix + "_residue_number"],
                    row.get(prefix + "_insertion_code") or "", protein_residue_name(row[prefix + "_residue_name"]))

        if all(identity(row, "native") == identity(parent, "structure")
               for row, parent in zip(original_rows, proposed["residues"], strict=True)):
            rows = []
            for row, parent in zip(original_rows, proposed["residues"], strict=True):
                rows.append({**row, **{key: value for key, value in parent.items() if key.startswith("native_")}})
            return validate_residue_mapping({**existing, "source_label": proposed["source_label"],
                    "source_coordinate_sha256": proposed["source_coordinate_sha256"],
                    "target_reference_sha256": proposed["target_reference_sha256"], "residues": rows})
    return existing


def project_saved_md_labels(structural, numbering):
    """Relabel stored values when the full recorded protein axis matches exactly."""
    if not numbering or not isinstance(structural, dict):
        return structural
    recorded = structural.get("residue_numbering") or {}
    if recorded.get("target_reference_sha256"):
        return structural
    aliases = {}
    for model, author in numbering["residues"].items():
        chain, residue, name = model.split(":")
        author_chain, author_residue, author_name = author.split(":")
        aliases[model] = author
        aliases[f"{name}{residue} · chain {chain}"] = f"{author_name}{author_residue} · chain {author_chain}"
    axis = (structural.get("rmsf") or {}).get("residues") or []
    if not axis or len(axis) != len(numbering["residues"]) or len(set(axis)) != len(axis):
        return structural
    matched = {key: aliases[key] for key in axis if key in aliases}
    if len(matched) != len(axis) or len(set(matched.values())) != len(axis):
        return structural

    def relabel(value):
        if isinstance(value, dict):
            return {aliases.get(key, key): relabel(item) for key, item in value.items()}
        if isinstance(value, list):
            return [relabel(item) for item in value]
        return aliases.get(value, value) if isinstance(value, str) else value

    result = relabel(structural)
    result["residue_numbering"] = {
        **recorded, "scheme": "source_author", "source_label": numbering["reference_label"],
        "source_coordinate_sha256": numbering["model_sha256"], "target_reference_sha256": numbering["reference_sha256"],
    }
    return result


def display_md_labels(structural, provenance, *, user, database=None):
    """Use a visible verified reference for this recorded preparation only."""
    from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
    from mn_molecular_design_studio.target_residue_numbering_database import saved_target_residue_numbering

    if not user or not isinstance(provenance, dict):
        return structural
    digest = provenance.get("prepared_target_sha256") or provenance.get("sha256")
    if not isinstance(digest, str) or not re.fullmatch(r"[a-f0-9]{64}", digest):
        return structural
    database = database or ReadOnlyLibrary()
    if not database.path.is_file():
        return structural
    try:
        numbering = saved_target_residue_numbering(database, user, digest)
    except (OSError, RuntimeError, ValueError):
        return structural
    return project_saved_md_labels(structural, numbering)
