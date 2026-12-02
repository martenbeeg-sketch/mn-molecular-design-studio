"""Transfer a prepared Amber simulation system without reparameterizing it."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from zipfile import BadZipFile, ZIP_DEFLATED, ZipFile

AMBER_TOPOLOGIES = ("complex.prmtop", "com.prmtop", "rec.prmtop", "lig.prmtop")
_FILES = (*AMBER_TOPOLOGIES, "complex.inpcrd", "complex_solvated.pdb", "ligand.mol2", "ligand.frcmod")
PREPARATION_SETTINGS = (
    "ligand_key", "forcefield_method", "protein_forcefield_method", "water_model",
    "box_shape", "padding_nm", "ionic_strength", "charge_method",
)
ORIGINAL_INPUTS = {"complex_pdb": "complex.pdb", "ligand_sdf": "ligand.sdf"}
AMBERTOOLS_BACKEND = "ambertools_mmpbsa"
_LIMIT = 64 * 1024 * 1024


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def amber_topology_digest(data: bytes) -> str:
    """Ignore Amber's timestamp in the version line, keeping all topology data."""
    if not data.startswith(b"%VERSION ") or b"\n%FLAG " not in data:
        raise ValueError("An Amber topology is missing its version or topology fields.")
    return _digest(data.partition(b"\n")[2])


def _identity(complex_pdb, ligand_sdf, settings):
    return {
        "complex_sha256": _digest(Path(complex_pdb).read_bytes()),
        "ligand_sha256": _digest(Path(ligand_sdf).read_bytes()),
        "parameters": {key: settings[key] for key in PREPARATION_SETTINGS},
    }


def export_amber_system(run_dir: Path, destination: Path) -> None:
    """Package the exact production and endpoint inputs of a completed OpenMM run."""
    inputs = run_dir / "artifacts/input"
    md = run_dir / "artifacts/md"
    settings = json.loads((inputs / "openmm_config.json").read_text())
    result = json.loads((md / "result.json").read_text())
    topology = result.get("ambertools_topology") or {}
    if result.get("success") is not True or topology.get("status") != "success":
        raise ValueError("Select a successful Amber system preparation or OpenMM run.")
    metadata = {
        "schema_version": 1, "source_run_id": run_dir.name,
        "identity": _identity(inputs / "complex.pdb", inputs / "ligand.sdf", settings),
        "solvation": topology["solvation"],
    }
    paths = {name: md / "ambertools_topology" / name for name in _FILES}
    if sum(path.stat().st_size for path in paths.values()) > _LIMIT:
        raise ValueError("The prepared Amber system exceeds the transfer limit.")
    with ZipFile(destination, "x", compression=ZIP_DEFLATED) as archive:
        metadata["sha256"] = {}
        for name, path in paths.items():
            data = path.read_bytes()
            metadata["sha256"][name] = _digest(data)
            archive.writestr(name, data)
        archive.writestr("manifest.json", json.dumps(metadata))


def _read_manifest(archive):
    entries = archive.infolist()
    expected = {"manifest.json", *_FILES}
    if (len(entries) != len(expected) or {item.filename for item in entries} != expected
            or sum(item.file_size for item in entries) > _LIMIT):
        raise ValueError("The prepared Amber system has an unexpected file inventory or size.")
    manifest = json.loads(archive.read("manifest.json"))
    if manifest["schema_version"] != 1:
        raise ValueError("The prepared Amber system archive version is unsupported.")
    return manifest


def original_input_paths(archive_path: Path) -> dict[str, Path]:
    """The preparation job keeps its exact source coordinates beside the archive."""
    return {key: archive_path.parent / "input" / name for key, name in ORIGINAL_INPUTS.items()}


def connected_openmm_inputs(archive_path: Path) -> dict:
    """Read the preparation settings and input coordinates from a graph-produced archive."""
    inputs = original_input_paths(archive_path)
    if any(not path.is_file() for path in inputs.values()):
        raise ValueError("The prepared Amber system is missing its original complex PDB or ligand SDF. Rerun Prepare Amber system.")
    try:
        with ZipFile(archive_path) as archive:
            identity = _read_manifest(archive)["identity"]
        settings = {key: identity["parameters"][key] for key in PREPARATION_SETTINGS}
        if identity != _identity(inputs["complex_pdb"], inputs["ligand_sdf"], settings):
            raise ValueError("The prepared Amber system does not match its saved complex and ligand.")
    except (BadZipFile, KeyError, TypeError) as exc:
        raise ValueError("The prepared Amber system archive is invalid.") from exc
    return {
        **{key: str(path) for key, path in inputs.items()}, **settings,
        "prepared_amber_system_file": str(archive_path), "mmgbsa_backend": AMBERTOOLS_BACKEND,
    }


def read_amber_system(path: Path, complex_pdb: Path, ligand_sdf: Path, settings: dict):
    """Verify the archived system matches the current molecular and preparation inputs."""
    if settings.get("mmgbsa_backend") != AMBERTOOLS_BACKEND:
        raise ValueError("A prepared Amber system requires the AmberTools backend.")
    try:
        with ZipFile(path) as archive:
            manifest = _read_manifest(archive)
            if manifest["identity"] != _identity(complex_pdb, ligand_sdf, settings):
                raise ValueError("The prepared Amber system disagrees with the requested inputs or preparation settings.")
            files = {name: archive.read(name) for name in _FILES}
    except (BadZipFile, KeyError, TypeError) as exc:
        raise ValueError("The prepared Amber system archive is invalid.") from exc
    if manifest.get("sha256") != {name: _digest(data) for name, data in files.items()}:
        raise ValueError("The prepared Amber system failed its checksum check.")
    provenance = {
        "source_run_id": manifest["source_run_id"], "solvation": manifest["solvation"],
        "topology_sha256": {name: amber_topology_digest(files[name]) for name in AMBER_TOPOLOGIES},
        "coordinates_sha256": manifest["sha256"]["complex.inpcrd"],
    }
    return files, provenance
