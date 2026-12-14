"""Preserve full FreeBindCraft AF2 confidence with its residue order."""

import json
import logging
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np


def _residue_order(pdb: Path) -> tuple[tuple[str, str, str], ...]:
    with pdb.open() as handle:
        return tuple(dict.fromkeys(
            (line[21], line[22:27].strip(), line[17:20].strip())
            for line in handle if line.startswith("ATOM  ")
        ))


def write_prediction_pae(pdb: str | Path, pae) -> Path | None:
    """Export the unrelaxed AF2 prediction's matrix in PDB record order."""
    pdb = Path(pdb)
    temporary = None
    try:
        residues = _residue_order(pdb)
        matrix = np.asarray(pae, dtype=np.float32)
        if not residues or matrix.shape != (len(residues), len(residues)) or not np.isfinite(matrix).all():
            raise ValueError(f"matrix shape or values do not match {len(residues)} PDB residues")
        destination = pdb.with_suffix(".pae.npz")
        with NamedTemporaryFile(dir=pdb.parent, prefix=f".{pdb.stem}-pae-", delete=False) as handle:
            temporary = Path(handle.name)
            np.savez(handle, pae=matrix, pdb_residues=np.asarray(residues))
        temporary.replace(destination)
        return destination
    except (OSError, ValueError, TypeError) as exc:
        logging.getLogger(__name__).warning("FreeBindCraft PAE unavailable for %s: %s", pdb.name, exc)
        return None
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def export_paired_prediction_pae(prediction_pdb: Path, candidate_pdb: Path) -> Path | None:
    """Publish AF2 JSON only when the saved structure keeps the prediction's residue order."""
    source = prediction_pdb.with_suffix(".pae.npz")
    temporary = None
    try:
        prediction_order = _residue_order(prediction_pdb)
        candidate_order = _residue_order(candidate_pdb)
        # Relaxation can renumber a chain while keeping its residues in order.
        if [(chain, residue) for chain, _, residue in candidate_order] != [
            (chain, residue) for chain, _, residue in prediction_order
        ]:
            return None
        with np.load(source, allow_pickle=False) as record:
            matrix = record["pae"]
            if (not prediction_order or matrix.shape != (len(prediction_order), len(prediction_order))
                    or not np.isfinite(matrix).all()
                    or not np.array_equal(record["pdb_residues"], np.asarray(prediction_order))):
                return None
        destination = candidate_pdb.with_suffix(".pae.json")
        with NamedTemporaryFile(mode="w", encoding="utf-8", dir=candidate_pdb.parent,
                                prefix=f".{candidate_pdb.stem}-pae-", delete=False) as handle:
            temporary = Path(handle.name)
            json.dump({"predicted_aligned_error": matrix.tolist(), "pdb_residues": candidate_order},
                      handle, separators=(",", ":"), allow_nan=False)
        temporary.replace(destination)
        return destination
    except (OSError, ValueError, KeyError, TypeError):
        return None
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
