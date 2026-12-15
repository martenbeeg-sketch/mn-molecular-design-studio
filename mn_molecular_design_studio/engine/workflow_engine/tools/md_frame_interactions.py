"""Score the archived dry trajectory frames with one installed interaction engine."""
from __future__ import annotations

import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

if __package__:
    from .md_contact_frames import frame_pdb, renumber_frame_atoms
    from .plip_report import score_plip
else:
    from md_contact_frames import frame_pdb, renumber_frame_atoms
    from plip_report import score_plip


def _pandamap(path):
    from pandamap.core import HybridProtLigMapper

    mapper = HybridProtLigMapper(str(path), ligand_resname="LIG")
    mapper.detect_interactions()
    rows = []
    for kind, interactions in mapper.interactions.items():
        for contact in interactions:
            residue = contact.get("protein_residue")
            if residue is None:
                continue
            names = {}
            for key in ("protein_atom", "ligand_atom"):
                atom = contact.get(key)
                if hasattr(atom, "get_name"):
                    names[key] = atom.get_name()
            distance = float(contact.get("distance", math.nan))
            rows.append({
                "interaction_type": kind.replace("_", " "),
                "protein_chain": residue.parent.id.strip(),
                "protein_residue_number": f"{residue.id[1]}{residue.id[2].strip()}",
                "protein_residue_name": residue.resname,
                "distance_angstrom": distance if math.isfinite(distance) else "",
                "native_fields_json": json.dumps(names),
            })
    return rows


def _score(task):
    method, template, frame = task
    try:
        with TemporaryDirectory(prefix="md-frame-") as temporary:
            path = Path(temporary) / "frame.pdb"
            path.write_text(frame_pdb(template, frame), encoding="utf-8")
            rows = {"plip": score_plip, "pandamap": _pandamap}[method](path)
        return {"source_index": frame["source_index"], "time_ns": frame["time_ns"], "contacts": rows}
    except Exception as exc:
        return {"source_index": frame["source_index"], "time_ns": frame["time_ns"], "error": str(exc)[:500]}


def main(method, archive, output, workers):
    template = (archive / "complex.pdb").read_text(encoding="utf-8")
    if method == "plip":
        # PLIP renumbers atom records itself, without updating CONECT.
        template = renumber_frame_atoms(template)
    output.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for path in sorted(archive.glob("[0-9]*.json")):
            frames = json.loads(path.read_text(encoding="utf-8"))
            tasks = ((method, template, {key: frame[key] for key in ("source_index", "time_ns", "xyz")})
                     for frame in frames)
            result = list(pool.map(_score, tasks))
            (output / path.name).write_text(json.dumps(result, allow_nan=False), encoding="utf-8")


if __name__ == "__main__":
    method, archive, output, workers = sys.argv[1:]
    main(method, Path(archive), Path(output), int(workers))
