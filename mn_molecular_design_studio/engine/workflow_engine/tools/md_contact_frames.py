"""Compact snapshots of the coordinates and contacts actually analyzed per frame."""
from __future__ import annotations

import base64
import csv
import io
import json
import zlib

import numpy as np


class ContactFrameArchive:
    def __init__(self, directory, first_frame, protein, ligand, *, author_labels=None):
        ligand = {int(index) for index in ligand}
        self.indices = sorted({int(index) for index in protein} | ligand)
        if len(self.indices) > 99999:
            raise ValueError("The selected complex exceeds the PDB atom-serial limit.")
        if len({first_frame.topology.atom(index).residue.index for index in ligand}) != 1:
            raise ValueError("The frame viewer needs a selection containing one ligand residue.")

        self.directory = directory
        self.directory.mkdir(parents=True, exist_ok=True)
        topology = self.directory / "complex.pdb"
        first_frame.atom_slice(self.indices).save_pdb(str(topology))
        records = topology.read_text().splitlines()
        lines = [line for line in records if line.startswith(("ATOM  ", "HETATM"))]
        self.atom_positions = {index: serial for serial, index in enumerate(self.indices)}
        self.author_labels = {}
        if author_labels:
            for index, line in zip(self.indices, lines, strict=True):
                if index not in ligand:
                    residue = first_frame.topology.atom(index).residue
                    if label := author_labels.get(residue.index):
                        self.author_labels[_residue_key(line)] = label
        lines = [
            "HETATM" + line[6:17] + "LIG" + line[20:] if index in ligand else line
            for index, line in zip(self.indices, lines, strict=True)
        ]
        bonds = [line for line in records if line.startswith("CONECT")]
        topology.write_text("\n".join([*lines, *bonds, "END", ""]), encoding="utf-8")
        self.frames_per_chunk = max(1, min(16, 200_000 // len(self.indices)))
        self.frames = []
        self.chunk = 0
        self.count = 0

    def add(self, source_index, time_ns, coordinates, hits):
        xyz = np.asarray(coordinates[self.indices], dtype="<f4")
        self.frames.append({
            "source_index": source_index,
            "time_ns": time_ns,
            "xyz": base64.b64encode(zlib.compress(xyz.tobytes(), level=1)).decode("ascii"),
            "contacts": [
                (kind, self.atom_positions[protein], self.atom_positions[ligand], evidence, round(distance, 5))
                for (kind, protein, ligand, evidence), distance in sorted(hits.items())
            ],
        })
        self.count += 1
        if len(self.frames) == self.frames_per_chunk:
            self.flush()

    def flush(self):
        if self.frames:
            (self.directory / f"{self.chunk:06d}.json").write_text(json.dumps(self.frames), encoding="utf-8")
            self.chunk += 1
            self.frames.clear()


def _residue_key(line):
    return f"{line[21].strip() or '_'}:{line[22:27].strip()}:{line[17:20].strip()}"


def renumber_frame_atoms(template):
    """Assign consecutive serials in archive order and preserve every bond reference."""
    records = template.splitlines()
    atoms = [line for line in records if line.startswith(("ATOM  ", "HETATM"))]
    serials = {int(line[6:11]): index for index, line in enumerate(atoms, 1)}
    if len(serials) != len(atoms) or not 1 <= len(atoms) <= 99999:
        raise ValueError("The archived frame has invalid atom serials.")

    renumbered = [f"{line[:6]}{index:5d}{line[11:]}" for index, line in enumerate(atoms, 1)]
    for line in records:
        if not line.startswith("CONECT"):
            continue
        fields = [line[start:start + 5] for start in range(6, len(line), 5)]
        try:
            bonds = [serials[int(field)] for field in fields if field.strip()]
        except KeyError as exc:
            raise ValueError(f"A CONECT record refers to missing atom serial {exc.args[0]}.") from exc
        renumbered.append("CONECT" + "".join(f"{serial:5d}" for serial in bonds))
    return "\n".join([*renumbered, "END", ""])


def frame_coordinates(frame, atom_count):
    """Decode the imaged coordinates in archived atom order."""
    packed = zlib.decompressobj()
    size = 12 * atom_count
    try:
        data = packed.decompress(base64.b64decode(frame["xyz"], validate=True), size + 1)
    except zlib.error as exc:
        raise ValueError("The saved frame coordinates are unreadable.") from exc
    if len(data) != size or not packed.eof:
        raise ValueError("The saved frame does not match the complex topology.")
    xyz = np.frombuffer(data, dtype="<f4").reshape((-1, 3))
    if not np.all(np.isfinite(xyz)) or np.any((xyz <= -999.9995) | (xyz >= 9999.9995)):
        raise ValueError("The saved frame has coordinates outside the PDB format.")
    return xyz


def frame_pdb(template, frame):
    """Rebuild one imaged, unaligned pose on the saved dry topology."""
    lines = [line for line in template.splitlines() if line.startswith(("ATOM  ", "HETATM"))]
    xyz = frame_coordinates(frame, len(lines))
    atom_lines = [
        line[:30] + "".join(f"{coordinate:8.3f}" for coordinate in point) + line[54:]
        for line, point in zip(lines, xyz, strict=True)
    ]
    bonds = [line for line in template.splitlines() if line.startswith("CONECT")]
    return "\n".join([*atom_lines, *bonds, "END", ""])


def frame_pose(template, frame):
    """Rebuild the selected PDB pose and native interaction CSV."""
    pdb = frame_pdb(template, frame)
    lines = [line for line in template.splitlines() if line.startswith(("ATOM  ", "HETATM"))]
    csv_file = io.StringIO()
    writer = csv.writer(csv_file)
    writer.writerow(("interaction", "protein_residue", "protein_atom", "ligand_atom", "evidence",
                     "minimum_distance_angstrom", "protein_atom_serial", "ligand_atom_serial"))
    for kind, protein, ligand, evidence, distance in frame["contacts"]:
        if not (0 <= protein < len(lines) and 0 <= ligand < len(lines)):
            raise ValueError("A saved contact points outside the selected frame.")
        first, second = lines[protein], lines[ligand]
        writer.writerow((kind, _residue_key(first), first[12:16].strip(), second[12:16].strip(),
                         evidence, distance, first[6:11].strip(), second[6:11].strip()))
    return pdb, csv_file.getvalue()
