import base64
import csv
import json
import struct
import zlib

from mn_molecular_design_studio.engine.workflow_engine.tools.md_contact_frames import frame_pdb, renumber_frame_atoms
from mn_molecular_design_studio.md_trajectory_interactions import summarize


def test_method_occupancy_counts_each_residue_once_and_drops_failed_frames(tmp_path):
    row = {"interaction_type": "hydrogen bond", "protein_chain": "A", "protein_residue_number": "1",
           "protein_residue_name": "SER", "native_fields_json": '{"ligand_atom":"O1","protein_atom":"OG"}'}
    frames = [
        {"source_index": 3, "time_ns": 1, "contacts": [row, row]},
        {"source_index": 6, "time_ns": 2, "error": "no ligand"},
        {"source_index": 9, "time_ns": 3, "contacts": []},
    ]
    (tmp_path / "000000.json").write_text(json.dumps(frames))
    counts = summarize("pandamap", tmp_path, {"count": 3, "frames_per_chunk": 16,
                                              "author_labels": {"A:1:SER": "B:23:SER"}})
    assert counts == {"analyzed_frames": 2, "requested_frames": 3}
    report = json.loads((tmp_path / "report.json").read_text())
    assert report["failed_frames"] == [{"source_index": 6, "error": "no ligand"}]
    (residue,) = report["contacts"]["residues"]
    assert residue["residue"] == "B:23:SER"
    assert residue["hydrogen_bond_occupancy"] == 0.5
    with (tmp_path / "timeseries.csv").open() as handle:
        assert [(point["source_index"], point["hydrogen_bond"]) for point in csv.DictReader(handle)] == [("3", "1"), ("9", "0")]


def test_plip_resolves_archive_atom_order_without_linking_wrong_distances(tmp_path):
    archive = tmp_path / "interaction_frames"
    archive.mkdir()
    template = (
        "ATOM      1  CB  ALA A   1       0.000   0.000   0.000  1.00 10.00           C\n"
        "HETATM    3  C1  LIG B   1       3.100   0.000   0.000  1.00 10.00           C\n"
        "HETATM    4  C2  LIG B   1       8.200   0.000   0.000  1.00 10.00           C\nEND\n"
    )
    (archive / "complex.pdb").write_text(template)
    positions = struct.pack("<9f", 0, 0, 0, 3.1, 0, 0, 8.2, 0, 0)
    encoded = base64.b64encode(zlib.compress(positions)).decode("ascii")
    (archive / "000000.json").write_text(json.dumps([
        {"source_index": index, "xyz": encoded} for index in (2, 4, 6)
    ]))
    row = {"interaction_type": "hydrophobic interaction", "protein_chain": "A", "protein_residue_number": "1",
           "protein_residue_name": "ALA", "distance_angstrom": "3.10", "native_fields_json": '{"ligcarbonidx":"2","protcarbonidx":"1"}'}
    wrong = {**row, "native_fields_json": '{"ligcarbonidx":"3","protcarbonidx":"1"}'}
    (tmp_path / "000000.json").write_text(json.dumps([
        {"source_index": 2, "time_ns": 1, "contacts": [row]},
        {"source_index": 4, "time_ns": 2, "contacts": [wrong]},
        {"source_index": 6, "time_ns": 3, "contacts": [wrong, {**row, "interaction_type": "pi stack", "native_fields_json": "{}"}]},
    ]))
    summarize("plip", tmp_path, {"count": 3, "frames_per_chunk": 16}, archive=archive)
    (residue,) = json.loads((tmp_path / "report.json").read_text())["contacts"]["residues"]
    assert residue["hydrophobic_occupancy"] == 1.0
    assert residue["pi_occupancy"] == 1 / 3
    assert residue["atom_endpoints"] == {"hydrophobic": {"ligand_atom": "C1", "protein_atom": "CB"}}


def test_plip_frame_template_renumbers_atoms_and_preserves_bond_order():
    template = (
        "ATOM      1  N   SER A   1       0.000   0.000   0.000  1.00 10.00           N\n"
        "HETATM    3  C1  LIG B   1       2.000   0.000   0.000  1.00 10.00           C\n"
        "HETATM    4  O3  LIG B   1       3.000   0.000   0.000  1.00 10.00           O\n"
        "CONECT    3    4    4\nCONECT    4    3    3\nEND\n"
    )
    positions = struct.pack("<9f", 0, 0, 0, 2.5, 0, 0, 3.7, 0, 0)
    frame = {"xyz": base64.b64encode(zlib.compress(positions)).decode("ascii")}
    original = frame_pdb(template, frame).splitlines()
    plip = frame_pdb(renumber_frame_atoms(template), frame).splitlines()
    assert [int(line[6:11]) for line in plip[:3]] == [1, 2, 3]
    assert [line[11:] for line in plip[:3]] == [line[11:] for line in original[:3]]
    assert plip[3:5] == ["CONECT    2    3    3", "CONECT    3    2    2"]
