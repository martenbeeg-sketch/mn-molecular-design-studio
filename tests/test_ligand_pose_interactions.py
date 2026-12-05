import csv
import io
import json

from mn_molecular_design_studio.ligand_pose_contacts import pose_atoms, pose_contacts


def test_plip_atom_lines_use_the_saved_coordinates_and_keep_group_contacts():
    pdb = (
        "ATOM     11  NH1 ARG A  85       0.000   0.000   0.000  1.00 10.00           N\n"
        "ATOM     12  O   ARG A  85       0.000   0.700   0.000  1.00 10.00           O\n"
        "HETATM   29  O4  LIG L   1       3.100   0.000   0.000  1.00 10.00           O\n"
    )
    fields = json.dumps({"donoridx": "11", "acceptoridx": "29", "protisdon": "True"})
    data = io.StringIO()
    writer = csv.writer(data)
    writer.writerow(["interaction_type", "protein_chain", "protein_residue_number",
                     "protein_residue_name", "distance_angstrom", "native_fields_json"])
    writer.writerow(["Hydrogen bond", "A", "85", "ARG", 3.10, fields])
    writer.writerow(["Hydrogen bond", "A", "85", "ARG", 2.50, fields])
    writer.writerow(["Salt bridge", "A", "85", "ARG", 3.10, "{}"])
    writer.writerow(["Halogen bond", "A", "85", "ARG", 3.18,
                     json.dumps({"acc_idx": "12", "don_idx": "29", "sidechain": "False"})])
    exact, different_geometry, group, backbone = pose_contacts("plip", data.getvalue(), pose_atoms(pdb))
    assert exact.endpoints == (11, 29)
    assert (exact.protein_atom, exact.ligand_atom) == ("NH1", "O4")
    assert different_geometry.endpoints is None
    assert exact.protein_region == "SC"
    assert group.kind == "salt_bridge" and group.endpoints is None
    assert group.protein_region == "unassigned"
    assert backbone.endpoints == (12, 29) and backbone.protein_region == "BB"
