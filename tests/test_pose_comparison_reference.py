import json

from mn_molecular_design_studio.evaluations import file_digest
from mn_molecular_design_studio.pose_comparison_reference import (
    FIELD, _reuse, compare_interface_energy, prepare_reference,
)


def test_unlinked_pharmit_query_keeps_its_original_features(tmp_path):
    query = tmp_path / "legacy.json"
    query.write_text(json.dumps({
        "points": [{"name": "Hydrophobic", "x": 1, "y": 2, "z": 3, "radius": 1}],
        "frame": {"receptor_sha256": "a" * 64},
    }))
    destination = tmp_path / "prepared"
    assert prepare_reference(destination, query, {}, {}, {}) is None
    assert not destination.exists()


def test_reuse_requires_the_same_protocol_and_validated_coordinates(tmp_path):
    model = tmp_path / "control.pdb"
    model.write_text("original coordinates")

    class Library:
        def structure_file(self, user, structure_id):
            assert structure_id == "prepared"
            return model

    signature = {"settings": {"pocket_radius": 6, "relax_repeats": 1}, "rosetta_image": "v1"}
    representation = {
        "id": "prepared", "group_id": "inputs",
        "context": {FIELD: {"signature": signature, "complex_sha256": file_digest(model),
                            "points": [{"name": "Hydrophobic", "x": 1, "y": 2, "z": 3}]}},
    }
    record = {"group": {"id": "inputs"}, "record": {"representations": [representation]}}
    library = Library()
    assert _reuse(library, {}, record, signature)["status"] == "reused"
    assert _reuse(library, {}, record, {**signature, "rosetta_image": "v2"}) is None
    assert _reuse(library, {}, record, {**signature, "settings": {"pocket_radius": 0, "relax_repeats": 1}}) is None
    model.write_text("changed coordinates")
    assert _reuse(library, {}, record, signature) is None


def test_control_delta_preserves_ranking_and_missing_scores():
    rows = [{"metrics": {"rosetta_ligand_interface_reu": -22., "shortlist_rank": 1}},
            {"metrics": {"shortlist_rank": 2}}]
    compare_interface_energy(rows, {"metrics": {"rosetta_ligand_interface_reu": -25.}})
    assert rows[0]["metrics"]["rosetta_interface_delta_vs_reference_reu"] == 3.
    assert rows[0]["metrics"]["shortlist_rank"] == 1
    assert rows[1]["metrics"] == {"shortlist_rank": 2}
