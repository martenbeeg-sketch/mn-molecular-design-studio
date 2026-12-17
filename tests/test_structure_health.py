"""Regression checks for Datasets inspection and linked preparation."""
from mn_molecular_design_studio.molecular_preparation import prepare_coordinate_subset
from mn_molecular_design_studio.structure_health import inspect_structure
from test_molecular_database_policy import _pdb_acd, _pdb_acd_with_generic_ligand


def test_partial_backbone_and_modified_site_even_with_no_coverage_warning():
    data = _pdb_acd_with_generic_ligand().replace("CYS A   2 ", "CAS A   2B").encode()
    report = inspect_structure(data, "test.pdb")
    assert report["segments"] == []
    assert report["sites"]["A", 2, "B"] == "CAS"
    assert report["findings"]["modified"] == ["A · CAS 2B"]
    assert report["findings"]["components"] == ["B · LIG 1"]
    assert len(report["findings"]["backbone"]) == 3


def test_annotation_and_intentional_cuts_are_distinct():
    original = b"REMARK 465     CYS A     2\n" + _pdb_acd().encode().replace(b"TER\n", b"")
    trimmed = prepare_coordinate_subset(original, "source.pdb", {"A": ((1, 1), (3, 3))}, output_format="cif")
    assert inspect_structure(trimmed, "subset.cif")["segments"][0]["kind"] == "numbering_jump"
    report = inspect_structure(trimmed, "subset.cif", annotation_source=(original, "source.pdb"))
    assert report["segments"][0]["kind"] == "unobserved"
    cut = inspect_structure(trimmed, "subset.cif", annotation_source=(original, "source.pdb"),
                            ranges={"A": ((1, 1), (3, 3))})
    assert cut["segments"] == []
    assert not inspect_structure(original, "source.pdb")["segments"]


def test_zero_occupancy_and_alternate_positions():
    data = _pdb_acd().replace(" CA  CYS", " CA ACYS").replace("  1.00 20.00", "  0.00 20.00").encode()
    report = inspect_structure(data, "test.pdb")
    assert report["segments"][0]["kind"] == "zero_occupancy"
    assert report["findings"]["alternate"] == ["A · CYS 2"]
