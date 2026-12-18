import pytest

from mn_molecular_design_studio.dataset_conformations import alternate_sites, resolve_choices
from mn_molecular_design_studio.molecular_preparation import prepare_coordinate_subset

SOURCE = b"""ATOM      1  N   SER A 305       1.000   2.000   3.000  1.00 20.00           N
ATOM      2  OG ASER A 305       2.000   2.000   3.000  0.31 20.00           O
ATOM      3  OG BSER A 305       3.000   2.000   3.000  0.21 20.00           O
ATOM      4  OG CSER A 305       4.000   2.000   3.000  0.48 20.00           O
ATOM      5  OG ASER A 305A      5.000   2.000   3.000  0.50 20.00           O
ATOM      6  OG BSER A 305A      6.000   2.000   3.000  0.50 20.00           O
HETATM    7  C1 ALIG A 501       7.000   2.000   3.000  0.45 20.00           C
HETATM    8  C1 BLIG A 501       8.000   2.000   3.000  0.55 20.00           C
END
"""
A = ("A", "", 305, "")
B = ("A", "", 305, "A")
L = ("A", "H_LIG", 501, "")
RANGES = {"A": (305, 305)}


@pytest.mark.parametrize("filename", ["test.pdb", "test.cif"])
def test_conformers_resolve_per_site_preserving_common_atoms_and_insertion_codes(filename):
    data = SOURCE if filename.endswith("pdb") else prepare_coordinate_subset(
        SOURCE, "test.pdb", RANGES, output_format="cif")
    sites = alternate_sites(data, filename)
    assert sites[A][1] == {"A": 0.31, "B": 0.21, "C": 0.48}
    assert resolve_choices(sites, "Keep all", {}) == {}
    assert resolve_choices(sites, "Highest occupancy", {}) == {A: "C", B: "A", L: "B"}
    assert resolve_choices(sites, "C", {B: "B"}) == {A: "C", B: "B", L: "B"}
    with pytest.raises(ValueError):
        resolve_choices(sites, "A", {B: "C"})
    selected = resolve_choices(sites, "Highest occupancy", {A: "B"})
    for fmt in ("pdb", "cif"):
        output = prepare_coordinate_subset(data, filename, RANGES, conformations=selected, output_format=fmt)
        assert alternate_sites(output, "out." + fmt) == {}
        as_pdb = prepare_coordinate_subset(output, "out." + fmt, RANGES, output_format="pdb")
        assert [float(line[30:38]) for line in as_pdb.splitlines() if line.startswith((b"ATOM ", b"HETATM"))] == [1, 3, 5, 8]
    partial = prepare_coordinate_subset(data, filename, RANGES, conformations={B: "B"}, remove_nonpolymer=True)
    assert set(alternate_sites(partial, filename)) == {A}
    assert len(alternate_sites(data, filename)) == 3


def test_controls_only_on_structures_with_alternates_and_allow_specific_overrides():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.dataset_conformations import conformation_controls
data = {SOURCE!r}
st.session_state["choice"] = conformation_controls(data, "x.pdb", "test")
conformation_controls(data.splitlines()[0] + b"\\n", "y.pdb", "ordinary")
""").run()
    assert not app.exception and len(app.selectbox) == 1
    assert app.session_state["choice"] == ({}, [])
    app.selectbox[0].select("Highest occupancy").run()
    app.multiselect[0].set_value([A]).run()
    app.radio[0].set_value("B").run()
    choices, rows = app.session_state["choice"]
    assert choices == {A: "B", B: "A", L: "B"}
    assert rows[0] == {"site": "A · SER 305", "label": "B", "occupancy": 0.21}
