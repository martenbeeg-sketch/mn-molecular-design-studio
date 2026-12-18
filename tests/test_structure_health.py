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


def test_gap_edges_do_not_cross_chains_or_mark_numbering_jumps():
    from mn_molecular_design_studio.structure_health import _mark_segments

    sites = {("A", 10, ""): "CYS", ("A", 10, "A"): "GLY", ("A", 14, ""): "ASP", ("B", 15, ""): "GLY"}
    marks = {}
    _mark_segments(sites, [{"chain": "A", "first": "11", "last": "13", "kind": "numbering_jump"}], marks)
    assert not marks
    _mark_segments(sites, [{"chain": "A", "first": "11", "last": "13", "kind": "unobserved"},
                           {"chain": "A", "first": "15", "last": "15", "kind": "unobserved"}], marks)
    assert marks == {("A", 10, "A"): "gap", ("A", 14, ""): "gap"}


def test_molstar_keeps_ligands_separate_from_modified_protein(monkeypatch):
    from mn_molecular_design_studio.dataset_preparation_ui import render_coordinate_preview
    from mn_molecular_design_studio.engine.workflow_engine.app.components import molstar_viewer

    data = _pdb_acd_with_generic_ligand().replace("TER\n", "").replace("LIG B   1", " T3 A 500").encode()
    report = inspect_structure(data, "example.pdb")
    captured = {}
    monkeypatch.setattr(molstar_viewer, "molstar_custom_component",
                        lambda structures, **kwargs: captured.update(structure=structures[0], **kwargs))
    render_coordinate_preview(data, key="preview", report=report)
    assert captured["component_names"] == ["T3"]
    assert captured["show_controls"] and not captured["show_structure_tools"]
    assert captured["structure"].representation_type == "cartoon"
    assert "\nTER   \nHETATM" in captured["structure"].pdb
    assert b"TER" not in data
    assert len(captured["preparation_marks"]) == 3


def test_pick_is_exact_and_rejects_stale_coordinates():
    from mn_molecular_design_studio.dataset_trim_ui import read_selection

    site = {"chainId": "X", "residueNumber": 247, "insertionCode": "A", "residueName": "PRO"}
    sites = {("X", 247, "A"): "PRO"}
    assert read_selection({"residuePick": site}, sites) == (("X", 247, "A"),) * 2
    for field, value in (("chainId", "Y"), ("insertionCode", ""), ("residueName", "T3")):
        changed = {**site, field: value}
        assert read_selection({"residuePick": changed}, sites) is None
        assert read_selection({"residuePick": site, "rangeEnd": changed}, sites) is None


def test_trim_counts_only_actual_residues_and_keeps_source_intact():
    from mn_molecular_design_studio.dataset_trim_ui import trim_preview

    sites = {("X", n, ""): "ALA" for n in range(202, 461) if not 252 <= n <= 263}
    report = {"sites": sites, "marks": {("X", 251, ""): "gap"}}
    preview, kept, omitted = trim_preview(report, {"X": (247, 460)})
    assert kept == 202 and omitted["X"] == list(range(202, 247))
    assert preview["marks"]["X", 246, ""] == "excluded"
    assert preview["marks"]["X", 251, ""] == "gap"
    assert report["marks"] == {("X", 251, ""): "gap"}
    assert trim_preview(report, {"X": (252, 263)})[1] == 0


def test_selection_does_not_trim_until_confirmed_and_can_be_reset():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.dataset_trim_ui import select_ranges, trim_actions, trim_preview, trim_summary
ranges = {"X": (202, 460)}
chosen, actions = select_ranges(["X"], ranges, "test")
source = {"sites": {("X", n, ""): "ALA" for n in range(202, 461)}, "marks": {}}
report, kept, excluded = trim_preview(source, chosen)
with actions:
    trim_actions("test", "viewer", report, ranges, chosen)
    trim_summary("test", kept, excluded, ranges)
st.session_state["result"] = chosen
""").run()

    def site(n):
        return {"chainId": "X", "residueNumber": n, "insertionCode": "", "residueName": "ALA"}

    app.session_state["viewer"] = {"residuePick": site(247)}
    app.run()
    assert app.slider[0].value == (202, 460)
    app.button(key="test-start").click().run()
    assert app.slider[0].value == (247, 460)
    assert not any(b.label == "Set start" for b in app.button)
    app.session_state["viewer"] = {"residuePick": site(460), "rangeEnd": site(264)}
    app.run()
    app.button(key="test-keep").click().run()
    assert app.slider[0].value == (264, 460)
    app.button(key="test-X-reset").click().run()
    assert app.slider[0].value == (202, 460)
    app.session_state["viewer"] = {"residuePick": site(247), "rangeEnd": site(264)}
    app.run()
    app.button(key="test-exclude").click().run()
    assert not app.exception and not app.slider
    assert app.session_state["result"] == {"X": ((202, 246), (265, 460))}
    app.button(key="test-X-full").click().run()
    assert not app.exception and app.slider[0].value == (202, 460)
