"""Exercise the existing MD report paths without creating or fetching trajectories."""
from __future__ import annotations

import pytest
import streamlit as st
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import residue_charts
from mn_molecular_design_studio.ensemble_interactions import (
    distance_traces, frequency_band, snapshot_atoms, snapshot_sites,
)
from mn_molecular_design_studio.md_browser import MDArtifactReader
from mn_molecular_design_studio.md_plot_matrix import contact_rows

import test_database_browser
from test_ensemble_reports import _saved_reports
from test_ensemble_scope import _buttons, _launch
from test_md_plot_matrix import _report
from test_molecular_database_policy import _pdb_acd, _pdb_efg_acd_complex, _pdb_for_sequence


database = test_database_browser.database
SITE = "PHE215 · chain A"
OTHER = "SER277 · chain A"


def _comparison():
    report = _report()
    for row in report["contact_consensus"]:
        row["mean_contact_sidechain_occupancy"] = .9
    report["contact_matrix"].update(replicas=[2, 1, 3], contact_sidechain_occupancy=[[0, .6, .9], [None, .8, .7]])
    for row in report["replica_series"][:2]:
        row["contact_distance_series_angstrom"] = {SITE: [3, 4, 5]}
    return report


def test_saved_regions_match_replica_ids_and_keep_absent_distinct_from_zero():
    report = _comparison()
    def values(i, region):
        return {r["residue"]: r["occupancies"] for r in contact_rows(report, i, region=region)}
    assert values(None, "sidechain")[SITE] == {"contact": .9}
    assert values(2, "sidechain") == {SITE: {"contact": 0}, OTHER: {}}
    assert values(1, "sidechain")[SITE] == {"contact": .6}
    assert values(1, "backbone")[SITE] == {}
    report["contact_matrix"]["replicas"] = [2, 2, 3]
    assert values(2, "sidechain")[SITE] == {}
    with pytest.raises(ValueError):
        values(2, "unknown")


def test_frequency_filter_uses_all_replicas_and_does_not_infer_missing_frames():
    assert frequency_band([.5, 1], .5) == "Frequent"
    assert frequency_band([.5, 1], .75) == "Mixed"
    assert frequency_band([0, .1], .5) == "Occasional"
    assert frequency_band([0, 0], .5) == "Zero"
    assert frequency_band([.9, None], .5) == "Incomplete"
    series = {row["replica"]: row for row in _comparison()["replica_series"]}
    series[2]["time_ns"] = [2, 3, 4]
    assert distance_traces(series, OTHER) == {}
    assert distance_traces(series, SITE) == {"Replica 1": ([0, 1, 2], [3, 4, 5]),
                                              "Replica 2": ([2, 3, 4], [3, 4, 5])}


def test_molstar_link_needs_exact_labels_or_the_complete_unambiguous_axis():
    pdb = _pdb_acd()
    axis = ["ALA101 · chain X", "CYS103A · chain X", "ASP104 · chain X"]
    assert snapshot_sites(pdb, "a.pdb", axis[1:], axis) == {axis[1]: "A:2:CYS", axis[2]: "A:3:ASP"}
    assert snapshot_sites(pdb, "a.pdb", axis, axis[:2]) == {}
    assert snapshot_sites(pdb, "a.pdb", axis, axis[::-1]) == {}
    assert snapshot_sites(pdb, "a.pdb", axis, None) == {}
    assert snapshot_sites(pdb, "a.pdb", ["A:1:ALA"], None) == {"A:1:ALA": "A:1:ALA"}
    assert snapshot_sites(_pdb_efg_acd_complex(), "a.pdb", axis, axis * 2) == {}
    assert snapshot_sites(_pdb_for_sequence("ACA"), "a.pdb", axis, [axis[0], axis[1], axis[0]]) == {
        axis[1]: "A:2:CYS"}
    inserted = pdb.replace("CYS A   2 ", "CYS A   2B")
    assert snapshot_sites(inserted, "a.pdb", [axis[1]], axis) == {axis[1]: "A:2B:CYS"}
    assert snapshot_atoms(inserted, "A:2B:CYS") == [2]
    assert not snapshot_atoms(inserted, "A:2:CYS")
    assert not snapshot_atoms(inserted + inserted, "A:2B:CYS")


def test_cell_selects_segment_and_returns_to_the_same_regional_filter(database, monkeypatch):
    _saved_reports(database)
    original = MDArtifactReader.report

    def saved(reader):
        obj = original(reader)
        if reader.observation["namespace"] == "md.analysis":
            return {**_comparison(), "replicas": obj["replicas"]}
        obj["md_result"]["analytics"]["structural_dynamics"] = {"contacts": {
            "residues": [{"residue": SITE, "contact_occupancy": .8}],
            "distance_series": {SITE: [3, 4]}}, "time_ps": [0, 1000]}
        return obj
    monkeypatch.setattr(MDArtifactReader, "report", saved)

    def capture(chart, columns, *, pick, replica_ids, **kwargs):
        if replica_ids:
            st.session_state["profile"] = chart
            st.button("Follow R2", on_click=pick, args=(0, 2))
    monkeypatch.setattr(residue_charts, "profile_chart", capture)
    app = _launch(database, monkeypatch)

    def menu(label):
        assert not app.exception
        return next(s for s in app.selectbox if s.label == label)

    _buttons(app, "open")[0].click().run()
    app.pills[-1].set_value("Overview · all replicas").run()
    next(x for x in app.segmented_control if x.label == "Report view").set_value("Interactions").run()
    menu("Protein region").set_value("sidechain").run()
    menu("Frequency across replicas").set_value("Mixed").run()
    assert app.session_state["profile"] == [(SITE, [.9, ""], [[.6, ""], [0, ""], [.9, ""]])]
    next(b for b in app.button if b.label == "Follow R2").click().run()
    assert menu("Follow replica").value == 2 and menu("Residue").value == SITE
    assert any("No trace for replica 3" in row.value for row in app.caption)
    next(b for b in app.button if b.label == "Open contacts").click().run()
    assert menu("Replica").value == "2" and menu("Residue").value == SITE
    assert any("Recorded contact distance" in row.value for row in app.text)
    next(b for b in app.button if "-jump-" in (b.key or "")).click().run()
    assert menu("Follow replica").value == 2 and menu("Residue").value == SITE
    assert menu("Protein region").value == "sidechain"
    assert menu("Frequency across replicas").value == "Mixed"
    menu("Interaction type").set_value("hydrogen_bond").run()
    assert not app.exception and any("no saved values" in row.value for row in app.info)


def test_picking_in_molstar_updates_the_existing_chart_once(monkeypatch):
    from mn_molecular_design_studio.engine.workflow_engine.app.components import molstar_viewer
    picks = []
    def viewer(structures, **kwargs):
        picks.append(structures[0].highlighted_selections)
        return {"residuePick": {"eventId": "click", "chainId": "A", "residueNumber": 2, "residueName": "CYS"}}
    monkeypatch.setattr(molstar_viewer, "molstar_custom_component", viewer)
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.ensemble_interactions import InteractionSelection
from mn_molecular_design_studio.ensemble_interactions_ui import snapshot_viewer
from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import StructureVisualization
from mn_molecular_design_studio.residue_charts import trajectory_chart
sites = ("ALA101 · chain X", "CYS102 · chain X")
kind, site = trajectory_chart([dict(residue=s,occupancies={{"contact":.3}}) for s in sites], "chart")
snapshot_viewer([StructureVisualization(pdb={_pdb_acd()!r})], "p.pdb", "viewer", 300,
                InteractionSelection("chart", sites, site, [*sites, "ASP103 · chain X"]))
""").run()
    assert not app.exception and picks[-1] == ["A:2^_"]
    app.selectbox(key="chart-residue").set_value("ALA101 · chain X").run()
    assert not app.exception and picks[-1] == ["A:1^_"]
