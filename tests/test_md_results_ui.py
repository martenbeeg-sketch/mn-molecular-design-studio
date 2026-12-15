from __future__ import annotations

import json
from pathlib import Path

import pytest

from mn_molecular_design_studio.md_artifacts import load_md_study_manifest, read_json_artifact, safe_artifact_path
from mn_molecular_design_studio.md_results_ui import (
    _endpoint_rows,
    _finite_pairs,
    _recorded_occupancy_rows,
    _render_recorded_occupancies,
    render_md_results,
)


class FakeStreamlit:
    def __init__(self):
        self.calls = []

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def __getattr__(self, name):
        def record(*args, **kwargs):
            self.calls.append((name, args, kwargs))
            if name == "selectbox":
                options = args[1]
                return options[0]
            if name == "expander":
                return self
            if name == "columns":
                return [self] * (args[0] if isinstance(args[0], int) else len(args[0]))
            if name == "multiselect":
                return kwargs.get("default", [])
            if name == "slider":
                return args[3]
            if name == "checkbox":
                return kwargs.get("value", False)
            return None

        return record


def _json(path: Path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload))
    return path


def test_saved_occupancy_table_keeps_all_residues_and_low_occupancy_without_changing_report():
    import copy

    structural = {"contacts": {"residues": [
        {"residue": f"PHE{index} · chain A", "hydrophobic_occupancy": 0.9897}
        for index in range(20)] + [
        {"residue": "SER277 · chain A", "top_ligand_atom": "O2", "contact_occupancy": 0.9991,
         "hydrogen_bond_occupancy": 0.5024, "water_bridge_occupancy": 0.09, "salt_bridge_occupancy": 0},
        {"residue": "SER277 · chain B", "contact_occupancy": 0.2, "hydrogen_bond_occupancy": float("inf")},
        {"residue": "INVALID", "contact_occupancy": True}]}}
    original = copy.deepcopy(structural)
    rows = _recorded_occupancy_rows(structural)
    assert len(rows) == 22
    serine = next(row for row in rows if row["Residue"] == "SER277 · chain A")
    assert serine["Ligand atom (representative)"] == "O2"
    assert serine["Geometric contact (%)"] == pytest.approx(99.91)
    assert serine["Hydrogen bond (%)"] == pytest.approx(50.24)
    assert serine["Water bridge (%)"] == pytest.approx(9)
    assert serine["Salt bridge (%)"] == 0
    assert serine["Hydrophobic (%)"] is None
    other_chain = next(row for row in rows if row["Residue"] == "SER277 · chain B")
    assert other_chain["Hydrogen bond (%)"] is None
    assert structural == original
    st = FakeStreamlit()
    _render_recorded_occupancies(st, structural)
    assert next(args[0] for name, args, _ in st.calls if name == "dataframe") == rows
    assert "not limited by the diagram" in json.dumps(st.calls, default=str)


def test_saved_occupancies_with_only_geometric_data_do_not_claim_classified_analysis():
    rows = _recorded_occupancy_rows({"interaction_network": {"nodes": [
        {"id": "ALA1", "contact_occupancy": 0}]}})
    assert rows == [{"Residue": "ALA1", "Ligand atom (representative)": None, "Geometric contact (%)": 0}]
    st = FakeStreamlit()
    _render_recorded_occupancies(st, {"contacts": {"residues": [{"residue": "INVALID", "contact_occupancy": 75}]}})
    assert not st.calls


def test_occupancy_comparison_shares_row_axis_and_keeps_water_off_by_default():
    from mn_molecular_design_studio.md_occupancy_ui import occupancy_matrices
    from mn_molecular_design_studio.md_trajectory_plots import render_trajectory_plots

    common = {"analysis_window": {"analyzed_frames": 800}}
    native = {**common, "methods": {"hydrogen_bond": "Native", "water_bridge": "Native"}, "contacts": {"residues": [
        {"residue": "A:277:SER", "hydrogen_bond_occupancy": 0.99, "water_bridge_occupancy": 0.2},
        {"residue": "A:52:ALA", "hydrogen_bond_occupancy": 0, "water_bridge_occupancy": 0.1},
    ]}}
    plip = {**common, "methods": {"hydrogen_bond": "PLIP"}, "contacts": {"residues": [
        {"residue": "A:277:SER", "hydrogen_bond_occupancy": 0.98},
    ]}}
    reports = {"native_ligand_interactions": native, "plip": plip}
    st = FakeStreamlit()
    render_trajectory_plots(st, {"selected_frame_count": 800}, reports, "native_ligand_interactions",
        [{"time_ns": 1., "ligand_rmsd_angstrom": 0.4}], [], load_text=lambda *_: None, run_root=None, key_prefix="test")
    menu = next(args[1] for name, args, _ in st.calls if name == "selectbox" and args[0] == "Trajectory plot")
    assert menu[:2] == ["Interaction occupancy comparison", "RMSD over time"]
    assert not any(name == "line_chart" for name, _, _ in st.calls)
    assert next(kwargs["value"] for name, args, kwargs in st.calls
                if name == "checkbox" and args[0] == "Water bridges") is False
    figure = next(args[0] for name, args, _ in st.calls if name == "plotly_chart")
    assert len(figure.data) == 2
    assert [trace.x for trace in figure.data] == [("H-bond",)] * 2
    assert [trace.y for trace in figure.data] == [("A:277:SER",)] * 2
    assert (figure.layout.coloraxis.cmin, figure.layout.coloraxis.cmax) == (0, 100)
    residues, matrices = occupancy_matrices(reports, ["hydrogen_bond", "water_bridge"])
    assert residues == ["A:52:ALA", "A:277:SER"]
    assert matrices == {"native_ligand_interactions": [[0.0, 10.0], [99.0, 20.0]],
                        "plip": [[0.0, None], [98.0, None]]}


def test_trajectory_plot_counts_regions_once_per_frame_and_excludes_failed_frames():
    from mn_molecular_design_studio.md_trajectory_plots import _region_figure, _timeline_figure, trajectory_events

    pdb = ("ATOM      1  N   SER A   9       0.000   0.000   0.000  1.00 10.00           N\n"
           "ATOM      2  OG  SER A   9       0.000   0.700   0.000  1.00 10.00           O\n"
           "HETATM    3  O3  LIG L   1       2.770   0.000   0.000  1.00 10.00           O\n")
    residue, kind = "A:277:SER", "hydrogen_bond"
    archive = {"directory": "native", "count": 3, "frames_per_chunk": 2, "author_labels": {"A:9:SER": residue}}

    def hit(atom):
        return {"interaction_type": "hydrogen bond", "protein_chain": "A", "protein_residue_number": "9",
                "protein_residue_name": "SER", "distance_angstrom": 2.77,
                "native_fields_json": json.dumps({"protein_atom": atom, "ligand_atom": "O3"})}

    artifacts = {"native/complex.pdb": pdb, "pandamap/000000.json": json.dumps([
        {"source_index": 1, "time_ns": 1., "contacts": [hit("N"), hit("N"), hit("OG")]},
        {"source_index": 2, "time_ns": 2., "error": "failed"},
    ]), "pandamap/000001.json": json.dumps([{"source_index": 3, "time_ns": 3., "contacts": [hit("N")]}])}
    scored, counts, bins = trajectory_events(lambda path, _: artifacts[path], archive, "pandamap",
        {"analysis_window": {"analyzed_frames": 2}}, "pandamap")
    assert scored == 2
    assert counts == {(residue, kind, "BB"): 2, (residue, kind, "SC"): 1}
    region_chart = _region_figure(scored, counts, [residue], kind)
    assert [bar.x[0] for bar in region_chart.data] == pytest.approx([200 / 3, 100 / 3])
    assert [bar.customdata[0] for bar in region_chart.data] == [100, 50]
    timeline = _timeline_figure(bins, [residue], kind)
    assert list(timeline.data[0].z[0]) == [100, None, 100]


def _study_manifest():
    return {
        "schema_version": 1,
        "studies": [{
            "study_id": "study-1",
            "compound_id": "cmp-123",
            "compound_name": "compound A",
            "target_pdb_id": "1ABC",
            "target_receptor": "PDB chain A",
            "md_engine": "GROMACS",
            "source_pose_id": "pose-4",
            "source_tool": "GNINA",
            "selection_status": "manual_nonbest",
            "selected_complex_run_id": "complex-7",
            "source_pose_rank": 4,
            "production_runs": [
                {"run_id": "prod-1", "status": "completed", "repeat_index": 1, "target_duration_ns": 20, "continuation_of_run_id": "", "source_completed_at": "2025-02-01T00:00:00Z", "result_path": "artifacts/legacy/prod-1/result.json"},
                {"run_id": "prod-2", "status": "failed", "repeat_index": 2, "target_duration_ns": 20, "continuation_of_run_id": "prod-1"},
            ],
            "mmgbsa_runs": [{"run_id": "endpoint-1", "status": "completed", "source_production_run_id": "prod-1", "result_path": "artifacts/legacy/source/endpoint/result.json", "superseded_by_run_id": "endpoint-2", "recorded_trajectory_sha256": "a" * 64, "copied_trajectory_sha256": "b" * 64, "trajectory_snapshot_matches": False, "source_md_job": {"task_group": "ligand-md", "run_id": "studio-md", "workstation": "pc004033"}, "legacy_source_md_job": {"task_group": "bound-ligand-md", "run_id": "prod-1", "workstation": "pc004033"}, "source_trajectory_ref": "cluster://node/ligand-md/studio-md/artifacts/legacy/prod-1/traj.dcd", "parameters": {"backend": "ambertools_mmpbsa", "stride": 10, "start_pct": 20, "end_pct": 80}}],
            "analysis_runs": [{"run_id": "analysis-1", "status": "completed", "result_path": "artifacts/md/analysis.json"}],
        }],
    }


def test_analyze_trajectory_button_opens_review_with_selected_segment(tmp_path):
    from streamlit.testing.v1 import AppTest

    run = tmp_path / "job"
    manifest = _study_manifest()
    production = manifest["studies"][0]["production_runs"][0]
    production["trajectory_path"] = "artifacts/legacy/prod-1/production.xtc"
    _json(run / "artifacts/md/study.json", manifest)
    script = f"""
import streamlit as st
from mn_molecular_design_studio.md_results_ui import render_md_results
if st.session_state.get("page") != "Results follow-up":
    render_md_results(st, {str(run)!r}, {{}}, followup_job={{
        "task_group": "ligand-md", "run_id": "md-job", "status": "completed", "project_id": "project"
    }})
"""
    app = AppTest.from_string(script).run()
    assert not app.exception
    action = next(button for button in app.button if button.label == "Analyze trajectory")
    action.click().run()
    assert not app.exception
    assert app.session_state["page"] == "Results follow-up"
    source = app.session_state["results-followup"]
    assert source["job"]["run_id"] == "md-job"
    assert source["selection"] == {"study_id": "study-1", "segment_id": "prod-1",
                                   "trajectory_path": production["trajectory_path"],
                                   "result_path": production["result_path"]}


def test_manifest_renderer_shows_study_lineage_replica_analysis_and_separate_endpoint_terms(tmp_path):
    run = tmp_path / "run"
    _json(run / "artifacts/md/study.json", _study_manifest())
    _json(run / "artifacts/md/analysis.json", {
        "replicas": [{"replica": 1, "status": "completed", "delta_g_bind_kcal_mol": -4.5}],
        "replica_series": [{"replica": 1, "time_ns": [0, 1, 2], "backbone_rmsd_angstrom": [0, 1, 2], "ligand_rmsd_angstrom": [0.5, 1.5, 2.5]}],
        "contact_consensus": [{"residue": "A:42", "mean_contact_occupancy": 0.75}],
        "contact_matrix": {"residues": ["A:42"], "replicas": [1], "contact_occupancy": [[0.75]]},
        "aggregate": {"completed": 1, "duration_ns": 20},
    })
    _json(run / "artifacts/legacy/prod-1/result.json", {
        "success": True,
        "md_result": {"status": "completed", "analytics": {
            "rmsd": {"time_ps": [0, 1000], "backbone_rmsd_angstrom": [0.2, 0.4], "ligand_rmsd_angstrom": [0.5, 0.7]},
            "structural_dynamics": {
                "time_ps": [0, 1000],
                "rmsf": {"residues": ["A:1", "A:2"], "ca_rmsf_angstrom": [0.8, 1.2]},
                "ligand_rmsf": {"atoms": ["C1", "O1"], "rmsf_angstrom": [0.6, 1.4]},
                "radius_of_gyration": {"protein_angstrom": [10, 11], "ligand_angstrom": [2, 2.1], "complex_angstrom": [12, 12.5]},
                "secondary_structure": {"helix_fraction": [0.4, 0.5], "sheet_fraction": [0.2, 0.1], "coil_fraction": [0.4, 0.4]},
                "pocket": {"retained_fraction": 0.75, "site_displacement_cutoff_angstrom": 5, "contact_cutoff_angstrom": 4.5,
                           "ligand_centroid_displacement_angstrom": [0.1, 1.2], "reference_site_retained": [True, False]},
                "contacts": {"residues": [{"residue": "A:42", "contact_occupancy": 0.8, "hydrogen_bond_occupancy": 0.4,
                                             "hydrophobic_occupancy": 0.5, "mean_minimum_distance_angstrom": 3.2}],
                             "distance_series": {"A:42": [3.0, 3.4]},
                             "interaction_hotspot_score": {"description": "stored weighted interaction occupancy", "weights": {"hydrogen_bond": 3}}},
                "water_bridges": {"method": "stored geometry method", "residues": [{"residue": "A:42", "occupancy": 0.2}]},
                "salt_bridges": {"applicable": True, "distance_cutoff_angstrom": 4.0, "residues": [{"residue": "A:99", "occupancy": 0.1}]},
                "interaction_network": {"nodes": [{"id": "A:42", "contact_occupancy": 0.8}], "edges": [{"source": "C1", "target": "A:42", "weight": 0.4, "interaction": "hydrogen_bond"}]},
                "interface_rin": {"applicable": True, "interfaces": [{"chain_a": "A", "chain_b": "B", "contact_fraction": 0.4}],
                                  "residue_pairs": [{"residue_a": "A:1", "residue_b": "B:2", "contact_occupancy": 0.5}], "nodes": []},
            },
        }},
    })
    _json(run / "artifacts/legacy/source/endpoint/result.json", {
        "success": True,
        "mmgbsa": {
            "status": "success",
            "method": "MMPBSA.py",
            "units": "kcal/mol",
            "metadata": {"n_frames_analyzed": 60, "n_frames_total": 300},
            "gb": {"delta": {"delta_g_bind_total_kcal_mol": -5.2, "delta_gbsa_kcal_mol": -2.0}},
            "pb": {"delta": {"delta_g_bind_total_kcal_mol": -3.1, "delta_gbsa_kcal_mol": -1.4}},
        },
    })
    st = FakeStreamlit()

    render_md_results(st, run, {"success": True})

    strings = json.dumps(st.calls, default=str)
    assert "cmp-123" in strings
    assert "GNINA" in strings and "pose-4" in strings
    assert "manual_nonbest" in strings
    assert "prod-1" in strings and "prod-2" in strings
    assert "continues" not in strings  # lineage is shown using the source run ID field
    assert "endpoint-2" in strings
    assert not any(call[0] == "json" for call in st.calls)
    endpoint_rows = next(call[1][0] for call in st.calls if call[0] == "dataframe" and "Trajectory snapshot matches" in str(call[1][0]))
    endpoint_details = {row["Field"]: row["Value"] for row in endpoint_rows}
    assert endpoint_details["Trajectory snapshot matches"] == "No"
    assert endpoint_details["Source production status"] == "completed"
    assert endpoint_details["Source MD job › Run id"] == "studio-md"
    assert endpoint_details["Legacy source MD job › Run id"] == "prod-1"
    assert "different trajectory snapshot" in strings
    lineage = next(call[1][0] for call in st.calls if call[0] == "dataframe" and "This segment (ns)" in str(call[1][0]))
    assert lineage[0]["Requested total (ns)"] == 20
    assert lineage[0]["This segment (ns)"] is None
    assert -5.2 in [value for call in st.calls if call[0] == "dataframe" for row in call[1][0] for value in row.values() if isinstance(value, float)]
    assert -3.1 in [value for call in st.calls if call[0] == "dataframe" for row in call[1][0] for value in row.values() if isinstance(value, float)]
    assert any(call[0] == "line_chart" for call in st.calls)
    assert sum(call[0] == "dataframe" for call in st.calls) >= 4
    rendered = json.dumps(st.calls, default=str, ensure_ascii=False)
    assert "Protein Cα RMSF" in rendered and "Ligand atom RMSF" in rendered
    assert "Reference-site retention" in rendered and "Recorded interaction network" in rendered
    assert "Water bridges" in rendered and "Salt bridges" in rendered
    assert "Interface residue pairs" in rendered or "Residue pairs" in rendered
    production_choices = [call for call in st.calls if call[0] == "selectbox" and call[1][0] == "Production result"]
    assert production_choices and production_choices[0][1][1][0].startswith("prod-1")
    occupancies = next(call[1][0] for call in st.calls if call[0] == "dataframe" and "Hydrogen bond (%)" in str(call[1][0]))
    assert occupancies[0]["Hydrogen bond (%)"] == 40
    assert occupancies[0]["Hydrophobic (%)"] == 50


def test_safe_artifact_resolution_rejects_parent_traversal_and_external_symlinks(tmp_path):
    root = tmp_path / "run"
    root.mkdir()
    external = tmp_path / "outside.json"
    external.write_text("{}")
    (root / "link.json").symlink_to(external)

    with pytest.raises(ValueError, match="safe relative"):
        safe_artifact_path(root.resolve(), "../outside.json")
    with pytest.raises(ValueError, match="outside"):
        safe_artifact_path(root.resolve(), "link.json")
    with pytest.raises(ValueError, match="safe relative"):
        safe_artifact_path(root.resolve(), "/tmp/outside.json")


def test_manifest_rejects_external_symlink_and_bad_schema(tmp_path):
    root = tmp_path / "run"
    root.mkdir()
    outside = _json(tmp_path / "outside.json", {"schema_version": 1, "studies": []})
    (root / "artifacts/md").mkdir(parents=True)
    (root / "artifacts/md/study.json").symlink_to(outside)
    with pytest.raises(ValueError, match="outside"):
        load_md_study_manifest(root)

    (root / "artifacts/md/study.json").unlink()
    _json(root / "artifacts/md/study.json", {"schema_version": 99, "studies": []})
    with pytest.raises(ValueError, match="Unsupported"):
        load_md_study_manifest(root)


def test_nonfinite_and_mismatched_plot_series_are_filtered():
    assert _finite_pairs([0, 1, 2], [1, float("nan"), 3, 4]) == [(0.0, 1.0), (2.0, 3.0)]


def test_mmgbsa_pb_and_gb_remain_separate_and_failed_status_is_not_inferred_from_file(tmp_path):
    endpoint = {
        "success": False,
        "mmgbsa": {
            "status": "failed",
            "units": "kcal/mol",
            "gb": {"delta": {"delta_g_bind_total_kcal_mol": -4.0}},
            "pb": {"delta": {"delta_g_bind_total_kcal_mol": -2.0}},
        },
    }
    row = _endpoint_rows(endpoint, {"run_id": "ep-1", "status": "failed"})[0]
    assert row["GB ΔG bind (kcal/mol)"] == -4
    assert row["PB ΔG bind (kcal/mol)"] == -2
    assert row["Result status"] == "failed"


def test_legacy_result_fallback_shows_direct_analysis_and_endpoint(tmp_path):
    run = tmp_path / "legacy"
    _json(run / "artifacts/md/result.json", {
        "success": False,
        "md_result": {
            "analytics": {
                "rmsd": {"time_ps": [0, 1000], "backbone_rmsd_angstrom": [0, float("inf")], "ligand_rmsd_angstrom": [1, 2]},
                "structural_dynamics": {"contacts": {"residues": [{"residue": "SER277 · chain A", "water_bridge_occupancy": 0.09}]}},
            },
        },
        "mmgbsa": {"status": "not_requested"},
    })
    st = FakeStreamlit()

    render_md_results(st, run, {"success": True})

    assert any(call[0] == "line_chart" for call in st.calls)
    assert any(call[0] == "dataframe" for call in st.calls)
    assert "not_requested" in json.dumps(st.calls, default=str)
    occupancies = next(call[1][0] for call in st.calls if call[0] == "dataframe" and "Water bridge (%)" in str(call[1][0]))
    assert occupancies[0]["Water bridge (%)"] == 9


@pytest.mark.parametrize("method", ["single-trajectory_openmm_mmgbsa_script", "ambertools_mmpbsa_mpi"])
def test_native_mmgbsa_results_show_downloadable_sandboxed_pandamap(tmp_path, monkeypatch, method):
    import streamlit.components.v1 as components
    from mn_molecular_design_studio.pandamap_view import with_interaction_filters

    frames = []
    monkeypatch.setattr(components, "html", lambda html, **kwargs: frames.append(html))
    html = """<html><head></head><body><script>
    var interactionList = [{id: 4, label: 'Hydrogen Bonds 2.89 Å'}];
    viewer.addSphere({radius: 0.3});
    viewer.addCylinder({color: 'green'});
    viewer.addSphere({callback: function() { selectInteraction(4); }});
    var legend = document.createElement('div');
    document.getElementById('container').appendChild(legend);
    </script></body></html>"""
    result_path = _json(tmp_path / "artifacts/md/result.json", {"mmgbsa": {
        "status": "success",
        "method": method,
        "interaction_view": {"path": "artifacts/md/structure_3d.html", "source_frame": 2000},
    }})
    result_path.with_name("structure_3d.html").write_text(html, encoding="utf-8")
    st = FakeStreamlit()

    render_md_results(st, tmp_path)

    frame, = frames
    assert 'sandbox="allow-scripts allow-downloads"' in frame
    assert "allow-same-origin" not in frame
    assert "registerStudioInteraction(4," in frame
    assert "addStudioInteractionFilters(legend);" in frame
    assert any("trajectory index 2000" in str(args) for name, args, _ in st.calls if name == "caption")
    download, = [args for name, args, _ in st.calls if name == "download_button"]
    updated = download[1]
    assert updated == with_interaction_filters(html) == with_interaction_filters(updated)
    assert "viewer.addSphere({radius: 0.3});" in updated
    assert download[2:] == ("structure_3d.html", "text/html")


@pytest.mark.parametrize("remote", [False, True])
@pytest.mark.parametrize("registered", [False, True])
def test_opengbsa_results_open_registered_and_older_viewer_files(tmp_path, monkeypatch, remote, registered):
    import streamlit.components.v1 as components
    from mn_molecular_design_studio.md_artifacts import OPENGBSA_SUMMARY_PATH, OPENGBSA_VIEW_PATH
    from mn_molecular_design_studio.md_remote_ui import render_remote_md_results

    frames = []
    monkeypatch.setattr(components, "html", lambda html, **kwargs: frames.append(html))
    raw = """<html><head></head><body><script>
var interactionList = [{id: 1, label: 'Hydrogen Bonds 2.89 Å'}];
viewer.addCylinder({callback: () => { selectInteraction(1); }});
var legend = document.createElement('div');
document.getElementById('container').appendChild(legend);
</script></body></html>"""
    summary = {"success": True, "artifacts": {"interaction_view": OPENGBSA_VIEW_PATH} if registered else {}}
    st = FakeStreamlit()
    if remote:
        paths = []
        st.toggle = lambda label, **kwargs: True

        def fetch(_job_id, path, _token, _state_key, _label):
            paths.append(path)
            return {OPENGBSA_SUMMARY_PATH: json.dumps(summary), OPENGBSA_VIEW_PATH: raw}[path]

        render_remote_md_results(st, "open-job", {"tool": "opengbsa_analysis"}, "token", fetch)
        assert paths == [OPENGBSA_SUMMARY_PATH, OPENGBSA_VIEW_PATH]
    else:
        _json(tmp_path / OPENGBSA_SUMMARY_PATH, summary)
        (tmp_path / OPENGBSA_VIEW_PATH).write_text(raw, encoding="utf-8")
        render_md_results(st, tmp_path)

    embedded, = frames
    assert 'sandbox="allow-scripts allow-downloads"' in embedded
    assert "registerStudioInteraction(1," in embedded and "addStudioInteractionFilters(legend);" in embedded
    assert any("PandaMap · OpenGBSA interaction report" in args for name, args, _ in st.calls if name == "caption")
    download, = [args for name, args, _ in st.calls if name == "download_button"]
    assert "addStudioInteractionFilters(legend);" in download[1]


def test_preloaded_manifest_uses_validated_loader_and_job_scoped_widget_keys():
    requested = []
    manifest = _study_manifest()

    def load_json(relative, label):
        requested.append(relative)
        if relative == "../outside.json":
            raise AssertionError("unsafe path reached callback")
        return None

    manifest["studies"][0]["mmgbsa_runs"] = [{"run_id": "bad", "status": "completed", "result_path": "../outside.json"}]
    manifest["studies"][0]["analysis_runs"] = [{"run_id": "stage-only", "status": "completed"}]
    st = FakeStreamlit()

    render_md_results(st, manifest=manifest, result={}, json_loader=load_json, key_prefix="remote-job", remote=True)

    assert requested == ["artifacts/legacy/prod-1/result.json"]
    keys = [call[2].get("key") for call in st.calls if call[0] == "selectbox"]
    assert keys == ["remote-job-study", "remote-job-production-study-1"]
    assert any(call[0] == "info" for call in st.calls)


def test_analysis_choices_put_latest_successful_result_first(tmp_path):
    run = tmp_path / "run"
    study = _study_manifest()["studies"][0]
    study["production_runs"] = []
    study["mmgbsa_runs"] = []
    study["analysis_runs"] = [
        {"run_id": "older-success", "status": "completed", "source_completed_at": "2025-01-01T00:00:00Z", "result_path": "artifacts/md/old.json"},
        {"run_id": "newer-success", "status": "success", "source_completed_at": "2025-02-01T00:00:00Z", "result_path": "artifacts/md/new.json"},
        {"run_id": "latest-failed", "status": "failed", "source_completed_at": "2025-03-01T00:00:00Z", "result_path": "artifacts/md/failed.json"},
    ]
    _json(run / "artifacts/md/study.json", {"schema_version": 1, "studies": [study]})
    _json(run / "artifacts/md/new.json", {"aggregate": {"selected": "newer-success"}})
    st = FakeStreamlit()

    render_md_results(st, run, {})

    analysis_choices = next(call[1][1] for call in st.calls if call[0] == "selectbox" and call[1][0] == "Analysis result")
    assert analysis_choices[0].startswith("newer-success")


def test_remote_production_view_loads_only_selected_owned_result_and_never_source_history_paths():
    study = _study_manifest()["studies"][0]
    study["production_runs"] = [
        {"run_id": "old", "status": "completed", "source_completed_at": "2025-01-01T00:00:00Z", "result_path": "artifacts/legacy/old/result.json"},
        {"run_id": "latest", "status": "completed", "source_completed_at": "2025-02-01T00:00:00Z", "result_path": "artifacts/legacy/latest/result.json"},
    ]
    study["analysis_runs"] = []
    study["mmgbsa_runs"] = []
    study["source_history"] = {
        "source_job": {"task_group": "old-group", "run_id": "old-job", "run_relative_path": "../outside/old-job"},
        "production_runs": [{"run_id": "old", "result_path": "../outside/result.json"}],
    }
    manifest = {"schema_version": 1, "studies": [study]}
    requested = []

    def load_json(relative, label):
        requested.append(relative)
        if relative != "artifacts/legacy/latest/result.json":
            raise AssertionError(f"unexpected remote artifact request: {relative}")
        return {"success": True, "md_result": {"status": "completed", "analytics": {
            "rmsd": {"time_ps": [0, 1000], "backbone_rmsd_angstrom": [0.2, 0.4]},
            "structural_dynamics": {"time_ps": [0, 1000], "pocket": {"retained_fraction": 0.8}},
        }}}

    st = FakeStreamlit()
    render_md_results(st, manifest=manifest, result={}, json_loader=load_json, key_prefix="remote", remote=True)

    assert requested == ["artifacts/legacy/latest/result.json"]
    calls = json.dumps(st.calls, default=str)
    assert "Source analysis history" in calls
    assert "../outside/result.json" in calls  # displayed as provenance only
    assert "Reference-site retention" in calls
    choices = [call for call in st.calls if call[0] == "selectbox" and call[1][0] == "Production result"]
    assert choices and choices[0][1][1][0].startswith("latest")


def test_production_duration_labels_and_failed_continuation_prerequisite(tmp_path):
    run = tmp_path / "run"
    study = _study_manifest()["studies"][0]
    study["production_runs"] = [
        {"run_id": "failed-prereq", "status": "failed", "segment_duration_ns": 1, "previous_duration_ns": 0, "target_duration_ns": 100, "trajectory_appended": False},
        {"run_id": "continuation", "status": "completed", "segment_duration_ns": 99, "previous_duration_ns": 1, "target_duration_ns": 100, "continuation_of_run_id": "failed-prereq", "trajectory_appended": True},
    ]
    study["mmgbsa_runs"] = []
    study["analysis_runs"] = []
    _json(run / "artifacts/md/study.json", {"schema_version": 1, "studies": [study]})
    st = FakeStreamlit()

    render_md_results(st, run, {})

    calls = json.dumps(st.calls, default=str)
    assert "This segment (ns)" in calls and "Previous (ns)" in calls and "Requested total (ns)" in calls
    assert "files support lineage only" in calls
