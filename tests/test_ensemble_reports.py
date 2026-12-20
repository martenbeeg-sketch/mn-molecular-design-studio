"""Keep a selected saved analysis, its source segment, and its snapshot together."""
from copy import deepcopy

import pytest

from mn_molecular_design_studio.ensemble_plots_ui import curve_points, report_curves
from mn_molecular_design_studio.ensemble_reports import (
    linked_productions, replica_series, segment_reports, window_label,
)
from mn_molecular_design_studio.md_browser import (
    MDArtifactReader, report_choices, snapshot_references, study_observations,
)
import test_database_browser
from test_database_browser import USER, _import
from test_ensemble_scope import _buttons, _launch
from test_md_browser import NODE, _cached, _inventory
from test_md_plot_matrix import _report

database = test_database_browser.database


def _productions():
    return [{"namespace": "md.production", "context": {
        "replica_index": i, "source_production_run_id": f"study-one-production-{i}"}}
        for i in [3, 1, 2]]


def test_source_and_series_identity_are_independent_of_row_order():
    report = _report()
    report["replica_series"].reverse()
    original = deepcopy(report)
    linked = linked_productions(report, _productions())
    series = replica_series(report, linked)
    assert list(series) == [1, 2, 3]
    assert linked[2]["context"]["source_production_run_id"] == "study-one-production-2"
    assert series[2]["ligand_rmsd_angstrom"] == [0, 1, 2]
    assert report == original
    report["replica_series"][0]["run_id"] = "other"
    report["replica_series"].append(dict(series[2]))
    assert list(replica_series(report, linked)) == [1]
    report["replicas"][0]["status"] = "failed"
    assert set(linked_productions(report, _productions())) == {2, 3}
    report["success"] = False
    assert not linked_productions(report, _productions())


def test_unverified_segment_cannot_supply_a_curve_or_snapshot():
    rows = _productions()
    for observations in (rows[1:], rows + [rows[1]]):
        with pytest.raises(ValueError):
            linked_productions(_report(), observations)
    rows[0]["context"]["production_status"] = "failed"
    with pytest.raises(ValueError):
        linked_productions(_report(), rows)
    with pytest.raises(ValueError):
        linked_productions({"replicas": [None]}, rows)
    run = dict(run_id="prod", repeat_index=2, topology_path="snapshot.pdb", topology_sha256="b" * 64)
    study = {"production_runs": [run]}
    assert snapshot_references(study, "prod", replica="2")[0]["path"] == "snapshot.pdb"
    assert not snapshot_references(study, "prod", replica=1)
    study["production_runs"].append(dict(run, topology_path="other.pdb"))
    assert not snapshot_references(study, "prod", replica=2)


def test_curves_keep_each_clock_and_break_at_invalid_points_and_time_resets():
    points = curve_points({
        "A": ([0, 50, 100, 150, 0, 20], [0, None, 2, 3, 4]),
        "B": ([10, 20, float("inf")], [3, False, 4]),
        "no time": (None, [1]),
    }, scale=1000)
    assert [(p["Series"], p["Time"], p["Part"]) for p in points] == [
        ("A", 0, 0), ("A", .1, 1), ("A", .15, 1), ("A", 0, 2), ("B", .01, 0)]
    metrics = report_curves({1: {"time_ns": [0], "backbone_rmsd_angstrom": [0],
                                 "ligand_rmsd_angstrom": [float("nan")], "helix_fraction": [None]}})
    assert metrics == {"backbone_rmsd_angstrom": ("Protein backbone RMSD", "RMSD (Å)")}
    assert window_label(_report()) == "0–99 ns"
    assert window_label({"analysis_window": {"start_ns": 10, "end_ns": 2}}) == "Window not recorded"


def _saved_reports(database):
    _import(database, name="Library", run_id="", kind="curated")
    run = "saved-md"
    group = _import(database, task="ligand-md", run_id=run, kind="intermediate", origin={"source_node": NODE})
    identity = dict(study_id="study", compound_id="example", target_pdb_id="1AAA",
                    selected_complex_run_id="complex", source_pose_id="pose")
    payloads = {"artifacts/md/study.json": {"schema_version": 1, "studies": [identity]}}
    for part in (1, 2):
        report = _report()
        for replica in (1, 2, 3):
            segment = f"replica-{replica}-part-{part}"
            report["replicas"][replica-1]["run_id"] = segment
            for namespace in ("md.production", "md.analysis"):
                production = namespace == "md.production"
                name = segment if production else f"report-{part}"
                path = f"artifacts/md/{name}/result.json"
                payloads[path] = {"success": True, "md_result": {"analytics": {"rmsd": {
                    "time_ps": [0, 1000], "backbone_rmsd_angstrom": [0, 1]}}}} if production else report
                context = dict(identity, run_id=run, task_group="ligand-md", source_node=NODE,
                               replica_index=replica, source_production_run_id=segment, md_engine="openmm",
                               source_completed_at=f"2026-03-0{part}", source_summary_relative_path=path)
                database.add_observation(group["group_id"], group["molecule_ids"][0], namespace, run,
                    {"recorded_count": 2}, context=context, source_key=f"{namespace}-{segment}")
    index, outcomes = _inventory(database)
    outcome, = [r for r in outcomes if r["outcome_kind"] == "Dynamics"]
    rows = study_observations(database, USER, outcome)
    reader = MDArtifactReader(database, USER, rows[0], index["runs"][outcome["primary"]["run_key"]])
    for path, obj in payloads.items():
        _cached(reader, path, obj)
    return rows


def test_report_to_earlier_segment_and_back_preserves_replica_and_viewer(database, monkeypatch):
    from mn_molecular_design_studio import ensemble_scope_ui

    rows = _saved_reports(database)
    latest, earlier = report_choices(rows, category="analysis")
    assert segment_reports(rows, 2, "replica-2-part-1") == [earlier]
    assert not segment_reports(rows, 3, "replica-2-part-1")
    assert not segment_reports(rows, 2, None)
    just_one = [r for r in rows if r["context"]["replica_index"] == 2]
    assert not segment_reports(just_one, 2, "replica-2-part-1")
    segments = []
    monkeypatch.setattr(ensemble_scope_ui, "render_md_structure",
                        lambda db, user, entry, ctx: segments.append(ctx["observation"]["context"]["source_production_run_id"]))
    app = _launch(database, monkeypatch)

    def menu(label):
        assert not app.exception
        return next(s for s in app.selectbox if s.label == label)

    _buttons(app, "open")[0].click().run()
    app.pills[-1].set_value("Overview · all replicas").run()
    assert menu("Saved analysis").value == latest["id"]
    assert app.get("vega_lite_chart") or app.get("arrow_vega_lite_chart")
    assert "Ligand RMSD" in menu("Measurement").options
    menu("Saved analysis").set_value(earlier["id"]).run()
    menu("Follow replica").set_value(2).run()
    menu("Measurement").set_value("ligand_rmsd_angstrom").run()
    app.toggle(key="ensemble-structure").set_value(True).run()
    assert segments[-1] == "replica-2-part-1"
    next(b for b in app.button if b.label == "Open segment").click().run()
    assert menu("Replica").value == "2"
    assert all(s.label != "Trajectory analysis" for s in app.selectbox)
    assert menu("Production segment").value == report_choices(rows, replica=2, production_id="replica-2-part-1")[0]["id"]
    assert segments[-1] == "replica-2-part-1"
    next(b for b in app.button if (b.key or "").endswith("-jump-" + earlier["id"])).click().run()
    assert menu("Saved analysis").value == earlier["id"]
    assert menu("Follow replica").value == 2
    assert menu("Measurement").value == "ligand_rmsd_angstrom"
    assert segments[-1] == "replica-2-part-1"
    menu("Saved analysis").set_value(latest["id"]).run()
    assert not app.exception and segments[-1] == "replica-2-part-2"
