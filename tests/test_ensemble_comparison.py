"""Cross-study display uses the actual saved analyses and the authorized MD topologies."""
from copy import deepcopy
from dataclasses import replace
import hashlib

import pytest

from mn_molecular_design_studio import residue_charts
from mn_molecular_design_studio.ensemble_comparison import (
    ComparisonUnavailable, comparison_rows, saved_means, validate_comparison,
)
from mn_molecular_design_studio.ensemble_interactions import snapshot_links
from mn_molecular_design_studio.md_browser import MDArtifactReader, report_choices, study_observations

import test_database_browser
from test_database_browser import USER, _import
from test_ensemble_scope import _checks, _launch
from test_md_browser import NODE, _cached, _inventory
from test_molecular_database_policy import _pdb_acd, _pdb_for_sequence


database = test_database_browser.database


def _add(database, n, pdb="1AAA"):
    run = f"example-{n}"
    if n == 1:
        _import(database, name="Library", run_id="", kind="curated")
    group = _import(database, task="ligand-md", run_id=run, kind="intermediate", origin={"source_node": NODE})
    identity = dict(study_id=run, compound_id=run, target_pdb_id=pdb, source_pose_id=run,
                    selected_complex_run_id=run)
    axis = [f"{name}{100*n+i} · chain X" for i, name in enumerate(("ALA", "CYS", "ASP"))]
    files = {}
    productions = []
    report = dict(replicas=[], replica_series=[], contact_consensus=[
        dict(residue=axis[0], mean_contact_occupancy=0 if n == 1 else .6, mean_contact_sidechain_occupancy=.4),
        dict(residue=axis[1], mean_contact_occupancy=.2 if n == 1 else None)])
    for i in [1, 2]:
        segment = f"{run}-{i}"
        path = f"artifacts/md/{segment}/snapshot.pdb"
        files[path] = _pdb_acd().encode()
        productions.append(dict(run_id=segment, repeat_index=i, topology_path=path,
                                topology_sha256=hashlib.sha256(files[path]).hexdigest()))
        report["replicas"].append(dict(replica=i, status="completed", run_id=segment))
        report["replica_series"].append(dict(replica=i, protein_rmsf_residues=axis))
        for part in (0, 1, 2):
            namespace = "md.analysis" if part else "md.production"
            label = f"report-{part}" if part else segment
            rel = f"artifacts/md/{label}/result.json"
            files[rel] = dict(report, analysis_window=dict(start_ns=0, end_ns=10*part)) if part else {}
            context = dict(identity, run_id=run, task_group="ligand-md", source_node=NODE, replica_index=i,
                           source_production_run_id=segment, source_summary_relative_path=rel,
                           source_completed_at=f"2026-03-1{part}")
            database.add_observation(group["group_id"], group["molecule_ids"][0], namespace, run,
                                     {"recorded_count": 2}, context=context, source_key=f"{segment}-{part}")
    files["artifacts/md/study.json"] = dict(schema_version=1, studies=[dict(identity, production_runs=productions)])
    index, inventory = _inventory(database)
    outcome = next(r for r in inventory if r["outcome_kind"] == "Dynamics" and r["primary"]["md"]["study_id"] == run)
    observations = study_observations(database, USER, outcome)

    def reader(row):
        return MDArtifactReader(database, USER, row, index["runs"][outcome["primary"]["run_key"]])

    choice = report_choices(observations, category="analysis")[0]
    for path, obj in files.items():
        _cached(reader(choice), path, obj)
    return outcome, observations, choice, reader


def test_comparison_requires_compatible_targets_and_every_residue_identity(database):
    a = saved_means(*_add(database, 1))
    b = saved_means(*_add(database, 2))
    other = saved_means(*_add(database, 3, "2BBB"))
    ala, cys, asp = a.residues
    assert a.labels[ala] != b.labels[ala]
    assert comparison_rows([a, b], "", "contact") == {ala: [0, .6], cys: [.2, None]}
    assert comparison_rows([b, a], "sidechain", "contact") == {ala: [.4, .4]}
    assert comparison_rows([a, b], "backbone", "contact") == {}
    with pytest.raises(ComparisonUnavailable, match="Targets"):
        validate_comparison([a, other])
    with pytest.raises(ComparisonUnavailable, match="Targets"):
        validate_comparison([a, replace(b, target=(*b.target, "changed"))])
    with pytest.raises(ComparisonUnavailable, match="chains"):
        validate_comparison([a, replace(b, residues=(ala, cys, ("X", *asp[1:])))])


def test_diagnostics_separate_repeated_labels_from_conflicting_positions():
    axis = ["X:21:ALA", "X:22:CYS", "X:21:ALA"]
    links = snapshot_links(_pdb_for_sequence("ACA"), "t.pdb", axis[:2], axis)
    assert links.matches == {"X:22:CYS": "A:2:CYS"}
    assert links.repeated == ("X:21:ALA",) and not links.error
    conflict = snapshot_links(_pdb_acd(), "t.pdb", axis[:2], axis)
    assert not conflict.matches and "1 of 3" in conflict.error
    assert not snapshot_links(_pdb_acd(), "t.pdb", ["A:1:ALA"], []).matches


def test_no_fallback_to_first_replica_original_pose_or_changed_topology(database, monkeypatch):
    args = _add(database, 1)
    _, _, choice, reader = args
    source = reader(choice)
    payload = source.report()
    path = choice["context"]["source_summary_relative_path"]
    different = deepcopy(payload)
    different["replica_series"][1]["protein_rmsf_residues"].reverse()
    _cached(source, path, different)
    with pytest.raises(ComparisonUnavailable, match="common ordered"):
        saved_means(*args)
    _cached(source, path, payload)
    manifest_path = "artifacts/md/study.json"
    manifest = source.object(manifest_path)
    study = manifest["studies"][0]
    study["target_provenance"] = {"preparations": [{"source_artifact_sha256": "a" * 64}]}
    segment = study["production_runs"][1]
    segment["repeat_index"] = 1
    _cached(source, manifest_path, manifest)
    with pytest.raises(ComparisonUnavailable, match="Replica 2"):
        saved_means(*args)
    segment["repeat_index"] = 2
    _cached(source, manifest_path, manifest)
    _cached(source, segment["topology_path"], b"changed")
    with pytest.raises(ValueError, match="digest mismatch"):
        saved_means(*args)
    choice["context"]["target_id"] = "changed"
    with pytest.raises(ValueError, match="evidence changed"):
        saved_means(*args)
    monkeypatch.setattr(database, "_visible_ids", lambda *a, **k: set())
    with pytest.raises(PermissionError):
        saved_means(*args)


def _compare(database, monkeypatch):
    app = _launch(database, monkeypatch)
    _checks(app)[0].check().run()
    _checks(app)[1].check().run()
    app.button(key="ensemble-compare").click().run()
    app.segmented_control(key="ensemble-compare-mode").set_value("Interactions").run()
    assert not app.exception
    return app


def test_cell_opens_exact_report_and_original_numbering_then_restores_comparison(database, monkeypatch):
    import streamlit as st

    def capture(chart, columns, *, pick, key, **kwargs):
        if key == "ensemble-means":
            st.session_state["rows"] = chart
            st.button("Choose B", on_click=pick, args=(0, "B"))

    monkeypatch.setattr(residue_charts, "profile_chart", capture)
    chosen = {}
    for n in (1, 2):
        _, observations, latest, _ = _add(database, n)
        chosen[latest["id"]] = report_choices(observations, category="analysis")[-1]["id"]
    app = _compare(database, monkeypatch)
    assert len(app.session_state["rows"]) == 1
    assert app.session_state["rows"][0][1] == [.6, ""]
    app.selectbox(key="ensemble-coverage-mode").set_value("Any study").run()
    assert app.session_state["rows"][1][1] == [None, ""]
    app.selectbox(key="ensemble-region").set_value("sidechain").run()
    picker = next(s for s in app.selectbox if s.label == "Analysis for study B")
    earlier = chosen[picker.value]
    picker.set_value(earlier).run()
    assert any("windows differ" in w.value for w in app.warning)
    label = app.session_state["rows"][0][2][1][1]
    next(b for b in app.button if b.label == "Choose B").click().run()
    assert not app.exception
    assert next(s.value for s in app.selectbox if s.label == "Saved analysis") == earlier
    assert next(s.value for s in app.selectbox if s.label == "Residue") == label
    assert next(s.value for s in app.selectbox if s.label == "Protein region") == "sidechain"
    app.button(key="data-browser-back").click().run()
    assert not app.exception
    assert app.selectbox(key="ensemble-position").value == "A:1:ALA"
    assert app.selectbox(key="ensemble-coverage-mode").value == "Any study"
    assert app.selectbox(key="ensemble-region").value == "sidechain"
    assert next(s.value for s in app.selectbox if s.label == "Analysis for study B") == earlier


def test_incompatible_studies_remain_visible_without_a_chart(database, monkeypatch):
    _add(database, 1)
    _add(database, 2, "2BBB")
    app = _compare(database, monkeypatch)
    assert any("Targets or preparations differ" in msg.value for msg in app.info)
    assert len([s for s in app.selectbox if s.label.startswith("Analysis for study")]) == 2
    assert not any(s.key == "ensemble-position" for s in app.selectbox)
    picker = next(s for s in app.selectbox if s.label == "Analysis for study B")
    chosen = picker.value
    next(b for b in app.button if b.label.startswith("B · ")).click().run()
    assert not app.exception
    assert next(s.value for s in app.selectbox if s.label == "Saved analysis") == chosen
    assert next(s.value for s in app.segmented_control if s.label == "Report view") == "Interactions"
