from copy import deepcopy

import pytest

from mn_molecular_design_studio.ensemble_energy_ui import _contributions, energy_rows, linked_segment


def _row(namespace="md.mmgbsa.gb", **context):
    return dict(id=namespace, namespace=namespace, created_at="2026-01-02T03:04:05",
                metrics={"delta_g_bind_kcal_mol": 0, "delta_mm_kcal_mol": float("inf")},
                context=dict(replica_index=2, source_production_run_id="part2", study_id="one", **context))


def test_endpoint_calculations_stay_distinct_even_if_the_source_report_is_shared():
    records = [_row(), _row("md.mmgbsa.pb", endpoint_superseded_by_run_id="new",
                           sampling_parameters={"mmgbsa_start_pct": 5, "mmgbsa_end_pct": 85}),
               _row("md.production")]
    rows = energy_rows(records)
    assert len(rows) == 2
    assert {r["Status"] for r in rows} == {"Current", "Superseded"}
    assert {r["Method"] for r in rows} == {"MM/GBSA", "MM/PBSA"}
    assert {r["Window"] for r in rows} == {"Unknown", "5–85%"}
    assert all(r["delta_g_bind_kcal_mol"] == 0 and r["delta_mm_kcal_mol"] is None for r in rows)


def test_energy_never_falls_back_to_unverified_segment():
    production = _row("md.production")
    endpoint = _row(source_segments=[{"run_id": "part1"}, {"run_id": "part2"}])
    assert linked_segment(endpoint, [production]) is production
    assert not linked_segment(endpoint, [production, deepcopy(production)])
    assert not linked_segment(_row(trajectory_snapshot_matches=False), [production])
    assert not linked_segment(_row(source_segments=[{"run_id": "part1"}]), [production])
    production["context"]["replica_index"] = 1
    assert not linked_segment(endpoint, [production])


@pytest.mark.parametrize("path", ["artifacts/../test.csv", "/tmp/file.csv", "artifacts/trajectory.xtc"])
def test_contribution_links_require_declared_archive_tables(path):
    with pytest.raises(ValueError):
        _contributions(None, {"artifacts": {"residue_decomposition_csv": path}})
