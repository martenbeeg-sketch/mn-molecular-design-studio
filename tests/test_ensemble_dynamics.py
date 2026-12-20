from mn_molecular_design_studio.ensemble_comparison import saved_analysis
from mn_molecular_design_studio.ensemble_dynamics_ui import RMSF, _profile, comparison_options, rmsf_values
from test_database_browser import database
from test_ensemble_comparison import _add
from test_md_browser import _cached


def test_only_common_recorded_fields_and_exact_length_fluctuations():
    row = {"time_ns": [0, 10], "protein_rmsf_residues": ["A", "B", "C", "D"],
           RMSF: [0, None, -1, 1], "backbone_rmsd_angstrom": [1, 3]}
    assert rmsf_values(row) == [0, None, None, 1]
    assert list(comparison_options([row, dict(row, time_ns=[])])) == [RMSF]
    assert list(comparison_options([row, dict(row, protein_rmsf_residues=["B"])])) == ["backbone_rmsd_angstrom"]


def test_dynamics_without_contacts_still_link_to_snapshots(database):
    outcome, observations, choice, read = _add(database, 1)
    report = read(choice).report()
    del report["contact_consensus"]
    for row in report["replica_series"]:
        row[RMSF] = [row["replica"], 0, None]
    _cached(read(choice), choice["context"]["source_summary_relative_path"], report)
    analysis = saved_analysis(observations, choice, read)
    profile = _profile(outcome, analysis, 2, read)
    assert profile.values == [2, 0, None]
    assert profile.residues[0] == ("A", "1", "ALA")
