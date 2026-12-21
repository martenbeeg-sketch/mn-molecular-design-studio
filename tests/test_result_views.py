import ast
from functools import lru_cache
from pathlib import Path
from unittest.mock import Mock

from mn_molecular_design_studio import result_profiles as profiles
from mn_molecular_design_studio import result_views as views
from mn_molecular_design_studio.result_details_ui import render_acceptance, render_summary
from mn_molecular_design_studio.result_summary import summarize


@lru_cache(maxsize=None)
def _definitions(module):
    path = Path(profiles.__file__).parent.joinpath(*module.split("."))
    source = path / "__init__.py" if path.is_dir() else path.with_suffix(".py")
    return {n.name for n in ast.parse(source.read_text()).body if isinstance(n, ast.FunctionDef)}


def test_view_catalog_references_actual_components_without_importing_the_application():
    for view in views.VIEWS.values():
        module, name = view.component.rsplit(".", 1)
        assert name in _definitions(module), view.component
        assert view.kind and view.requires
    assert views.REVIEWS.keys() == profiles.PROFILES.keys()
    for family, (_, review) in views.REVIEWS.items():
        assert review and set(views.view_keys(family)) <= views.VIEWS.keys()


def test_workflow_inventory_identifies_specific_views_and_evaluation_questions():
    rows = {r["workflow"]: r for r in profiles.inventory()}
    for row in rows.values():
        assert row["review"] and set(row["views"]) <= views.VIEWS.keys()
    for workflow, key in (
        ("simulation.bioemu2_cuda", "trajectory"), ("sequence.mpnn", "sequences"),
        ("analysis.validation_acceptance", "validation"), ("refolding.openfold3", "pae"),
        ("ligand.md.analysis", "md_plots"), ("ligand.docking.gnina", "pose"),
        ("ligand.affinity.nesso", "table"), ("library.centroids", "table"),
        ("analysis.sequence_qc", "sequences"), ("ligand.generation.omtra", "table"),
    ):
        assert key in rows[workflow]["views"]
    assert "pae" not in rows["refolding.boltz2_monomer"]["views"]
    assert "validation" not in rows["campaign.validation_sequence"]["views"]


def test_review_guide_is_collapsed_and_does_not_claim_missing_measurements():
    panel = Mock()
    row = {"workflow": "sequence.mpnn"}
    render_summary(panel, summarize(row), tool="Test")
    assert "<details" not in panel.html.call_args.args[0]
    render_summary(panel, summarize(dict(row, metrics={"sequence_count": 4})), tool="Test")
    html = panel.html.call_args.args[0]
    assert "<details" in html and "<details open" not in html and "chain assignments" in html


def test_acceptance_report_preserves_unknowns_zeroes_table_and_download(tmp_path):
    st = Mock()
    cols = st.columns.return_value = [Mock() for _ in range(5)]
    for directory in ("analysis", "validation"):
        (tmp_path / "artifacts" / directory).mkdir(parents=True)
    (tmp_path / "artifacts/analysis/acceptance_measurements.csv").write_text("candidate_id,value\nID,3\n")
    (tmp_path / "artifacts/validation/acceptance.csv").write_bytes(b"saved report")
    render_acceptance(st, tmp_path, "id", {"validation_acceptance": {"candidate_count": 5, "accepted": 0}})
    cols[1].metric.assert_called_once_with("Accepted", 0)
    cols[2].metric.assert_called_once_with("Rejected", "—")
    assert st.dataframe.call_args.args[0].iloc[0].value == 3
    assert st.download_button.call_args.args[1] == b"saved report"
    assert "without a new prediction" not in str(st.caption.call_args_list)
