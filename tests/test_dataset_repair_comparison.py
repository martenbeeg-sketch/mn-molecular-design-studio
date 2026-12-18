import json

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import auth, job_catalog, runtime
from mn_molecular_design_studio.dataset_repair_comparison import (
    _atom_index, _change_index, _changes, _points, _read_pair, _saved_pair,
)
from mn_molecular_design_studio.preparation_history import sha256
from mn_molecular_design_studio.structure_health import inspect_structure

BEFORE = b"""ATOM      1  N   HIS X 251A      1.000   2.000   3.000  1.00 20.00           N
ATOM      2  CA  CAS X 254       6.000   2.000   3.000  1.00 20.00           C
ATOM      3  CA  GLY Y 254       6.000   9.000   3.000  1.00 20.00           C
END
"""
AFTER = b"""ATOM      1  N   HIS X 251A      1.000   2.000   3.000  1.00 20.00           N
ATOM      2  CA  HIS X 251A      2.000   2.000   3.000  1.00 20.00           C
ATOM      3  CA  ALA X 252       3.000   2.000   3.000  1.00 20.00           C
ATOM      4  CA  GLY X 253       4.000   2.000   3.000  1.00 20.00           C
ATOM      5  CA  CYS X 254       6.000   2.000   3.000  1.00 20.00           C
ATOM      6  CA  GLY Y 254       6.000   9.000   3.000  1.00 20.00           C
END
"""


def _fixture(tmp_path, name="prepared_complex.pdb"):
    root = tmp_path / "ligand-preparation/run1/artifacts"
    source, output = root / "input/source_complex.pdb", root / "prepared" / name
    report = output.with_name("repair_report.json")
    for path, data in ((source, BEFORE), (output, AFTER)):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    report.write_text(json.dumps({"source_sha256": sha256(BEFORE), "output_sha256": {name: sha256(AFTER)}}))
    return source, output, report


def test_site_diff_preserves_author_ids_and_focuses_real_flanks():
    a, b = [inspect_structure(data, "x.pdb")["sites"] for data in (BEFORE, AFTER)]
    rows = _changes(a, b, _atom_index(BEFORE, a), _atom_index(AFTER, b))
    assert [r["label"] for r in rows] == ["X · 251A · HIS · added CA", "X · 252–253 · New coordinates",
                                        "X · 254 · CAS → CYS"]
    assert _points(a, rows[1]) == [("X", 251, "A"), ("X", 254, "")]
    assert _points(b, rows[1]) == [("X", 252, ""), ("X", 253, "")]
    assert _change_index(a, rows, ("X", 251, "A")) == 1
    assert _change_index(a, rows[1:], ("X", 251, "A")) == 1
    assert _change_index(a, rows, ("Y", 254, "")) is None
    reverse = _changes(b, a, _atom_index(AFTER, b), _atom_index(BEFORE, a))
    assert reverse[1]["kind"] == "removed"
    assert reverse[0]["detail"] == "HIS · removed CA"


def test_only_matched_published_files_are_shown(tmp_path):
    source, output, report = _fixture(tmp_path, "review_complex.pdb")
    run = output.parents[2]
    nested = run / "artifacts/worker/artifacts/prepared/prepared_target.pdb"
    nested.parent.mkdir(parents=True)
    nested.write_bytes(BEFORE)
    app = AppTest.from_string(f"""
from pathlib import Path
from mn_molecular_design_studio.dataset_preparation_ui import render_prepared_outputs
run = Path({str(run)!r})
render_prepared_outputs([({{}}, p) for p in run.rglob("*") if p.is_file()], "run1", "demo", run_dir=run)
""", default_timeout=15).run()
    assert not app.exception and not app.warning
    assert app.selectbox[0].options == ["Complex for review only"]
    assert len(app.get("component_instance")) == 2
    assert app.selectbox[1].options[2] == "X · 252–253 · New coordinates"
    app.selectbox[1].set_value(2).run()
    assert any("flanking" in c.value for c in app.caption)
    assert not app.checkbox[0].value
    app.checkbox[0].check().run()
    assert not app.exception and app.checkbox[0].value
    for component in app.get("component_instance"):
        args = json.loads(component.proto.json_args)
        model, = json.loads(args["structures"])
        assert model["representation_type"] == "cartoon"
        assert model["pocket_atoms"] == model["interaction_focus"]["atoms"]
        assert len(args["preparationMarks"]) == 2
    source.write_bytes(AFTER)
    app.run()
    assert not app.get("component_instance") and "verified" in app.warning[0].value
    source.write_bytes(BEFORE)
    output.write_bytes(BEFORE)
    with pytest.raises(ValueError, match="verified"):
        _read_pair(source, output, json.loads(report.read_bytes()), output.name)


def test_saved_comparison_requires_matching_job_access_and_report(tmp_path, monkeypatch):
    source, output, report = _fixture(tmp_path)
    job = {"hidden": False, "run_relative_path": "ligand-preparation/run1"}
    monkeypatch.setattr(runtime, "runs_root", lambda: tmp_path)
    monkeypatch.setattr(job_catalog, "get_job_access_record", lambda *args: job)
    monkeypatch.setattr(auth, "can_access_job", lambda user, row: user["id"] == "owner")
    record = {"run_id": "run1", "path": output.name, "sha256": sha256(AFTER),
              "report_sha256": sha256(report.read_bytes())}
    context = {"preparation_run_id": "run1", "preparation_history": {
        "structure_sha256": sha256(AFTER), "artifacts": [record]}}
    assert _saved_pair({"id": "other"}, context) is None
    assert _saved_pair({"id": "owner"}, context)[0] == source
    job["hidden"] = True
    assert _saved_pair({"id": "owner"}, context) is None
    job["hidden"] = False
    report.write_text("{}")
    assert _saved_pair({"id": "owner"}, context) is None
