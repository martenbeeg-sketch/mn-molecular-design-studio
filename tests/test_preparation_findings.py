import json

import pytest

from mn_molecular_design_studio.engine.workflow_engine.workflows import ligand_complex_prepare_runner as runner
from mn_molecular_design_studio.engine.workflow_engine.workflows import ligand_tools
from mn_molecular_design_studio.preparation_findings import (
    parse_preparation_options, retain_modres, selected_atom_output, validate_selection,
)
from mn_molecular_design_studio.preparation_history import report_steps

PDB = """ATOM      1  N   HIS X 413       1.000   2.000   3.000  1.00 20.00           N
ATOM      2  N   HIS X 414A      4.000   2.000   3.000  1.00 20.00           N
HETATM    3  CA  CAS X 434       6.000   2.000   3.000  1.00 20.00           C
HETATM    4  CA  CAS X 435       9.000   2.000   3.000  1.00 20.00           C
HETATM    5  C1   T3 X 500      14.000   2.000   3.000  1.00 20.00           C
END
"""
CAS = "CAS|X|434|_"
HIS = "HIS|X|414|A"


def params(**choices):
    return {"modelling_options": {"findings": choices}, "max_internal_gap": 0, "map_modified_residues": False,
            "repair": bool(choices.get("atoms")), "preserve_original_backbone": True}


def test_per_site_checklist_rejects_stale_or_global_selections(tmp_path):
    source = tmp_path / "source.pdb"
    source.write_text(PDB)
    available = ligand_tools.inspect_preparation_findings(PDB.encode())
    assert available["modified"] == {CAS: "CYS", "CAS|X|435|_": "CYS"}
    assert available["atoms"][HIS] == ["C", "CA", "O"]
    settings = params(atoms=[HIS], modified=[CAS])
    ligand_tools.validate_ligand_tool_request("ligand.complex.prepare", {"source_pdb": source, **settings})
    for invalid in [params(), params(atoms=[HIS, HIS]), params(modified=[HIS]), params(atoms=["HIS|X|414|_"]),
                    params(modified=["CAS|X|1|_"]), params(atoms=True), params(other=[]),
                    {**settings, "repair": False}, {**settings, "map_modified_residues": True}]:
        with pytest.raises(ValueError):
            validate_selection(parse_preparation_options(invalid), available)
    with pytest.raises(ValueError, match="all modified"):
        validate_selection({"findings": {"modified": [CAS]}, "gaps": [{}]}, available)


def test_selective_atoms_leave_observations_unchecked_sites_and_heterogens_alone():
    available = ligand_tools.inspect_preparation_findings(PDB.encode())
    fixed = "\n".join(line.replace(" N  ", f" {name:<3}").replace("2.000", "8.000")
                      for line in PDB.splitlines()[:2] for name in ("N", "C", "CA", "O", "CB"))
    result = selected_atom_output(PDB, fixed, [HIS], available)
    assert [line[12:16].strip() for line in result.splitlines() if "HIS X 414A" in line] == ["N", "C", "CA", "O", "CB"]
    assert result.count("413 ") == 1 and result.count("2.000") == 5 and " T3 X 500" in result
    with pytest.raises(ValueError, match="missing backbone"):
        selected_atom_output(PDB, PDB, [HIS], available)


def test_deposition_mapping_requires_matching_residue_and_author_id():
    record = b"MODRES 3GWS CAS X  434  CYS  MODIFIED\n"
    assert retain_modres(PDB.encode(), record + record.replace(b"434", b"432") + record.replace(b"CAS", b"CAF")) == (
        record + PDB.encode())


def test_worker_uses_only_requested_native_replacements(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ligand_tools._studio_ligand_runtime_root()))
    monkeypatch.setenv("MN_LIGAND_RUN_DIR", str(tmp_path / "runs"))
    from mn_ligand.workflows import protein_preparation

    def replace(data, replacements, **kwargs):
        assert replacements == [{"key": CAS, "target": "CYS"}]
        return data.replace("HETATM    3  CA  CAS", "ATOM      3  CA  CYS"), {"replacements": replacements}

    monkeypatch.setattr(protein_preparation, "repair_noncanonical_residues_with_modeller", replace)
    monkeypatch.setattr(protein_preparation, "run_protein_cleaning_job", lambda *a, **k: pytest.fail("unselected"))
    source, settings = tmp_path / "source.pdb", tmp_path / "settings.json"
    source.write_text(PDB)
    settings.write_text(json.dumps(params(modified=[CAS])))
    runner.run(source, tmp_path / "out", settings)
    output = (tmp_path / "out/prepared_complex.pdb").read_text()
    assert "CYS X 434" in output and "CAS X 435" in output and " T3 X 500" in output
    assert source.read_text() == PDB
    report = json.loads((tmp_path / "out/repair_report.json").read_text())
    assert report_steps(report) == [{"label": "MODELLER residue repair",
                                     "details": {"replacements": [{"key": CAS, "target": "CYS"}]}}]


def test_show_and_pick_are_independent_from_job_consent():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.dataset_repairs_ui import render_repairs
from mn_molecular_design_studio.structure_health import inspect_structure
data = {PDB.encode()!r}
st.session_state["test-trim-viewer"] = "molstar"
st.session_state["plan"] = render_repairs(data, inspect_structure(data, "x.pdb"), "test")
""", default_timeout=20).run()
    assert not app.exception
    widget = next(box.key for box in app.checkbox if "CAS 434" in box.label)
    app.button(key=widget + "-show").click().run()
    assert app.session_state["plan"] == ({}, False, ["X:434^_"])
    app.checkbox(key=widget).check().run()
    app.session_state["molstar"] = {"residuePick": {"chainId": "X", "residueName": "HIS",
                                                   "residueNumber": 414, "insertionCode": "A"}}
    app.run()
    settings, ready, highlights = app.session_state["plan"]
    assert ready and highlights == ["X:414^A"]
    assert settings["modelling_options"]["findings"] == {"modified": [CAS]}
    assert not settings["repair"]
    app.button(key=widget + "-show").click().run()
    assert app.session_state["plan"][2] == ["X:434^_"]
    app.button(key=widget + "-show").click().run()
    assert app.session_state["plan"][2] == []


def test_a_deliberate_cut_is_not_a_repair():
    from mn_molecular_design_studio.dataset_repairs_ui import _rows

    available = {"atoms": {}, "modified": {}, "gaps": [
        {"chain": "X", "author_start": 252, "author_end": 263, "numbering_gap_length": 12}]}
    assert not list(_rows(available, {"ranges": {"X": [(202, 251), (264, 460)]}}))
    row, = _rows(available, {"ranges": {"X": [(247, 460)]}})
    assert row[3] == [("X", 251, ""), ("X", 264, "")]
