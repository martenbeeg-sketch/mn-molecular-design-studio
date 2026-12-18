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
    assert available["atoms"][HIS] == ["C", "CA", "CB", "CD2", "CE1", "CG", "ND1", "NE2", "O"]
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
                      for line in PDB.splitlines()[:2] for name in ("N", *available["atoms"][HIS], "OXT"))
    result = selected_atom_output(PDB, fixed, [HIS], available)
    assert [line[12:16].strip() for line in result.splitlines() if "HIS X 414A" in line] == ["N", *available["atoms"][HIS]]
    assert result.count("413 ") == 1 and result.count("2.000") == 5 and " T3 X 500" in result
    with pytest.raises(ValueError, match="requested heavy atoms"):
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
        return data.replace("HETATM    3  CA  CAS", "ATOM      3  CA  CYS"), {
            "replacements": [{**replacements[0], "resname": "CAS", "chain": "X", "resseq": "434", "icode": ""}]}

    monkeypatch.setattr(protein_preparation, "repair_noncanonical_residues_with_modeller", replace)
    monkeypatch.setattr(protein_preparation, "run_protein_cleaning_job", lambda *a, **k: pytest.fail("unselected"))
    source, settings = tmp_path / "source.pdb", tmp_path / "settings.json"
    source.write_text(PDB)
    settings.write_text(json.dumps(params(modified=[CAS])))
    runner.run(source, tmp_path / "out", settings)
    assert not (tmp_path / "out/prepared_target.pdb").exists()
    output = (tmp_path / "out/review_complex.pdb").read_text()
    assert "CYS X 434" in output and "CAS X 435" in output and " T3 X 500" in output
    assert source.read_text() == PDB
    report = json.loads((tmp_path / "out/repair_report.json").read_text())
    assert report_steps(report)[-1]["label"] == "Complex for review only"
    assert report_steps(report)[:1] == [{"label": "MODELLER residue repair",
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


def test_bound_ligand_is_not_a_modified_protein_site():
    catalog = ligand_tools.inspect_preparation_findings(PDB.encode())
    assert catalog["ligands"] == {"T3|X|500|_": {"ccd": "T3"}}
    with pytest.raises(ValueError, match="supported ligands"):
        validate_selection(parse_preparation_options(params(ligands=[CAS])), catalog)
    with pytest.raises(ValueError, match="only for selected"):
        parse_preparation_options({"modelling_options": {"findings": {}, "ligand_references": {"unknown": "CO"}}})
    with pytest.raises(ValueError, match="reference SMILES"):
        generic = PDB.replace(" T3 X", "LIG X")
        validate_selection(parse_preparation_options(params(ligands=["LIG|X|500|_"])),
                           ligand_tools.inspect_preparation_findings(generic.encode()))


def test_hiqbind_uncertain_identity_is_review_only(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ligand_tools._studio_ligand_runtime_root()))
    from mn_ligand.workflows import bound_ligand_md

    def uncertain(**kwargs):
        assert kwargs["reference_smiles"] == "CO"
        assert "CAS" not in kwargs["ligand_pdb"] and " T3 X 500" in kwargs["ligand_pdb"]
        (tmp_path / "site_1_ligand_refined.sdf").write_text("candidate")
        return {"ligand_fix_identity_status": 2, "reference_smiles_found": True, "ligand_refined_sdf": "candidate"}

    monkeypatch.setattr(bound_ligand_md, "_build_ligand_sdf_artifacts", uncertain)
    record = runner.prepare_ligand(PDB, "T3|X|500|_", "CO", tmp_path, 1)
    assert record["files"] == {"review": "site_1_ligand_review.sdf"}
    assert not (tmp_path / "site_1_ligand_refined.sdf").exists()
    assert "graphs differ" in record["warning"]
    assert "review required" in report_steps({"hiqbind_ligands": [record]})[0]["label"]


def test_native_ligand_check_and_typed_outputs_offline(tmp_path, monkeypatch):
    from mn_molecular_design_studio.engine.workflow_engine.core import jobs

    pytest.importorskip("rdkit")
    monkeypatch.setattr(jobs, "runs_root", lambda: tmp_path / "runs")
    source = tmp_path / "source.pdb"
    source.write_text(PDB.replace(" T3 X", "LIG X").replace("END\n",
        "HETATM    6  O1  LIG X 500      15.425   2.000   3.000  1.00 20.00           O\nEND\n"))
    key = "LIG|X|500|_"
    preview = ligand_tools.inspect_preparation_ligand(source.read_bytes(), key, "CO")
    assert preview["identity"] == 0 and "warning" not in preview
    settings = params(ligands=[key])
    settings["modelling_options"]["ligand_references"] = {key: "CO"}
    run_dir = ligand_tools.run_ligand_complex_prepare(source, **settings)
    result = json.loads((run_dir / "result.json").read_text())
    assert result["success"], result.get("error")
    artifacts = {row["name"]: row for row in result["outputs"]["artifacts"]}
    assert artifacts["ligand_1_refined"]["type"] == "ligand_coordinates/sdf/v1"
    assert (run_dir / artifacts["review_complex"]["path"]).read_bytes() == source.read_bytes()
    assert not result["downstream_artifacts"] and "prepared_target" not in artifacts
    for name in ("ligand_1_refined", "ligand_1_reference", "ligand_1_raw"):
        assert (run_dir / artifacts[name]["path"]).is_file()


def test_combined_job_passes_explicit_sites_and_confirmed_gap_to_native_cleaning(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ligand_tools._studio_ligand_runtime_root()))
    monkeypatch.setenv("MN_LIGAND_RUN_DIR", str(tmp_path / "runs"))
    from mn_ligand.workflows import protein_preparation

    class Captured(Exception):
        pass

    def capture(import_id, **kwargs):
        assert not kwargs["map_modified_residues"] and kwargs["confirmed_gaps_only"]
        assert kwargs["noncanonical_replacements"] == [
            {"key": CAS, "target": "CYS"}, {"key": "CAS|X|435|_", "target": "CYS"}]
        gap, = kwargs["internal_gap_definitions"]
        assert gap["sequence"] == "G" and gap["confirmed"]
        raise Captured

    monkeypatch.setattr(protein_preparation, "run_protein_cleaning_job", capture)
    source, settings = tmp_path / "source.pdb", tmp_path / "settings.json"
    source.write_text(PDB.replace("414A", "415 "))
    plan = params(atoms=["HIS|X|413|_"], modified=[CAS, "CAS|X|435|_"])
    plan["modelling_options"]["gaps"] = [{"chain": "X", "left_resseq": 413, "right_resseq": 415,
                                          "sequence": "G", "confirmed": True}]
    settings.write_text(json.dumps(plan))
    with pytest.raises(Captured):
        runner.run(source, tmp_path / "out", settings)


def test_sidechain_findings_match_the_viewer_and_exclude_glycine_and_oxt():
    from mn_molecular_design_studio.preparation_findings import missing_protein_atoms
    from mn_molecular_design_studio.structure_health import inspect_structure

    backbone = ["N", "CA", "C", "O"]
    assert missing_protein_atoms("GLY", backbone) == []
    assert missing_protein_atoms("ALA", [*backbone, "CB"]) == []
    assert missing_protein_atoms("CAS", backbone) == []
    leucine = "\n".join(f"ATOM  {i:5d} {name:>4} LEU A 154       {i}.000   2.000   3.000  1.00 20.00           C"
                        for i, name in enumerate([*backbone, "CB"], 1)).encode()
    report = inspect_structure(leucine, "subset.pdb")
    assert report["marks"]["A", 154, ""] == "incomplete"
    assert report["findings"]["sidechain"] == ["A · LEU 154 lacks CD1, CD2, CG"]
    assert ligand_tools.inspect_preparation_findings(leucine)["atoms"] == {"LEU|A|154|_": ["CD1", "CD2", "CG"]}


def test_gap_merge_never_completes_an_unchecked_residue(monkeypatch):
    monkeypatch.syspath_prepend(str(ligand_tools._studio_ligand_runtime_root()))
    from mn_ligand.workflows.protein_preparation import _merge_modeled_chain

    first, last = PDB.splitlines()[:2]
    last = last.replace("414A", "415 ")
    source = "\n".join((first, last, PDB.splitlines()[-2], "END"))
    model = "\n".join((first.replace("1.000", "8.000"), first.replace(" N  ", " CA "),
                       first.replace("413", "414"), last))
    output, _ = _merge_modeled_chain(source, model, chain="X", gaps_only=True)
    records = [line for line in output.splitlines() if line.startswith("ATOM")]
    assert [int(line[22:26]) for line in records] == [413, 414, 415]
    assert records[0] == first
    assert "T3 X 500" in output


def test_open_gap_uses_temporary_chains_only_for_disconnected_flanks(monkeypatch):
    monkeypatch.syspath_prepend(str(ligand_tools._studio_ligand_runtime_root()))
    from mn_ligand.workflows.protein_preparation import _cleaning_fragments, _restore_fragment_ids

    left = PDB.splitlines()[0].replace(" N  ", " C  ")
    right = PDB.splitlines()[1].replace("414A", "416 ")
    ligand = PDB.splitlines()[-2]
    data = "\n".join((left, right, ligand, "END", ""))
    disconnected, mapping = _cleaning_fragments(data)
    assert list(mapping.values()) == [{"chain": "X", "start": 416}]
    assert ligand in disconnected and "HIS X 416" not in disconnected
    assert _restore_fragment_ids(disconnected, mapping) == data
    # Numbering alone and abnormal geometry alone are both insufficient.
    assert not _cleaning_fragments(data.replace("4.000", "2.300"))[1]
    assert not _cleaning_fragments(data.replace("416 ", "414 "))[1]


def test_group_control_and_run_order_follow_the_checked_plan():
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio.dataset_repairs_ui import _plan

    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.dataset_repairs_ui import render_repairs
from mn_molecular_design_studio.structure_health import inspect_structure
data = {PDB.encode()!r}
st.session_state["plan"] = render_repairs(data, inspect_structure(data, "x.pdb"), "test")
""", default_timeout=20).run()
    assert not app.exception
    next(box for box in app.checkbox if "CAS 434" in box.label).check().run()
    next(b for b in app.button if b.label == "Select all sites").click().run()
    settings, ready, _ = app.session_state["plan"]
    assert ready and settings["modelling_options"]["findings"] == {
        "atoms": ["HIS|X|413|_", HIS], "modified": [CAS]}
    assert any("MODELLER replacements → PDBFixer → OpenMM → Check geometry" in md.value for md in app.markdown)
    next(box for box in app.checkbox if "OpenMM" in box.label).uncheck().run()
    assert any("PDBFixer → Check geometry" in md.value for md in app.markdown)
    next(b for b in app.button if b.label == "Clear sites").click().run()
    assert app.session_state["plan"][0]["modelling_options"]["findings"] == {"modified": [CAS]}
    assert _plan({"modified": [CAS], "atoms": [HIS], "ligands": ["T3|X|500|_"]}, [{}], True) == (
        "Apply trim → MODELLER replacements → MODELLER gaps → PDBFixer → OpenMM → Check geometry → HiQBind")


def test_openmm_pose_choices_do_not_request_hiqbind_or_fall_back(monkeypatch):
    monkeypatch.syspath_prepend(str(ligand_tools._studio_ligand_runtime_root()))
    from mn_ligand.ligandx.services.structure.processor import _refinement_ligands

    one, two = "T3|A|501|_", "T3|A|501|B"
    available = {"ligands": {one: {"ccd": "T3"}, two: {"ccd": "T3"}}}
    poses = {i: {"name": "T3", "chain": "A", "residue_number": 501, "insertion_code": code,
                 "sdf_data": str(i), "has_valid_3d_coords": True} for i, code in enumerate(["", "B"])}
    assert _refinement_ligands(poses, None) == [poses[0]]
    for keys, indexes in [([], []), ([two], [1]), ([two, one], [1, 0])]:
        options = parse_preparation_options({"modelling_options": {"openmm_ligands": keys}})
        validate_selection(options, available)
        assert _refinement_ligands(poses, options["openmm_ligands"]) == [poses[i] for i in indexes]
    for invalid in [True, [one, one], [CAS], [one, None]]:
        with pytest.raises(ValueError):
            validate_selection(parse_preparation_options({"modelling_options": {"openmm_ligands": invalid}}), available)
    with pytest.raises(ValueError, match="OpenMM"):
        parse_preparation_options({"modelling_options": {"openmm_ligands": [two]}, "refine_rebuilt_positions": False})
    poses[1]["has_valid_3d_coords"] = False
    with pytest.raises(ValueError, match="original pose"):
        _refinement_ligands(poses, [one, two])


def test_openmm_selection_ui_sends_exact_pose_list():
    from streamlit.testing.v1 import AppTest

    data = PDB.replace("END", PDB.splitlines()[-2].replace("X 500", "X 501") + "\nEND")
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.dataset_repairs_ui import render_repairs
st.session_state["plan"] = render_repairs({data.encode()!r}, {{}}, "test")
""", default_timeout=20).run()
    next(b for b in app.button if b.label == "Select all sites").click().run()
    assert not app.exception
    a, b = "T3|X|500|_", "T3|X|501|_"
    for subset in ([a], [b], [a, b], []):
        app.multiselect[0].set_value(subset).run()
        settings, ready, _ = app.session_state["plan"]
        options = settings["modelling_options"]
        assert ready and options["openmm_ligands"] == subset and "ligands" not in options["findings"]
    next(box for box in app.checkbox if "OpenMM" in box.label).uncheck().run()
    assert "openmm_ligands" not in app.session_state["plan"][0]["modelling_options"]
