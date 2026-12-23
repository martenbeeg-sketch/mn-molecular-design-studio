import json

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import compound_forms as forms
from mn_molecular_design_studio import scope_analysis, scope_interactions, small_molecule_scope as scope
from test_molecular_database import ADMIN, database


def test_inputs_are_attempt_specific_and_fail_closed(tmp_path):
    p = tmp_path / "attempt"
    (p / "input").mkdir(parents=True)
    t = p / "input/compounds.tsv"
    t.write_text("compound_id\tsmiles\nA\t[13CH3]O\n")
    meta = dict(source_compound_run_id="src", selection_mode="Two salts, one parent")
    (p / "input.json").write_text(json.dumps(dict(compound_artifacts=[dict(metadata=meta, run_id="sel")])))
    result = forms.attempt_forms(p)["A"]
    assert result["attempt"] == "attempt" and result["smiles"] == "[13CH3]O"
    assert result["import_id"] == "src" and result["selection"] == meta["selection_mode"]
    t.write_text(t.read_text()+"A\tCO\n")
    with pytest.raises(ValueError):
        forms.attempt_forms(p)
    t.unlink()
    t.symlink_to(p / "input.json")
    with pytest.raises(ValueError):
        forms.attempt_forms(p)


@pytest.mark.parametrize("a,b,change", [
    ("OCC", "CCO", "Equivalent SMILES"), ("C[C@H](O)F", "CC(O)F", "Stereochemistry labels changed"),
    ("[2H]OC", "OC", "Isotope labels changed"), ("CC(=O)O", "CC(=O)[O-]", "Net charge changed"),
    ("CO.[Na+]", "CO", "Fragment count changed"), ("CCC", "CCC", "Same SMILES"),
])
def test_label_differences(a, b, change):
    assert change in forms.compare(a, b)


def test_forms_keep_the_same_supplier_id_separate_and_check_source_access(database, monkeypatch):
    imported = database.import_records(ADMIN, [{"name":"C", "components":[
        {"chain":"L", "type":"small_molecule","smiles":"CO"}]}])
    group, molecule = imported["group_id"], imported["molecule_ids"][0]
    with database.connection() as conn:
        conn.execute("UPDATE molecule_groups SET project_id='p' WHERE id=?", (group,))
        conn.execute("INSERT INTO molecule_groups VALUES ('source','Imported',?,'p','user_uploads',?,'{}','','')",
                     (ADMIN["id"], json.dumps(dict(source_import_run_id="import", source_application="MN-Ligand"))))
        conn.execute("""INSERT INTO molecule_members SELECT 'source',molecule_id,name,components,?,added_at
                        FROM molecule_members WHERE group_id=?""", (json.dumps(dict(compound_id="A")), group))
    for i, smiles in enumerate(["CO", "[13CH3]O"]):
        form = dict(compound_id="A", smiles=smiles, attempt=str(i), import_id="import", selection="One parent")
        ctx = dict(task_group="docking", legacy_run_id=str(i), compound_form=form, row={"compound_id":"A","replicate":"1"},
                   structure_digest="abc")
        database.add_observation(group, molecule, "vina", "mnligand-form", {"best_score_kcal_mol":-i},
                                 context=ctx, source_key=f"test{i}")
    allowed = [group]
    monkeypatch.setattr(database, "_visible_ids", lambda *a, **kw: allowed)
    rows = list(scope.library_rows(database, ADMIN, {}))
    assert {r["identity"] for r in rows} == {("A", "CO"), ("A", "[13CH3]O")}
    assert not forms.source_member(database, ADMIN, ADMIN["id"], "p", form)
    with pytest.raises(PermissionError):
        forms.dataset_forms(database, ADMIN, "source")
    allowed.append("source")
    assert forms.source_member(database, ADMIN, ADMIN["id"], "p", form)["smiles"] == "CO"
    assert len(forms.dataset_forms(database, ADMIN, "source")) == 2
    assert not forms.source_member(database, ADMIN, ADMIN["id"], "p", dict(form, import_id="wrong"))
    newer = next(r for r in rows if r["identity"][1] != "CO")
    original = dict(newer, identity=("A", "CO"))
    check = dict(method="posebusters", ref=scope_analysis.source_digest(original, "abc"))
    _, followups = scope_interactions.additional(rows, [check], None, None)
    assert list(followups) == [scope_interactions.row_id(newer)]


def test_forms_ui_keeps_parent_and_salt_separate(monkeypatch):
    monkeypatch.setattr(forms, "dataset_forms", lambda *a: [
        dict(compound="P", smiles="CO", selection="P and S collapsed to a single parent")])
    app = AppTest.from_string("""
from mn_molecular_design_studio.compound_forms_ui import member_details
group = dict(id="g", molecule_count=2, origin=dict(source_import_run_id="original"))
member_details(None, None, group, dict(metadata=dict(compound_id="S"), components=[dict(smiles="CO.[Na+]")]))
""").run()
    assert not app.exception
    app.session_state["dataset-forms-g"] = True
    app.run()
    assert not app.exception
    assert "No separate docking input" in app.info[0].value
    assert "single parent" in app.text[0].value


def test_only_exact_pose_reports_are_used_by_filters():
    from scripts.recover_legacy_campaigns import exact_checks
    quality = dict(method="PoseBusters", matched=True, summary=dict(passed_all="False", failed_test_count="2"))
    other = dict(quality, matched=False, summary=dict(passed_all="True", failed_test_count="0"))
    contacts = dict(method="Native MD geometry", matched=True, summary=dict(success="True", contacted_residue_count="0"))
    result = scope.measures(exact_checks([quality, other, contacts]))
    assert result["PoseBusters"] == "Fail" and result["Interactions"] == 0
    assert scope.measures(exact_checks([other]))["PoseBusters"] is None
    assert scope.measures(exact_checks([quality, dict(other, matched=True)]))["PoseBusters"] is None


def test_source_and_prepared_form_are_labeled_independently(monkeypatch):
    monkeypatch.setattr(forms, "source_member", lambda *a: dict(dataset="Original", name="A", smiles="CO"))
    app = AppTest.from_string("""
from mn_molecular_design_studio.compound_forms_ui import pose_details
form = dict(smiles="[13CH3]O", attempt="first", input_sha256="1"*64)
pose_details(None, None, dict(compound_form=form, registered_smiles="CO", owner="owner", project="p"), "test")
""")
    app.session_state["test-form"] = True
    app.run()
    assert not app.exception
    assert [v.value for v in app.code] == ["CO", "[13CH3]O"]
    assert "Isotope labels changed" in app.caption[0].value


def test_scored_attempts_resolve_inputs_separately_and_ignore_unscored_tables(tmp_path):
    folders = {key: tmp_path / key for key in ("first", "retry", "unfinished")}
    for key, value in (("first", "CO"), ("retry", "[13CH3]O"), ("unfinished", None)):
        (folders[key] / "input").mkdir(parents=True)
        (folders[key] / "input/compounds.tsv").write_text(
            "compound_id\tsmiles\n" + (f"A\t{value}\n" if value else ""))
    scores = [dict(legacy_run_id=key, compound_id="A") for key in ("first", "retry")]
    inputs = forms.score_forms(folders, scores)
    assert {attempt: rows["A"]["smiles"] for attempt, rows in inputs.items()} == {
        "first": "CO", "retry": "[13CH3]O"}
    with pytest.raises(ValueError, match="no unique input"):
        forms.score_forms(folders, scores + [dict(legacy_run_id="retry", compound_id="B")])
    with pytest.raises(ValueError, match="Empty docking input"):
        forms.score_forms(folders, scores + [dict(legacy_run_id="unfinished", compound_id="A")])
