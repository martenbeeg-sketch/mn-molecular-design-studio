import json

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio.dataset_coverage import coverage, overview
from test_molecular_database import ADMIN, database


def test_replicates_are_distinct_slots():
    member = dict(name="Alcohol", cid="A", inputs=0)
    base = dict(engine="Vina", link="Import", attempt="first", scored=True, report=True, available=True)
    records = [dict(base, replicate=i, pose=str(i)) for i in range(3)]
    rows = overview([(member, records)])
    assert rows[0]["Poses"] == rows[0]["Scores"] == rows[0]["Analysed"] == 3
    assert rows[0]["Extra"] == 0
    records.append(dict(records[0], pose="unselected", available=False))
    records.append(dict(records[1], pose=None, attempt="second", engine="GNINA"))
    row = overview([(member, records)])[0]
    assert (row["Extra"], row["Pending"], row["Attempts"]) == (1, 1, 2)
    assert overview([(member, records)], "GNINA")[0]["Scores"] == 1
    assert overview([(member, records)], "GNINA")[0]["Poses"] == 0


def test_coverage_respects_import_and_access_boundaries(database, monkeypatch):
    imported = database.import_records(ADMIN, [{"name": "Alcohol", "components": [
        {"chain": "L", "type": "small_molecule", "smiles": "CO"}]}])
    group, molecule = imported["group_id"], imported["molecule_ids"][0]
    with database.connection() as conn:
        conn.execute("UPDATE molecule_groups SET project_id='p' WHERE id=?", (group,))
        conn.execute("INSERT INTO molecule_groups VALUES ('source','Imported',?,'p','user_uploads',?,'{}','','')",
                     (ADMIN["id"], json.dumps(dict(source_import_run_id="src", source_application="MN-Ligand"))))
        conn.execute("""INSERT INTO molecule_members SELECT 'source',molecule_id,name,components,?,added_at
                        FROM molecule_members WHERE group_id=?""", (json.dumps(dict(compound_id="A")), group))
    for i, original in enumerate(["src", "unrelated", "src"]):
        form = dict(compound_id="A", import_id=original, attempt=str(i), selection="parent")
        ctx = dict(task_group="docking", legacy_run_id=str(i), status="completed", compound_form=form,
                   row=dict(compound_id="A", replicate="1"), campaign_evidence=dict(count=1, node="other", bundle="f"*64))
        if i == 2:
            ctx["status"] = "failed"
        database.add_observation(group, molecule, "vina", "mnligand-test", {"best_score_kcal_mol": -i},
                                 context=ctx, source_key=str(i))
    allowed = [group]
    monkeypatch.setattr(database, "_visible_ids", lambda *a, **k: allowed)
    with pytest.raises(PermissionError):
        coverage(database, ADMIN, "source")
    allowed[:] = ["source"]
    assert overview(coverage(database, ADMIN, "source"))[0]["Scores"] == 0
    allowed.append(group)
    row = overview(coverage(database, ADMIN, "source"))[0]
    assert (row["Scores"], row["Pending"], row["Link"]) == (1, 1, "Import")
    with database.connection() as conn:
        conn.execute("UPDATE molecule_groups SET project_id='other' WHERE id=?", (group,))
    assert overview(coverage(database, ADMIN, "source"))[0]["Scores"] == 0


def test_coverage_view_separates_parent_records_and_filters_by_method():
    app = AppTest.from_string("""
from mn_molecular_design_studio.dataset_coverage_ui import render
base = dict(link="Import", attempt="first", scored=True, report=True, available=True, note="P and S grouped")
items = [(dict(name="Parent", cid="P", inputs=0), [dict(base, replicate=i, pose=str(i), engine="Vina")
                                                    for i in range(3)]),
         (dict(name="Salt", cid="S", inputs=0), [])]
render(items, dict(id="g",name="Example"))
""").run(timeout=12)
    assert not app.exception
    assert app.metric[1].value == "1 / 2" and "3 indexed docking poses" in app.caption[0].value
    assert "× 3 replicates = 3 poses" in app.markdown[0].value
    app.selectbox(key="coverage-g-filter").select("No linked score").run()
    assert app.dataframe[0].value["Compound"].tolist() == ["S"]
    app.selectbox(key="coverage-g-filter").select("Extra poses per replicate").run()
    assert "No compounds" in app.info[0].value
    app.button(key="coverage-g-results").click().run()
    assert app.session_state["dataset-results-request"]["group_id"] == "g"


def test_storage_checks_only_distinct_portable_files_and_counts_nested_models(tmp_path):
    import hashlib
    from mn_molecular_design_studio.dataset_coverage import storage
    data = b"MODEL 1\nENDMDL\nMODEL 2\nENDMDL\n"
    sha = hashlib.sha256(data).hexdigest()
    pose = tmp_path / "molecular_files" / sha[:2] / (sha + ".pdbqt")
    pose.parent.mkdir(parents=True)
    pose.write_bytes(data)
    local = dict(engine="Vina", file=(str(pose), "pdbqt", sha))
    remote = dict(engine="GNINA", file=("cluster-library://peer/1", "pdbqt", sha))
    items = [({}, [local, local, remote])]
    totals = storage(tmp_path, items)
    assert totals["multi"] == totals["local"] == totals["extra_models"] == totals["unverified"] == 1
    assert totals["bytes"] == len(data) and totals["after_first"] == len(data) // 2
    assert not storage(tmp_path, items, "Vina")["unverified"]
    pose.write_bytes(b"bad")
    assert storage(tmp_path, items)["unverified"] == 2
