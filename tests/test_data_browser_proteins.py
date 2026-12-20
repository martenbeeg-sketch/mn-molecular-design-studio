"""ProteinScope shares saved models without transferring scores across versions."""
from copy import deepcopy
import hashlib

from mn_molecular_design_studio.browser_home import views_for
from mn_molecular_design_studio.browser_selection import (
    coordinate_role, exact_model, model_ids, model_options, model_reference, reconcile, saved_models,
)
from mn_molecular_design_studio.data_browser import listed_results, matches_type, molecule_type
from mn_molecular_design_studio.data_browser_table import result_table
from mn_molecular_design_studio.database_browser import _attach_model_metadata
from test_data_browser import inventory
from test_data_browser_home import _app
import test_database_browser
from test_database_browser import USER, _import, _record
from test_molecular_database_policy import _pdb_efg_acd_complex

database = test_database_browser.database


def _cofold(database, user=USER):
    run = "mnligand-proteinscope-fixture"
    records = [_record(name="Example ligand", components=[{"type": "small_molecule", "chain": "L", "smiles": "CCO"}])]
    _import(database, user=user, name="Synthetic compounds", run_id="", kind="curated", method="user_uploads", records=records)
    imported = _import(database, user=user, name="Synthetic cofold", run_id=run, task="refolding", kind="evaluation", records=records)
    group, molecule = imported["group_id"], imported["molecule_ids"][0]
    for number in (1, 2):
        data = (f"REMARK    TEST {number}\n" + _pdb_efg_acd_complex()).encode()
        digest = hashlib.sha256(data).hexdigest()
        context = {"task_group": "refolding", "run_id": run, "model_id": str(number), "tool": "Boltz-2",
                   "database_structure_policy": "best_prediction", "portable_sha256": digest}
        sid = database.attach_structure(group, molecule, {"name": f"test-{number}.pdb", "content": data}, context=context)
        database.add_observation(group, molecule, "Boltz-2", run, {"confidence": 0.1 * number, "replicate": number},
            context={**context, "representation_id": sid, "structure_digest": digest,
                     "candidate": {"stage": "complex_refolding", "source_tool": "Boltz-2"}})


def test_complex_requires_distinct_chains_and_accessible_target():
    component = {"type": "protein", "chain": "B"}
    index = {"molecules": {"subject": {"components": [component]}}}
    row = {"molecule_id": "subject", "target_id": "target", "originals": [{"evaluation": {
        "binder_chains": ["B"], "target_chains": ["A"]}}]}
    assert matches_type(index, row, "single_protein")
    index["molecules"]["target"] = {"components": [{"type": "protein"}]}
    assert matches_type(index, row, "protein_complex")
    row["originals"][0]["evaluation"]["target_chains"] = ["B"]
    assert molecule_type(index, row) == "Single protein"
    index["molecules"]["subject"]["components"].append({"type": "protein", "chain": "A"})
    assert molecule_type(index, row) == "Protein complex"
    index["molecules"]["subject"]["components"].append({"type": "small_molecule"})
    assert matches_type(index, row, "protein_ligand")


def test_only_verified_legacy_predictions_are_shared(database):
    _cofold(database)
    index, _, outcomes = inventory(database)
    outcome, = [row for row in outcomes if row["activity"] == "Cofolding"]
    assert outcome["structure_count"] == 2
    assert views_for(index, outcome) == {"protein", "small"}
    assert matches_type(index, outcome, "protein_ligand")
    assert matches_type(index, outcome, "protein")
    assert matches_type(index, outcome, "small_molecule")
    for row in outcome["originals"]:
        row["has_saved_prediction"] = False
    assert views_for(index, outcome) == {"small"}


def test_verified_sources_and_duplicate_coordinate_files_keep_their_own_evaluations():
    refold = {"id": "a", "molecule_id": "m", "structure_ids": ["refold"], "source_structure_id": "source",
              "source_structure_digest": "a" * 64, "receipt": {"representation_role": "refolded_validation"},
              "evaluation_id": "e1", "observation_id": "o1", "metrics": {"confidence": 0.5}}
    files = [{"id": sid, "molecule_id": "m", "context": {"portable_sha256": digest * 64}}
             for sid, digest in [("refold", "b"), ("copy", "b"), ("source", "a")]]
    duplicate = {**refold, "id": "b", "structure_ids": ["copy"], "evaluation_id": "e2"}
    _attach_model_metadata([refold, duplicate], files)
    outcome = {"primary": refold, "originals": [refold, duplicate], "outcome_kind": "Design"}
    entry = {"id": "summary", "result": refold, "outcome": outcome}
    assert list(model_options(entry)) == ["refold", "source"]
    assert len(saved_models(outcome, distinct=False)) == 3
    state, _ = reconcile(None, "ctx", [entry], [entry])
    state["versions"]["summary"] = "source"
    chosen = exact_model(state, entry)["result"]
    assert coordinate_role(chosen) == "Generated design"
    assert not chosen["evaluation_id"] and not chosen["metrics"]
    assert refold["evaluation_id"] == "e1"
    original = {**refold, "id": "c", "structure_ids": ["source"], "evaluation_id": "e3",
                "source_structure_id": "", "receipt": {}, "metrics": {"confidence": 0.1}}
    outcome["originals"].append(original)
    assert model_options(entry)["source"]["evaluation_id"] == "e3"
    assert coordinate_role(model_options(entry)["source"]) == "Generated design"
    state, _ = reconcile(state, "ctx", [entry], [entry])
    assert not state["versions"] and state["needs_choice"]
    for unavailable in (files[:-1], [*files[:-1], {**files[-1], "molecule_id": "other"}],
                        [*files[:-1], {**files[-1], "context": {"sha256": "c" * 64}}]):
        _attach_model_metadata([refold], unavailable)
        assert model_ids(refold) == ["refold"]


def test_legacy_replica_source_requires_exact_owner_group_molecule_and_checksum():
    groups = {"g": {"origin": {"_replica_node": "owner"}}}
    refold = {"group_id": "g", "molecule_id": "m", "structure_ids": ["local-refold"],
              "source_structure_id": "original", "source_structure_digest": "a" * 64,
              "receipt": {"representation_role": "refolded_validation"}, "evaluation_id": "score"}
    local = {"id": "local-refold", "group_id": "g", "molecule_id": "m",
             "context": {"portable_sha256": "b" * 64}}
    context = {"_replica_node": "owner", "_replica_structure": "original", "portable_sha256": "a" * 64}
    source = {"id": "local-original", "group_id": "g", "molecule_id": "m", "context": context}
    result = dict(refold)
    _attach_model_metadata([result], [local, source], groups)
    assert model_ids(result) == ["local-refold", "local-original"]
    assert result["model_digests"]["local-original"] == "a" * 64
    models = saved_models({"primary": result, "originals": [result]})
    assert not models["local-original"]["evaluation_id"]
    assert models["local-refold"]["evaluation_id"] == "score"
    assert context["_replica_structure"] == "original"

    for alternatives in ([], [{**source, "group_id": "unrelated"}], [{**source, "molecule_id": "other"}],
                         [{**source, "context": {**context, "_replica_node": "other"}}],
                         [{**source, "context": {**context, "_replica_structure": "another"}}],
                         [{**source, "context": {**context, "portable_sha256": "c" * 64}}],
                         [source, {**source, "id": "duplicate"}]):
        result = dict(refold)
        _attach_model_metadata([result], [local, *alternatives], groups)
        assert model_ids(result) == ["local-refold"]
    for change in ({"source_structure_digest": ""}, {"receipt": {}}):
        result = {**refold, **change}
        _attach_model_metadata([result], [local, source], groups)
        assert model_ids(result) == ["local-refold"]


def test_switch_scope_keeps_exact_coordinates_scores_and_history(database, monkeypatch):
    _cofold(database)
    index, _, outcomes = inventory(database)
    entry, = listed_results(outcomes)
    first, second = model_options(entry)
    selected = exact_model({"versions": {entry["id"]: second}}, entry)
    row, = result_table(database, index, [selected])
    assert row["Structures"] == 2 and row["Structure ID"] == second
    assert row["Molecule type"] == "Protein–ligand complex"
    old = model_reference(entry, second)
    changed = deepcopy(entry)
    model_options(changed)[second]["observation_id"] = "replacement"
    assert old != model_reference(changed, second)
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    assert not app.exception
    control = next(e for e in app.selectbox if e.label == "Saved structure")
    assert control.value == first
    assert all("Replicate " in option for option in control.options)
    control.set_value(second).run()
    assert not app.exception
    for scope in ("small", "protein"):
        app.button(key="data-browser-open-partner").click().run()
        assert not app.exception and app.session_state["data-browser-scope"] == scope
        assert next(e for e in app.selectbox if e.label == "Saved structure").value == second
        table = next(frame.value for frame in app.dataframe if "Inspect" in frame.value.columns)
        assert app.session_state["data-browser-page-table"][1][0]["Structure ID"] == second
        assert table.iloc[0]["Model / pose"] == row["Model / pose"]
        assert table.iloc[0]["Result · confidence"] == row["Result · confidence"]
    app.button(key="data-browser-back").click().run()
    assert not app.exception and app.session_state["data-browser-scope"] == "small"
    assert next(e for e in app.selectbox if e.label == "Saved structure").value == second
    app.session_state["data-browser-model-link"] = model_reference(changed, second)
    app.run()
    assert not app.exception and not app.session_state["data-browser-page-selection"]["focused"]
    assert not any(e.label == "Saved structure" for e in app.selectbox)


def test_shared_complex_is_reachable_when_small_molecule_card_opens_screening(database, monkeypatch):
    from test_data_browser_table import entries

    _cofold(database)
    entries(database)
    app = _app(database, monkeypatch)
    assert not app.exception
    button = app.button(key="home-shared-complexes")
    assert button.label == "Protein–ligand complexes · 1"
    button.click().run()
    assert not app.exception
    assert app.session_state["data-browser-scope"] == "small"
    assert app.selectbox(key="data-browser-type").value == "protein_ligand"
    table = next(frame.value for frame in app.dataframe if "Inspect" in frame.value.columns)
    assert list(table["Molecule type"]) == ["Protein–ligand complex"]
