from mn_molecular_design_studio import auth, benchmark_refolds, refold_selection
from mn_molecular_design_studio.data_browser import saved_results
from mn_molecular_design_studio.database_browser import build_browser_index, subject_results
from mn_molecular_design_studio.molecular_database import MolecularDatabase


def test_refold_selection_keeps_inputs_separate_and_holds_unranked_models(tmp_path):
    structure = tmp_path / "model.cif"
    structure.write_text("data_refold\n")

    def row(candidate_id, parent, metrics, producer="job-1", path=structure):
        return {"candidate_id": candidate_id, "parents": [parent] if parent else [],
                "complex_pdb": str(path), "metrics": metrics,
                "raw_metadata": {"batch_item_id": "input-1", "input_provenance": producer, "pae_path": candidate_id + ".json"}}

    models = [
        row("lower", "first", {"ranking_score": 0.5, "iptm": 0.9}),
        row("higher", "first", {"ranking_score": 0.8, "iptm": 0.7}),
        row("missing", "first", {"ranking_score": 1.0}, path=tmp_path / "missing.cif"),
        row("only", "second", {}),
        row("unranked-1", "third", {}),
        row("unranked-2", "third", {}),
        row("other-job", "", {"native_rank": 1}, producer="job-2"),
    ]
    selected, summary = refold_selection.select_best(models)

    assert [row["candidate_id"] for row in selected] == ["higher", "only", "other-job"]
    assert selected[0]["raw_metadata"]["pae_path"] == "higher.json"
    assert selected[0]["raw_metadata"]["refold_selection"] == {"model_count": 3, "metric": "ranking_score", "value": 0.8}
    assert summary == {"input_models": 7, "selected_models": 3, "unranked_inputs": 1, "missing_structure_inputs": 0}
    assert "refold_selection" not in models[1]["raw_metadata"]


def test_choose_native_rank_join_exact_model_and_keep_unmeasured_labels(tmp_path, monkeypatch):
    user = {"id": "bae0", "role": "admin"}
    monkeypatch.setattr(auth, "list_users", lambda: [user])
    monkeypatch.setattr(auth, "require_project_access", lambda *_: None)
    monkeypatch.setattr(auth, "user_input_root", lambda _: tmp_path / "inputs")
    database = MolecularDatabase(tmp_path / "database")
    originals = []
    for design, label, sequence in [("design-1", False, "LEKLK"), ("design-2", True, "LEKAK")]:
        components = [{"type": "protein", "chain": "A", "role": "binder", "sequence": sequence},
                      {"type": "protein", "chain": "B", "role": "target", "sequence": "GAVLST"}]
        metadata = {"Source design ID": design, "Experimental binding detected": label, "benchmark_target_id": "control"}
        new = database.import_records(user, [{"name": design, "components": components, "metadata": metadata}])
        originals.append({"candidate_id": new["molecule_ids"][0],
                          "raw_metadata": {"name": design, "metadata": metadata, "components": components}})
    coordinates = tmp_path / "refold.cif"
    coordinates.write_text("data_refold\n")
    models = [
        {"candidate_id": model, "complex_pdb": str(coordinates),
         "parents": [originals[0]["candidate_id"]], "binder_chains": ["B"], "target_chains": ["A"],
         "metrics": {"ranking_score": score, "iptm": iptm}}
        for model, score, iptm in [("model-1", 0.6, 0.9), ("model-2", 0.8, 0.5)]
    ]
    sources = {"molecule_source": originals, "prediction_af3_cuda": models,
               "ipsae": [{"parents": ["model-1"], "metrics": {"ipsae_min": 0.9}},
                         {"parents": ["model-2"], "metrics": {"ipsae_min": 0.0}}],
               "rosetta_metrics": [{"parents": ["model-2"], "metrics": {"rosetta_interface_dG": -4.2}}]}
    selected, report = benchmark_refolds.summarize(sources)

    assert [row["candidate_id"] for row in selected] == ["model-2"]
    assert selected[0]["metrics"]["ipsae_min"] == 0
    assert selected[0]["metrics"]["rosetta_interface_dG"] == -4.2
    assert report["experimental_binding"].tolist() == [False, True]
    assert report["status"].tolist() == ["partial measurements", "prediction missing"]
    assert report["model_count"].tolist() == [2, 0]

    parent = tmp_path / "campaign" / "benchmark-run"
    target = {"target_source_structure_id": "reference-structure"}
    first = benchmark_refolds.publish(parent, selected, originals, target, owner_id=user["id"],
                                      project_id="control-project", database=database)
    second = benchmark_refolds.publish(parent, selected, originals, target, owner_id=user["id"],
                                       project_id="control-project", database=database)
    assert first == second and first["published"] == 1
    records = database.list_molecules(user, group_id=first["group_id"])["items"]
    assert records[0]["id"] == originals[0]["candidate_id"]
    assert records[0]["metadata"]["experimental_binding"] is False
    [structure] = records[0]["structures"]
    assert structure["context"]["portable"] is True
    assert structure["context"]["target_source_structure_id"] == "reference-structure"
    assert database.structure_file(user, structure["id"]).read_bytes() == coordinates.read_bytes()
    with database.connection() as connection:
        connection.execute("UPDATE molecule_structures SET context=json_remove(context, '$.portable', '$.portable_sha256') WHERE id=?",
                           (structure["id"],))
    assert benchmark_refolds.ensure_portable_structures(database, user, first["group_id"]) == 1
    assert benchmark_refolds.ensure_portable_structures(database, user, first["group_id"]) == 0
    index = build_browser_index(database, user, project_id="control-project", include_related=True)
    subject = {"id": "benchmark", "molecule_ids": set(index["molecules"]), "group_ids": set(index["groups"])}
    outcomes = saved_results(index, subject_results(database, index, subject))
    assert any(row["outcome_kind"] == "Cofolding" and structure["id"] in row["structure_ids"] for row in outcomes)
