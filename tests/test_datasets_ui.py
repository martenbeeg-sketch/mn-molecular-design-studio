import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import datasets, molecule_imports, workspace
from mn_molecular_design_studio.dataset_structure_input import options
from mn_molecular_design_studio.datasets_ui import dataset_tree
from dataset_wizard import destination, identify, paste
from test_database_browser import USER, database
from test_database_workspace import _app, _library, _saved_selector, _select_rows


def test_visible_import_requires_no_project_and_preserves_chemical_identity(database, monkeypatch):
    app = _app(database, monkeypatch, inputs=True)
    assert not app.exception
    assert app.title[0].value == "Datasets"
    paste(app, "CCO ethanol\nCCO duplicate")
    next(item for item in app.checkbox if item.label.startswith("I reviewed the report")).set_value(True).run()
    destination(app, "General screening compounds")
    assert app.selectbox(key="molecular-import-project").value == ""
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception
    group = database.groups(USER)[0]
    assert group["project_id"] == "" and group["molecule_count"] == 1
    assert datasets.is_input_dataset(group)
    assert app.session_state["datasets-selected"] == group["id"]
    assert database.list_molecules(USER)["items"][0]["metadata"]["dataset_input"] is True


def test_project_shortcut_prefills_reference_without_owning_new_dataset(database, monkeypatch):
    project = workspace.create_project("Docking project", owner_id=USER["id"])
    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda user: [project["id"]])
    app = _app(database, monkeypatch, inputs=True, state={"datasets-project": project["id"]}, projects=[project])
    paste(app, ">Target\nACDEFGHIKLMNPQRSTVWY", "Paste sequences")
    destination(app, "Reusable inputs")
    assert app.selectbox(key="molecular-import-project").value == project["id"]
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception
    group = database.groups(USER)[0]
    assert group["project_id"] == ""
    assert datasets.project_references(group) == [project["id"]]


def test_dataset_member_selection_reuses_original_ids_and_links_to_results(database, monkeypatch):
    saved = _library(database)
    app = _app(database, monkeypatch, inputs=True)
    _select_rows(app, "datasets-members-", [1])
    assert app.session_state["datasets-page-selection"]["ids"]
    assert not app.button(key="data-browser-selection-actions").disabled
    app.button(key="datasets-member-results").click().run()
    assert not app.exception
    assert app.session_state["page"] == "Data Browser"
    assert app.session_state["molecular-preselect-group"] == saved["group_id"]
    assert app.session_state["molecular-preselect-molecule"] in saved["molecule_ids"]
    assert database.groups(USER)[0]["molecule_count"] == 2


def test_reference_editor_and_project_filter_keep_one_dataset(database, monkeypatch):
    first, second = [workspace.create_project(name, owner_id=USER["id"]) for name in ("Docking", "Cofolding")]
    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda user: [first["id"], second["id"]])
    saved = _library(database)
    app = _app(database, monkeypatch, inputs=True, projects=[first, second])
    app.button(key="datasets-project-references").click().run()
    key = next(item.key for item in app.multiselect if item.key.startswith("datasets-project-links-"))
    app.multiselect(key=key).set_value([first["id"], second["id"]]).run()
    app.button(key="datasets-save-project-links").click().run()
    assert not app.exception
    app.selectbox(key="datasets-project").set_value(second["id"]).run()
    assert not app.exception
    assert app.session_state["datasets-selected"] == saved["group_id"]
    assert database.group(saved["group_id"], USER)["project_id"] == ""
    with database.connection() as connection:
        assert connection.execute("SELECT count(*) FROM molecules").fetchone()[0] == 2


def test_project_tree_uses_project_identity_not_identical_display_names():
    group = {"id": "dataset", "name": "Compounds", "molecule_count": 1000,
        "category": "Small-molecule libraries", "project_references": ["first", "second"]}
    nodes, choices = dataset_tree([group], by_project=True, projects=[
        {"id": "first", "name": "Research"}, {"id": "second", "name": "Research"}])
    assert len(nodes) == 2 and nodes[0]["id"] != nodes[1]["id"]
    assert len(choices) == 2 and set(choices.values()) == {"dataset"}


def test_pdb_browser_opens_exact_coordinate_entry_across_imports_and_historical_inputs(database, monkeypatch):
    from test_molecular_database_policy import _pdb_acd, _pdb_acd_efg_complex

    data = ("HEADER    REFERENCE PROTEIN".ljust(62) + "1MEL\n" + _pdb_acd()).encode()
    original, = molecule_imports.parse_structure(data, "original.pdb")
    assert original["files"][0]["pdb_id"] == "1MEL"
    imported = database.import_records(USER, [original], name="Protein Library")
    project = workspace.create_project("Reference analysis", owner_id=USER["id"])
    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda user: [project["id"]])
    historical, = molecule_imports.parse_structure(data + b"\n", "prepared.pdb")
    historical["files"][0].update(label="Prepared receptor", input_role="target")
    shared_member, = molecule_imports.parse_structure(data.replace(b"1MEL", b"2GHI"), "other-accession.pdb")
    historical["files"].append({**shared_member["files"][0], "label": "2GHI receptor", "input_role": "target"})
    other_complex, = molecule_imports.parse_structure(
        ("HEADER    REFERENCE COMPLEX".ljust(62) + "2GHI\n" + _pdb_acd_efg_complex()).encode(), "other-complex.pdb")
    other_complex["files"][0].update(label="2GHI complex", input_role="target")
    recovered = database.import_records(USER, [historical, other_complex], name="Tool inputs", project_id=project["id"],
        import_method="tool_inputs", origin={"type": "job", "collection_kind": "inputs"})
    dispatched = set()

    def select_prepared(nodes, **kwargs):
        pdb = next(node for node in nodes if node["label"] == "1MEL")
        assert [node["label"] for node in pdb["children"]] == ["1MEL · original", "1MEL · prepared"]
        if not dispatched:
            dispatched.add(True)
            return {"token": "select-prepared", "selectedId": pdb["children"][1]["id"]}
        assert kwargs["selected_id"] == pdb["children"][1]["id"]

    monkeypatch.setattr("mn_molecular_design_studio.datasets_ui.render_tree", select_prepared)
    app = _app(database, monkeypatch, inputs=True, projects=[project], state={"datasets-folder-order": "PDB ID"})
    assert not app.exception
    assert app.session_state["datasets-selected"] == recovered["group_id"]
    table = next(frame for frame in app.dataframe if "datasets-members-" in frame.proto.id)
    assert table.value["PDB ID"].tolist() == ["1MEL"]
    assert table.value["Structures"].tolist() == [1]
    assert not any(box.label == "Saved structure" for box in app.selectbox)
    assert any("Prepared receptor" in item.value for item in app.caption)
    group_view = datasets.DatasetView(database, recovered["group_id"])
    expected, = [item for record in group_view.list_molecules(USER)["items"] for item in record["structures"]
                if item["context"].get("pdb_id") == "1MEL"]
    assert any(button.proto.id.endswith(expected["id"]) for button in app.get("download_button"))
    assert all(row["label"].startswith("1MEL ·") for row in options(database, USER, search="1mel"))
    assert len(options(database, USER, search="1mel")) == 2
    assert imported["group_id"] != recovered["group_id"]


def test_data_browser_has_a_visible_handoff_instead_of_a_competing_input_importer(database, monkeypatch):
    app = _app(database, monkeypatch)
    assert not app.exception
    assert not any(button.key == "data-browser-import" for button in app.button)
    app.button(key="data-browser-open-datasets").click().run()
    assert not app.exception
    assert app.session_state["page"] == "Datasets"


def test_selected_input_export_does_not_offer_scientific_ranking(database):
    saved = _library(database)
    entries = [{"id": molecule_id, "result": {"molecule_id": molecule_id}} for molecule_id in saved["molecule_ids"]]
    app = AppTest.from_string("from pathlib import Path\n"
        "from mn_molecular_design_studio.data_browser import ReadOnlyLibrary\n"
        "from mn_molecular_design_studio.datasets import DatasetView\n"
        "from mn_molecular_design_studio.database_actions_ui import render_selection_actions\n"
        f"view=DatasetView(ReadOnlyLibrary(Path({str(database.root)!r})), {saved['group_id']!r})\n"
        f"render_selection_actions(view, {USER!r}, [], {entries!r})").run()
    app.button(key="data-browser-selection-actions").click().run()
    assert not app.exception
    assert not any(toggle.key == "data-browser-compare-selection" for toggle in app.toggle)
    app.button(key="data-browser-molecule-export-prepare").click().run()
    assert not app.exception and app.get("download_button")


def test_unstructured_input_members_are_paginated_not_hidden(database, monkeypatch):
    database.import_records(USER, [{"name": "Sequence " + str(position), "components": [
        {"chain": "A", "type": "protein", "sequence": "A" * (position + 4)}]} for position in range(121)],
        name="Reusable sequences", origin=datasets.input_origin(USER))
    app = _app(database, monkeypatch, inputs=True)
    assert not app.exception
    table = next(frame for frame in app.dataframe if "datasets-members-" in frame.proto.id)
    assert len(table.value) == 100 and not table.value["Structures"].any()
    key = next(item.key for item in app.number_input if item.key.startswith("datasets-member-page-"))
    app.number_input(key=key).set_value(2).run()
    assert not app.exception
    assert len(next(frame for frame in app.dataframe if "datasets-members-" in frame.proto.id).value) == 21


def test_input_chemistry_and_sequence_previews_are_visible_without_calculations(database, monkeypatch):
    _library(database)
    app = _app(database, monkeypatch, inputs=True)
    assert not app.exception
    assert app.image
    assert any(code.value in {"CCO", "CO"} for code in app.code)
    sequence = "ACDEFGHIKLMNPQRSTVWY"
    imported = database.import_records(USER, [{"name": "Reference sequence", "components": [
        {"chain": "A", "type": "protein", "sequence": sequence}]}], name="Sequence inputs", origin=datasets.input_origin(USER))
    app = _app(database, monkeypatch, inputs=True, state={"datasets-open-group": imported["group_id"]})
    assert not app.exception
    assert any(code.value == sequence for code in app.code)


def test_saved_reference_structure_is_rendered_as_cartoon_without_result_scores(database, monkeypatch):
    from test_molecular_database_policy import _pdb_acd
    from mn_molecular_design_studio.engine.workflow_engine.app.components import molstar_viewer
    imported = database.import_records(USER, [{"name": "Reference structure", "components": [
        {"chain": "A", "type": "protein", "sequence": "ACD"}]}], name="Input structures", origin=datasets.input_origin(USER))
    structure = database.attach_structure(imported["group_id"], imported["molecule_ids"][0], {
        "name": "reference.pdb", "content": _pdb_acd().encode()})
    rendered = []
    monkeypatch.setattr(molstar_viewer, "molstar_custom_component", lambda visualizations, **kwargs: rendered.extend(visualizations))
    app = _app(database, monkeypatch, inputs=True, state={"datasets-open-group": imported["group_id"]})
    assert not app.exception
    assert not any(item.label == "Saved structure" for item in app.selectbox)
    assert any(button.proto.id.endswith(structure) for button in app.get("download_button"))
    assert len(rendered) == 1 and rendered[0].representation_type == "cartoon"
    assert app.get("download_button")
    assert not any("Original result scores" in item.value for item in app.markdown)


def test_dataset_ligand_analysis_actions_open_the_exact_structure_and_run(database, monkeypatch):
    from test_molecular_database_policy import _pdb_acd_with_generic_ligand

    record, = molecule_imports.parse_structure(_pdb_acd_with_generic_ligand().encode(), "bound.pdb")
    imported = database.import_records(USER, [record], name="Bound reference", origin=datasets.input_origin(USER))
    group_id = imported["group_id"]
    molecule_id = imported["molecule_ids"][0]
    structure_id = database.list_molecules(USER, molecule_ids=[molecule_id])["items"][0]["structures"][0]["id"]
    other_analysis = database.add_observation(group_id, molecule_id, "native_ligand_interactions", "other-run", {},
        context={"source_group_id": group_id, "representation_id": "other-structure", "task_group": "analysis"})
    analysis = database.add_observation(group_id, molecule_id, "native_ligand_interactions", "saved-run", {},
        context={"source_group_id": group_id, "representation_id": structure_id, "task_group": "analysis"})

    app = _app(database, monkeypatch, inputs=True, state={"datasets-open-group": group_id})
    assert not app.exception
    assert all(button.key != "dataset-ligand-results-" + other_analysis for button in app.button)
    app.button(key="dataset-ligand-results-" + analysis).click().run()
    assert not app.exception
    assert app.button(key=f"dataset-{analysis}-run").label == "Open analysis run"
    from mn_molecular_design_studio.saved_ligand_interactions_ui import saved_interaction_links

    links = saved_interaction_links(database, USER, group_id, molecule_id, structure_id)
    assert [link["reference"] for link in links] == ["analysis/saved-run"]
    app.button(key="dataset-ligand-analysis-" + structure_id).click().run()
    assert not app.exception
    assert app.session_state["complex-analysis-open"] == {
        "kind": "database", "molecule_id": molecule_id, "evaluation_id": "",
        "structure_id": structure_id, "exact_model": True,
    }


def test_input_ligand_preview_excludes_docked_poses(database, monkeypatch):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from mn_molecular_design_studio import data_browser_ui
    from mn_molecular_design_studio.engine.workflow_engine.app.components import molstar_viewer
    molecule = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(molecule, randomSeed=7)
    imported = _library(database)
    database.attach_structure(imported["group_id"], imported["molecule_ids"][0], {
        "name": "reference.pdb", "content": Chem.MolToPDBBlock(molecule).encode()},
        context={"database_structure_policy": "best_docking_pose"})
    reference = database.attach_structure(imported["group_id"], imported["molecule_ids"][0], {
        "name": "reference.pdb", "content": Chem.MolToPDBBlock(molecule).encode(), "label": "Imported ligand"})
    rendered = []
    monkeypatch.setattr(molstar_viewer, "molstar_custom_component", lambda visualizations, **kwargs: rendered.extend(visualizations))
    monkeypatch.setattr(data_browser_ui, "saved_receptor_file", lambda *args: (_ for _ in ()).throw(
        AssertionError("Input previews must not hydrate calculation contexts")))
    app = _app(database, monkeypatch, inputs=True, state={"datasets-focus-molecule": imported["molecule_ids"][0]})
    assert not app.exception
    assert len(rendered) == 1 and rendered[0].representation_type == "ball-and-stick"
    assert any("Imported ligand" in item.value for item in app.caption)
    assert any(button.proto.id.endswith(reference) for button in app.get("download_button"))


def test_pose_analysis_accepts_saved_result_dataset_members(database, monkeypatch):
    from mn_molecular_design_studio import auth
    from mn_molecular_design_studio.database_selections import freeze_ligand_selection
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import read_candidates
    from test_molecular_database_policy import _pdb_acd_with_generic_ligand

    record, = molecule_imports.parse_structure(_pdb_acd_with_generic_ligand().encode(), "saved-complex.pdb")
    next(c for c in record["components"] if c["type"] == "small_molecule")["smiles"] = "CC"
    original = database.import_records(USER, [record], name="Run results")
    group = datasets.create_dataset(database, USER, "Saved result selection",
                                    molecule_ids=original["molecule_ids"], from_results=True)
    view = datasets.DatasetView(database, group["id"])
    monkeypatch.setattr(auth, "require_project_access", lambda user, project: None)
    project = workspace.create_project("Ligand pose analysis", owner_id=USER["id"])
    source = freeze_ligand_selection(view, USER, original["molecule_ids"], project["id"])
    assert source.is_relative_to(database.root.parent / "results")
    candidate, = read_candidates(source)
    assert candidate["raw_metadata"]["ligand_smiles"] == "CC"
    assert candidate["raw_metadata"]["saved_pose"]["group_id"] == original["group_id"]
    assert candidate["complex_pdb"]


def test_protein_import_is_registered_and_automatic_reference_groups_are_hidden(database, monkeypatch):
    from test_molecular_database_policy import _pdb_acd

    automatic = database.create_group(USER, "Automatic Protein Library", import_method="tool_inputs",
        origin={"type": "job", "collection_kind": "reference"})
    monkeypatch.setattr("mn_molecular_design_studio.molecule_imports.fetch_identifier",
        lambda identifier, source, *, structure_format: (identifier.lower() + ".pdb", _pdb_acd().encode()))
    app = _app(database, monkeypatch, inputs=True)
    identify(app, "1LYZ")
    destination(app, "Imported protein", inspect=True)
    assert not app.button(key="molecular-import-commit").disabled
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception
    groups = datasets.catalog(database, USER)
    assert len(groups) == 1 and groups[0]["name"] == "Imported protein"
    assert database.group(automatic, USER)["name"] == "Automatic Protein Library"
    from mn_molecular_design_studio.target_editor import saved_protein_structure_options
    assert len(saved_protein_structure_options(database, USER)) == 1


def test_structure_picker_uses_registered_inputs_and_keeps_the_original_bytes(database, monkeypatch, tmp_path):
    from mn_molecular_design_studio import dataset_structure_input, molecule_imports
    from test_molecular_database_policy import _pdb_acd

    content = _pdb_acd().encode()
    database.import_records(USER, molecule_imports.parse_structure(content, "intermediate.pdb"),
                            name="Unregistered output", import_method="tool_output", origin={"type": "job"})
    example = tmp_path / "public-example.pdb"
    example.write_bytes(content)
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    monkeypatch.setattr(dataset_structure_input, "MolecularDatabase", lambda: database)
    app = AppTest.from_string(
        "import streamlit as st\n"
        "from mn_molecular_design_studio.dataset_structure_input import register_example, select_dataset_files\n"
        f"st.session_state['_molecular_database_user'] = {USER!r}\n"
        f"if st.button('Load example'): register_example({str(example)!r}, {USER['id']!r})\n"
        "selection = select_dataset_files('Coordinates', key='coordinates')\n"
        "if selection: st.session_state['input_bytes'] = selection.getvalue()\n"
    ).run()
    assert not app.exception and not app.get("file_uploader")
    for _ in range(2):
        app.button[0].click().run()
        assert not app.exception
    options = dataset_structure_input.options(database, USER)
    assert len(options) == 1
    assert options[0]["name"] == "public-example.pdb"
    from test_pipeline_saved_inputs import _open, _pick, _use
    _open(app, "coordinates")
    assert len(app.dataframe[0].value) == 1
    assert "input_bytes" not in app.session_state
    _pick(app, "coordinates")
    _use(app, "coordinates")
    assert not app.exception and app.session_state["input_bytes"] == content
    assert "page" not in app.session_state


def test_pdb_import_opens_preparation_for_the_selected_chain(database, monkeypatch):
    from mn_molecular_design_studio import molecule_imports
    from test_molecular_database_policy import _pdb_efg_acd_complex

    annotations = "REMARK 465     ALA A     4\nREMARK 465     CYS B     4\n"
    monkeypatch.setattr(molecule_imports, "fetch_identifier",
                        lambda *args, **kwargs: ("example.pdb", (annotations + _pdb_efg_acd_complex()).encode()))
    app = _app(database, monkeypatch, inputs=True)
    identify(app, "1LYZ")
    chains = next(item for item in app.multiselect if item.label == "Chains and ligands to keep")
    assert set(chains.value) == {"A", "B"}
    chains.set_value(["A"]).run()
    report = next(frame.value for frame in app.dataframe if "Finding" in frame.value.columns)
    assert report.to_dict("records") == [{"Chain": "A", "Residues": "4", "Location": "After observed region",
                                           "Finding": "Unobserved"}]
    assert not database.groups(USER)
    destination(app, "Import and prepare fixture", inspect=True)
    app.button(key="molecular-import-prepare").click().run()
    assert not app.exception and not app.error
    assert any(slider.label == "Chain A residue range" for slider in app.slider)
    assert not any(slider.label == "Chain B residue range" for slider in app.slider)
    assert any("Unobserved" in item.value and "4" in item.value for item in app.markdown)
    request = app.session_state["datasets-prepare-request"]
    record, = datasets.DatasetView(database, request["group_id"]).list_molecules(USER)["items"]
    structure, = record["structures"]
    assert structure["context"]["preparation_history"]["steps"][0]["details"]["chains"] == ["A"]


@pytest.mark.parametrize("separate_ranges, expected_sequence, expected_ranges", [
    ("", "CD", [2, 3]),
    ("1, 3", "AD", [[1, 1], [3, 3]]),
])
def test_preparation_saves_a_separate_trim_with_original_residue_numbers(
        database, separate_ranges, expected_sequence, expected_ranges):
    import json
    from pathlib import Path

    from mn_molecular_design_studio import molecule_imports
    from test_molecular_database_policy import _pdb_acd

    water = "HETATM   30  O   HOH A 230       8.000   8.000   8.000  1.00 20.00           O  "
    ligand = "HETATM   31  C1  LIG B 300       9.000   9.000   9.000  1.00 20.00           C  "
    content = (_pdb_acd().split("END")[0] + water + "\n" + ligand + "\nEND\n").encode()
    imported = database.import_records(USER, datasets.input_records(molecule_imports.parse_structure(content, "target.pdb")),
                                       name="Target inputs", origin=datasets.input_origin(USER))
    group_id = imported["group_id"]
    app = AppTest.from_string(
        "import streamlit as st\n"
        "from pathlib import Path\n"
        "from mn_molecular_design_studio.data_browser import ReadOnlyLibrary\n"
        "from mn_molecular_design_studio.datasets import DatasetView\n"
        "from mn_molecular_design_studio.dataset_preparation_ui import render_preparation\n"
        f"user = {USER!r}\n"
        f"view = DatasetView(ReadOnlyLibrary(Path({str(database.root)!r})), {group_id!r})\n"
        f"record = view.list_molecules(user, molecule_ids={imported['molecule_ids']!r}, limit=1)['items'][0]\n"
        "def capture(schema, workflow, parameters, project, settings, label):\n"
        "    st.session_state['queued'] = parameters\n"
        "    return {'job':{'run_id':'previewed-trim'}}\n"
        "render_preparation(view, user, record, projects=[{'id':'p1','name':'Project'}], preferred_projects=['p1'], submit=capture)\n"
    ).run()
    assert not app.exception
    assert app.slider[0].proto.max == 3
    assert len(app.slider) == 1
    app.slider[0].set_value((2, 3)).run()
    if separate_ranges:
        next(item for item in app.text_input if item.label == "Chain A ranges").set_value(separate_ranges).run()
    next(item for item in app.checkbox if item.label == "Remove waters").set_value(False).run()
    assert next(item for item in app.button if item.label == "Run preparation").disabled
    next(item for item in app.checkbox if " · add " in item.label).check().run()
    next(item for item in app.checkbox if item.label == "Refine rebuilt atoms with OpenMM").set_value(False).run()
    next(item for item in app.button if item.label == "Run preparation").click().run()
    assert not app.exception and not app.error
    queued = app.session_state["queued"]
    assert queued["repair"] and queued["refine_rebuilt_positions"] is False
    pending = Path(queued["source_pdb"]).read_text()
    assert ("ALA A   1" in pending) == ("A" in expected_sequence)
    assert ("CYS A   2" in pending) == ("C" in expected_sequence)
    assert "HOH A 230" in pending
    history = json.loads(queued["input_preparation_history_text"])
    assert history["steps"][0]["details"]["ranges"]["A"] == expected_ranges
    assert len(datasets.DatasetView(database, group_id).list_molecules(USER)["items"]) == 1
    next(button for button in app.button if button.label == "Save prepared variant").click().run()
    assert not app.exception
    view = datasets.DatasetView(database, group_id)
    original, cropped = sorted(view.list_molecules(USER)["items"], key=lambda row: row["name"])
    source = original["structures"][0]
    prepared = cropped["structures"][0]
    assert view.structure_file(USER, source["id"]).read_bytes() == content
    assert cropped["components"][0]["sequence"] == expected_sequence
    assert prepared["context"]["derived_from_structure_id"] == source["id"]
    assert prepared["context"]["portable"] is True
    changed = view.structure_file(USER, prepared["id"]).read_text()
    assert ("ALA A   1" in changed) == ("A" in expected_sequence)
    assert ("CYS A   2" in changed) == ("C" in expected_sequence)
    assert "HOH A 230" in changed and "LIG B 300" in changed


def test_preparation_bundles_keep_each_source_accession_and_variant_name(database):
    from mn_molecular_design_studio import dataset_inventory
    from mn_molecular_design_studio.preparation_history import extend_history, portable_bundle, sha256
    from test_molecular_database_policy import _pdb_acd

    source = _pdb_acd().encode()
    records = []
    for accession in ("1ABC", "2DEF"):
        content = f"REMARK    {accession} variant\n".encode() + source
        history = extend_history(None, sha256(source), sha256(content), [
            {"label": "Trim structure", "details": {"source_pdb_id": accession}},
        ])
        records.extend(molecule_imports.parse_archive(portable_bundle(f"{accession} variant.pdb", content, history)))
    imported = database.import_records(USER, datasets.input_records(records), name="Prepared inputs",
                                       origin=datasets.input_origin(USER))
    view = datasets.DatasetView(database, imported["group_id"])
    record, = view.list_molecules(USER)["items"]
    assert {structure["label"] for structure in record["structures"]} == {"1ABC variant", "2DEF variant"}
    entries = dataset_inventory.structure_entries(database, datasets.catalog(database, USER))
    assert {(entry["accession"], entry["name"]) for entry in entries} == {
        ("1ABC", "1ABC · variant"), ("2DEF", "2DEF · variant"),
    }


def test_saved_mmcif_trim_flags_deposited_sequence_and_queues_modeller(database):
    from mn_molecular_design_studio.molecular_preparation import prepare_coordinate_subset
    from mn_molecular_design_studio.preparation_history import extend_history, sha256
    from test_molecular_database_policy import _pdb_acd

    source = b"\n".join(line for line in _pdb_acd().encode().splitlines() if b"CYS A   2" not in line) + b"\n"
    trim = prepare_coordinate_subset(source, "source.pdb", {"A": (1, 3)}, output_format="cif")
    original = trim + b"""\nloop_
_pdbx_unobs_or_zero_occ_residues.id
_pdbx_unobs_or_zero_occ_residues.auth_asym_id
_pdbx_unobs_or_zero_occ_residues.auth_seq_id
_pdbx_unobs_or_zero_occ_residues.PDB_ins_code
_pdbx_unobs_or_zero_occ_residues.PDB_model_num
_pdbx_unobs_or_zero_occ_residues.polymer_flag
_pdbx_unobs_or_zero_occ_residues.occupancy_flag
_pdbx_unobs_or_zero_occ_residues.auth_comp_id
1 A 2 . 1 Y 1 CYS
#
"""
    records = molecule_imports.parse_structure(original, "source.cif") + molecule_imports.parse_structure(trim, "trim.cif")
    records[1]["files"][0]["preparation_history"] = extend_history(None, sha256(original), sha256(trim), [
        {"label": "Trim structure", "details": {"ranges": {"A": [1, 3]}}},
    ])
    records[1]["metadata"]["expected_protein_sequences"] = {"A": "ACD"}
    imported = database.import_records(USER, datasets.input_records(records), name="Coverage inputs", origin=datasets.input_origin(USER))
    group_id = imported["group_id"]
    row, = datasets.DatasetView(database, group_id).list_molecules(USER)["items"]
    selected = next(item["id"] for item in row["structures"] if item["context"].get("preparation_history"))
    app = AppTest.from_string(
        "import streamlit as st\nfrom pathlib import Path\n"
        "from mn_molecular_design_studio.data_browser import ReadOnlyLibrary\n"
        "from mn_molecular_design_studio.datasets import DatasetView\n"
        "from mn_molecular_design_studio.dataset_preparation_ui import render_preparation\n"
        f"user = {USER!r}\n"
        f"view = DatasetView(ReadOnlyLibrary(Path({str(database.root)!r})), {group_id!r})\n"
        "def capture(schema, workflow, parameters, project, settings, label):\n"
        "    st.session_state['queued'] = parameters\n"
        "    return {'job':{'run_id':'mmcif-repair-test'}}\n"
        f"render_preparation(view, user, view.list_molecules(user)['items'][0], preferred_structure={selected!r},"
        " projects=[{'id':'p1','name':'Project'}], preferred_projects=['p1'], submit=capture)\n"
    ).run()
    assert not app.exception and not app.error
    gap_table = next(frame.value for frame in app.dataframe if "Missing sequence" in frame.value.columns)
    assert gap_table.iloc[0]["Missing sequence"] == "C"
    assert gap_table.iloc[0]["Evidence"] == "mmCIF deposition"
    assert any("2/3 sequence positions mapped" in warning.value for warning in app.warning)
    assert not any(widget.label == "Preparation operation" for widget in app.selectbox)
    next(widget for widget in app.checkbox if " · rebuild " in widget.label).check().run()
    assert not app.exception and not app.error, [message.value for message in app.error]
    assert next(widget for widget in app.text_input if widget.label == "Missing amino-acid sequence").value == "C"
    submit = next(widget for widget in app.button if widget.label == "Run preparation")
    assert submit.disabled
    next(widget for widget in app.checkbox if widget.label.startswith("I confirm")).set_value(True).run()
    next(widget for widget in app.button if widget.label == "Run preparation").click().run()
    queued = app.session_state["queued"]
    assert queued["source_pdb"].endswith(".pdb")
    assert queued["modelling_options"]["gaps"] == [
        {"chain": "A", "left_resseq": 1, "right_resseq": 3, "sequence": "C", "confirmed": True}
    ]


def test_import_records_explicit_smiles_replacement_and_original(database, monkeypatch):
    app = _app(database, monkeypatch, inputs=True)
    paste(app, "C1CC incomplete\nCCO ethanol")
    # The first issue opens directly, without clicking a table cell.
    assert next(item for item in app.text_input if item.label == "Replacement SMILES").value == "C1CC"
    correction = next(item for item in app.text_input if item.label == "Replacement SMILES")
    correction.set_value("C1CC1").run()
    next(button for button in app.button if button.label == "Apply correction").click().run()
    assert not app.exception and not app.error
    next(item for item in app.checkbox if item.label.startswith("I reviewed the report")).set_value(True).run()
    destination(app, "Corrected screening compounds")
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    with database.connection() as connection:
        import json

        rows = [json.loads(row["provenance"]) for row in connection.execute("SELECT provenance FROM molecule_sources")]
    assert any(row.get("raw_smiles") == "C1CC" and row.get("corrected_smiles") == "C1CC1" for row in rows)


def test_pubchem_component_review_is_saved_with_dataset_member(database, monkeypatch):
    from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.mn_ligand.workflows import compound_pubchem

    monkeypatch.setattr(compound_pubchem, "search_pubchem_candidates", lambda *args, **kwargs: [{
        "cid": 123, "smiles": "CCO.[Na+]", "molecular_formula": "C2H6NaO", "query": "fixture", "query_type": "name",
    }])
    app = _app(database, monkeypatch, inputs=True)
    paste(app, "C1CC fixture")
    _select_rows(app, "-review-table-", [], cells=[(0, "Original SMILES")])
    next(item for item in app.radio if item.label == "Replacement source").set_value("PubChem").run()
    next(item for item in app.button if item.label == "Search PubChem").click().run()
    next(item for item in app.selectbox if item.label == "PubChem structure").set_value(0).run()
    next(item for item in app.selectbox if item.label == "Component to import").set_value(0).run()
    next(item for item in app.button if item.label == "Accept selected structure").click().run()
    assert not app.exception and not app.error
    next(item for item in app.checkbox if item.label.startswith("I reviewed the report")).set_value(True).run()
    destination(app, "Reviewed compounds")
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    group_id = database.groups(USER)[0]["id"]
    record, = datasets.DatasetView(database, group_id).list_molecules(USER)["items"]
    source = next(item for item in record["sources"] if item.get("compound_review"))
    assert source["raw_smiles"] == "C1CC" and source["canonical_smiles"] == "CCO"
    evidence = source["compound_review"]["candidate"]
    assert evidence["cid"] == 123 and evidence["pubchem_record_smiles"] == "CCO.[Na+]"
    assert evidence["component_selection"] == "user-selected component"


def test_completed_preparation_can_be_saved_in_datasets_without_reupload(database, monkeypatch, tmp_path):
    import json

    from mn_molecular_design_studio.preparation_history import extend_history, sha256
    from test_molecular_database_policy import _pdb_acd

    prepared = tmp_path / "prepared_target.pdb"
    prepared.write_text(_pdb_acd(), encoding="utf-8")
    digest = sha256(prepared.read_bytes())
    selected_digest = sha256(b"selected residues")
    parent = extend_history(None, sha256(b"original pdb"), selected_digest, [{"label": "Trim structure"}])
    report = tmp_path / "repair_report.json"
    report.write_text(json.dumps({
        "output_sha256": {prepared.name: digest},
        "source_sha256": selected_digest,
        "input_preparation_history": parent,
        "loop_remodelling": {"enabled": True, "chain": "A", "start": 2, "end": 2},
    }), encoding="utf-8")
    app = AppTest.from_string(
        "import streamlit as st\n"
        "from pathlib import Path\n"
        "from mn_molecular_design_studio.data_browser import ReadOnlyLibrary\n"
        "from mn_molecular_design_studio.dataset_preparation_ui import render_prepared_outputs\n"
        "from mn_molecular_design_studio.datasets_ui import render_datasets\n"
        f"user = {USER!r}\n"
        "if st.session_state.get('page') == 'Datasets':\n"
        f"    render_datasets(user, [], database=ReadOnlyLibrary(Path({str(database.root)!r})))\n"
        "else:\n"
        f"    render_prepared_outputs([({{}}, Path({str(prepared)!r})), ({{}}, Path({str(report)!r}))], 'repair-1', '')\n"
    ).run()
    app.button(key="prepared-output-save-repair-1").click().run()
    assert not app.exception
    destination(app, "Repaired targets", inspect=True)
    app.button(key="molecular-import-commit").click().run()
    assert not app.exception and not app.error
    group_id = database.groups(USER)[0]["id"]
    saved = datasets.DatasetView(database, group_id).list_molecules(USER)["items"][0]
    context = saved["structures"][0]["context"]
    assert context["preparation_run_id"] == "repair-1"
    history = context["preparation_history"]
    assert history["structure_sha256"] == digest
    assert history["steps"] == [{"label": "Trim structure"}, {
        "label": "MODELLER existing-loop remodelling", "details": {"chain": "A", "start": 2, "end": 2},
    }]
    assert history["artifacts"][0]["report_sha256"] == sha256(report.read_bytes())


def test_dataset_surface_hotspots_carry_the_exact_structure_into_a_pipeline(database, monkeypatch):
    from mn_molecular_design_studio import dataset_surface_analysis, dataset_surface_ui
    from mn_molecular_design_studio.evaluations import file_digest
    from test_molecular_database_policy import _pdb_acd

    project = workspace.create_project("Surface prediction project", owner_id=USER["id"])
    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda user: [project["id"]])
    imported = database.import_records(USER, [{"name": "Reference structure", "components": [
        {"chain": "A", "type": "protein", "sequence": "ACD"}]}], name="Input structures", origin=datasets.input_origin(USER))
    group_id = imported["group_id"]
    molecule_id, = imported["molecule_ids"]
    structure_id = database.attach_structure(group_id, molecule_id, {
        "name": "reference.pdb", "content": _pdb_acd().encode()})
    digest = file_digest(database.structure_file(USER, structure_id))
    for mode in ("protein", "ligand"):
        database.add_observation(
            group_id, molecule_id, dataset_surface_analysis.NAMESPACE, f"{mode}-run", {},
            context={"representation_id": structure_id, "source_structure_digest": digest,
                     "tool": "pesto", "mode": mode, "target_chains": ["A"], "project_id": project["id"]},
        )
    scores = {
        "protein": b"chain,residue,score\nA,1,0.9\nA,2,0.1\nB,1,1.0\n",
        "ligand": b"chain,residue,score\nA,1,0.2\nA,2,0.8\n",
    }
    monkeypatch.setattr(dataset_surface_ui, "_score_bytes", lambda user, link: scores[link["mode"]])
    viewer = {}

    def render(structures, **kwargs):
        viewer["structure"] = structures[0]
        return viewer.get("click")

    monkeypatch.setattr(dataset_surface_ui, "molstar_custom_component", render)
    monkeypatch.setattr(dataset_surface_ui, "render_surface_results_links", lambda links: None)
    app = _app(database, monkeypatch, inputs=True, projects=[project], state={"datasets-open-group": group_id})
    assert not app.exception
    comparison = next(frame.value for frame in app.dataframe if "Protein interface" in frame.value.columns)
    assert comparison.loc["A1"].to_dict() == {"Protein interface": 0.9, "Ligand binding": 0.2}
    assert "B1" not in comparison.index
    assert viewer["structure"].color == "uncertainty"
    assert viewer["structure"].pdb.splitlines()[0][60:66].strip() == "90.00"

    viewer["click"] = {"residuePick": {"eventId": "click-1", "chainId": "A", "residueNumber": 1}}
    app.run()
    assert not app.exception
    assert next(item.value for item in app.multiselect if item.label == "Selected hotspots") == ["A1"]
    assert viewer["structure"].highlighted_selections == ["A1"]
    next(item for item in app.button if item.label == "Use hotspots in new pipeline").click().run()
    assert not app.exception and not app.error
    request = app.session_state["pipeline-pending-draft"]
    assert request["project_id"] == project["id"]
    target, = request["graph"]["nodes"]
    params = target["data"]["params"]
    assert params["hotspots"] == "A1" and params["target_chains"] == "A"
    assert params["target_source_structure_id"] == structure_id
    assert params["target_source_molecule_id"] == molecule_id
    assert file_digest(params["target_pdb"]) == digest


def test_imported_view_and_saved_result_selections_open_separately(database, monkeypatch):
    imported = _library(database, name="Input compounds")
    result = datasets.create_dataset(database, USER, "Ranked selection", molecule_ids=imported["molecule_ids"])
    app = _app(database, monkeypatch, inputs=True)
    assert not app.exception
    assert app.session_state["datasets-selected"] == imported["group_id"]
    assert app.segmented_control(key="datasets-view").value == "Imported data"
    app.segmented_control(key="datasets-view").set_value("Data from results").run()
    assert not app.exception
    assert _saved_selector(app).value == result["id"]
    assert sorted(app.dataframe[0].value["Name"].tolist()) == ["Ethanol", "Methanol"]
    app.segmented_control(key="datasets-view").set_value("Imported data").run()
    assert app.session_state["datasets-selected"] == imported["group_id"]
    app = _app(database, monkeypatch)
    app.segmented_control(key="data-browser-view").set_value("Saved selections").run()
    assert not app.exception
    assert _saved_selector(app).value == result["id"]
    assert sorted(app.dataframe[0].value["Name"].tolist()) == ["Ethanol", "Methanol"]


def test_single_proteins_excludes_assemblies_in_the_selected_project(database, monkeypatch):
    from test_molecular_database_policy import _pdb_acd_efg_complex
    from mn_molecular_design_studio.molecule_imports import parse_structure

    project = workspace.create_project("Assembly project", owner_id=USER["id"])
    monkeypatch.setattr("mn_molecular_design_studio.auth.accessible_project_ids", lambda user: [project["id"]])
    record, = parse_structure(_pdb_acd_efg_complex().encode(), "assembly.pdb")
    saved = database.import_records(USER, [record], name="Assembly inputs", project_id=project["id"])
    app = _app(database, monkeypatch, inputs=True, projects=[project], state={
        "datasets-project": project["id"], "datasets-molecule-type": "Protein–protein complexes",
    })
    assert not app.exception
    assert app.session_state["datasets-selected"] == saved["group_id"]
    assert app.dataframe[0].value["Type"].tolist() == ["Protein–protein complex"]

    app.selectbox(key="datasets-molecule-type").set_value("Single proteins").run()
    assert not app.dataframe and app.button(key="datasets-clear-empty-type")
    app.selectbox(key="datasets-molecule-type").set_value("All complexes").run()
    assert app.dataframe[0].value["Type"].tolist() == ["Protein–protein complex"]

    app.selectbox(key="datasets-molecule-type").set_value("With surface predictions").run()
    assert app.button(key="datasets-clear-empty-type")
    app.button(key="datasets-clear-empty-type").click().run()
    assert not app.exception
    assert app.session_state["datasets-project"] == project["id"]
    assert app.session_state["datasets-selected"] == saved["group_id"]


def test_saved_selections_keep_same_names_distinct_and_clear_old_search(database, monkeypatch):
    imported = _library(database, name="Source")
    first, second = [datasets.create_dataset(database, USER, "Student review", molecule_ids=[identifier])
                     for identifier in imported["molecule_ids"]]
    app = _app(database, monkeypatch, inputs=True)
    app.segmented_control(key="datasets-view").set_value("Data from results").run()
    selector = _saved_selector(app)
    assert len(set(selector.options)) == 2
    other = first if selector.value != first["id"] else second
    app.text_input(key="saved-selection-query").set_value("no matching entry").run()
    assert any("No molecules match your search." in caption.value for caption in app.caption)
    _saved_selector(app).select(other["id"]).run()
    assert app.text_input(key="saved-selection-query").value == ""
    assert len(app.dataframe[0].value) == 1 and not app.exception


def test_structure_version_switch_preserves_exact_source_and_labels_in_pickers(database, monkeypatch):
    from mn_molecular_design_studio import dataset_picker
    from mn_molecular_design_studio.molecular_preparation import prepare_coordinate_subset
    from mn_molecular_design_studio.preparation_history import extend_history, sha256
    from test_molecular_database_policy import _pdb_acd

    data = _pdb_acd().encode()
    original, = molecule_imports.parse_structure(data, "target.pdb")
    imported = database.import_records(USER, datasets.input_records([original]), name="Versioned inputs",
                                       origin=datasets.input_origin(USER))
    group_id = imported["group_id"]
    view = datasets.DatasetView(database, group_id)
    original, = view.list_molecules(USER)["items"]
    source = original["structures"][0]["id"]
    subset = prepare_coordinate_subset(data, "target.pdb", {"A": (2, 3)})
    trimmed, = molecule_imports.parse_structure(subset, "trim.pdb")
    history = extend_history(None, sha256(data), sha256(subset),
                             [{"label": "Trim structure", "summary": "A 2–3", "details": {"ranges": {"A": [2, 3]}}}])
    trimmed["files"][0].update(label="Prepared structure", derived_from_structure_id=source, preparation_history=history)
    database.import_records(USER, datasets.input_records([trimmed]), group_id=group_id)
    versions = {row["id"]: row for row in view.preparation_versions(USER, [source])}
    assert len(versions) == 2
    child, = set(versions) - {source}
    label = versions[child]["label"]
    assert label.startswith("Prepared · A 2–3")
    assert datasets.DatasetView(database, group_id, structure_ids=[source]).preparation_versions(USER, [source]) == []
    assert dataset_picker.options(database, USER, "", "structure")[child]["details"]["Version"] == label
    assert label in next(item["label"] for item in options(database, USER) if item["id"] == child)
    app = _app(database, monkeypatch, inputs=True, state={"datasets-open-group": group_id,
                                                         "datasets-focus-molecule": original["id"]})
    assert not app.exception
    selector = next(item for item in app.selectbox if item.label == "Structure version")
    assert selector.value == source
    selector.set_value(child).run()
    assert not app.exception and any(item.proto.id.endswith(child) for item in app.get("download_button"))
    assert any("Compare with source" in item.label for item in app.expander)
    next(item for item in app.selectbox if item.label == "Structure version").set_value(source).run()
    assert not app.exception and any(item.proto.id.endswith(source) for item in app.get("download_button"))
    assert view.structure_file(USER, source).read_bytes() == data


def test_coverage_opens_on_compound_dataset(database, monkeypatch):
    imported = _library(database, origin=datasets.input_origin(USER, []))
    app = _app(database, monkeypatch, inputs=True, state={"datasets-selected": imported["group_id"]})
    app.button(key="datasets-coverage-" + imported["group_id"]).click().run()
    assert not app.exception
    assert any("No accessible docking records" in item.value for item in app.caption)
    assert any(item.label == "With poses" and item.value == "0 / 2" for item in app.metric)
