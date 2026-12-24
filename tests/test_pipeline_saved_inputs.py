"""Source nodes reuse stored, authorized records instead of importing local files."""
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import ligand_compounds, dataset_picker as inputs, pipeline_saved_inputs as pipeline
from mn_molecular_design_studio.pipeline_molecule_inputs import sequence_collection
from test_database_browser import database
from test_molecular_database import A, B


def _protein(name, sequence):
    return {"name": name, "components": [{"chain": "A", "type": "protein", "sequence": sequence}]}


def _compound(name, identifier):
    return {"name": name, "components": [{"chain": "L", "type": "small_molecule", "smiles": "CCO"}],
            "metadata": {"compound_id": identifier}}


def test_membership_filtering_and_multichain_sequences(database):
    record = _protein("Two\nchains", "ACDE")
    record["components"].append({"chain": "B", "type": "protein", "sequence": "GQ"})
    database.import_records(A, [record], name="Targets")
    database.import_records(A, [_protein("Shared", "GAGA")], name="Selected", project_id="project-1")
    database.import_records(B, [_protein("Private", "KDE")], name="Hidden")
    options = inputs.options(database, A, "project-1", "protein")
    assert len(options) == 2
    selected = inputs.options(database, A, "project-1", "protein", "targets")
    assert len(selected) == 1
    assert len(inputs.options(database, A, "another-project", "protein")) == 1
    assert len(inputs.options(database, A, "project-1", "protein", "shared", list(selected))) == 2
    assert sequence_collection(inputs.sequence_text(selected.values())) == [
        {"name": "Two chains", "protein_sequences": "ACDE:GQ"}]


def test_coordinate_sources_filter_formats_and_materialize_verified_files(database, monkeypatch):
    group = database.create_group(A, "Saved structures", project_id="project-1")
    with database.connection() as connection:
        for i, fmt in enumerate(["pdb", "sdf"]):
            database._put(connection, group, {**_protein("Example", "ACDE"),
                          "files": [{"name": "source."+fmt, "content": b"coordinates"}]}, source_key=str(i))
    structures = inputs.options(database, A, "project-1", "structure")
    assert len(structures) == 1
    assert not inputs.options(database, B, "project-1", "structure")
    ligand, = inputs.options(database, A, "project-1", "structure", formats=("sdf",)).values()
    assert ligand["filename"].endswith(".sdf")
    path = database.structure_file(A, next(iter(structures)))
    monkeypatch.setattr(pipeline, "library", lambda: database)
    monkeypatch.setattr(inputs.st, "session_state", {"_molecular_database_user": A})
    assert pipeline.structure_names([path], "project-1")[str(path)] == "Example"
    assert pipeline.structure_names([path], "another-project")[str(path)] == "Saved structure"


def test_compound_memberships_remain_distinct_and_permissions_are_rechecked(database):
    pairs = []
    for name in ("First", "Second"):
        saved = database.import_records(A, [_compound(name, name), _protein("Mixed", "ACDE")], name=name)
        pairs.append((saved["group_id"], saved["molecule_ids"][0]))
    assert len(inputs.options(database, A, "project-1", "small_molecule")) == 2
    saved = database.compound_member_snapshot(A, pairs[::-1], project_id="project-1")
    compounds = ligand_compounds.load_compound_set(Path(saved["path"]))["compounds"]
    assert [row["compound_id"] for row in compounds] == ["Second", "First"]
    with pytest.raises(PermissionError):
        database.compound_member_snapshot(B, pairs, project_id="project-1")
    database.remove_from_group(A, pairs[0][0], [pairs[0][1]])
    with pytest.raises(ValueError, match="no longer"):
        database.compound_member_snapshot(A, pairs, project_id="project-1")


def _open(app, key):
    # AppTest exposes popovers as blocks, so set the tracked open state.
    app.session_state[key+"-datasets"] = True
    app.run()
    assert not app.exception


def _pick(app, key, *rows):
    from test_database_workspace import _select_rows
    app.session_state[key+"-datasets"] = True
    _select_rows(app, key+"-members-", list(rows or [0]))


def _use(app, key):
    app.button(key=key+"-use").click().run()
    assert not app.exception
    assert not app.session_state[key+"-datasets"]


def test_loose_browser_records_are_never_dataset_choices(database):
    group = database.create_group(A, "Browser results", project_id="project-1", import_method="tool_output")
    with database.connection() as connection:
        for i, record in enumerate([_protein("Loose", "ACDE"), _compound("Loose", "one")]):
            database._put(connection, group, {**record, "files": [{"name": "source.pdb",
                          "content": b"coordinates"}]}, source_key=str(i))
    for kind in ("structure", "protein", "small_molecule"):
        assert not inputs.options(database, A, "project-1", kind)


def test_individual_compound_picker_freezes_on_apply(database, monkeypatch):
    database.import_records(A, [_compound("Ethanol", "one")], name="Demo")
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph_ui import _compound_set_choice
values, snapshot = _compound_set_choice(dict(id="c", data=dict(params={{}})), {A!r}, "project-1", "test")
if snapshot and st.button("Apply"):
    st.session_state["path"] = snapshot()
""").run()
    _open(app, "test-compounds")
    assert not app.exception
    _pick(app, "test-compounds")
    assert not app.exception
    _use(app, "test-compounds")
    assert "path" not in app.session_state
    next(button for button in app.button if button.label == "Apply").click().run()
    assert not app.exception
    assert ligand_compounds.load_compound_set(Path(app.session_state["path"]))["compounds"][0]["compound_id"] == "one"


def _form(database, monkeypatch, kind, params, sources=()):
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_node_ui import render_node_form
from mn_molecular_design_studio.pipeline_graph_ui import _compound_set_choice
user = st.session_state["_molecular_database_user"] = {A!r}
kind = {kind!r}
spec = NODE_CATALOG[kind]
node = dict(id="step", data=dict(kind=kind, label=spec["label"], params={params!r}))
graph = dict(nodes=[node], edges=[])
for port, source, params in {sources!r}:
    graph["nodes"].append(dict(id=port, data=dict(kind=source, label=port, params=params)))
    graph["edges"].append(dict(id=port, source=port, sourceHandle="out", target="step", targetHandle=port))
def render_input():
    choices, snapshot = _compound_set_choice(node, user, "project-1", "molecule")
    st.session_state["snapshot"] = bool(snapshot)
    return choices
st.session_state["params"] = render_node_form(
    node, graph, key="fixture", render_input=render_input, owner_id=user["id"], project_id="project-1"
)[0]
""").run()
    assert not app.exception
    assert all(kind == "tile_prepare_library" and field.label == "Worker nodes" for field in app.text_area)
    assert all(kind == "tile_tmol" and field.label == "Prepared ligand parameters"
               for field in app.get("file_uploader"))
    return app


def test_source_form_keeps_previous_records_until_replaced(database, monkeypatch):
    database.import_records(A, [_protein("Saved", "ACDE")], name="Demo")
    app = _form(database, monkeypatch, "sequence_set_input", {"sequences": "AAAA"})
    assert app.session_state["params"]["sequences"] == "AAAA"
    assert not app.multiselect
    _open(app, "fixture-sequences")
    _pick(app, "fixture-sequences")
    assert app.session_state["params"]["sequences"] == "AAAA"
    app.button(key="fixture-sequences-back").click().run()
    assert app.session_state["params"]["sequences"] == "AAAA"
    _open(app, "fixture-sequences")
    _pick(app, "fixture-sequences")
    _use(app, "fixture-sequences")
    assert app.session_state["params"]["sequences"] == ">Saved\nACDE"
    assert not app.button(key="fixture-apply").disabled


def test_open_and_wired_assembly_inputs(database, monkeypatch):
    database.import_records(A, [_protein("Saved", "ACDE")], name="Demo")
    group = database.import_records(A, [_compound("Ethanol", "one")], name="Library")
    params = {"task_type": "protein_ligand"}
    app = _form(database, monkeypatch, "cofold_input", params)
    assert app.button(key="fixture-apply").disabled
    _open(app, "fixture-primary")
    _pick(app, "fixture-primary")
    _use(app, "fixture-primary")
    _open(app, "molecule-compounds")
    app.checkbox(key="molecule-compounds-whole-"+group["group_id"]).check()
    _open(app, "molecule-compounds")
    _use(app, "molecule-compounds")
    assert not app.exception and app.session_state["snapshot"]
    assert app.session_state["params"]["target_protein_sequences"] == "ACDE"
    assert not app.button(key="fixture-apply").disabled
    wired = _form(database, monkeypatch, "cofold_input", params, [
        ("sequences", "sequence_set_input", {"sequences":"AAAA"}),
        ("compounds", "compound_set_input", {"compound_set_file":"saved.json"}),
    ])
    assert not wired.button(key="fixture-apply").disabled
    assert not {"Target sequence", "Compound dataset"}.intersection(widget.label for widget in wired.selectbox)
    assert not {"SMILES", "Compound collection", "Sequence collection"}.intersection(widget.label for widget in wired.text_input)

    assert "fixture-primary-datasets" not in wired.session_state
    assert "molecule-compounds-datasets" not in wired.session_state


def test_sequence_popup_preserves_order_across_datasets_and_rechecks_access(database, monkeypatch):
    first, second = [database.import_records(A, [_protein(name, seq)], name=name)
                     for name, seq in [("First", "ACDE"), ("Second", "ASDF")]]
    app = _form(database, monkeypatch, "sequence_set_input", {})
    key = "fixture-sequences"
    _open(app, key)
    for name in ("Second", "First"):
        app.text_input(key=key+"-find-dataset").set_value(name)
        _open(app, key)
        assert app.dataframe[0].value["Name"].tolist() == [name]
        _pick(app, key)
    _use(app, key)
    assert app.session_state["params"]["sequences"] == ">Second\nASDF\n>First\nACDE"
    database.remove_from_group(A, first["group_id"], first["molecule_ids"])
    app.run()
    assert app.button(key="fixture-apply").disabled
    assert any("no longer available" in w.value for w in app.warning)


def test_bioemu_chain_input_uses_dataset_members_including_all_chains(database, monkeypatch):
    record = _protein("Two chains", "ACDE")
    record["components"].append({"chain": "B", "type": "protein", "sequence": "GQ"})
    database.import_records(A, [record], name="Demo")
    app = _form(database, monkeypatch, "tile_bioemu2", {"workflow_parameters": {"mode": "predict-structure"}})
    key = "fixture-bioemu2-sequences"
    _open(app, key)
    _pick(app, key)
    _use(app, key)
    assert app.session_state["params"]["workflow_parameters"]["protein_sequences"] == ["ACDE", "GQ"]


def test_library_preparation_uses_only_dataset_compounds_and_keeps_source_identity(database, monkeypatch):
    import csv

    group = database.import_records(A, [_compound("Ethanol, sample", "0001")], name="Demo")
    app = _form(database, monkeypatch, "tile_prepare_library", {"workflow_parameters": {}})
    _open(app, "molecule-compounds")
    app.checkbox(key="molecule-compounds-whole-"+group["group_id"]).check()
    _open(app, "molecule-compounds")
    _use(app, "molecule-compounds")
    assert app.session_state["snapshot"]
    params = app.session_state["params"]["workflow_parameters"]
    assert [params[k] for k in ("id_column", "name_column", "smiles_column")] == ["id", "name", "smiles"]
    snapshot = database.compound_group_snapshot(A, group["group_id"], project_id="project-1")
    with Path(pipeline.library_table(snapshot["path"])).open() as table:
        assert list(csv.DictReader(table)) == [{"id": "0001", "name": "Ethanol, sample", "smiles": "CCO"}]


def test_picker_retains_page_selection_and_cancels_pending_edits(database, monkeypatch):
    from mn_molecular_design_studio.dataset_inventory import structure_name

    assert structure_name("Crambin (1CRN)", "1CRN") == "1CRN · Crambin"
    for batch in range(2):
        database.import_records(A, [
            _protein(f"Row {i:03d}", "G" * (i+3)) for i in range(batch*60, batch*60+60)
        ], name=f"Page {batch}")
    app = _form(database, monkeypatch, "sequence_set_input", {})
    key = "fixture-sequences"
    _open(app, key)
    assert len(app.dataframe[0].value) == 100
    _pick(app, key, 1)
    app.button(key=key+"-next").click()
    _open(app, key)
    assert len(app.dataframe[0].value) == 20
    _pick(app, key, 0)
    _use(app, key)
    before = app.session_state["params"]["sequences"]
    assert before.startswith(">Row 001\n") and ">Row 100\n" in before
    _open(app, key)
    app.button(key=key+"-clear").click()
    _open(app, key)
    assert app.button(key=key+"-use").disabled
    app.button(key=key+"-back").click().run()
    assert app.session_state["params"]["sequences"] == before


def test_standalone_molecule_editor_filters_components_and_consumes_only_once(database, monkeypatch):
    database.import_records(A, [_protein("Protein", "ACDE"), _compound("Not a protein", "1")], name="Mixed")
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.database_ui import render_molecule_picker
row = render_molecule_picker({A!r}, key="editor", allowed_types={{"protein"}})
if row:
    st.session_state["entries"] = st.session_state.get("entries", []) + [row["name"]]
""").run()
    key = "editor-library"
    _open(app, key)
    assert app.dataframe[0].value["Name"].tolist() == ["Protein"]
    _pick(app, key)
    _use(app, key)
    app.run()
    assert app.session_state["entries"] == ["Protein"]


def test_standalone_compound_input_requires_confirmation_and_preserves_choice(database, monkeypatch):
    database.import_records(A, [_compound("Ethanol", "one")], name="Demo")
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.dataset_picker import choose_compounds
st.session_state["_molecular_database_user"] = {A!r}
st.session_state["selected"] = choose_compounds(key="demo", project_id="project-1")
""").run()
    _open(app, "demo")
    _pick(app, "demo")
    assert app.session_state["selected"] is None
    _use(app, "demo")
    app.run()
    assert app.session_state["selected"]["compound_count"] == 1
    app.button(key="demo-remove-compounds").click().run()
    assert app.session_state["selected"] is None


def test_prediction_inputs_keep_settings_and_exact_template_on_chain_changes(database, monkeypatch):
    from mn_molecular_design_studio import datasets, molecule_imports
    from test_molecular_database_policy import _pdb_acd

    content = _pdb_acd()
    database.import_records(A, datasets.input_records(molecule_imports.parse_structure(
        content.encode(), "template.pdb")), name="Templates", origin=datasets.input_origin(A))
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.cofolding_input import render_molecule_editor, default_model
st.session_state["_molecular_database_user"] = {A!r}
initial = default_model()
initial["settings"]["seed"] = 147
st.session_state.setdefault("test-editor-model", initial)
values, settings, submitted = render_molecule_editor("test", (), project_id="project-1", supports_templates=True)
st.session_state["checked"] = values, settings["seed"], submitted
""").run()
    assert not app.exception
    for key in ("test-templates", "test-library"):
        _open(app, key)
        _pick(app, key)
        _use(app, key)
    app.run()
    values, seed, submitted = app.session_state["checked"]
    assert seed == 147 and not submitted
    assert values["structure_templates"] == [{"name": "template.pdb", "text": content}]
    assert values["protein_sequences"] == "ACD"


def test_analysis_selection_keeps_chosen_membership_and_rechecks_before_save(database, monkeypatch, tmp_path):
    import json
    from mn_molecular_design_studio.engine.workflow_engine.core import jobs
    from mn_molecular_design_studio.database_selections import freeze_protein_selection
    monkeypatch.setattr(jobs, "runs_root", lambda: tmp_path)
    first, second = [database.import_records(A, [_protein(name, "ACDE")], name=name)
                     for name in ("Original", "Selected")]
    assert first["molecule_ids"] == second["molecule_ids"]
    ids = second["molecule_ids"]
    memberships = {ids[0]: second["group_id"]}
    source = freeze_protein_selection(database, A, ids, "project-1", memberships=memberships)
    snapshot = json.loads((source / "selection_snapshot.json").read_text())
    assert snapshot["molecules"][0]["name"] == "Selected"
    database.remove_from_group(A, second["group_id"], ids)
    with pytest.raises(PermissionError):
        freeze_protein_selection(database, A, ids, "project-1", memberships=memberships)


def test_tmol_mol2_dataset_preserves_the_original_coordinates(database, monkeypatch):
    from mn_molecular_design_studio import datasets, molecule_imports
    from mn_molecular_design_studio.database_ui import _structure_text

    data = b"""@<TRIPOS>MOLECULE
Water
3 2 0 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
1 O 0.000 0.000 0.000 O.3
2 H1 0.750 0.000 0.500 H
3 H2 -0.750 0.000 0.500 H
@<TRIPOS>BOND
1 1 2 1
2 1 3 1
"""
    records = molecule_imports.parse_structure(data, "water.mol2")
    database.import_records(A, datasets.input_records(records), name="Coordinates", origin=datasets.input_origin(A))
    assert not inputs.options(database, A, "project-1", "structure", formats=("pdb",))
    choice, = inputs.options(database, A, "project-1", "structure", formats=("mol2",))
    path = database.structure_file(A, choice)
    assert path.read_bytes() == data and "HETATM" in _structure_text(path, {})
    with pytest.raises(ValueError, match="one molecule"):
        molecule_imports.parse_structure(data + data, "two.mol2")
    app = _form(database, monkeypatch, "tile_tmol", {"workflow_parameters": {}})
    key = "fixture-structures"
    _open(app, key)
    _pick(app, key)
    _use(app, key)
    saved, = app.session_state["params"]["workflow_parameters"]["structure_paths"]
    assert Path(saved).read_bytes() == data


def test_foldseek_selection_uses_exact_structure_version_and_excludes_sequence_only(database, monkeypatch):
    from mn_molecular_design_studio import database_selections

    group = database.create_group(A, "Structures", project_id="project-1")
    with database.connection() as connection:
        database._put(connection, group, {**_protein("Example", "ACDE"),
                      "files": [{"name": "source.pdb", "content": b"coordinates"},
                                {"name": "other.pdb", "content": b"alternate"}]}, source_key="1")
    database.import_records(A, [_protein("Sequence only", "KDE")], name="Sequences")
    structures = inputs.options(database, A, "project-1", "structure")
    assert len(structures) == 2 and len(inputs.options(database, A, "project-1", "protein")) == 2
    version = list(structures.values())[1]
    saved = []
    monkeypatch.setattr(pipeline, "library", lambda: database)
    monkeypatch.setattr(database_selections, "freeze_protein_selection", lambda *a, **kw: saved.append(kw))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_saved_inputs import protein_choice
snapshot = protein_choice({A!r}, "project-1", "fold", require_structure=True)
if snapshot and st.button("Save"):
    snapshot()
""").run()
    assert not app.exception
    assert "PDB or mmCIF" in app.caption[0].value
    key = "fold-proteins-dataset-picked"
    app.session_state[key] = {"ids": list(structures)}
    app.run()
    assert "one structure version" in app.warning[0].value
    app.session_state[key] = {"ids": [version["id"]]}
    app.run()
    assert not saved
    next(b for b in app.button if b.label == "Save").click().run()
    assert not app.exception
    assert saved == [{"memberships": {version["molecule_id"]: group},
                      "structures": {version["molecule_id"]: version["id"]}}]
