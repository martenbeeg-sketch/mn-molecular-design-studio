"""Exact file selection, independent of other versions of the same identity."""
import json
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import datasets, molecule_imports
from mn_molecular_design_studio.preparation_history import sha256
from test_database_browser import OTHER, USER, database
from test_database_workspace import _app, _select_rows
from test_molecular_database_policy import _pdb_acd


def _versions(database, user=USER):
    data = _pdb_acd().encode()
    record, = molecule_imports.parse_structure(data, "first.pdb")
    record["files"][0]["label"] = "First file"
    record["files"].append({**record["files"][0], "content": data + b"\n", "label": "Second file"})
    saved = database.import_records(user, [record], name="Original", origin=datasets.input_origin(user))
    member, = datasets.DatasetView(database, saved["group_id"]).list_molecules(user)["items"]
    files = {item["label"]: item["id"] for item in member["structures"]}
    return saved["group_id"], member["id"], files


def _finish_save(app, name):
    app.button(key="data-browser-collect-selection").click().run()
    assert not app.exception and not app.error
    app.text_input(key="molecular-group-name").set_value(name).run()
    app.button(key="molecular-group-save").click().run()
    assert not app.exception and not app.error


def test_select_exact_viewed_input_then_reopen_new_dataset(database, monkeypatch):
    group, molecule, versions = _versions(database)
    app = _app(database, monkeypatch, inputs=True, state={"datasets-folder-order": "Input type"})
    _select_rows(app, "datasets-members-", [0])
    selector = next(item for item in app.selectbox if item.label == "Saved structure")
    selector.select(versions["Second file"]).run()
    app.button(key="data-browser-selection-actions").click().run()
    assert not app.exception and not app.error
    assert any("Selected structure · Second file" in item.value for item in app.caption)
    _finish_save(app, "My new dataset")
    current = app.session_state["datasets-selected"]
    assert current != group and database.group(current, USER)["name"] == "My new dataset"
    view = datasets.DatasetView(database, current)
    member, = view.list_molecules(USER)["items"]
    assert member["id"] == molecule
    file, = member["structures"]
    assert file["id"] != versions["Second file"]
    assert file["context"]["source_structure_id"] == versions["Second file"]
    assert file["context"]["source_group_id"] == group
    assert file["context"]["portable_sha256"] == sha256(_pdb_acd().encode() + b"\n")
    database.remove_from_group(USER, group, [molecule])
    assert view.structure_file(USER, file["id"]).read_bytes() == _pdb_acd().encode() + b"\n"


def test_repeated_result_rows_retain_distinct_chosen_structures_without_scores(database):
    group, molecule, versions = _versions(database)
    database.add_observation(group, molecule, "fixture", "run", {"score": 5.0})
    entries = [{"id": str(i), "structure_id": sid, "result": {"group_id": group, "molecule_id": molecule,
        "structure_ids": list(versions.values())}} for i, sid in enumerate([*versions.values(), versions["First file"]])]
    app = AppTest.from_string("import streamlit as st\nfrom pathlib import Path\n"
        "from mn_molecular_design_studio.data_browser import ReadOnlyLibrary\n"
        "from mn_molecular_design_studio.database_actions_ui import render_selection_actions, render_library_actions\n"
        f"db=ReadOnlyLibrary(Path({str(database.root)!r}))\n"
        f"render_library_actions(db, {USER!r}, [])\n"
        f"render_selection_actions(db, {USER!r}, [], {entries!r})", default_timeout=20).run()
    app.button(key="data-browser-selection-actions").click().run()
    assert not app.exception and not app.error
    choice = next(item for item in app.multiselect if item.label == "Structures to retain")
    assert set(choice.value) == set(versions.values())
    choice.set_value([versions["First file"]]).run()
    _finish_save(app, "Selected results")
    saved, = datasets.catalog(database, USER, source="results")
    assert saved["name"] == "Selected results"
    view = datasets.DatasetView(database, saved["id"], saved_results=True)
    member, = view.list_molecules(USER)["items"]
    file, = member["structures"]
    assert file["context"]["source_structure_id"] == versions["First file"]
    assert view.structure_file(USER, file["id"]).read_bytes() == _pdb_acd().encode()
    with database.connection() as connection:
        assert not connection.execute("SELECT 1 FROM molecule_observations WHERE group_id=?", (saved["id"],)).fetchone()


def test_save_identity_only_and_multiple_files_does_not_infer_sibling_files(database):
    group, molecule, versions = _versions(database)
    other = database.import_records(USER, [{"name": "sequence", "components": [
        {"type": "protein", "chain": "A", "sequence": "ACDE"}]}], name="Sequences")
    second, = other["molecule_ids"]
    for retained in ([], list(versions.values())):
        saved = datasets.create_dataset(database, USER, "Inputs", molecule_ids=[molecule, second],
            source_groups={molecule: group, second: other["group_id"]}, from_results=False,
            source_structures=[(group, molecule, sid) for sid in retained])
        rows = datasets.DatasetView(database, saved["id"]).list_molecules(USER)["items"]
        assert {item["id"]: len(item["structures"]) for item in rows} == {molecule: len(retained), second: 0}


def test_inaccessible_changed_or_mismatched_selection_leaves_no_dataset(database):
    group, molecule, versions = _versions(database)
    hidden, _, private = _versions(database, OTHER)
    first, second = versions.values()
    before = database.groups(USER)
    for wrong, error in [((hidden, molecule, private["First file"]), PermissionError),
                         ((group, molecule, "gone"), PermissionError),
                         ((hidden, molecule, first), ValueError), ((group, "wrong", first), ValueError)]:
        with pytest.raises(error):
            datasets.create_dataset(database, USER, "Rejected", molecule_ids=[molecule],
                source_groups={molecule: group}, source_structures=[(group, molecule, first), wrong])
    with database.connection() as connection:
        path, = connection.execute("SELECT path FROM molecule_structures WHERE id=?", (second,)).fetchone()
    Path(path).write_bytes(b"changed")
    with pytest.raises(ValueError, match="digest mismatch"):
        datasets.create_dataset(database, USER, "Rejected", molecule_ids=[molecule],
            source_groups={molecule: group}, source_structures=[(group, molecule, first), (group, molecule, second)])
    assert database.groups(USER) == before


def test_disappearing_file_is_rechecked_after_peer_read(database, monkeypatch):
    group, molecule, versions = _versions(database)
    sid = versions["First file"]
    with database.connection() as connection:
        path, context = connection.execute("SELECT path,context FROM molecule_structures WHERE id=?", (sid,)).fetchone()
        connection.execute("UPDATE molecule_structures SET path=?,context=? WHERE id=?",
            ("cluster-library://peer/file", json.dumps({**json.loads(context), "_replica_node": "peer"}), sid))

    def fetch(row, user):
        assert row["id"] == sid and user == USER
        with database.connection() as connection:
            connection.execute("DELETE FROM molecule_structures WHERE id=?", (sid,))
        return Path(path)

    monkeypatch.setattr("mn_molecular_design_studio.molecular_database_peer.fetch_structure", fetch)
    with pytest.raises(PermissionError, match="inaccessible"):
        datasets.create_dataset(database, USER, "Rejected", molecule_ids=[molecule],
            source_groups={molecule: group}, source_structures=[(group, molecule, sid)])
    assert [row["id"] for row in database.groups(USER)] == [group]


def test_select_multiple_molecules_and_reopen_collection(database, monkeypatch):
    from test_database_workspace import _library

    source = _library(database)
    app = _app(database, monkeypatch, inputs=True)
    app.button(key="datasets-select-page").click().run()
    app.button(key="data-browser-selection-actions").click().run()
    assert any("2 molecules · 0 structures" in caption.value for caption in app.caption)
    _finish_save(app, "Both compounds")
    current = app.session_state["datasets-selected"]
    assert current != source["group_id"]
    members = datasets.DatasetView(database, current).list_molecules(USER)["items"]
    assert {member["id"] for member in members} == set(source["molecule_ids"])


def _offline_version(database, monkeypatch, sid):
    from mn_molecular_design_studio.cluster import config, transport

    with database.connection() as connection:
        path, context = connection.execute("SELECT path,context FROM molecule_structures WHERE id=?", (sid,)).fetchone()
        content = Path(path).read_bytes()
        remote = dict(json.loads(context), _replica_node="peer", _replica_structure="original", sha256=sha256(content))
        connection.execute("UPDATE molecule_structures SET path=?,context=? WHERE id=?",
                           ("cluster-library://peer/original", json.dumps(remote), sid))
    settings = config.load()
    peer = {"id": "peer", "name": "Classroom", "url": "http://classroom.invalid"}
    monkeypatch.setattr(config, "load", lambda: {**settings, "peers": [peer]})
    responses = []

    def request(endpoint, payload, **kwargs):
        assert endpoint == "/molecules/structures/original"
        assert payload["user_id"] == USER["id"] and kwargs["base_url"] == peer["url"]
        if not responses:
            raise transport.ClusterUnavailable("offline")
        return responses.pop()

    monkeypatch.setattr(transport, "node_request", request)
    return content, responses


def test_offline_preview_keeps_exact_version_and_retries_with_access_and_hash_checks(database, monkeypatch):
    group, molecule, versions = _versions(database)
    sid = versions["Second file"]
    content, responses = _offline_version(database, monkeypatch, sid)
    app = _app(database, monkeypatch, inputs=True)
    _select_rows(app, "datasets-members-", [0])
    next(s for s in app.selectbox if s.label == "Saved structure").select(sid).run()
    assert not app.exception and any("Classroom" in w.value for w in app.warning)
    assert app.session_state["datasets-page-selection"]["entries"][molecule]["structure_id"] == sid
    assert app.button(key="dataset-prepare-" + molecule).disabled
    responses.append(content)
    next(b for b in app.button if b.label == "Retry loading structure").click().run()
    assert not app.exception and not any("Classroom" in w.value for w in app.warning)
    assert not app.button(key="dataset-prepare-" + molecule).disabled
    assert not responses
    view = datasets.DatasetView(database, group)
    assert view.structure_file(USER, sid).read_bytes() == content
    with pytest.raises(PermissionError):
        view.structure_file(OTHER, sid)
    app.button(key="data-browser-selection-actions").click().run()
    assert any("Selected structure · Second file" in item.value for item in app.caption)


def test_picker_retries_unavailable_version_without_accepting_wrong_bytes(database, monkeypatch):
    from test_pipeline_saved_inputs import _open, _pick, _use

    _, _, versions = _versions(database)
    sid = versions["Second file"]
    content, responses = _offline_version(database, monkeypatch, sid)
    monkeypatch.setenv("MDS_DATA_BROWSER_DATABASE_ROOT", str(database.root))
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.dataset_picker import choose
st.session_state["chosen"] = choose("structure", "Target", key="target", project_id="", user={USER!r})
""").run()
    _open(app, "target")
    table = next(f for f in app.dataframe if "target-members-" in f.proto.id)
    pos = table.value["Version"].tolist().index("Second file")
    _pick(app, "target", pos)
    assert app.button(key="target-use").disabled and not app.session_state["chosen"]
    responses.append(b"changed")
    app.session_state["target-datasets"] = True  # AppTest needs the popover open on rerun.
    next(b for b in app.button if b.label == "Retry loading structure").click().run()
    assert any("structure changed" in w.value for w in app.warning)
    assert app.button(key="target-use").disabled
    responses.append(content)
    _open(app, "target")
    assert not app.button(key="target-use").disabled
    _use(app, "target")
    selected, = app.session_state["chosen"]
    assert selected.structure_id == sid and selected.path.read_bytes() == content
