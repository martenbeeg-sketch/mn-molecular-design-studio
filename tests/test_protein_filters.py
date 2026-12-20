"""List matches and Foldseek comparisons stay bound to the exact accessible model and run."""
import csv
import io

import pytest

from mn_molecular_design_studio.data_browser import listed_results
from mn_molecular_design_studio.data_browser_table import table_csv
from mn_molecular_design_studio.protein_filters import (
    ANY, EVERY, FIRST, NAMES, SEQUENCES, STRUCTURES, assignment_label, export_assignments, filter_runs,
    list_matches, parse_list, saved_runs,
)
from test_data_browser import inventory
from test_data_browser_home import _app
from test_data_browser_proteins import _cofold
import test_database_browser
from test_database_browser import OTHER, _import, _record

database = test_database_browser.database


def _models(database):
    index, _, outcomes = inventory(database)
    return index, listed_results([row for row in outcomes if row["activity"] == "Cofolding"], structures=True)


def _attach(database, entry, run, metrics, *, tool="foldseek", **overrides):
    source, sid = entry["result"], entry["structure_id"]
    database.add_observation(source["group_id"], source["molecule_id"], tool, run, metrics, context={
        "task_group": "analysis", "run_id": run, "representation_id": sid, "source_group_id": source["group_id"],
        "source_structure_id": sid, "source_structure_digest": source["model_digests"][sid],
        "candidate": {"stage": "quality", "source_tool": tool}, **overrides})


def _reports(database):
    _cofold(database)
    _, (first, second) = _models(database)
    for position, entry in enumerate([first, second]):
        _attach(database, entry, "one", {"cluster_id": 0, "representative": not position, "cluster_size": 2})
        _attach(database, entry, "two", {"diversity_cluster": position, "diversity_representative": bool(position)})
    index, entries = _models(database)
    runs = saved_runs(database, index, entries)
    keys = {run["name"]: key for key, run in runs.items()}
    assert set(keys) == {"one", "two"}
    return entries, runs, keys, first["structure_id"], second["structure_id"]


def test_same_molecule_two_models_repeated_cluster_labels_across_runs(database):
    entries, runs, keys, first, second = _reports(database)
    rules = {keys[name]: {"clusters": [], "representatives": True} for name in ("one", "two")}

    def ids(mode):
        return {entry["structure_id"] for entry in filter_runs(entries, runs, rules, mode)}

    assert ids(ANY) == {first, second}
    assert ids(EVERY) == set()
    assert ids(FIRST) == {first}
    rules[keys["two"]] = {"clusters": ["0"], "representatives": False}
    assert ids(EVERY) == {first}
    assert ids(FIRST) == set()
    selected = [runs[key] for key in rules]
    assert assignment_label(selected[0], second) == "0 · Member (2)"
    rows = export_assignments([{"Structure ID": e["structure_id"]} for e in entries], entries, selected)
    exported = {row["Structure ID"]: row for row in csv.DictReader(io.StringIO(table_csv(rows).decode("utf-8-sig")))}
    assert exported[first]["Foldseek A · Cluster"] == "0"
    assert exported[first]["Foldseek A · Representative"] == "True"
    assert exported[first]["Foldseek B · Representative"] == "False"
    assert exported[second]["Foldseek B · Run"] == "two"
    assert exported[second]["Foldseek B · Cluster"] == "1"


def test_access_conflicts_missing_and_separate_steps(database):
    _cofold(database)
    _, (first, second) = _models(database)
    assignment = {"foldseek_cluster": "1", "is_representative": True}
    _attach(database, first, "other-tool", assignment, tool="analysis.interface_clustering")
    _attach(database, first, "wrong-group", assignment, source_group_id="unrelated")
    _attach(database, first, "wrong-digest", assignment, source_structure_digest="f" * 64)
    _attach(database, first, "multi", assignment, node_id="left")
    _attach(database, first, "multi", {"cluster": "2"}, node_id="right")
    _attach(database, first, "multi", {"cluster": "3"}, node_id="left", candidate_id="repeat")
    _attach(database, second, "multi", assignment, node_id="left", status="failed")
    _attach(database, second, "pipeline", {"diversity_method": "foldseek", "diversity_cluster": 7,
            "diversity_representative": False}, tool="visual_pipeline", node_id="analysis")
    private = _import(database, user=OTHER, name="Other private group", records=[_record("VVVVV")])
    database.add_observation(private["group_id"], private["molecule_ids"][0], "foldseek", "private", assignment,
                             context={"representation_id": first["structure_id"], "task_group": "analysis"})
    index, entries = _models(database)
    runs = saved_runs(database, index, entries)
    assert {run["label"] for run in runs.values()} == {"multi · left", "multi · right", "pipeline · analysis"}
    nodes = {run["node"]: run for run in runs.values()}
    assert nodes["analysis"]["assignments"] == {second["structure_id"]: ("7", False, None)}
    assert assignment_label(nodes["left"], first["structure_id"]) == "Conflicting records"
    assert assignment_label(nodes["left"], second["structure_id"]) == "No assignment"
    assert assignment_label(nodes["right"], second["structure_id"]) == "—"
    assert not nodes["left"]["assignments"]
    assert nodes["right"]["assignments"][first["structure_id"]] == ("2", None, None)
    assert not saved_runs(database, {**index, "groups": {}}, entries)


def test_lists_match_whole_chains_names_and_structure_ids():
    index = {"molecules": {"m": {"components": [{"type": "protein", "chain": "A", "sequence": "ACD"},
        {"type": "protein", "chain": "B", "sequence": "EFG"}, {"type": "dna", "sequence": "TT"}]}}}
    entries = [{"label": "Named result", "structure_id": sid, "outcome": {"name": "Sample"},
                "result": {"molecule_id": "m", "candidate": "trial"}} for sid in ("one", "two")]
    values = parse_list(">one\naC\nd\n>two\nACD\n>three\nAC\n>four\nTT", SEQUENCES)
    assert values == ["ACD", "AC", "TT"]
    assert list_matches(index, entries, SEQUENCES, values) == (entries, ["AC", "TT"])
    assert list_matches(index, entries, NAMES, parse_list("TRIAL\nsample\nnamed result", NAMES)) == (entries, [])
    assert list_matches(index, entries, STRUCTURES, ["one", "Two"]) == (entries[:1], ["Two"])
    assert parse_list("\ufeffName,Structure ID\nignored,one; two\nignored,one\n", STRUCTURES) == ["one", "two"]
    values = parse_list("Name\tSequence\nx\tA: ACD; B: EFG", SEQUENCES)
    assert list_matches(index, entries, SEQUENCES, values) == (entries, [])
    for text, kind in ((">record", SEQUENCES), (">record\nACD", STRUCTURES), ("X,Y\none,two", STRUCTURES)):
        with pytest.raises(ValueError):
            parse_list(text, kind)


def test_dialog_applies_and_clears_exact_shortlist(database, monkeypatch):
    _, _, _, first, second = _reports(database)
    app = _app(database, monkeypatch)

    def dialog():
        # AppTest runs the whole script for each change, including dialog widgets.
        app.button(key="protein-filter").click().run()
        assert not app.exception

    app.button(key="home-card-protein").click().run()
    dialog()
    app.multiselect(key="protein-runs").set_value(["one", "two"])
    dialog()
    one, two = app.multiselect(key="protein-runs").value
    app.checkbox(key="protein-reps-" + one).check()
    app.checkbox(key="protein-reps-" + two).check()
    app.radio(key="protein-combine").set_value(FIRST)
    dialog()
    assert any("1 of 2 structures" in message.value for message in app.info)
    app.button(key="protein-apply").click()
    dialog()
    assert not app.exception
    table = next(df.value for df in app.dataframe if "Foldseek A" in df.value)
    assert len(table) == 1 and table.iloc[0]["Foldseek A"] == "0 · Rep (2)"
    app.button(key="data-browser-prepare-csv").click().run()
    _, data, count = app.session_state["data-browser-prepared-csv"]
    assert count == 1
    row, = csv.DictReader(io.StringIO(data.decode("utf-8-sig")))
    assert row["Structure ID"] == first and row["Foldseek B · Representative"] == "False"
    app.button(key="data-browser-select-page").click().run()
    dialog()
    app.radio(key="protein-combine").set_value(ANY)
    app.button(key="protein-apply").click()
    dialog()
    assert len(app.session_state["data-browser-page-selection"]["selected"]) == 1
    table = next(df.value for df in app.dataframe if "Foldseek A" in df.value)
    assert len(table) == 2
    app.button(key="protein-clear").click().run()
    assert not app.exception and "data-browser-protein-filter" not in app.session_state
    dialog()
    app.checkbox(key="protein-match-list").check()
    dialog()
    app.text_area(key="protein-match-text").set_value(second + "\nmissing")
    dialog()
    assert any("1 of 2 list entries" in section.label for section in app.expander)
    app.button(key="protein-apply").click()
    dialog()
    assert not app.exception
    app.button(key="data-browser-prepare-csv").click().run()
    _, data, count = app.session_state["data-browser-prepared-csv"]
    assert count == 1
    assert next(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))["Structure ID"] == second
