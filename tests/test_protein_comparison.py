"""Side-by-side comparison reads only the selected saved structures and their own values."""
import json
import re

import pytest

from mn_molecular_design_studio.browser_selection import model_result
from mn_molecular_design_studio.data_browser import listed_results
from mn_molecular_design_studio.protein_comparison import (
    choice_labels, choices, comparison_data, comparison_document, display_coordinates, measurement_rows,
)
from test_data_browser import inventory
from test_data_browser_home import _app
from test_data_browser_proteins import _cofold
import test_database_browser
from test_database_browser import OTHER, USER

database = test_database_browser.database


def _pair(database):
    _cofold(database)
    index, _, outcomes = inventory(database)
    entry, = listed_results(outcomes)
    state = {"selected": [], "focused": entry["id"], "versions": {}}
    models, defaults, skipped = choices([entry], state)
    assert len(models) == len(defaults) == 2 and skipped == 0
    return index, [models[key] for key in defaults]


def test_checked_order_and_versions_include_other_pages_without_changing_checks():
    refold = {"structure_ids": ["new"], "source_structure_id": "original", "evaluation_id": "scored",
              "receipt": {"representation_role": "refolded_validation"}, "metrics": {"confidence": 80}}
    entries = [{"id": name, "label": "Result", "result": {"structure_ids": ids, "tool": "example"}}
               for name, ids in (("visible", ["visible"]), ("empty", []), ("other", ["other"]))]
    entries.append({"id": "pair", "label": "Result", "result": refold})
    state = {"selected": ["pair", "other", "empty"], "versions": {"pair": "original"}, "focused": "visible"}
    models, defaults, skipped = choices(entries, state)
    assert [models[key]["structure_id"] for key in defaults] == ["original", "other"]
    assert skipped == 1 and len(set(choice_labels(models).values())) == 4
    assert not models[defaults[0]]["result"]["metrics"]
    assert state["selected"] == ["pair", "other", "empty"]
    assert refold["evaluation_id"] == "scored"
    models, defaults, _ = choices(entries, {**state, "selected": ["pair"]})
    assert [models[key]["structure_id"] for key in defaults] == ["original", "new"]
    assert models[defaults[1]]["result"]["evaluation_id"] == "scored"


def test_recheck_access_structure_and_evaluation_before_display(database):
    index, pair = _pair(database)
    with pytest.raises(PermissionError):
        comparison_data(database, OTHER, index, pair)
    for entries in (pair[:1], pair * 3, [pair[0], pair[0]]):
        with pytest.raises(ValueError):
            comparison_data(database, USER, index, entries)
    result = pair[0]["result"]
    for change in ({"evaluation_id": "changed"}, {"model_digests": {pair[0]["structure_id"]: "0" * 64}}):
        stale = {**pair[0], "result": {**result, **change}}
        with pytest.raises(PermissionError):
            comparison_data(database, USER, index, [stale, pair[1]])


def test_missing_coordinates_keep_the_right_measurements(database, monkeypatch):
    index, pair = _pair(database)
    original = database.structure_file

    def missing(user, sid):
        if sid == pair[0]["structure_id"]:
            raise FileNotFoundError("/private/path")
        return original(user, sid)

    monkeypatch.setattr(database, "structure_file", missing)
    data = comparison_data(database, USER, index, pair)
    first, second = data["models"]
    assert first["error"] and not first["pdb"] and "ATOM" in second["pdb"]
    assert "/private" not in json.dumps(data)
    scores = next(row for row in data["rows"] if row["field"] == "confidence")
    assert scores["values"] == [int(entry["result"]["model"]) * 0.1 for entry in pair]
    with pytest.raises(ValueError):
        display_coordinates(b"not a structure")
    with pytest.raises(ValueError):
        display_coordinates(("MODEL        1\n" + second["pdb"] + "ENDMDL\nMODEL        2\n" +
                             second["pdb"] + "ENDMDL\n").encode())


def test_generated_source_never_borrows_a_refold_score(database):
    index, (first, second) = _pair(database)
    refold = {**first["result"], "source_structure_id": second["structure_id"],
              "receipt": {"representation_role": "refolded_validation"}}
    source = model_result(refold, second["structure_id"])
    data = comparison_data(database, USER, index, [{**first, "result": refold}, {**second, "result": source}])
    assert "Refolded validation" in data["models"][0]["description"]
    assert "Generated design" in data["models"][1]["description"]
    assert all("ATOM" in model["pdb"] for model in data["models"])
    assert data["rows"] == [{"source": "Native", "field": "confidence", "label": "Confidence",
                             "values": [int(first["result"]["model"]) * 0.1, None]}]


def test_ambiguous_reports_and_similar_fields_are_not_pooled():
    prefix = "Analysis · BinderScope · "
    report = {prefix + "Status": "Completed", prefix + "Result · binderscope_hydrogen_bond_count": 0}
    columns = [({"confidence_score": .21, "replicate": 1, "debug": True, "bad": float("nan")},
                {**report, prefix + "Scored evaluation ID": "unique"}),
               ({"confidence": 87}, {**report, prefix + "Status": "Several matches"})]
    rows = measurement_rows(columns)
    by_field = {row["field"]: row for row in rows}
    assert len(rows) == 4
    assert by_field["confidence_score"]["values"] == [.21, None]
    assert by_field["confidence"]["values"] == [None, 87]
    assert by_field["confidence"]["label"] != by_field["confidence_score"]["label"]
    assert by_field["Status"]["values"] == ["Completed", "Several matches"]
    assert by_field["binderscope_hydrogen_bond_count"]["values"] == [0, None]


def _payload(html):
    return json.loads(re.search('id="comparison-data" type="application/json">(.*?)</script>', html, re.S)[1])


def test_inline_data_cannot_inject_scripts():
    data = {"models": [{"name": "</script><script>bad()</script>__STUDIO_SCRIPT__"}], "rows": []}
    html = comparison_document(data)
    assert _payload(html) == data
    assert "<script>bad()" not in html and "<script src=" not in html
    assert "connect-src 'none'" in html


def test_proteinscope_opens_an_exact_pair_without_modifying_selection(database, monkeypatch):
    _cofold(database)
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    before = dict(app.session_state["data-browser-page-selection"])
    app.button(key="protein-compare").click().run()
    assert not app.exception
    frame, = app.get("iframe")
    data = _payload(frame.proto.srcdoc)
    assert len({model["id"] for model in data["models"]}) == 2
    assert all("ATOM" in model["pdb"] for model in data["models"])
    assert sorted(next(row["values"] for row in data["rows"] if row["field"] == "confidence")) == [0.1, 0.2]
    assert app.session_state["data-browser-page-selection"] == before
