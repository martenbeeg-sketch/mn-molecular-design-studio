"""Browse saved ProteinScope results without changing scientific or checked identities."""
from copy import deepcopy
import json
import re

from mn_molecular_design_studio.binderscope_table import PREFIX
from mn_molecular_design_studio.protein_scope import (
    analysis_summaries, binder_summary, comparison_rows, model_caption, native_scores, split_refold_scores,
)
from test_data_browser import inventory
from test_data_browser_home import _app
from test_data_browser_proteins import _cofold
from test_binderscope_table import add_saved, report
import test_database_browser
import test_database_design_evaluations
from test_database_design_evaluations import _analysis
from test_database_outcomes import _pass_design

database = test_database_browser.database
design = test_database_design_evaluations.design


def test_native_scores_keep_the_source_scale_and_exclude_missing_or_non_numeric_values():
    metrics = {"iptm": 0.0, "oracle_ppi.plddt_coi": 0.84, "pLDDT": 85,
               "confidence": True, "Binder_RMSD": float("inf"), "ranking_score": float("nan")}
    assert {name: value for name, _, value in native_scores(metrics)} == {
        "iptm": 0.0, "oracle_ppi.plddt_coi": 0.84, "pLDDT": 85}
    assert native_scores({"plddt": None, "confidence_score": "unknown"}) == []


def test_comparison_does_not_transfer_scores_or_use_an_unrelated_observation():
    row = {"Evaluation ID": "e", "Observation ID": "o", "Structure ID": "first", "Method": "A", "Replicate": 0,
           "Model / pose": "1", "Run": "r", "Result · iptm": 0.0}
    missing = {**row, "Observation ID": "b", "Structure ID": "", "Result · iptm": 0.8}
    first, other = comparison_rows([row, missing], {"evaluation_id": "e", "observation_id": "o"})
    assert first["Evaluation"].startswith("Selected · Rep 0") and first["iptm"] == 0
    assert "Selected" not in other["Evaluation"] and "Scores only" in other["Evaluation"] and other["iptm"] == 0.8
    outcome = {"structure_count": 1, "originals": [{"evaluation_id": "e", "structure_ids": ["one"]}, {"evaluation_id": "b"}]}
    assert model_caption({"outcome": outcome}) == "1 model · 2 evaluations · 1 without coordinates"


def test_generator_oracle_measurements_remain_separate_from_selected_coordinate_confidence():
    field = "oracle_ppi.iptm_coi"
    metrics = {field: 0.62, "binder_ca_count": 50}
    native, evidence = split_refold_scores(metrics, "Generated design")
    assert native == {"binder_ca_count": 50} and evidence == {field: 0.62}
    assert not native_scores(native)
    row = {"Evaluation ID": "e", "Observation ID": "o", "Structure ID": "generated", "Method": "A",
           "Replicate": None, "Model / pose": None, "Run": "r", "Result · " + field: 0.62}
    generated, refold = comparison_rows([row, {**row, "Coordinate role": "Refolded validation"}], {})
    assert field not in generated and refold[field] == 0.62
    assert split_refold_scores(metrics, "Refolded validation") == (metrics, {})


def test_reports_require_the_exact_verified_assessment_and_do_not_mix_repeated_scores():
    report = {"observation_id": "x", "evaluation_id": "first", "relationship": "Selected structure",
              "status": "completed", "report_available": True}
    row = {PREFIX + "Records": json.dumps([report]), PREFIX + "Status": "Recorded",
           PREFIX + "Scored evaluation ID": "first", PREFIX + "Result · binderscope_salt_bridge_count": 0}
    assert binder_summary(row)[0][-1] == 0
    for changes in ({"relationship": "Other structure of this design"}, {"report_available": False},
                    {"status": "failed"}, {"evaluation_id": "second"}):
        assert not binder_summary({**row, PREFIX + "Records": json.dumps([{**report, **changes}])})
    row.pop(PREFIX + "Scored evaluation ID")
    row[PREFIX + "Status"] = "Multiple evaluations (2)"
    assert not binder_summary(row)
    assert list(analysis_summaries(row)) == [("BinderScope", "Multiple evaluations (2)", {})]


def test_protein_scope_filters_models_without_changing_checked_results(database, design, monkeypatch):
    _cofold(database)
    _pass_design(database, design)
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    assert not app.exception and not app.session_state["data-browser-pin-folders"]
    assert [tab.label for tab in app.tabs] == ["Structure", "Scores", "Analyses", "History"]
    app.button(key="data-browser-select-page").click().run()
    state = app.session_state["data-browser-page-selection"]
    checked = set(state["selected"])
    assert len(checked) == 2
    first = state["focused"]
    app.button(key="protein-chevron_right").click().run()
    assert not app.exception and app.session_state["data-browser-page-selection"]["focused"] != first
    app.button(key="protein-chevron_left").click().run()
    assert app.session_state["data-browser-page-selection"]["focused"] == first
    app.selectbox(key="data-browser-protein-method").set_value("Boltz-2").run()
    assert not app.exception
    rows = app.session_state["data-browser-page-table"][1]
    assert len(rows) == 1 and rows[0]["Method"] == "Boltz-2"
    assert set(app.session_state["data-browser-page-selection"]["selected"]) == checked
    app.session_state["data-browser-protein-tab"] = "Scores"
    app.run()
    assert not app.exception
    comparison = next(frame.value for frame in app.dataframe if "Evaluation" in frame.value.columns)
    assert set(comparison["confidence"]) == {0.1, 0.2}


def test_verified_post_analysis_is_reachable_in_the_inspector(database, design, monkeypatch):
    _pass_design(database, design)
    _analysis(database, design, "ipsae", metrics={"ipsae_min": 0.42})
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    app.session_state["data-browser-protein-tab"] = "Analyses"
    app.run()
    assert not app.exception
    assert any("ipSAE" in item.value for item in app.markdown)
    assert any("Source field" in frame.value.columns and "ipsae_min" in set(frame.value["Source field"])
               for frame in app.dataframe)


def _interface(design, number=1):
    saved = report(design)
    saved["source"]["residue_map"] = {
        chain: [{"canonical_number": i, "chain": chain, "number": i, "insertion_code": ""} for i in range(1, 4)]
        for chain in ("A", "B")}
    saved["analysis"].update(contacts=[{"t": number, "b": 2, "d": 3.2, "n": 4}], t_dsasa={"1": 24.0})
    return saved


def _inline_payload(app):
    assert not app.exception
    frame, = app.get("iframe")
    data = re.search(r'id="assessment-data">(.*?)</script>', frame.proto.srcdoc, re.S)
    return json.loads(data.group(1))


def test_linked_interface_is_lazy_and_opens_the_same_saved_report(database, design, monkeypatch):
    _pass_design(database, design)
    observation = add_saved(database, design, saved=_interface(design))
    opened = []
    monkeypatch.setattr("mn_molecular_design_studio.binderscope_inspector.inspection_dialog",
                        lambda result, *args: opened.append(result["_studio_sql_binding"]["observation_id"]))
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    assert not app.exception and not app.get("iframe")
    before = database.path.read_bytes()
    app.button(key="protein-open-interface").click().run()
    payload = _inline_payload(app)
    assert payload["inline"] and payload["contacts_recorded"]
    assert payload["details"]["termini"]["n"]["tags"]["his6"]["s"] == "free"
    assert payload["details"]["hotspot_summary"]["contacted_count"] == 0
    assert all(f'id="nav-{section}"' in app.get("iframe")[0].proto.srcdoc
               for section in ("overview", "interface", "confidence", "properties", "context"))
    assert "function renderProteinSections(" in app.get("iframe")[0].proto.srcdoc
    assert payload["source_sha256"] == design["digest"]
    assert payload["contacts"][0]["target"] == "A:1"
    assert payload["residues"]["A"][0]["burial"] == 24
    assert not opened
    next(b for b in app.button if b.label == "Full report").click().run()
    assert not app.exception and opened == [observation]
    assert database.path.read_bytes() == before


def test_inline_reports_require_explicit_selection_and_update_the_pairs(database, design, monkeypatch):
    _pass_design(database, design)
    first = add_saved(database, design, run="first", saved=_interface(design))
    second = add_saved(database, design, run="second", saved=_interface(design, 3))
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    app.button(key="protein-open-interface").click().run()
    assert not app.exception and not app.get("iframe")
    assert not any(b.label == "Full report" for b in app.button)
    key = next(s.key for s in app.selectbox if s.label == "Saved BinderScope assessment")
    for identifier, target in ((second, "A:3"), (first, "A:1")):
        # AppTest does not submit the browser's active tab on selectbox changes.
        app.session_state["data-browser-protein-tab"] = "Analyses"
        app.selectbox(key=key).set_value(identifier).run()
        assert _inline_payload(app)["contacts"][0]["target"] == target


def test_saved_measurements_survive_missing_map(database, design, monkeypatch):
    _pass_design(database, design)
    add_saved(database, design)
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    app.button(key="protein-open-interface").click().run()
    assert not app.exception and not app.get("iframe")
    assert any("residue mappings" in c.value for c in app.caption)
    assert any(e.label == "Saved measurements · BinderScope" for e in app.expander)
    assert any(b.label == "Full report" for b in app.button)


def test_inline_report_is_rechecked_before_exposing_coordinates(database, design, monkeypatch):
    _pass_design(database, design)
    add_saved(database, design, saved=_interface(design))
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    monkeypatch.setattr("mn_molecular_design_studio.binderscope.saved_result", lambda *args: None)
    app.button(key="protein-open-interface").click().run()
    assert not app.exception and not app.get("iframe")
    assert any("no longer accessible" in warning.value for warning in app.warning)
    assert not any(b.label == "Full report" for b in app.button)


def test_open_from_a_saved_result_and_return_to_the_same_source(database, design, monkeypatch):
    _pass_design(database, design)
    app = _app(database, monkeypatch)
    next(b for b in app.button if (b.key or "").startswith("home-open-result:")).click().run()
    scope = app.session_state["data-browser-scope"]
    focused = app.session_state["data-browser-page-selection"]["focused"]
    app.button(key="data-browser-open-partner").click().run()
    assert not app.exception and app.session_state["data-browser-scope"] == "protein"
    assert app.session_state["data-browser-page-selection"]["focused"] == focused
    app.button(key="data-browser-back").click().run()
    assert not app.exception and app.session_state["data-browser-scope"] == scope
    assert app.session_state["data-browser-page-selection"]["focused"] == focused


def test_next_moves_across_pages_without_selecting_neighbors(database, design, monkeypatch):
    _pass_design(database, design)
    _, _, outcomes = inventory(database)
    base = next(row for row in outcomes if row["outcome_kind"] == "Design")
    many = [{**deepcopy(base), "id": f"result-{n}", "display_name": f"Example {n}"} for n in range(52)]
    monkeypatch.setattr("mn_molecular_design_studio.data_browser.saved_results", lambda *args, **kwargs: many)
    app = _app(database, monkeypatch)
    app.button(key="home-card-protein").click().run()
    app.selectbox(key="data-browser-rows-shown").set_value("50").run()
    state = app.session_state["data-browser-page-selection"]
    state["inspected"] = "result-49"
    app.run()
    assert not app.exception
    app.button(key="protein-chevron_right").click().run()
    assert not app.exception
    state = app.session_state["data-browser-page-selection"]
    assert state["focused"] == "result-50" and not state["selected"]
    app.button(key="protein-chevron_left").click().run()
    assert not app.exception and app.session_state["data-browser-page-selection"]["focused"] == "result-49"
