"""Exercise the data-only review model and student-facing controls without running jobs."""
from dataclasses import asdict

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import review_rules as rules
from mn_molecular_design_studio.review_rules import Rule, compile_rules, review


def _check(*steps, name="Reading", status="valid", issues=0):
    return review(compile_rules([asdict(step) for step in steps]), name=name, identifier="0001",
                  status=status, issues=issues)


def test_order_both_branches_and_prior_decision_are_visible():
    route = Rule(10, "If", "Issues", "at least", "1", "Review", "Ready")
    rename = Rule(20, "If", "Decision", "is", "Ready", "Trim name")
    ready = _check(rename, route, name=" A ")
    assert ready["Name"] == "A" and ready["ID"] == "0001"
    assert ready["Trace"] == "10 else · Ready → 20 then · Trim name"
    flagged = _check(rename, route, name=" A ", issues=2)
    assert flagged["Name"] == flagged["Original name"] == " A "
    assert flagged["Decision"] == "Review"
    assert "20 else" in flagged["Trace"]


def test_loop_exits_on_condition_limit_or_stall_and_never_approves_partial_rows():
    strip = Rule(1, "While", "Name", "starts with", "copy-", "Strip prefix", limit=2)
    mark = Rule(2, "If", "Name", "is blank", then="Review", otherwise="Ready")
    assert _check(strip, mark, name="copy-copy-Card")["Name"] == "Card"
    assert _check(strip, mark, name="copy-copy-Card")["Decision"] == "Ready"
    assert _check(strip, mark, name="copy-copy-copy-Card")["Trace"] == "1 stopped at limit 2"
    assert _check(strip, mark, name="copy-copy-copy-Card")["Decision"] == "Review"
    stalled = Rule(1, "While", "Status", "is", "valid", "Trim name")
    assert "without progress" in _check(stalled, mark)["Trace"]
    assert _check(strip, name="")["Trace"] == "1 repeated 0"


@pytest.mark.parametrize("change", [{"field": "Score"}, {"value": "NaN"}, {"order": False}, {"mode": "Execute"},
    {"then": "Start job"}, {"limit": 999}, {"script": "pass"}, {"otherwise": "Strip prefix"}, {"mode": "While"}])
def test_bad_programs_have_no_side_effects(change):
    row = asdict(Rule(1, "If", "Issues", "is", "0"))
    with pytest.raises(ValueError):
        compile_rules([{**row, **change}])
    with pytest.raises(ValueError, match="different order"):
        compile_rules([row, row])


def test_rule_storage_scope_and_optimistic_revision_guard(monkeypatch, tmp_path):
    monkeypatch.setattr(rules, "app_home", lambda: tmp_path)
    rows = [asdict(Rule(1, "If", "Name", "is blank"))]
    first = rules.save_program("one", "Review", rows)
    assert not rules.load_programs("two")
    with pytest.raises(ValueError, match="Reload"):
        rules.save_program("one", "REVIEW", rows)
    second = rules.save_program("one", "Review", rows, first["revision"])
    with pytest.raises(ValueError, match="Reload"):
        rules.save_program("one", "Review", rows, first["revision"])
    assert rules.load_programs("one") == {"Review": second}
    assert "Reading" not in next(tmp_path.rglob("*.json")).read_text()


def test_editor_preview_save_reopen_and_copy_only_ready_labels(tmp_path, monkeypatch):
    monkeypatch.setattr(rules, "app_home", lambda: tmp_path)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.review_rules_ui import review_draft
graph = {"id":"draft1", "name":"Measurements", "nodes":[
    {"id":"left","data":{"label":"  Read    data  ", "params":{"setting": 3}}},
    {"id":"right","data":{"label":"Output"}},
    {"id":"missing","data":{"label":"  Unconnected  "}}],
    "edges":[{"source":"left","target":"right"}]}
copy = review_draft("user", "studio", [{"graph": graph}])
if copy:
    st.session_state["copy"] = copy
    st.session_state["original"] = graph
""").run()
    assert not app.exception and not app.warning
    assert list(app.dataframe[-1].value["Decision"]) == ["Ready", "Review", "Review"]
    app.text_input[0].set_value("Name checks").run()
    app.button(key="studio-save").click().run()
    assert not app.exception and app.success and "Name checks" in rules.load_programs("user")
    app.selectbox(key="studio-source").select("draft1").run()
    assert not app.exception and not app.warning
    app.button(key="studio-copy").click().run()
    copy, original = app.session_state["copy"], app.session_state["original"]
    assert copy["nodes"][0]["data"] == {"label": "Read data", "params": {"setting": 3}}
    assert original["nodes"][0]["data"]["label"] == "  Read    data  "
    assert copy["nodes"][1:] == original["nodes"][1:] and copy["edges"] == original["edges"]
