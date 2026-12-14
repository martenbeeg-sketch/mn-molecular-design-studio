"""Private report decisions use step states, never job parameters or molecular data."""
from copy import deepcopy

import pytest

from mn_molecular_design_studio import outcome_routing as routing, pipeline_graph_ui


def graph():
    return {"nodes": [
        {"id": "source", "kind": "all", "x": 0, "y": 0},
        {"id": "choice", "kind": "if", "test": "attention", "x": 100, "y": 0},
        {"id": "loop", "kind": "while", "test": "success", "limit": 2, "x": 200, "y": 0},
        {"id": "check", "kind": "report", "label": "Check", "x": 300, "y": 0},
        {"id": "next", "kind": "report", "label": "Next", "x": 300, "y": 100},
        {"id": "later", "kind": "report", "label": "Later", "x": 300, "y": 200},
    ], "edges": [
        {"source": "source", "port": "out", "target": "choice"},
        {"source": "choice", "port": "then", "target": "check"},
        {"source": "choice", "port": "else", "target": "loop"},
        {"source": "loop", "port": "matched", "target": "next"},
        {"source": "loop", "port": "remaining", "target": "later"},
    ]}


def entries(*states):
    return [{"id": str(i), "label": str(i), "status": state, "attention": state == "failed"}
            for i, state in enumerate(states)]


def test_branches_stop_at_limit_without_dropping_or_repeating_a_row():
    flow = graph()
    rows = entries("failed", "completed", "cached", "completed", "failed")
    before = deepcopy(rows)
    out = routing.evaluate(flow, rows)
    assert rows == before
    assert [row["Report"] for row in out] == ["Check", "Next", "Next", "Later", "Check"]
    assert [row["Step ID"] for row in out] == [str(i) for i in range(len(rows))]
    assert "Then" in out[0]["Route"] and "Remaining" in out[3]["Route"]


def test_while_exits_on_first_mismatch_and_named_source_is_exact():
    flow = graph()
    rows = entries("completed", "running", "completed")
    assert [row["Report"] for row in routing.evaluate(flow, rows)] == ["Next", "Later", "Later"]
    flow["nodes"][0].update(kind="step", step="2")
    out, = routing.evaluate(flow, rows)
    assert out["Step ID"] == "2" and out["Report"] == "Next"
    with pytest.raises(ValueError, match="missing"):
        routing.evaluate(flow, rows[:1])


@pytest.mark.parametrize("change", ["duplicate", "dangling", "bad-port", "cycle", "task", "duplicate-branch",
                                   "fractional", "unbounded", "unknown", "bad-position"])
def test_invalid_graphs_are_rejected(change):
    flow = graph()
    match change:
        case "duplicate": flow["nodes"].append(flow["nodes"][0])
        case "dangling": flow["edges"].pop()
        case "bad-port": flow["edges"][1]["port"] = "output"
        case "cycle": flow["edges"][3]["target"] = "choice"
        case "task": flow["nodes"][1]["command"] = "run"
        case "duplicate-branch": flow["edges"].append(flow["edges"][0])
        case "fractional": flow["nodes"][2]["limit"] = 1.5
        case "unbounded": flow["nodes"][2]["limit"] = 0
        case "unknown": flow["nodes"][0]["kind"] = "run"
        case "bad-position": flow["nodes"][0]["x"] = float("nan")
    with pytest.raises(ValueError):
        routing.validate(flow)


def test_preview_is_read_only_and_storage_is_private_revision_guarded(tmp_path, monkeypatch):
    monkeypatch.setattr(routing, "app_home", lambda: tmp_path)
    draft = {"id": "p", "nodes": [{"id": "one", "data": {"label": "First"}}]}
    event = {"id": "query", "pipeline": "p", "flow": graph(), "action": "preview"}
    state = {"one": {"status": "completed", "worker_batch_statuses": {"failed": 1}}}
    preview = pipeline_graph_ui._decision_event(event, "a", draft, state)
    assert preview["preview"]["rows"][0]["Report"] == "Check"
    assert not list(tmp_path.iterdir())
    save = dict(event, action="save")
    reply = pipeline_graph_ui._decision_event(save, "a", draft, state)
    assert reply["revision"] == routing.load("a", "p")["revision"]
    assert not routing.load("b", "p")["revision"] and not routing.load("a", "q")["revision"]
    assert "another tab" in pipeline_graph_ui._decision_event(save, "a", draft, state)["error"]
    assert graph() == routing.load("a", "p")["flow"]
    assert "error" in pipeline_graph_ui._decision_event(dict(event, pipeline="q"), "a", draft, state)
