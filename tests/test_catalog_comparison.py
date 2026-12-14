"""The admin inventory must describe registration without modifying any live catalog."""
from __future__ import annotations

from copy import deepcopy
import json

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import catalog_comparison as audit


def catalog():
    return {"Tile": {"a" * 64: ["Viewer", "c" * 64], "b" * 64: ["Viewer", "d" * 64]},
            "Node": {"1" * 64: ["Browse", ""]}}


def report():
    return {"reference": "first", "stations": {"first": catalog(), "second": catalog()},
            "schema": 1, "captured": "2026-12-14T08:30:00+00:00"}


def test_equal_counts_and_duplicate_titles_do_not_hide_drift():
    data = report()
    current = catalog()
    current["Tile"]["a" * 64][1] = "f" * 64
    current["Tile"]["b" * 64][0] = "Preview"
    current["Node"]["2" * 64] = current["Node"].pop("1" * 64)
    totals, rows = audit.comparison(data, "second", current)
    assert [r["Differences"] for r in totals] == [0, 4]
    assert len({r["Name"] for r in rows if r["Type"] == "Tile"}) == 2
    assert [r["Inventory"] for r in totals] == ["Snapshot", "Live"]
    assert {row["second"] for row in rows} == {"Renamed", "Links differ", "Missing", "Extra"}
    assert data == report()


def test_current_reference_supersedes_capture_without_modifying_other_stations():
    data = report()
    current = catalog()
    current["Node"].clear()
    totals, rows = audit.comparison(data, "first", current)
    assert totals[0]["Differences"] == 0 and totals[1]["Differences"] == 1
    assert rows[-1]["first"] == "Absent" and rows[-1]["second"] == "Extra"
    assert data == report()


def test_snapshot_is_order_independent_and_filters_internal_nodes(monkeypatch):
    from mn_molecular_design_studio import tool_connections

    nodes = {"a": {"label": "Item A"}, "b": {"label": "Item B"}, "x": {"label": "Unlisted", "hidden": True}}
    item = {"id": "sample", "title": "Sample", "pipeline_operations": ["b", "a", "x", "b"]}
    monkeypatch.setattr(tool_connections, "editor_tool_catalog", lambda: nodes)
    monkeypatch.setattr(tool_connections, "_tiles", lambda: [item])
    first = audit.snapshot()
    assert len(first["Node"]) == 2 and "Unlisted" not in str(first)
    item["pipeline_operations"] = ["a", "b"]
    assert first == audit.snapshot()


def test_report_validation(tmp_path):
    path = tmp_path / "catalog.json"
    good = report()
    path.write_text(json.dumps(good))
    assert audit.read_report(path) == good
    bad = deepcopy(good)
    bad["stations"]["second"]["Tile"]["a" * 64][1] = "wrong"
    for payload in [None, [], bad, dict(good, reference="absent"), dict(good, captured="today"),
                    dict(good, stations={"first": {"Tile": []}})]:
        path.write_text(json.dumps(payload))
        with pytest.raises(ValueError):
            audit.read_report(path)


@pytest.mark.parametrize("role,disabled,mcp", [("user", False, False), ("admin", True, False), ("admin", False, True)])
def test_comparison_is_for_signed_in_administrators_only(role, disabled, mcp):
    script = f"""
from mn_molecular_design_studio.catalog_comparison import render
render({{"role": {role!r}, "disabled": {disabled}, "mcp_session": {mcp}}})
"""
    app = AppTest.from_string(script).run()
    assert not app.exception and not app.expander and not app.dataframe


def test_comparison_loads_only_when_opened_and_handles_bad_snapshot(monkeypatch, tmp_path):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path))
    monkeypatch.setattr(audit.socket, "gethostname", lambda: "SECOND.lab")
    monkeypatch.setattr(audit, "snapshot", catalog)
    app = AppTest.from_string("""
from mn_molecular_design_studio.catalog_comparison import render
render({"role": "admin"})
""").run()
    assert not app.exception and not app.dataframe
    # AppTest does not send an expander's open state back on each rerun.
    def open_panel():
        app.session_state["catalog-comparison"] = True
        app.run()

    open_panel()
    assert app.info
    path = tmp_path / audit.REPORT
    path.write_text("{")
    open_panel()
    assert not app.exception and app.warning
    path.write_text(json.dumps(report()))
    open_panel()
    assert not app.exception and app.success and len(app.dataframe) == 1
    app.checkbox[0].uncheck()
    open_panel()
    assert len(app.dataframe) == 2 and len(app.dataframe[1].value) == 3
