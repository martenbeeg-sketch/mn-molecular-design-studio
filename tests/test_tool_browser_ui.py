"""Tools discovery must use the same menu and launch identities as setup."""
import json

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import tool_browser_ui as browser, tool_presets_ui as menus
from mn_molecular_design_studio.cluster import tool_presets as presets


@pytest.fixture(autouse=True)
def workspace(tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(tmp_path / "app"))


def test_card_details_and_launch_use_the_registered_tile_including_modes_and_profiles():
    rows, _ = menus.tile_rows(None)
    inventory, _, _ = menus._inventory()
    items = [browser.catalog_item(row, 30) for row in rows]
    assert [item["id"] for item in items] == list(inventory)
    assert json.loads(json.dumps(items))
    for item, row in zip(items, rows):
        assert item["title"] == row["display_title"]
        assert item["inputs"] == row["tags"]["input_types"]
        assert item["nodes"] == row["node_labels"]
        assert item["references"] == row["references"]
        assert all(ref["url"].startswith("https://") for ref in item["references"])
        assert item["version"] == row.get("engine_version")
        assert item["modes"] == list(row.get("modes", {}))
        assert item["summary"] and item["description"]
        assert "analyze the selected collection" not in item["summary"]
        state = dict(selected_workflow="old", selected_workflow_engine="old", selected_workflow_group="old")
        assert browser.open_tile(state, rows, item["id"])
        assert state["page"] == "Workflow setup"
        assert state.get("selected_workflow") == row.get("workflow")
        assert state.get("selected_workflow_engine") == row.get("optimized_engine")
        assert state.get("selected_workflow_group") == row["group_id"]


def test_setup_guide_maps_each_registered_mode_to_one_visible_tile():
    rows, _ = menus.tile_rows(None)
    for row in rows:
        for mode in row["registered_modes"]:
            state = {"selected_workflow": mode["workflow"], "selected_workflow_group": row["group_id"],
                     "selected_workflow_engine": mode.get("engine_profile")}
            item = browser.setup_item(state, rows)
            assert item["id"] == row["key"]
            assert item["nodes"] == row["node_labels"]
            assert browser.setup_item(state, [r for r in rows if r != row]) is None


def test_task_groups_and_purposes_ignore_custom_category_titles():
    rows, _ = menus.tile_rows(None)
    items = {r["key"]: browser.catalog_item(dict(r, category="Class practical"), 30) for r in rows}
    for key, task in (("analysis.plip", "Analysis"), ("detection.scannet", "Sites"),
                      ("ligand.md.analysis", "Dynamics"), ("library.prepare", "Ligands"),
                      ("design.bindcraft2", "Design"), ("group-boltzgen_fold", "Prediction"),
                      ("ligand.docking.vina", "Docking")):
        assert items[key]["family"] == task
        assert items[key]["category"] == "Class practical"
    for item in items.values():
        if "AlphaFold3" in item["title"].replace(" ", ""):
            assert "AF3" in item["keywords"]
        if "Ligand" in item["modalities"]:
            assert "small molecules" in item["keywords"]
    assert "contacts" in items["analysis.plip"]["summary"]
    assert "shape similarity" in items["analysis.foldseek"]["description"]


APP = """
import streamlit as st
from mn_molecular_design_studio import tool_browser_ui, navigation
if st.session_state.get("page") == "Workflow setup":
    if st.button("Back to Tools"):
        navigation.open_tools(st.session_state)
        st.rerun()
else:
    tool_browser_ui.render_catalog(highlight_days=14)
"""


def capture_browser(*, data, key, **kwargs):
    import streamlit as st

    st.session_state["catalog"] = data
    return {"action": st.session_state.pop("next-action", None)}


def test_student_catalog_only_exposes_assigned_tools_and_rechecks_clicks(monkeypatch):
    doc = presets.initial()
    doc["assignments"] = {}
    doc["assignments"]["student"] = {
        "level": "Beginner", "presets": ["analysis"], "start": "analysis", "overrides": {},
        "tools": {"tiles": ["analysis.plip"], "nodes": []},
    }
    monkeypatch.setattr(presets, "read", lambda: doc)
    monkeypatch.setattr(browser, "_browser", capture_browser)
    app = AppTest.from_string(APP, default_timeout=10)
    app.session_state["_molecular_database_user"] = {"id": "student", "role": "user"}
    app.run()
    assert not app.exception
    for level in ("Beginner", "Advanced"):
        app.selectbox[1].set_value(level).run()
        catalog = app.session_state["catalog"]
        assert not catalog["compare"]
        assert [item["id"] for item in catalog["items"]] == ["analysis.plip"]
        assert catalog["days"] == 14
        app.session_state["next-action"] = {"compare": True, "id": "analysis.foldseek"}
        app.run()
        assert app.warning and not app.exception
        assert "selected_workflow" not in app.session_state
        assert "tools-compare" not in app.session_state
    app.session_state["next-action"] = {"id": "analysis.plip"}
    app.run()
    assert not app.exception
    assert app.session_state["selected_workflow"] == "analysis.plip"


@pytest.mark.parametrize("change", ["back", "different account", "different view"])
def test_return_to_search_is_one_shot_and_scoped_to_the_current_menu(monkeypatch, change):
    monkeypatch.setattr(browser, "_browser", capture_browser)
    app = AppTest.from_string(APP, default_timeout=10)
    app.session_state["_molecular_database_user"] = {"id": "admin", "role": "admin"}
    app.run()
    assert not app.exception
    items = app.session_state["catalog"]["items"]
    item = next(i for i in items if i["id"] == "ligand.md.analysis")
    app.session_state["next-action"] = {
        "id": item["id"],
        "view": {"family": "Dynamics", "query": "MD", "limit": 9999,
                 "inputs": ["MD Trajectory", "unknown", None]},
    }
    app.run()
    assert not app.exception
    assert app.session_state["page"] == "Workflow setup"
    if change == "different account":
        app.session_state["_molecular_database_user"] = {"id": "another", "role": "admin"}
    elif change == "different view":
        app.session_state["tool-filter-version"] = 2
    app.button[0].click().run()
    assert not app.exception
    restored = app.session_state["catalog"]["restore"]
    if change == "back":
        assert restored == {
            "query": "MD", "family": "Dynamics", "limit": len(items), "anchor": item["id"],
            "filters": {"inputs": ["MD Trajectory"]},
        }
    else:
        assert not restored
    assert "tools-return" not in app.session_state


def test_result_previews_follow_the_registered_workflow():
    from mn_molecular_design_studio.studio_layout import _result_preview
    from mn_molecular_design_studio.result_profiles import WORKFLOW_PROFILES
    from mn_molecular_design_studio.result_views import REVIEWS

    rows, _ = menus.tile_rows(None)
    for row in rows:
        for mode in row["registered_modes"]:
            workflow = mode["workflow"]
            outputs, guide = _result_preview(workflow)
            assert 0 < len(outputs) <= 3 and all(outputs)
            assert guide == REVIEWS[WORKFLOW_PROFILES[workflow].key][1]
    assert _result_preview("ligand.docking.vina")[0] == ("Compounds", "Poses", "Scores")
    assert _result_preview("refolding.optimized_prediction")[0] == ("Structures", "Scores", "Confidence data")
    assert _result_preview("ligand.md.analysis")[0] == ("Time series", "Structures", "Contacts")
    assert _result_preview("unknown") == ((), "")
