from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import projects_ui


PROJECTS = [{"id": "p", "name": "Important research", "description": "Keep imported data"},
            {"id": "q", "name": "Smoke comparison", "description": "Not automatic deletion"}]
SCRIPT = '''
from mn_molecular_design_studio import projects_ui as ui
ui.render_projects({"id": "scientist", "role": "user"}, ui._test_projects,
    load_inventory=ui._test_load, on_create=lambda: None,
    on_results=ui._test_results, on_database=ui._test_database, read_only=True)
'''


def setup_ui(monkeypatch):
    calls = []
    monkeypatch.setattr(projects_ui, '_test_projects', PROJECTS, raising=False)
    monkeypatch.setattr(projects_ui, '_test_load', lambda: calls.append('load') or {
        'jobs': [{"run_id": "one", "task_group": "design", "project_id": "p", "status": "completed"}],
        'collections': [{"id": "g", "name": "Imported research", "project_id": "p", "origin": {"type": "file"}}],
    }, raising=False)
    monkeypatch.setattr(projects_ui, '_test_results', lambda project: calls.append(('results', project)), raising=False)
    monkeypatch.setattr(projects_ui, '_test_database', lambda project: calls.append(('database', project)), raising=False)
    return calls


def _detail(script=SCRIPT, project="p"):
    app = AppTest.from_string(script)
    app.session_state["projects-focus"] = project
    return app.run()


def _capture_directory(monkeypatch):
    pages, actions = [], []

    def browser(*, data, **kwargs):
        pages.append(data)
        return {"action": actions.pop(0) if actions else None}

    monkeypatch.setattr(projects_ui.project_browser, "_browser", browser)
    return pages, actions


def test_projects_navigation_cache_and_safe_cleanup_review(monkeypatch):
    calls = setup_ui(monkeypatch)
    app = _detail()
    assert not app.exception
    assert next(button for button in app.button if button.label == 'New project').disabled
    assert [(metric.label, metric.value) for metric in app.metric] == [
        ('Runs', '1'), ('Jobs', '1'), ('Completed', '1'), ('Needs attention', '0')]
    assert not any('nothing is deleted without confirmation' in entry.value for entry in app.markdown)
    assert not any('Confirm' in button.label or 'purge' in button.label for button in app.button)
    app.button(key='projects-results').click().run()
    assert calls == ['load', ('results', 'p')]
    app.button(key='projects-database').click().run()
    assert calls[-1] == ('database', 'p')
    app.button(key='projects-refresh').click().run()
    assert calls.count('load') == 2
    app.selectbox(key='projects-selected').set_value('q').run()
    assert [metric.value for metric in app.metric] == ['0', '0', '0', '0']
    app.segmented_control(key="project-section-q").set_value("Manage").run()
    assert "Cleanup" not in app.segmented_control(key="project-manage-q").options
    app.segmented_control(key="project-manage-q").set_value("Storage & archive").run()
    app.button(key='projects-cleanup-results').click().run()
    assert calls[-1] == ('results', 'q')


def test_project_pending_admission_distinguishes_results_from_library(monkeypatch):
    setup_ui(monkeypatch)
    monkeypatch.setattr(projects_ui, '_test_projects', [dict(PROJECTS[0], library_admission_review={'status': 'pending'})])
    app = _detail()
    assert not app.exception
    assert any('pending admission review' in item.value and 'do not mean a design passed' in item.value for item in app.info)


def test_directory_rechecks_access_before_opening_a_card(monkeypatch):
    calls = setup_ui(monkeypatch)
    pages, actions = _capture_directory(monkeypatch)
    app = AppTest.from_string(SCRIPT).run()
    assert not app.exception and not app.metric
    assert [card["name"] for card in pages[-1]["cards"]] == ["Important research", "Smoke comparison"]
    assert not any("cleanup" in str(button.key) for button in app.button)
    actions.append({"kind": "open", "scope": pages[-1]["scope"], "index": 0})
    monkeypatch.setattr(projects_ui, "_test_projects", [PROJECTS[1]])
    app.run()
    assert not app.exception and not app.metric
    assert [card["name"] for card in pages[-1]["cards"]] == ["Smoke comparison"]
    assert calls.count("load") == 2


def test_revoking_the_open_project_returns_to_directory_without_substitution(monkeypatch):
    setup_ui(monkeypatch)
    pages, _ = _capture_directory(monkeypatch)
    app = _detail()
    monkeypatch.setattr(projects_ui, "_test_projects", [PROJECTS[1]])
    app.run()
    assert not app.exception and not app.metric
    assert any("no longer available" in message.value for message in app.warning)
    assert [card["name"] for card in pages[-1]["cards"]] == ["Smoke comparison"]


def test_inventory_failure_never_looks_like_an_empty_project(monkeypatch):
    setup_ui(monkeypatch)
    def unavailable():
        raise OSError('Workstation unavailable')
    monkeypatch.setattr(projects_ui, '_test_load', unavailable)
    app = AppTest.from_string(SCRIPT).run()
    assert not app.exception
    assert app.error
    assert not app.metric
    assert not any(button.label == 'Review and select runs in My results' for button in app.button)


def test_sidebar_order_and_navigation_preserve_account_controls():
    app = AppTest.from_string('''
import streamlit as st
from mn_molecular_design_studio.navigation import render_workspace_navigation
with st.sidebar:
    render_workspace_navigation({"id": "admin", "role": "admin"})
''').run()
    assert [button.label for button in app.sidebar.button] == [
        'Tools', 'Projects', 'Datasets', 'Pipelines', 'My Results', 'Data Browser', 'Users & access', 'Account',
    ]
    assert len(app.sidebar.get('divider')) == 1
    app.button(key='nav-projects').click().run()
    assert app.session_state['page'] == 'Projects'
    app.session_state['selected_workflow'] = 'previous-tool'
    app.session_state['selected_workflow_group'] = 'previous-group'
    app.session_state['selected_workflow_engine'] = 'previous-engine'
    app.session_state['page'] = 'Workflow setup'
    app.run()
    assert app.sidebar.button[0].proto.type == 'primary'
    app.button(key='nav-all-tools').click().run()
    assert app.session_state['page'] == 'All tools'
    assert 'selected_workflow' not in app.session_state
    assert 'selected_workflow_group' not in app.session_state
    assert 'selected_workflow_engine' not in app.session_state
    assert app.sidebar.button[0].proto.type == 'primary'


def test_student_sidebar_starts_with_tools_and_keeps_project_links():
    app = AppTest.from_string('''
import streamlit as st
from mn_molecular_design_studio.navigation import render_workspace_navigation
with st.sidebar:
    render_workspace_navigation({"id": "student", "role": "user"})
''').run()
    assert not app.exception
    assert [button.label for button in app.sidebar.button] == [
        'Tools', 'Projects', 'Datasets', 'Pipelines', 'My Results', 'Data Browser', 'Account',
    ]
    assert app.button(key='nav-projects').proto.type == 'primary'
    app.sidebar.button[0].click().run()
    assert app.session_state['page'] == 'All tools'


def test_project_run_pagination_and_clamping_after_refresh(monkeypatch):
    setup_ui(monkeypatch)
    jobs = [{"task_group": "design", "run_id": str(index), "project_id": "p", "status": "completed"}
            for index in range(53)]
    monkeypatch.setattr(projects_ui, '_test_load', lambda: {'jobs': list(jobs), 'collections': []})
    app = _detail()
    assert not app.exception
    app.segmented_control(key="project-section-p").set_value("Runs").run()
    assert len(app.dataframe[0].value) == 25
    app.number_input(key='projects-runs-page-p').set_value(3).run()
    assert len(app.dataframe[0].value) == 3
    del jobs[26:]
    app.button(key='projects-refresh').click().run()
    assert not app.exception
    assert app.number_input(key='projects-runs-page-p').value == 2
    assert len(app.dataframe[0].value) == 1


def test_project_handoff_scopes_shared_results_and_drops_stale_purge(monkeypatch, tmp_path):
    from mn_molecular_design_studio import workspace
    from mn_molecular_design_studio.cluster import ui

    setup_ui(monkeypatch)
    monkeypatch.setenv('MDS_CLUSTER_HOME', str(tmp_path / 'cluster'))
    monkeypatch.setenv('MN_MOLECULAR_DESIGN_STUDIO_HOME', str(tmp_path / 'studio'))
    monkeypatch.setattr(workspace, 'load_organization', lambda: {'projects': PROJECTS})
    jobs = [{'cluster_job_id': project, 'node_id': 'remote', 'project_id': project,
             'campaign_name': 'Job ' + project, 'status': 'completed'} for project in ('p', 'q')]
    monkeypatch.setattr(ui, 'catalog', lambda *args, **kwargs: ({'items': jobs, 'total': 2}, False))
    app = _detail('''
import streamlit as st
from mn_molecular_design_studio import projects_ui as ui
from mn_molecular_design_studio.navigation import open_project_results
from mn_molecular_design_studio.cluster.ui import render_runs
def results(project_id):
    open_project_results(st.session_state, project_id)
    st.rerun()
if st.session_state.get('page') == 'My runs':
    render_runs({'id': 'scientist'}, 'token', lambda **kwargs: {'items': [], 'total': 0})
else:
    ui.render_projects({'id': 'scientist'}, ui._test_projects, load_inventory=ui._test_load,
        on_create=lambda: None, on_results=results, on_database=lambda project_id: None)
''')
    app.segmented_control(key="project-section-p").set_value("Manage").run()
    app.segmented_control(key="project-manage-p").set_value("Storage & archive").run()
    app.session_state['cluster-results-selected'] = {'q': jobs[1]}
    app.session_state['cluster-results-pending-remove-and-purge'] = [jobs[1]]
    app.button(key='projects-cleanup-results').click().run()
    assert not app.exception
    app.segmented_control(key="cluster-results-view").set_value("Table").run()
    assert not app.exception
    assert app.selectbox(key='cluster-results-project').value == 'p'
    assert list(app.dataframe[0].value.index) == ['p']
    assert not app.session_state['cluster-results-selected']
    assert not any(button.label == 'Confirm removal and purge' for button in app.button)


def test_connected_execution_panel_and_cancellation_preserve_upstream_and_scope(monkeypatch):
    calls = []
    jobs = [{'node_id': 'node', 'task_group': 'design', 'run_id': name, 'project_id': 'p', 'owner_id': 'scientist',
             'status': 'queued', 'campaign_name': name} for name in ('design', 'analysis', 'unrelated')]
    jobs[1].update(upstream_task_group='design', upstream_run_id='design')
    monkeypatch.setattr(projects_ui, '_test_projects', [PROJECTS[0]], raising=False)
    monkeypatch.setattr(projects_ui, '_test_load', lambda: {'jobs': jobs, 'collections': []}, raising=False)
    monkeypatch.setattr(projects_ui, '_test_cancel', lambda row: calls.append(row['run_id']) or {'downstream_count': 1}, raising=False)
    app = _detail('''
from mn_molecular_design_studio import projects_ui as ui
ui.render_projects({'id': 'scientist'}, ui._test_projects, load_inventory=ui._test_load,
    on_create=lambda: None, on_results=lambda project: None, on_database=lambda project: None,
    on_cancel=ui._test_cancel)
''')
    assert not app.exception
    assert app.metric[0].value == '2'
    app.segmented_control(key="project-section-p").set_value("Runs").run()
    from mn_molecular_design_studio.projects import project_inventory
    connected = next(run for run in project_inventory(PROJECTS[:1], jobs, [])['p']['logical_runs'] if run['job_count'] == 2)
    app.selectbox(key='projects-inspect-run-p').set_value(connected['id']).run()
    assert 'Depends on' in app.dataframe[1].value.columns
    next(button for button in app.button if button.label == 'Cancel selected job + downstream').click().run()
    assert not app.exception and len(calls) == 1
    assert any('1 recorded downstream' in entry.value for entry in app.success)

def test_return_to_projects_keeps_selection_and_filters_and_new_project_gets_focus(monkeypatch):
    setup_ui(monkeypatch)
    app = AppTest.from_string('''
import streamlit as st
from mn_molecular_design_studio import projects_ui as ui
if st.session_state.get("page") == "away":
    st.button("Return", key="back", on_click=st.session_state.update, args=({"page": "Projects"},))
else:
    def leave(project):
        st.session_state["page"] = "away"
        st.rerun()
    ui.render_projects({"id": "scientist"}, ui._test_projects, load_inventory=ui._test_load,
        on_create=lambda: None, on_results=leave, on_database=leave, read_only=True)
''').run()
    # Open a card from the browser, visit another workspace, and return.
    pages, actions = _capture_directory(monkeypatch)
    app.run()
    view = {"query": "smoke", "order": "name", "filter": "current", "page": 0}
    actions.append({"kind": "open", "scope": pages[-1]["scope"], "index": 1, "view": view})
    app.run()
    app.button(key="projects-results").click().run()
    app.button(key="back").click().run()
    assert not app.exception
    assert app.selectbox(key="projects-selected").value == "q"
    app.button(key="projects-back").click().run()
    assert pages[-1]["restore"] == view
    app.session_state["projects-focus"] = "p"
    app.run()
    assert not app.exception
    assert app.selectbox(key="projects-selected").value == "p"
    app.button(key="projects-back").click().run()
    assert pages[-1]["restore"]["query"] == ""


def test_project_pipeline_link_keeps_drafts_and_clears_previous_deep_link():
    from mn_molecular_design_studio.navigation import open_project_pipelines

    state = {"visual-pipeline-shared-template-open": {"id": "old"},
             "visual-pipeline-old-graph": {"draft": True},
             "project-pending-selection": {"other": "keep"}}
    params = {"pipeline": "draft", "pipeline_project": "old", "other": "keep"}
    open_project_pipelines(state, "p", params)
    assert params == {"other": "keep"}
    assert "visual-pipeline-shared-template-open" not in state
    assert state["visual-pipeline-old-graph"] == {"draft": True}
    assert state["visual-pipeline-p-view"] == "library"
    assert state["project-pending-selection"] == {"other": "keep", "visual-pipeline-project-id": "p"}


def test_project_tool_handoff_uses_the_selected_project_only_on_launch():
    from mn_molecular_design_studio import tool_browser_ui, tool_presets_ui

    rows, _ = tool_presets_ui.tile_rows(None)
    state = {"tools-project": ("a", "project1")}
    assert tool_browser_ui.open_tile(state, rows, rows[0]["key"])
    assert state.pop("tool-project-default") == ("a", "project1")
    state.pop("tools-project")
    assert tool_browser_ui.open_tile(state, rows, rows[0]["key"])
    assert "tool-project-default" not in state


def test_current_job_counts_and_run_states_do_not_present_paused_or_waiting_as_running(monkeypatch):
    setup_ui(monkeypatch)
    jobs = [{"project_id": "p", "task_group": "design", "run_id": state, "status": state}
            for state in ("completed", "paused", "queued", "running", "failed", "cancelled", "unknown")]
    jobs += [dict(jobs[1], run_id="hidden", hidden=True),
             dict(jobs[0], run_id="old", data_state="not_found", history_label="Retired")]
    monkeypatch.setattr(projects_ui, "_test_load", lambda: {"jobs": jobs})
    app = _detail()
    assert not app.exception
    assert [metric.value for metric in app.metric] == ["7", "7", "1", "1"]
    assert any("1 running · 1 waiting · 1 paused · 1 cancelled · 1 other" in c.value for c in app.caption)
    assert any("1 hidden · 1 retired" in c.value for c in app.caption)
    app.segmented_control(key="project-section-p").set_value("Runs").run()
    assert set(app.dataframe[0].value["Status"]) == {
        "Completed", "Paused", "Waiting", "Running", "Failed", "Cancelled", "Other"}
    assert len(app.selectbox(key="projects-inspect-run-p").options) == 7


def test_recent_activity_is_grouped_sorted_and_limited_to_visible_project_updates(monkeypatch):
    setup_ui(monkeypatch)
    pages, _ = _capture_directory(monkeypatch)
    base = dict(project_id="p", task_group="tool", status="completed", created_at="2026-11-03T08:30:00Z")
    jobs = [
        dict(base, run_id="parent", campaign_name="Combined", tool="visual_pipeline", job_code="PARENT"),
        dict(base, run_id="child", parent_run_id="parent", updated_at="2026-12-01T10:00:00Z"),
        dict(base, run_id="other", updated_at="2026-12-01T11:00:00+02:00", campaign_name="Earlier"),
        dict(base, run_id="hide", campaign_name="Hidden", hidden=True, updated_at="2026-12-02T09:00:00Z"),
        dict(base, run_id="retired", campaign_name="Retired", data_state="not_found", history_label="Retired"),
        dict(base, run_id="missing", campaign_name="Undated", created_at="unknown"),
        dict(base, run_id="private", campaign_name="Private", project_id="secret"),
    ]
    monkeypatch.setattr(projects_ui, "_test_load", lambda: {"jobs": jobs})
    app = AppTest.from_string(SCRIPT).run()
    assert not app.exception
    p, q = pages[-1]["cards"]
    assert [r["name"] for r in p["recent"]] == ["Combined", "Earlier"]
    assert p["recent"][0]["jobs"] == 2 and p["recent"][0]["code"] == "PARENT"
    assert p["updated"] == p["recent"][0]["updated"]
    assert not q["recent"]
    assert all(not {"run_id", "owner_id", "node_id", "run_dir"} & set(row) for row in p["recent"])


def test_activity_click_rechecks_target_and_opens_pipeline_root_with_scoped_results(monkeypatch):
    setup_ui(monkeypatch)
    pages, actions = _capture_directory(monkeypatch)
    base = dict(project_id="p", task_group="task", status="completed", created_at="2026-12-02T12:00:00Z")
    jobs = [dict(base, run_id="root", tool="visual_pipeline"), dict(base, run_id="child", parent_run_id="root")]
    monkeypatch.setattr(projects_ui, "_test_load", lambda: {"jobs": list(jobs)})
    app = AppTest.from_string(SCRIPT).run()
    event = {"kind": "recent", "scope": pages[-1]["scope"], "index": 0, "key": pages[-1]["cards"][0]["recent"][0]["key"]}
    actions.append(dict(event, index=1))
    app.run()
    assert app.warning and "selected-job-reference" not in app.session_state
    app.session_state["pipeline-step-return"] = {"parent": "stale"}
    actions.append(event)
    app.run()
    assert not app.exception and app.session_state["page"] == "Job details"
    assert app.session_state["selected-job-reference"] == app.session_state["pipeline-final-results-reference"] == "task/root"
    assert "pipeline-step-return" not in app.session_state
    assert app.session_state["results-project-filter"] == "p"
    jobs[:] = [dict(base, run_id="replacement")]
    actions.append(event)
    app.button(key="projects-refresh").click().run()
    assert app.warning and app.session_state["selected-job-reference"] == "task/root"


def test_recent_group_uses_latest_job_and_keeps_remote_reference(monkeypatch):
    from mn_molecular_design_studio import navigation, projects
    from mn_molecular_design_studio.cluster import config

    monkeypatch.setattr(config, "identity", lambda: "local")
    base = dict(project_id="p", studio_run_id="batches", status="completed", node_id="peer", task_group="tool")
    jobs = [dict(base, run_id="first", created_at="2026-12-01T12:00:00Z"),
            dict(base, run_id="last", completed_at="2026-12-02T12:00:00Z", cluster_job_id="peer-job")]
    item = projects.project_inventory(PROJECTS, jobs, [])["p"]
    (visible, target), = projects_ui.project_browser._recent(item["activity"])
    assert visible["latestJob"] and target["run_id"] == "last"
    state = {}
    navigation.open_project_job(state, "p", target)
    assert state["selected-job-reference"] == "cluster:peer-job" and state["cluster-results-project"] == "p"
    assert state["pipeline-final-results-reference"] is None


def test_card_shortcuts_dispatch_only_to_the_chosen_project(monkeypatch):
    calls = setup_ui(monkeypatch)
    pages, actions = _capture_directory(monkeypatch)
    app = AppTest.from_string(SCRIPT).run()
    assert pages[-1]["cards"][1]["shortcuts"] == ["results", "database"]
    for kind in ("results", "database", "tools", "pipelines", "datasets", "cleanup"):
        actions.append({"kind": kind, "scope": pages[-1]["scope"], "index": 1})
        app.run()
        assert not app.exception
    assert calls == ["load", ("results", "q"), ("database", "q")]
    assert "projects-detail" not in app.session_state
    assert "tools-project" not in app.session_state
    assert "project-pending-selection" not in app.session_state


def test_archived_and_locked_projects_keep_data_links_and_cannot_start_new_work(monkeypatch):
    setup_ui(monkeypatch)
    pages, actions = _capture_directory(monkeypatch)
    app = AppTest.from_string(SCRIPT.replace(
        "read_only=True", "on_datasets=lambda p: None, preset_selector=lambda: None")).run()
    assert pages[-1]["cards"][0]["shortcuts"] == ["results", "database", "datasets", "tools", "pipelines"]
    scope = pages[-1]["scope"]
    monkeypatch.setattr(projects_ui, "_test_projects", [
        dict(PROJECTS[0], archived_at="2026-12-01"), dict(PROJECTS[1], lifecycle={"status": "running"})])
    for index in (0, 1):
        for kind in ("pipelines", "tools"):
            actions.append({"kind": kind, "scope": scope, "index": index})
            app.run()
            assert not app.exception
            assert pages[-1]["cards"][index]["shortcuts"] == ["results", "database", "datasets"]
            assert "tools-project" not in app.session_state
            assert "project-pending-selection" not in app.session_state
    actions.append({"kind": "open", "scope": scope, "index": 0})
    app.run()
    assert app.button(key="projects-pipelines").disabled and app.button(key="projects-browse-tools").disabled
    assert not app.button(key="projects-results").disabled


def test_project_return_requires_same_account_and_current_access():
    script = """
import streamlit as st
from mn_molecular_design_studio.navigation import render_project_return
render_project_return({"id": "viewer"}, [{"id": "p", "name": "Research"}])
"""
    for actor, pid in (("other", "p"), ("viewer", "revoked")):
        app = AppTest.from_string(script)
        app.session_state["project-origin"] = (actor, pid)
        app.run()
        assert not app.exception and not app.button
        assert "project-origin" not in app.session_state
    app = AppTest.from_string(script)
    app.session_state["project-origin"] = ("viewer", "p")
    app.session_state["projects-inventory"] = {"old": True}
    app.session_state["tools-project"] = ("viewer", "p")
    app.run().button(key="project-return").click().run()
    assert app.session_state["page"] == "Projects" and app.session_state["projects-detail"] == "p"
    assert not any(key in app.session_state for key in ("tools-project", "projects-inventory", "project-origin"))


def test_overview_has_project_activity_but_no_background_management(monkeypatch):
    setup_ui(monkeypatch)
    pages, _ = _capture_directory(monkeypatch)
    app = _detail()
    assert pages[-1]["recentOnly"] and [card["name"] for card in pages[-1]["cards"]] == ["Important research"]
    assert not any("projects-archive" in str(button.key) for button in app.button)
    app.segmented_control(key="project-section-p").set_value("Manage").run()
    assert not any(b.key == "projects-archive-p" for b in app.button)
    app.segmented_control(key="project-manage-p").set_value("Storage & archive").run()
    assert app.button(key="projects-archive-p").disabled
    app.selectbox(key="projects-selected").set_value("q").run()
    assert app.segmented_control(key="project-section-q").value == "Overview"
    assert not any("projects-archive" in str(button.key) for button in app.button)


def test_tool_shortcut_respects_assigned_tiles_and_project(monkeypatch):
    from mn_molecular_design_studio import tool_presets_ui

    setup_ui(monkeypatch)
    rows, _ = tool_presets_ui.tile_rows(None)
    tile = next(row for row in rows if row.get("workflow") and not row["group_id"])
    preset = {"tiles": [tile["key"]], "nodes": []}
    app = _detail(SCRIPT.replace("read_only=True", f"preset_selector=lambda: {preset!r}"))
    assert not app.exception
    assert app.selectbox(key="project-tile").options == [tile["display_title"]]
    app.selectbox(key="project-tile").set_value(tile["key"]).run()
    app.button(key="project-setup").click().run()
    assert not app.exception
    assert app.session_state["selected_workflow"] == tile["workflow"]
    assert app.session_state["page"] == "Workflow setup"
    assert app.session_state["tool-project-default"] == app.session_state["project-origin"] == ("scientist", "p")


def test_project_pipelines_are_scoped_searchable_and_open_the_verified_revision(monkeypatch, tmp_path):
    from mn_molecular_design_studio import pipeline_graph as graph

    setup_ui(monkeypatch)
    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    for project, owner in (("p", "other"), ("q", "scientist")):
        graph.save_definition(graph.new_graph(), owner, project)
    for move in ("archived", "trashed"):
        draft = graph.save_definition(graph.new_graph(), "scientist", "p")
        getattr(graph, "set_draft_" + move)("scientist", "p", draft["graph"]["id"],
                                            expected_revision=draft["revision"], **{move: True})
    first = graph.new_graph()
    first["nodes"][0]["data"]["label"] = "Special input"
    saved = graph.save_definition(first, "scientist", "p", version=True)
    graph.save_definition(dict(graph.new_graph(), name="Another pipeline"), "scientist", "p")
    app = _detail(SCRIPT.replace("read_only=True", "read_only=False"))
    app.segmented_control(key="project-section-p").set_value("Pipelines").run()
    assert not app.exception
    assert len(app.selectbox(key="project-pipeline-selected-p").options) == 2
    app.text_input(key="project-pipeline-query-p").set_value("special input").run()
    assert len(app.selectbox(key="project-pipeline-selected-p").options) == 1
    app.button(key="project-pipeline-open-" + saved["revision"]).click().run()
    assert not app.exception
    assert app.session_state["visual-pipeline-p-graph"] == saved["graph"]
    assert app.session_state["visual-pipeline-p-draft-base"] == (first["id"], saved["revision"])
    assert app.session_state["project-pending-selection"]["visual-pipeline-project-id"] == "p"
    assert app.session_state["project-origin"] == ("scientist", "p")
    assert app.session_state["visual-pipeline-p-view"] == "editor"
    app.button(key="project-pipeline-runs-" + saved["revision"]).click().run()
    assert app.session_state["visual-pipeline-p-view"] == "runs"
    app.button(key="project-pipeline-new").click().run()
    draft = app.session_state["visual-pipeline-p-graph"]
    assert draft["id"] != first["id"] and draft["nodes"] == []
    assert app.session_state["visual-pipeline-p-guided-open"] == draft["id"]
    assert len(graph.list_definitions("scientist", "p")) == 2


def test_resume_keeps_local_edits_and_handles_a_read_only_project(monkeypatch, tmp_path):
    from mn_molecular_design_studio import pipeline_graph as graph

    setup_ui(monkeypatch)
    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    saved = graph.save_definition(graph.new_graph(), "scientist", "p")
    app = _detail(SCRIPT.replace("read_only=True", "read_only=False"))
    current = dict(saved["graph"], name="Unsaved")
    app.session_state["visual-pipeline-p-graph"] = current
    app.session_state["visual-pipeline-p-draft-base"] = (current["id"], saved["revision"])
    app.segmented_control(key="project-section-p").set_value("Pipelines").run()
    assert not app.exception
    for action in ("new", "open", "runs", "library"):
        assert next(b for b in app.button if str(b.key).startswith("project-pipeline-" + action)).disabled
    app.session_state["pipeline-pending-draft"] = {"project_id": "p", "graph": graph.new_graph()}
    app.run()
    assert app.button(key="project-pending-pipeline").disabled
    app.button(key="project-dismiss-pending").click().run()
    app.button(key="project-pipeline-resume").click().run()
    assert app.session_state["visual-pipeline-p-view"] == "editor"
    assert app.session_state["visual-pipeline-p-graph"] == current
    assert graph.list_definitions("scientist", "p")[0]["graph"]["name"] != "Unsaved"
    monkeypatch.setattr(projects_ui, "_test_projects", [dict(PROJECTS[0], archived_at="2026-03-01")])
    app.run()
    assert not app.exception
    assert [b.key for b in app.button if str(b.key).startswith("project-pipeline-")] == ["project-pipeline-library"]


def test_project_runs_find_matching_job_and_open_its_remote_reference_or_pipeline(monkeypatch):
    setup_ui(monkeypatch)
    base = dict(project_id="p", task_group="task", owner_id="scientist", status="completed", node_id="peer",
                node_name="Peer station", campaign_name="Repeated")
    jobs = [dict(base, run_id="parent", tool="visual_pipeline", job_code="PARENT", cluster_job_id="root-id"),
            dict(base, run_id="child", parent_run_id="parent", status="failed", tool="child_tool",
                 job_code="STEP", cluster_job_id="child-id"),
            dict(base, run_id="other", job_code="SECOND"),
            dict(base, run_id="hidden", status="failed", hidden=True),
            dict(base, run_id="secret", status="failed", project_id="q")]
    monkeypatch.setattr(projects_ui, "_test_load", lambda: {"jobs": jobs})
    app = _detail()
    app.segmented_control(key="project-section-p").set_value("Runs").run()
    assert not app.exception
    assert len(set(app.selectbox(key="projects-inspect-run-p").options)) == 2
    app.selectbox(key="projects-job-status-p").set_value("Needs attention").run()
    app.text_input(key="projects-run-query-p").set_value("peer step").run()
    assert not app.exception and len(app.dataframe[0].value) == 1
    assert len(next(box for box in app.selectbox if box.label == "Matching jobs").options) == 1
    next(b for b in app.button if b.label == "Open job").click().run()
    assert app.session_state["selected-job-reference"] == "cluster:child-id"
    assert app.session_state["pipeline-final-results-reference"] is None
    next(b for b in app.button if b.label == "Open run").click().run()
    assert app.session_state["selected-job-reference"] == "cluster:root-id"
    assert app.session_state["pipeline-final-results-reference"] == "cluster:root-id"
    assert app.session_state["project-origin"] == ("scientist", "p")
    app.text_input(key="projects-run-query-p").set_value("missing").run()
    assert not app.exception and not app.dataframe


def test_refresh_does_not_redirect_a_click_to_a_replacement_job_or_draft(monkeypatch, tmp_path):
    from mn_molecular_design_studio import pipeline_graph as graph

    setup_ui(monkeypatch)
    jobs = [dict(project_id="p", task_group="task", run_id="first", status="completed")]
    monkeypatch.setattr(projects_ui, "_test_load", lambda: {"jobs": list(jobs)})
    monkeypatch.setattr(graph, "app_home", lambda: tmp_path)
    app = _detail(SCRIPT.replace("read_only=True", "read_only=False"))
    app.segmented_control(key="project-section-p").set_value("Runs").run()
    jobs[:] = [dict(jobs[0], run_id="replacement")]
    app.session_state["projects-inventory"] = {}
    next(b for b in app.button if b.label == "Open run").click().run()
    assert not app.exception and "selected-job-reference" not in app.session_state
    draft = graph.save_definition(graph.new_graph(), "scientist", "p")
    app.segmented_control(key="project-section-p").set_value("Pipelines").run()
    graph.save_definition(dict(draft["graph"], name="Updated elsewhere"), "scientist", "p",
                          expected_revision=draft["revision"])
    app.button(key="project-pipeline-open-" + draft["revision"]).click().run()
    assert not app.exception and "visual-pipeline-p-graph" not in app.session_state
    assert "Updated elsewhere" in app.selectbox(key="project-pipeline-selected-p").options[0]


def test_storage_returns_to_the_same_panel_and_hides_admin_controls(monkeypatch):
    setup_ui(monkeypatch)
    app = _detail("""
import streamlit as st
from mn_molecular_design_studio import projects_ui as ui
from mn_molecular_design_studio.navigation import render_project_return

user = {"id": "scientist", "role": "user"}
def results(project):
    st.session_state["page"] = "My runs"
    st.rerun()
if st.session_state.get("page") == "My runs":
    render_project_return(user, ui._test_projects)
else:
    ui.render_projects(user, ui._test_projects, load_inventory=ui._test_load,
        on_create=lambda: None, on_results=results, on_database=lambda project: None)
""")
    app.segmented_control(key="project-section-p").set_value("Manage").run()
    assert app.segmented_control(key="project-manage-p").options == ["Settings & access", "Storage & archive"]
    app.segmented_control(key="project-manage-p").set_value("Storage & archive").run()
    app.button(key="projects-cleanup-results").click().run()
    app.button(key="project-return").click().run()
    assert not app.exception
    assert app.segmented_control(key="project-manage-p").value == "Storage & archive"
    assert not any(b.label == "Prepare cleanup review" for b in app.button)


def test_review_attention_opens_only_matching_jobs_and_clears_old_search(monkeypatch):
    setup_ui(monkeypatch)
    pages, actions = _capture_directory(monkeypatch)
    projects = [dict(PROJECTS[0], entity_properties={"tags": "priority", "notes": "long notes"}), PROJECTS[1]]
    monkeypatch.setattr(projects_ui, "_test_projects", projects)
    jobs = [dict(run_id=state, task_group="group", project_id="p", status=state, node_name="Peer")
            for state in ("completed", "failed", "running")]
    monkeypatch.setattr(projects_ui, "_test_load", lambda: {"jobs": jobs})
    app = AppTest.from_string(SCRIPT).run()
    card = pages[-1]["cards"][0]
    assert card["tags"] == "priority" and "long notes" not in str(card)
    actions.append({"kind": "attention", "index": 1, "scope": pages[-1]["scope"]})
    app.run()
    assert "projects-detail" not in app.session_state
    app.session_state["projects-run-query-p"] = "old search"
    actions.append({"kind": "attention", "index": 0, "scope": pages[-1]["scope"]})
    app.run()
    assert not app.exception
    assert app.selectbox(key="projects-job-status-p").value == "Needs attention"
    assert app.text_input(key="projects-run-query-p").value == ""
    assert len(app.selectbox(key="projects-inspect-run-p").options) == 1
    assert any("Peer" in text.value for text in app.text)
    app.selectbox(key="projects-job-status-p").set_value("All").run()
    app.segmented_control(key="project-section-p").set_value("Overview").run()
    app.button(key="project-review-attention").click().run()
    assert app.selectbox(key="projects-job-status-p").value == "Needs attention"


def test_card_return_restores_directory_and_rechecks_project_access(monkeypatch):
    setup_ui(monkeypatch)
    pages, actions = _capture_directory(monkeypatch)
    app = AppTest.from_string(SCRIPT).run()
    actions.append({"kind": "database", "index": 0, "scope": pages[-1]["scope"], "view": {"query": "Important"}})
    app.run()
    origin = app.session_state["project-origin"]
    assert app.session_state["projects-browser-view"]["query"] == "Important"
    script = """
from mn_molecular_design_studio.navigation import render_project_return
render_project_return({"id": "scientist"}, [{"id": "p", "name": "Research"}])
"""
    app = AppTest.from_string(script)
    app.session_state["project-origin"] = ("scientist", "q", "directory")
    assert not app.run().button
    app.session_state["project-origin"] = origin
    app.run().button(key="project-return").click().run()
    assert app.session_state["page"] == "Projects"
    assert "project-origin" not in app.session_state and "projects-detail" not in app.session_state


def test_grouping_is_reused_only_for_the_current_access_snapshot(monkeypatch):
    setup_ui(monkeypatch)
    calls = []
    inventory = projects_ui.project_inventory

    def counted(projects, *args):
        calls.append([p["id"] for p in projects])
        return inventory(projects, *args)

    monkeypatch.setattr(projects_ui, "project_inventory", counted)
    app = _detail()
    app.segmented_control(key="project-section-p").set_value("Runs").run()
    app.text_input(key="projects-run-query-p").set_value("one").run()
    monkeypatch.setattr(projects_ui, "_test_projects", [dict(PROJECTS[0], name="Renamed", archived_at="today"), PROJECTS[1]])
    app.run()
    assert app.title[0].value == "Renamed" and any("Archived project" in x.value for x in app.info)
    assert calls == [["p", "q"]]
    app.button(key="projects-refresh").click().run()
    app.session_state["projects-inventory"]["loaded_at"] -= 61
    app.run()
    monkeypatch.setattr(projects_ui, "_test_projects", PROJECTS[:1])
    app.run()
    assert not app.exception
    assert calls == [["p", "q"]] * 3 + [["p"]]
    assert set(app.session_state["projects-inventory"]["items"]) == {"p"}


def test_only_storage_and_cleanup_load_fresh_collection_metadata(monkeypatch):
    setup_ui(monkeypatch)
    loaded = []
    groups = [dict(project_id="p", id="a"), dict(project_id="q", id="b")]
    monkeypatch.setattr(projects_ui, "_test_groups", lambda: loaded.append(1) or groups, raising=False)
    app = _detail(SCRIPT.replace("read_only=True", "load_collections=ui._test_groups, read_only=True"))
    app.segmented_control(key="project-section-p").set_value("Runs").run()
    app.segmented_control(key="project-section-p").set_value("Manage").run()
    assert not loaded
    app.segmented_control(key="project-manage-p").set_value("Storage & archive").run()
    assert loaded == [1] and any("1 project-owned" in x.value for x in app.markdown)
    groups.clear()
    app.run()
    assert loaded == [1, 1] and any("0 project-owned" in x.value for x in app.markdown)

    def offline():
        raise OSError("offline")

    monkeypatch.setattr(projects_ui, "_test_groups", offline)
    app.run()
    assert not app.exception and "Could not verify project collections" in app.error[0].value
    assert not any(b.label == "Measure local storage" for b in app.button)


def test_project_workstation_filter_scopes_matching_jobs_and_keeps_run_context(monkeypatch):
    setup_ui(monkeypatch)
    base = dict(task_group="task", status="failed", project_id="p", run_id="one")
    jobs = [dict(base, node_id="A", node_name="Labs", updated_at="2026-08-21T12:00:00+02:00", status="completed"),
            dict(base, node_id="B", node_name="Office", updated_at="2026-08-21T11:00:00Z",
                 cluster_job_id="remote", availability="cached")]
    monkeypatch.setattr(projects_ui, "_test_load", lambda: dict(
        jobs=jobs, stale=True, remote_incomplete=True, synchronized_at="2026-08-21T13:02:00+02:00"))
    app = _detail()
    assert any("2026-08-21 11:02 UTC" in w.value for w in app.warning)
    app.segmented_control(key="project-section-p").set_value("Runs").run()
    assert not app.exception
    assert app.dataframe[0].value["Workstations"].tolist() == ["Office (last known)", "Labs"]
    machine = "projects-workstation-p"
    app.selectbox(key=machine).set_value("A").run()
    assert len(app.dataframe[0].value) == 1
    app.selectbox(key="projects-job-status-p").set_value("Needs attention").run()
    assert not app.dataframe
    app.segmented_control(key="project-section-p").set_value("Overview").run()
    app.button(key="project-review-attention").click().run()
    assert app.selectbox(key=machine).value == ""
    assert app.dataframe[0].value["Workstations"].tolist() == ["Office (last known)"]
    next(b for b in app.button if b.label == "Open run").click().run()
    assert app.session_state["selected-job-reference"] == "cluster:remote"


def test_offline_review_cannot_prepare_cleanup_and_refresh_clears_warning(monkeypatch):
    setup_ui(monkeypatch)
    data = dict(stale=True, remote_incomplete=True)
    monkeypatch.setattr(projects_ui, "_test_load", lambda: dict(data))
    app = _detail(SCRIPT.replace('"role": "user"', '"role": "admin"'))
    app.segmented_control(key="project-section-p").set_value("Manage").run()
    app.segmented_control(key="project-manage-p").set_value("Cleanup").run()
    assert not app.exception and any("No complete remote job list" in w.value for w in app.warning)
    assert any("before preparing a cleanup" in w.value for w in app.warning)
    data.clear()
    data.update(synchronized_at="2026-08-21T11:00:00Z", cache_write_failed=True)
    app.button(key="projects-refresh").click().run()
    assert not app.exception and any("11:00 UTC" in x.value for x in app.caption)
    assert any("offline use" in x.value for x in app.warning)
    assert not any("before preparing a cleanup" in w.value for w in app.warning)
