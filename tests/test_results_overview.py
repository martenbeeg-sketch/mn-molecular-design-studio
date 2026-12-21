"""What appears in the default, read-only My Results list."""
import json

from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import results_overview as overview, workspace
from mn_molecular_design_studio.cluster import ui
from mn_molecular_design_studio.run_listing_ui import group_statuses, status_group


def test_local_overview_uses_only_small_current_results_in_the_expected_directory(tmp_path):
    run = tmp_path / "ligand-md" / "md"
    run.mkdir(parents=True)
    path = run / "result.json"
    job = dict(tool="openmm_md", task_group="ligand-md", run_id="md", run_dir=str(run), status="completed")

    def read(**other):
        row = dict(job, result_mtime_ns=path.stat().st_mtime_ns) | other
        return overview.overview_item(row, project="A", tool="MD", local_root=tmp_path)

    path.write_text(json.dumps({"metrics": {"production_ns": 0.05, "private_field": "secret"}}))
    assert "secret" not in repr(read())
    assert read()["facts"] == ["0.05 ns production"]
    assert read(result_mtime_ns=1)["facts"] == ["Open for details"]
    assert read(run_id="../md")["facts"] == ["Open for details"]
    assert read(run_dir=str(tmp_path))["facts"] == ["Open for details"]
    source = path.rename(tmp_path / "another.json")
    path.symlink_to(source)
    assert read()["facts"] == ["Open for details"]
    path.unlink()
    path.write_text(source.read_text() + " " * overview.SUMMARY_LIMIT)
    assert read()["facts"] == ["Open for details"]
    path.write_text("{")
    assert read()["facts"] == ["Open for details"]


def test_untrusted_catalog_fields_are_not_opened_or_given_to_the_client(monkeypatch):
    def unexpected(*args):
        raise AssertionError("no discovery reads")

    monkeypatch.setattr(overview, "_local_details", unexpected)
    row = dict(tool="visual_pipeline", status="completed", metrics={"node_count": 8, "failed_steps": 1},
               candidate_summary={"candidate_count": 42}, run_dir="/private", owner_id="private",
               campaign_name="<b>plain text</b>", job_id="private")
    item = overview.overview_item(row, project="A", tool="Pipeline", files="Offline")
    assert item["facts"] == ["1 failed step", "42 result records"]
    assert item["title"] == row["campaign_name"] and "private" not in repr(item)
    assert item["files"] == "Offline" and item["status"] == "Completed"
    group = overview.overview_item(row, project="A", tool="Pipeline", collection="3/5 complete")
    assert group["facts"] == ["3/5 complete"]
    assert group["action"] == "Jobs"


def test_overview_rejects_stale_pages_invalid_indexes_and_unavailable_actions():
    items = [{"steps": True}, {"steps": False}]
    event = {"index": 0, "action": "steps", "page": "shown"}
    assert overview._choice(event, items, "shown") == (0, "steps")
    assert overview._choice(event, items, "new") is None
    for invalid in [None, -1, 1, 2, False, "0"]:
        assert overview._choice(dict(event, index=invalid), items, "shown") is None
    assert overview._choice(dict(event, action="delete"), items, "shown") is None


def test_quick_statuses_keep_unknowns_and_empty_selections_distinct():
    assert status_group("Waiting For Workstation") == "Active"
    assert status_group("Partial") == "Needs attention"
    assert status_group("Canceled") == "Cancelled"
    assert group_statuses("Other", ["custom", "Failed"]) == ["custom"]
    assert group_statuses("Active", ["Failed"])
    assert group_statuses("All", ["Failed"]) == []


def test_workstation_overview_opens_results_and_steps_by_visible_identity(tmp_path, monkeypatch):
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path))
    root = dict(cluster_job_id="root", node_id="peer", run_id="one", campaign_name="Same", tool="visual_pipeline",
                project_id="p", status="completed", availability="offline")
    child = dict(root, cluster_job_id="child", campaign_id="one", run_id="two", campaign_step="Fit", tool="md")
    rows = [child, dict(root, cluster_job_id="other", run_id="three", tool="md"), root]
    monkeypatch.setattr(ui, "catalog", lambda *a, **kw: ({"items": rows}, True))
    monkeypatch.setattr(workspace, "load_organization", lambda: {"projects": []})
    calls, events = [], []
    monkeypatch.setattr(ui, "_navigate_to_job_details", lambda ref, **kw: calls.append((ref, kw)))
    monkeypatch.setattr(ui, "_render_results_pipeline_steps", lambda members, *a: calls.append(members))

    def render(items, identities, **kw):
        assert len(items) == 2 and items[0]["steps"]
        assert items[0]["files"] == "Last known · Offline"
        assert items[0]["facts"][0] == "1/1 finished"
        return events.pop() if events else None

    monkeypatch.setattr(overview, "render", render)
    app = AppTest.from_string(
        'from mn_molecular_design_studio.cluster.ui import render_runs\n'
        'render_runs({"id":"reader"}, "token", lambda **kw: {"items":[], "total":0})'
    ).run()
    assert not app.exception and not calls and not app.dataframe
    assert app.segmented_control(key="cluster-results-view").value == "Overview"
    for choice in [(0, "open"), (0, "steps"), (1, "open")]:
        events.append(choice)
        app.run()
        assert not app.exception
    assert calls == [("cluster:root", {"final_results": True}), [root, child],
                     ("cluster:other", {"final_results": False})]
