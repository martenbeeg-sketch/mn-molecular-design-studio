"""Run monitoring uses the submitted graph and recorded identities."""
from mn_molecular_design_studio.pipeline_run_results import group_controllers


def test_pipeline_runs_group_only_recorded_children_within_scope():
    parent = dict(run_id="one", node_id="local", owner_id="me", project_id="project")
    child = dict(parent, run_id="two", parent_run_id="one")
    records = [child, dict(parent, run_id="three", parent_run_id="two"), parent,
               dict(parent, run_id="other"), dict(child, owner_id="someone"), dict(child, project_id="other"),
               dict(parent, node_id="peer"), dict(child, node_id="peer")]
    roots = group_controllers(records, "local")
    assert len(roots) == 5
    assert [row["run_id"] for row in roots[0]["children"]] == ["two", "three"]
    assert roots[-1]["children"][0]["node_id"] == "peer"
    assert all(not row["children"] for row in roots[1:-1])
    assert all("children" not in row for row in records)
    cyclic = [dict(parent, parent_run_id="two"), child]
    assert len(group_controllers(cyclic, "local")) == 2
