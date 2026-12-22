from statistics import median
from time import perf_counter

from mn_molecular_design_studio import job_catalog as catalog, result_links as links
from mn_molecular_design_studio.database_browser import library_node
from test_molecular_database_policy import A, B, _make_run, database


def test_return_to_source_in_a_large_catalog(database, monkeypatch):
    _make_run(database, "task", "original")
    # Keep the synthetic rows in SQLite. A reconcile would quite correctly
    # discard fixture jobs that have no corresponding run directories.
    monkeypatch.setattr(catalog, "_reconcile_for_read", lambda root: None)
    root = catalog._root_id(catalog._results_root())
    with catalog._connection() as connection:
        connection.executemany("""
            INSERT INTO jobs (storage_root_id, task_group, run_id, run_relative_path,
                              owner_id, project_id, created_at, tool, hidden, capacity_parent, indexed_at)
            VALUES (?, 'task', ?, ?, ?, 'project-1', '2026-01-01', 'example', ?, ?, '2026-01-01')
        """, ((root, f"job-{i}", f"task/job-{i}", A["id"], i == 1, i == 2) for i in range(5000)))

    def key(run):
        return links.job_key(library_node(database), "task", run, A["id"], "project-1")

    def no_details(*args, **kwargs):
        raise AssertionError("Source lookup must not expand complete job records or open run files")

    monkeypatch.setattr(catalog, "_catalog_item", no_details)
    visible = catalog.iter_visible_job_identities(access_owner_id=A["id"], accessible_project_ids=["project-1"])
    assert sum(1 for _ in visible) == 4999  # Original plus 4,998 visible synthetic jobs.
    # Force a full traversal regardless of catalog ordering.
    timings = []
    for _ in range(3):
        start = perf_counter()
        assert links.source_reference(database, A, key("missing"), "") is None
        timings.append(perf_counter() - start)
    print(f"5,000 jobs, full source lookup median {median(timings)*1000:.1f} ms")
    assert links.source_reference(database, A, key("job-0"), "") == "task/job-0"
    assert links.source_reference(database, B, key("job-0"), "") is None
    assert links.source_reference(database, A, key("job-1"), "") is None
    assert links.source_reference(database, A, key("job-2"), "") is None
