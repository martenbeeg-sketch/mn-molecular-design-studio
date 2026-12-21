"""Shared run navigation and manifest safety across workstation refreshes."""

import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import result_workspace_ui as workspace


@pytest.mark.parametrize("filename, kind", [
    ("model/topology.cif", "Structures"), ("md/traj.xtc", "Trajectories"),
    ("fit.PDF", "Figures and reports"), ("analysis.csv", "Tables"),
    ("stderr.txt", "Logs"), ("stdout", "Logs"), ("worker.3.log", "Logs"),
    ("catalog.json", "JSON records"), ("data/mylog.pdb", "Structures"),
])
def test_file_type(filename, kind):
    assert workspace.file_kind(filename) == kind


def test_manifest_search_and_refresh_keep_original_file_identity():
    def viewer():
        import streamlit as st
        from mn_molecular_design_studio.result_workspace_ui import choose_file

        rows = [{"File": name} for name in st.session_state["manifest"]]
        st.session_state["picked"] = choose_file(rows, "pick")

    app = AppTest.from_function(viewer)
    names = [f"job-{i}.log" for i in range(10)] + ["a.pdb", "b.PDB"]
    app.session_state["manifest"] = names
    app.run()
    app.selectbox(key="pick-kind").select("Structures").run()
    assert app.session_state["picked"] == 10
    app.selectbox(key="pick").select("b.PDB").run()
    assert app.session_state["picked"] == 11
    app.session_state["manifest"] = names[::-1]
    app.run()
    assert app.session_state["picked"] == 0
    app.text_input(key="pick-search").set_value("A.pDb").run()
    assert app.session_state["picked"] == 1
    app.text_input(key="pick-search").set_value("no-match").run()
    assert app.session_state["picked"] is None
    assert not app.exception


def test_sections_are_scoped_and_unavailable_actions_do_not_persist():
    def viewer():
        import streamlit as st
        from mn_molecular_design_studio.result_workspace_ui import section

        online = st.session_state["online"]
        st.session_state["view"] = section(st.session_state["ref"], pipeline=True,
                                           files=online, logs=False, actions=online)

    app = AppTest.from_function(viewer)
    app.session_state["online"] = True
    app.session_state["ref"] = "campaign/1"
    app.run()
    assert app.segmented_control[0].options == ["Results", "Steps", "Files", "Run details", "Use results"]
    app.segmented_control[0].set_value("Use results").run()
    assert app.session_state["view"] == "Use results"
    app.session_state["ref"] = "cluster:1"
    app.run()
    assert app.session_state["view"] == "Results"
    app.session_state["ref"] = "campaign/1"
    app.run()
    assert app.session_state["view"] == "Use results"
    app.session_state["online"] = False
    app.run()
    assert not app.exception
    assert app.session_state["view"] == "Results"


def test_log_has_bounded_tail_and_only_lists_logs(tmp_path):
    def viewer():
        import streamlit as st
        from mn_molecular_design_studio.result_workspace_ui import local_files

        root = st.session_state["root"]
        files = [({"relative_path": p.name}, p) for p in root.iterdir()]
        local_files("test", files, root, {}, logs=True)

    (tmp_path / "input.txt").write_text("never display")
    (tmp_path / "worker.log").write_bytes(b"head" + b"x" * 200_000 + b"tail")
    app = AppTest.from_function(viewer)
    app.session_state["root"] = tmp_path
    app.run()
    assert not app.exception
    assert app.selectbox[0].options == ["worker.log"]
    assert app.code[0].value.endswith("tail")
    assert len(app.code[0].value) == 200_000
    assert "200 KB" in app.caption[0].value


def test_report_preserves_source_units_and_limits_untyped_fields():
    from types import SimpleNamespace
    from mn_molecular_design_studio.result_summary import Measurement

    summary = SimpleNamespace(measurements=[
        Measurement("failed_count", "Failed", 0), Measurement("duration", "Time", 2, "ns"),
    ])
    rows = workspace.report_rows(summary, {
        "duration": 99, "nested": {"details": "large"}, "note": "string", "enabled": True,
        "nonfinite": float("inf"), "total": 1234, "extra": 7,
    }, limit=3)
    assert rows == [
        {"Measurement": "Failed", "Recorded value": "0"},
        {"Measurement": "Time", "Recorded value": "2 ns"},
        {"Measurement": "Total", "Recorded value": "1,234"},
    ]


def test_report_links_stay_within_available_sections():
    def viewer():
        from types import SimpleNamespace
        from mn_molecular_design_studio import result_workspace_ui as workspace

        if workspace.section("cluster:1", files=False, logs=False) == "Results":
            summary = SimpleNamespace(measurements=[], profile=SimpleNamespace(key="generic"))
            workspace.recorded_report("cluster:1", summary, {}, [], allow_files=False)

    app = AppTest.from_function(viewer).run()
    assert not app.exception
    assert [button.label for button in app.button] == ["Check settings"]
    app.button[0].click().run()
    assert not app.exception
    assert app.segmented_control[0].value == "Run details"
