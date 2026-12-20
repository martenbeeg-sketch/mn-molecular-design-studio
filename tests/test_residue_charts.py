"""Saved MD occupancy and distance plots in the Data Browser."""
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import residue_charts as explorer


def test_md_chart_keeps_reported_mean_and_missing_replica_distinct(monkeypatch):
    def capture(chart, columns, *, metric, pick, **kwargs):
        import streamlit as st
        st.session_state["profile"] = chart, columns, metric
        st.button("Pick", on_click=pick, args=(0, ""))
    monkeypatch.setattr(explorer, "profile_chart", capture)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.residue_charts import trajectory_chart
def sample(values):
    return [{"residue":"Ser277", "occupancies":values}]
trajectory_chart(sample({"hydrogen_bond":.7}), "traj",
                 {1:sample({"hydrogen_bond":.5}), 2:sample({"hydrogen_bond":0}), 3:sample({})})
""").run()
    assert not app.exception
    chart, columns, metric = app.session_state["profile"]
    assert chart == [("Ser277", [.7, ""], [[.5, ""], [0, ""], [None, ""]])]
    assert metric == "Mean occupancy" and len(columns) == 3
    app.button[0].click().run()
    assert not app.exception
    assert app.session_state["traj-residue"] == "Ser277"


def test_selected_md_residue_does_not_fall_back_to_another_time_series():
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.md_results_ui import _render_structural_dynamics
structural = {"time_ps": [0, 1000], "contacts": {"distance_series": {"Ser277": [3.0, 2.9]}}}
site = st.selectbox("Site", ["Ser277", "Arg228"])
_render_structural_dynamics(st, structural, {}, label="Replica 1", focus_residue=site)
""").run(timeout=20)
    assert not app.exception
    assert len(app.get("arrow_vega_lite_chart")) + len(app.get("vega_lite_chart")) == 1
    app.selectbox[0].set_value("Arg228").run()
    assert not app.exception
    assert not app.get("arrow_vega_lite_chart") and not app.get("vega_lite_chart")
    assert any("No distance series" in c.value for c in app.caption)
