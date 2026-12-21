"""Setup summaries describe the current request without changing the saved values."""

from mn_molecular_design_studio.vina_ui import _docking_request


def test_compound_limit_is_a_cap_and_never_promises_a_result_count():
    params = {"compound_limit": 50, "num_modes": 4, "import_to_database": True}
    assert not _docking_request(0, params)
    assert _docking_request(103, params) == [
        "50 of 103 selected compounds", "Up to 4 poses per compound", "Import into Data Browser",
    ]
    assert _docking_request(1, params)[0] == "1 compound"
    assert _docking_request(103, {"compound_limit": 0, "replicates": 2}) == [
        "103 compounds", "2 replicates per compound",
    ]
    assert params == {"compound_limit": 50, "num_modes": 4, "import_to_database": True}


def test_md_preview_counts_production_separately_and_is_explicit_about_analysis():
    from mn_molecular_design_studio.ligand_tools_ui import _simulation_request

    params = {"replica_count": 3, "production_ns": 2.5, "replica_equilibration_ns": 1.0, "mmgbsa_enabled": True}
    assert _simulation_request(params) == ("3 replicas", "2.5 ns per replica", "7.5 ns total production", "MM/GBSA")
    assert _simulation_request({"replica_count": 1, "production_ns": 1}) == ("1 replica", "1 ns production", "", "")


def test_affinity_setup_never_implies_a_bound_structure():
    from mn_molecular_design_studio.studio_layout import _result_preview

    assert _result_preview("ligand.affinity.nesso")[0] == ("Compounds", "Scores")


def test_generation_form_keeps_batch_and_compute_options_when_count_changes():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.ligand_tools_ui import render_ligand_generation_settings
st.session_state["values"] = render_ligand_generation_settings({}, key="demo", standalone=True)
""").run()
    assert not app.exception
    assert [group.label for group in app.expander] == ["Compute settings and seed"]
    assert {widget.key for widget in app.expander[0].number_input} == {"demo-seed", "demo-cpu"}
    app.number_input(key="demo-batch").set_value(7).run()
    app.number_input(key="demo-count").set_value(42).run()
    assert app.session_state["values"]["requested_count"] == 42
    assert app.session_state["values"]["batch_size"] == 7
    assert app.session_state["values"]["cpu_cores"] == 8


def test_analysis_sections_keep_every_field_once_and_preserve_order_and_defaults():
    from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import workflow_schema
    from mn_molecular_design_studio.quality_tools import WORKFLOWS
    from mn_molecular_design_studio.workflow_settings_ui import analysis_sections

    for workflow in WORKFLOWS:
        params = workflow_schema(workflow)["parameters"]
        fields = [p for p in params if not p.get("required")]
        sections = analysis_sections(fields)
        flat = [item for section in sections.values() for item in section]
        assert sorted(map(id, flat)) == sorted(map(id, fields))
        for section in sections.values():
            assert section == [field for field in fields if field in section]
    sections = analysis_sections(workflow_schema("analysis.foldseek")["parameters"])
    assert [f["name"] for f in sections["Compute and scheduling"]] == ["cpu_cores"]
    assert {"similarity_threshold", "coverage"} <= {f["name"] for f in sections["Analysis settings"]}
    sections = analysis_sections(workflow_schema("analysis.plip")["parameters"])
    assert "ligand_selection" in {f["name"] for f in sections["Structure and selection"]}
    assert "source_workstation_id" in {f["name"] for f in sections["Source details"]}


def test_analysis_form_keeps_core_choices_visible_and_compute_separate(tmp_path, monkeypatch):
    from pathlib import Path
    from streamlit.testing.v1 import AppTest

    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_AUTH_MODE", "development")
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_HOME", str(tmp_path))
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(tmp_path))
    monkeypatch.setenv("MDS_CLUSTER_HOME", str(tmp_path / "cluster"))
    monkeypatch.setenv("MDS_API_BASE_URL", "http://127.0.0.1:1")
    app = AppTest.from_file(str(Path(__file__).parents[1] / "mn_molecular_design_studio" / "run_app.py"),
                            default_timeout=15)
    app.session_state["page"] = "Workflow setup"
    app.session_state["selected_workflow"] = "analysis.foldseek"
    app.run()
    assert not app.exception
    compute = next(e for e in app.main.expander if e.label == "Compute and scheduling")
    assert [w.label for w in compute.number_input] == ["CPU cores"]
    essential = {"Similarity threshold", "Alignment coverage"}
    assert {w.label for w in app.main.number_input} >= essential
    assert essential.isdisjoint(w.label for panel in app.main.expander for w in panel.number_input)
    assert sum(w.label == "Prioritize in scheduler queue" for w in compute.checkbox) == 1
    assert next(button for button in app.main.button if button.label == "Run workflow").disabled


def test_compute_summary_uses_only_requested_values_and_never_promises_allocation():
    from mn_molecular_design_studio.studio_layout import compute_summary

    assert compute_summary({}) == ""
    assert compute_summary({"cpu_cores": 1, "gpu_device": "none"}) == "1 CPU core · CPU only"
    assert compute_summary({"gpu_device": "auto"}) == "Automatic GPU selection"
    assert compute_summary({"gpu_device": 0}) == "GPU 0"
    assert compute_summary({"gpu_device": "all"}) == "GPU selector set to all"
    assert compute_summary({"gpu_device": "device=0,1"}) == "GPUs 0, 1"
    assert compute_summary({"gpu_device": "auto", "gpu_count": 2}) == "2 GPUs · automatic"
    assert compute_summary({"gpu_device": "invalid"}) == ""
    params = {"cpu_threads": 6, "gpu_device": "1"}
    assert compute_summary(params, priority=True) == "6 CPU cores · GPU 1 · Priority requested"
    assert params == {"cpu_threads": 6, "gpu_device": "1"}


def test_missing_requirements_and_compute_follow_changes_before_submission():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.studio_layout import render_submission_checks
project = st.checkbox("Project")
source = st.checkbox("Source")
with st.expander("Compute"):
    cpu = st.number_input("CPU cores", value=4)
    priority = st.checkbox("Priority")
ready = render_submission_checks(project, ("structure", source), parameters={"cpu_cores": cpu}, priority=priority)
st.button("Run", disabled=not ready)
""").run()
    assert not app.exception
    assert app.button[0].disabled
    assert app.caption[0].value == "Still needed · project · structure"
    app.checkbox[0].check().run()
    assert app.caption[0].value == "Still needed · structure"
    app.number_input[0].set_value(3).run()
    app.checkbox[2].check().run()
    assert app.button[0].disabled
    assert "3 CPU cores · Priority requested" in app.get("html")[0].proto.body
    app.checkbox[1].check().run()
    assert not app.button[0].disabled and not app.caption
