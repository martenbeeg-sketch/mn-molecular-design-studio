import copy
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import md_pipeline, pipeline_graph
from mn_molecular_design_studio.engine.workflow_engine.tools.md_analysis import CoordinateFluctuations, radius_of_gyration
from mn_molecular_design_studio.engine.workflow_engine.workflows import graph_pipeline as runner


def _json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload))
    return path


def test_md_pipeline_declares_real_trajectory_ports_and_executable_tool():
    graph = pipeline_graph.new_graph("md_analysis")
    plan = pipeline_graph.validate_graph(graph)
    assert plan["order"] == ["md_source", "md_analysis", "results"]
    assert pipeline_graph.NODE_CATALOG["md_analysis"]["workflow"] == "ligand.md.analysis"
    assert pipeline_graph.connection_compatibility("md_source", "md_analysis")["compatible"]
    assert pipeline_graph.connection_compatibility("md_analysis", "results")["compatible"]
    assert not pipeline_graph.connection_compatibility("boltz2", "md_analysis")["compatible"]
    assert not pipeline_graph.connection_compatibility("md_source", "ipsae")["compatible"]
    with pytest.raises(ValueError, match="completed MD job"):
        pipeline_graph.validate_graph(graph, require_inputs=True)


def test_md_analysis_cpu_limit_uses_studio_settings_and_honors_lower_requests(monkeypatch):
    from mn_molecular_design_studio import workspace

    monkeypatch.setattr(workspace, "parallel_cpu_workers", lambda: 16)
    assert md_pipeline.md_analysis_cpu_cores() == 16
    assert md_pipeline.md_analysis_cpu_cores(24) == 16
    assert md_pipeline.md_analysis_cpu_cores(2) == 2
    graph = pipeline_graph.new_graph("md_analysis")
    node = next(node for node in graph["nodes"] if node["data"]["kind"] == "md_analysis")
    assert "cpu_cores" not in md_pipeline.validate_analysis_parameters(node["data"]["params"])


def test_md_analysis_canvas_loads_shared_controls_and_validates_saved_timing():
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import new_graph
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

graph = new_graph("md_analysis")
node = next(node for node in graph["nodes"] if node["id"] == "md_analysis")
node["data"]["params"].update(end_ns="12.5", dcd_frame_interval_ps="10", dcd_first_time_ps="0", run_plip=True)
st.session_state["values"] = render_node_form(
    node, graph, key="test", render_input=None, owner_id="qa"
)[0]
""").run()
    assert not app.exception
    assert app.checkbox(key="test-run_plip").value
    assert app.text_input(key="test-end_ns").value == "12.5"
    assert md_pipeline.validate_analysis_parameters(app.session_state["values"])["dcd_first_time_ps"] == 0

    app.text_input(key="test-dcd_frame_interval_ps").set_value("").run()
    assert not app.exception
    assert app.button(key="test-apply").disabled
    assert any("require both" in error.value for error in app.error)


def test_opengbsa_canvas_uses_shared_options_and_preserves_connected_source():
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import _render_tile_workflow_settings
from mn_molecular_design_studio.pipeline_tile_workflows import TILES

source = {"id": "md", "data": {"label": "Saved MD run"}}
node = {"id": "score", "data": {"label": "OpenGBSA"}}
graph = {"nodes": [source, node], "edges": [{"source": "md", "target": "score", "targetHandle": "trajectory"}]}
initial = {"gb_model": "OBC2", "sa_model": "ACE", "gpu_device": "2", "frame_start": 3,
           "frame_end": 20, "cpu_cores": 4, "topology_path": "/saved/fallback.prmtop"}
st.session_state["values"], st.session_state["ready"] = _render_tile_workflow_settings(
    TILES["tile_opengbsa"], initial, node, graph, "tool")
""").run()
    assert not app.exception
    assert app.selectbox(key="tool-gb").value == "OBC2"
    assert app.text_input(key="tool-gpu-device").value == "2"
    assert not any(widget.key == "tool-topology_path" for widget in app.text_input)
    assert app.session_state["values"]["topology_path"] == "/saved/fallback.prmtop"
    assert app.session_state["values"]["frame_end"] == 20
    assert app.session_state["ready"]

    app.selectbox(key="tool-platform").select("CPU").run()
    assert app.session_state["values"]["gpu_device"] == "none"
    app.number_input(key="tool-end").set_value(2).run()
    assert not app.exception
    assert not app.session_state["ready"]


@pytest.mark.parametrize(
    ("overrides", "expected_solvation"),
    [
        ({}, {"gb_model": "OBC1", "sa_model": "LCPO", "lcpo_typing": "amber",
              "amber_compatible": True, "salt_concentration": 0.15}),
        ({"gb_model": "OBC2", "sa_model": "ACE", "salt_concentration": 0.2},
         {"gb_model": "OBC2", "sa_model": "ACE", "lcpo_typing": "element",
          "amber_compatible": False, "salt_concentration": 0.2}),
    ],
)
def test_opengbsa_scores_one_connected_md_segment(tmp_path, monkeypatch, overrides, expected_solvation):
    import yaml

    from mn_molecular_design_studio.engine.workflow_engine.core import jobs
    from mn_molecular_design_studio.engine.workflow_engine.workflows import md_analysis, opengbsa

    runs = tmp_path / "runs"
    source = runs / "ligand-md" / "saved"
    _json(source / "metadata.json", {"status": "completed"})
    trajectory = source / "production.dcd"
    topology = source / "production.pdb"
    trajectory.write_text("trajectory")
    topology.write_text("matching atom inventory")
    native = source / "production.tpr"
    native.write_text("parameterized topology")
    monkeypatch.setattr(md_analysis, "runs_root", lambda: runs)
    monkeypatch.setattr(jobs, "runs_root", lambda: runs)
    monkeypatch.setattr(opengbsa, "parallel_cpu_workers", lambda: 16)

    graph = pipeline_graph.new_graph("opengbsa_analysis")
    assert pipeline_graph.validate_graph(graph)["order"] == ["md_source", "tile_opengbsa", "results"]
    assert pipeline_graph.connection_compatibility("tile_md_openmm_omm_cuda", "tile_opengbsa",
                                                   target_handle="trajectory")["compatible"]
    inputs = {"source_run_dir": str(source), "topology_path": str(topology), "trajectory_path": str(trajectory)}
    request = runner.node_request("tile_opengbsa", {"workflow_parameters": {**overrides, "use_gpu": False}},
                                  {"workflow_inputs": {"trajectory": {"md_source": inputs}}}, "OpenGBSA")
    assert request["workflow"] == "ligand.md.opengbsa"
    assert {key: request["parameters"][key] for key in expected_solvation} == expected_solvation
    assert request["parameters"]["expected_source_sha256"]["complex_pdb"] == hashlib.sha256(native.read_bytes()).hexdigest()

    def fake_run(run_dir, manifest, args, *, extra_mounts, gpu_device, **kwargs):
        assert manifest["image"] == "mn-opengbsa:v0.0.26-8398342-cu128"
        assert args[0] == "python" and gpu_device == "none"
        assert extra_mounts == [(source, "/source", True)]
        config = yaml.safe_load((run_dir / "artifacts/input/opengbsa.yaml").read_text())
        assert config["input_files"] == {"complex_pdb": "/source/production.tpr", "trajectory": "/source/production.dcd"}
        assert {key: config["analysis_settings"][key] for key in expected_solvation} == expected_solvation
        assert config["analysis_settings"]["max_workers"] == 16
        assert kwargs["environment"]["OPENMM_CPU_THREADS"] == "1"
        assert jobs.read_json(run_dir / "input.json")["params"]["cpu_cores"] == 16
        output = run_dir / "artifacts/opengbsa"
        (output / "results_summary.yaml").write_text("mmgbsa: {mean_binding_energy: -4.5, n_frames: 2, platform_used: CPU}\n")
        model = expected_solvation["gb_model"].lower()
        (output / f"fixed_enhanced_mmgbsa_results_{model}.csv").write_text("frame,binding_energy\n0,-4\n1,-5\n")
        if not overrides:
            (output / "structure_3d.html").write_text("""<script>
var interactionList = [{id: 4, label: 'Hydrogen Bonds 2.89 Å'}];
viewer.addCylinder({callback: () => { selectInteraction(4); }});
var legend = document.createElement('div');
document.getElementById('container').appendChild(legend);
</script>""", encoding="utf-8")
        return 0

    monkeypatch.setattr(opengbsa, "run_docker_job", fake_run)
    child = opengbsa.run_opengbsa_analysis(**request["parameters"])
    result = jobs.read_json(child / "result.json")
    assert result["success"] and result["metrics"]["binding_enthalpy_kcal_mol"] == -4.5
    output = runner._tile_output("tile_opengbsa", child, {}, owner_id="owner", project_id="project")
    assert Path(output["tile_artifact"]["path"]).name == "summary.json"
    summary = jobs.read_json(child / result["outputs"]["md_analysis_summary"])
    if not overrides:
        path = "artifacts/opengbsa/structure_3d.html"
        assert result["outputs"]["interaction_view"] == summary["artifacts"]["interaction_view"] == path
        assert "addStudioInteractionFilters(legend);" in (child / path).read_text(encoding="utf-8")
    else:
        assert "interaction_view" not in result["outputs"]

    native.write_text("changed parameterized topology")
    with pytest.raises(ValueError, match="changed after it was selected"):
        opengbsa.run_opengbsa_analysis(**request["parameters"])


def test_opengbsa_preserves_bond_energy_when_exporting_constraints(tmp_path):
    import openmm
    from openmm import unit

    from mn_molecular_design_studio.engine.workflow_engine.tools.opengbsa import prepare_openmm_bond_types

    system = openmm.System()
    for mass in (12.0, 12.0, 1.0):
        system.addParticle(mass)
    bonds = openmm.HarmonicBondForce()
    bonds.addBond(0, 1, 0.15, 1000.0)
    system.addForce(bonds)
    system.addConstraint(0, 1, 0.15)
    system.addConstraint(1, 2, 0.10)
    path = tmp_path / "system.xml"
    path.write_text(openmm.XmlSerializer.serialize(system))

    prepare_openmm_bond_types(path)
    prepared = openmm.XmlSerializer.deserialize(path.read_text())
    assert prepared.getNumForces() == 1 and prepared.getNumConstraints() == 2
    force = prepared.getForce(0)
    assert force.getNumBonds() == 2
    assert force.getBondParameters(0) == bonds.getBondParameters(0)
    first, second, distance, energy = force.getBondParameters(1)
    assert (first, second) == (1, 2)
    assert distance == 0.10 * unit.nanometer
    assert energy.value_in_unit(unit.kilojoules_per_mole / unit.nanometer**2) == 0.0


def test_openmm_mmgbsa_reports_ace_once_and_preserves_polar_energy():
    import openmm
    from openmm.app.internal.customgbforces import GBSAOBC2Force

    from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.scripts import openmm_mmgbsa

    platform = openmm.Platform.getPlatformByName("CPU")

    def context(surface, track=False):
        system = openmm.System()
        force = GBSAOBC2Force(SA=surface)
        for charge in (0.5, -0.5):
            system.addParticle(12.0)
            force.addParticle([charge, 0.17, 0.72])
        force.finalize()
        if track:
            openmm_mmgbsa.track_ace_energy(force)
        system.addForce(force)
        return openmm_mmgbsa.make_context(system, platform, 1)

    positions = tuple(np.array([[0, 0, 0], [distance, 0, 0]]) for distance in (0.32, 0.43, 0.51))
    tracked = context("ACE", track=True)
    contexts = [(tracked, 1)] * 3

    def binding_energy(surface):
        reference = context(surface)
        states = openmm_mmgbsa.component_states([(reference, 1)] * 3, positions)
        return openmm_mmgbsa.component_binding_energy_kjmol(states)

    total, surface, _, _ = openmm_mmgbsa.frame_energy_terms([contexts] * 3, positions)
    assert total == pytest.approx(binding_energy("ACE"), abs=1e-5)
    assert total - surface == pytest.approx(binding_energy(None), abs=1e-5)
    assert abs(surface) > 1e-3


@pytest.mark.parametrize("field,value", [("stride", 1.5), ("stride", True), ("start_ns", float("nan")),
    ("end_ns", "0"), ("end_ns", "invalid"), ("cpu_cores", -1), ("dcd_frame_interval_ps", "10"),
    ("protein_selection", "")])
def test_md_pipeline_rejects_invalid_analysis_configuration(field, value):
    graph = pipeline_graph.new_graph("md_analysis")
    graph["nodes"][1]["data"]["params"][field] = value
    with pytest.raises(ValueError):
        pipeline_graph.validate_graph(graph)


def test_md_node_request_preserves_exact_lineage_without_joining_segments():
    graph = pipeline_graph.new_graph("md_analysis")
    params = graph["nodes"][1]["data"]["params"]
    params.update(end_ns="25", dcd_frame_interval_ps="10", dcd_first_time_ps="1000")
    source = {"md_source": {"source_run_dir": "/runs/ligand-md/source", "topology_path": "/runs/ligand-md/source/system.pdb",
        "trajectory_path": "/runs/ligand-md/source/trajectory.dcd",
        "source_segments": [{"study_id": "study-a", "run_id": "segment-2", "previous_duration_ns": 1., "segment_duration_ns": 99.}]},
        "source_metadata": {"ligand_resname": "DRG"}}
    request = runner.node_request("md_analysis", params, source, "test")
    assert request["workflow"] == "ligand.md.analysis"
    assert request["parameters"]["end_ns"] == 25.
    assert request["parameters"]["source_segments"] == source["md_source"]["source_segments"]
    assert request["parameters"]["dcd_first_time_ps"] == 1000.
    assert request["parameters"]["ligand_selection"] == ""
    assert request["parameters"]["ligand_resname_hint"] == "DRG"
    override = runner.node_request("md_analysis", {**params, "ligand_selection": "resname XYZ"}, source, "test")
    assert override["parameters"]["ligand_selection"] == "resname XYZ"
    assert "ligand_resname_hint" not in override["parameters"]
    with pytest.raises(ValueError, match="Saved MD run"):
        runner.node_request("md_analysis", params, {}, "test")


@pytest.fixture
def md_source(tmp_path, monkeypatch):
    from mn_molecular_design_studio import auth, job_catalog, md_sources
    from mn_molecular_design_studio.engine.workflow_engine import runtime
    from mn_molecular_design_studio.engine.workflow_engine.workflows import md_analysis
    root = tmp_path / "runs"
    source = root / "ligand-md" / "source"
    _json(source / "metadata.json", {"status": "completed"})
    topology = source / "system.pdb"
    trajectory = source / "trajectory.xtc"
    topology.write_bytes(b"topology")
    trajectory.write_bytes(b"trajectory")
    monkeypatch.setattr(runtime, "runs_root", lambda: root)
    monkeypatch.setattr(md_analysis, "runs_root", lambda: root)
    access = {"owner_id": "owner", "project_id": "project"}
    monkeypatch.setattr(job_catalog, "get_job_access_record", lambda *args: access)
    monkeypatch.setattr(auth, "list_users", lambda: [{"id": "owner", "role": "user"}, {"id": "other", "role": "user"}])
    monkeypatch.setattr(auth, "require_job_access", lambda user, record: None if user["id"] == "owner" else (_ for _ in ()).throw(PermissionError("not accessible")))
    monkeypatch.setattr(md_sources, "discover_source_options", lambda row: [{"option_id": "segment-2", "label": "Ligand A · replica 2",
        "trajectory_path": trajectory, "topology_paths": [topology], "study": {"study_id": "study-a", "ligand_resname": "DRG"},
        "segment": {"run_id": "production-2", "replica_index": 2, "segment_duration_ns": 99.}}])
    return {"source_run_dir": str(source), "option_id": "segment-2", "topology_relative_path": "system.pdb"}, access


def test_pipeline_source_requires_access_exact_topology_and_project(md_source, tmp_path):
    params, access = md_source
    original = (Path(params["source_run_dir"]) / "trajectory.xtc").read_bytes()
    output = md_pipeline.source_output(params, owner_id="owner", project_id="project")
    assert output["md_source"]["source_segments"][0]["run_id"] == "production-2"
    assert output["source_metadata"]["ligand_resname"] == "DRG"
    assert output["md_source"]["expected_source_sha256"]["trajectory"] == hashlib.sha256(original).hexdigest()
    assert runner._cache_valid(output)
    assert (Path(params["source_run_dir"]) / "trajectory.xtc").read_bytes() == original
    with pytest.raises(PermissionError):
        md_pipeline.source_output(params, owner_id="other", project_id="project")
    with pytest.raises(ValueError, match="pipeline project"):
        md_pipeline.source_output(params, owner_id="owner", project_id="other")
    with pytest.raises(ValueError, match="no longer available"):
        md_pipeline.source_output({**params, "option_id": "other-replica"}, owner_id="owner", project_id="project")
    other = tmp_path / "other.pdb"
    other.write_bytes(b"different topology")
    with pytest.raises(ValueError, match="does not belong"):
        md_pipeline.source_output({**params, "topology_relative_path": str(other)}, owner_id="owner", project_id="project")
    (Path(params["source_run_dir"]) / "trajectory.xtc").write_bytes(b"changed")
    assert not runner._cache_valid(output)


def test_md_analysis_form_uses_connected_topology_for_custom_selection(md_source):
    params, _ = md_source
    topology = Path(params["source_run_dir"]) / params["topology_relative_path"]
    topology.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    2  C1  DRG B   1       3.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    3  O1  DRG B   1       4.000   0.000   0.000  1.00  0.00           O\nEND\n"
    )
    app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import new_graph
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

graph = new_graph("md_analysis")
graph["nodes"][0]["data"]["params"].update({params!r})
st.session_state["values"] = render_node_form(
    graph["nodes"][1], graph, key="test", render_input=None, owner_id="owner", project_id="project"
)[0]
""").run()
    assert not app.exception
    assert any("Ligand candidates in this topology · DRG" in caption.value for caption in app.caption)
    assert app.text_input(key="test-ligand_selection").value == ""
    app.text_input(key="test-ligand_selection").set_value("resname UNK").run()
    assert app.button(key="test-apply").disabled
    assert any("Residue UNK is absent" in error.value for error in app.error)
    app.text_input(key="test-ligand_selection").set_value("resname DRG").run()
    assert not app.button(key="test-apply").disabled
    assert app.session_state["values"]["ligand_selection"] == "resname DRG"
    app.text_input(key="test-ligand_selection").set_value("none").run()
    assert not app.button(key="test-apply").disabled
    assert app.checkbox(key="test-run_plip").disabled


def _write_analysis(child, *, success=True, source_segments=None):
    _json(child / "metadata.json", {"status": "completed" if success else "failed", "task_group": "md-analysis"})
    _json(child / "result.json", {"success": success, "outputs": {}})
    summary = {"success": success, "schema_version": 1, "source_study_id": "study-a",
        "source": {"trajectory": {"sha256": "a" * 64}},
        "source_segments": source_segments or [{"run_id": "production-2"}],
        "metrics": {"selected_frame_count": 5}, "artifacts": {"timeseries_csv": "artifacts/md_analysis/timeseries.csv"}}
    _json(child / "artifacts/md_analysis/summary.json", summary)
    (child / "artifacts/md_analysis/timeseries.csv").write_text("time_ns,ligand_rmsd_angstrom\n0,0\n")
    return child


def _analysis_child(tmp_path, *, success=True):
    return _write_analysis(tmp_path / "md-analysis" / "child", success=success)


@pytest.fixture
def md_selections(md_source, monkeypatch):
    from mn_molecular_design_studio import md_sources

    params, _ = md_source
    options = md_sources.discover_source_options({})
    selections = [params]
    for replica, ligand in enumerate(("XYZ", ""), 3):
        run = Path(params["source_run_dir"])
        trajectory = run / f"trajectory-{replica}.xtc"
        trajectory.write_bytes(f"trajectory-{replica}".encode())
        option_id = f"segment-{replica}"
        selections.append({**params, "option_id": option_id})
        options.append({**options[0], "option_id": option_id, "label": f"Replica {replica}",
                        "trajectory_path": trajectory,
                        "study": {"study_id": "study-a", "ligand_resname": ligand},
                        "segment": {"run_id": f"production-{replica}", "replica_index": replica,
                                    "segment_duration_ns": 50.}})
    monkeypatch.setattr(md_sources, "discover_source_options", lambda row: options)
    return selections


@pytest.mark.parametrize("mode, fail_replica", [("sharded", None), ("native", 3)])
def test_md_pipeline_batches_independent_trajectories(tmp_path, monkeypatch, md_selections, mode, fail_replica):
    from mn_molecular_design_studio import cache_provenance, workspace
    from mn_molecular_design_studio.engine.workflow_engine.core import jobs
    from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation
    from mn_molecular_design_studio.engine.workflow_engine.workflows import input_batch

    graph = pipeline_graph.new_graph("md_analysis")
    graph["nodes"][0]["data"]["params"]["md_selections"] = md_selections
    graph["candidate_execution"] = {"mode": mode, "batch_size": 2, "max_in_flight": 1,
                                    "cpu_cores": 3, "failure_policy": "partial", "placement": "local"}
    monkeypatch.setattr(pipeline_graph, "app_home", lambda: tmp_path / "home")
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *args, **kwargs: None)
    monkeypatch.setattr(cache_provenance, "execution_identity", lambda *args: {"runtime": "test"})
    monkeypatch.setattr(jobs, "runs_root", lambda: tmp_path / "runs")
    parent = tmp_path / "runs" / "campaign" / "parent"
    _json(parent / "metadata.json", {"status": "queued", "job_type": "visual_pipeline"})
    _json(parent / "input.json", {})
    monkeypatch.setattr(runner, "create_job", lambda *args, **kwargs: SimpleNamespace(run_dir=parent))
    monkeypatch.setattr(runner.time, "sleep", lambda seconds: None)

    def fake_analysis(cpu_cores, source_segments, **parameters):
        job = jobs.create_job("md-analysis", "md_analysis", "md_analysis", {})
        replica = source_segments[0]["replica_index"]
        return _write_analysis(job.run_dir, success=replica != fail_replica, source_segments=source_segments)

    requests = []

    def submit(request, *_args, **kwargs):
        requests.append(copy.deepcopy(request))
        assert kwargs["gpu_device"] == "none"
        assert request["resources"]["cpu_cores"] == 3
        spec = workflow_automation.WORKFLOWS[request["workflow"]]
        parameters, _, cpu, _ = workflow_automation._prepare_selection(spec, request, parent / "requests/md.json")
        if isinstance(parameters, list):
            with monkeypatch.context() as worker:
                worker.setattr(workflow_automation, "_get_function", lambda spec: fake_analysis)
                return input_batch.run_input_batch(request["workflow"], parameters, cpu_cores=cpu)
        return fake_analysis(**parameters)

    monkeypatch.setattr(runner, "_submit", submit)
    run = runner.run_graph_pipeline(graph, "MD batch test", "owner", "project", reuse_completed=False)
    result = json.loads((run / "result.json").read_text())
    state = json.loads((run / "graph_execution.json").read_text())
    groups = [req["parameters"] if isinstance(req["parameters"], list) else [req["parameters"]]
              for req in requests]
    assert [len(group) for group in groups] == ([2, 1] if mode == "sharded" else [3])
    inputs = [item for group in groups for item in group]
    assert [item.get("ligand_resname_hint") for item in inputs] == ["DRG", "XYZ", None]
    assert [Path(item["trajectory_path"]).name for item in inputs] == [
        "trajectory.xtc", "trajectory-3.xtc", "trajectory-4.xtc"]
    assert all(Path(item["topology_path"]).name == "system.pdb" and len(item["source_segments"]) == 1
               for item in inputs)
    outputs = result["outputs"]["md_analyses"]
    assert [item["source_segments"][0]["replica_index"] for item in outputs] == (
        [2, 3, 4] if fail_replica is None else [2, 4])
    nested = jobs.read_json(run / "result.json")["outputs"]["md_analyses"][0]
    assert nested["batch_item_relative"].startswith("artifacts/batch_items/")
    assert state["nodes"]["md_analysis"]["status"] == ("completed" if fail_replica is None else "partial")
    assert state["nodes"]["results"]["status"] == "completed"
    assert result["metrics"]["md_analysis_count"] == len(outputs)


def test_md_analysis_cache_requires_all_numerical_outputs_and_exact_hashes(tmp_path):
    child = _analysis_child(tmp_path)
    output = md_pipeline.analysis_output(child)
    assert output["analysis_run"]["source_study_id"] == "study-a"
    assert runner._cache_valid(output)
    (child / "artifacts/md_analysis/timeseries.csv").write_text("changed")
    assert not runner._cache_valid(output)


@pytest.mark.parametrize("success", [True, False])
def test_md_pipeline_executes_an_analysis_child_and_collects_it_not_designs(tmp_path, monkeypatch, md_source, success):
    from mn_molecular_design_studio import cache_provenance, workspace
    params, access = md_source
    graph = pipeline_graph.new_graph("md_analysis")
    graph["nodes"][0]["data"]["params"] = params
    monkeypatch.setattr(pipeline_graph, "app_home", lambda: tmp_path / "home")
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *args, **kwargs: None)
    monkeypatch.setattr(cache_provenance, "execution_identity", lambda *args: {"runtime": "test"})
    parent = tmp_path / "campaign" / "parent"
    _json(parent / "metadata.json", {"status": "queued", "job_type": "visual_pipeline"})
    _json(parent / "input.json", {})
    monkeypatch.setattr(runner, "create_job", lambda *args, **kwargs: SimpleNamespace(run_dir=parent))
    child = _analysis_child(tmp_path, success=success)
    requests = []
    monkeypatch.setattr(runner, "_submit", lambda request, *args, **kwargs: (requests.append(copy.deepcopy(request)) or child))
    run = runner.run_graph_pipeline(graph, "MD test", "owner", "project", reuse_completed=False)
    result = json.loads((run / "result.json").read_text())
    state = json.loads((run / "graph_execution.json").read_text())
    assert len(requests) == 1
    assert requests[0]["workflow"] == "ligand.md.analysis"
    assert requests[0]["parameters"]["source_segments"][0]["run_id"] == "production-2"
    assert result["success"] is success
    assert state["nodes"]["results"]["status"] == ("completed" if success else "blocked")
    assert result["metrics"]["candidate_count"] == 0
    if success:
        assert result["outputs"]["md_analyses"][0]["kind"] == "md_analysis"
        assert not result["outputs"]["surface_analyses"]
        assert state["nodes"]["md_analysis"]["output"]["content_manifest"]


def test_streaming_fluctuations_are_population_rmsf_about_window_mean():
    accumulator = CoordinateFluctuations(2)
    frames = np.asarray([[[0, 0, 0], [1, 0, 0]], [[2, 0, 0], [1, 0, 0]], [[4, 0, 0], [1, 0, 0]]], dtype=float)
    for frame in frames:
        accumulator.update(frame)
    expected = np.sqrt(np.mean(np.sum((frames - frames.mean(axis=0)) ** 2, axis=2), axis=0))
    assert accumulator.rmsf() == pytest.approx(expected)
    with pytest.raises(ValueError, match="finite"):
        accumulator.update(np.full((2, 3), float("nan")))
    assert radius_of_gyration([[0, 0, 0], [2, 0, 0]], [1, 1]) == pytest.approx(1.)
    assert radius_of_gyration([[0, 0, 0], [2, 0, 0]], [1, 3]) == pytest.approx(np.sqrt(.75))


def test_md_pipeline_submission_requests_cpu_and_keeps_child_lineage(tmp_path, monkeypatch):
    from mn_molecular_design_studio import workspace
    from mn_molecular_design_studio.cluster import config
    from mn_molecular_design_studio.engine.workflow_engine.core import jobs
    from mn_molecular_design_studio.engine.workflow_engine.services import workflow_automation
    parent = tmp_path / "parent"
    _json(parent / "metadata.json", {})
    _json(parent / "input.json", {})
    captured = {}

    def submit(path):
        captured.update(json.loads(Path(path).read_text()))
        child = jobs.create_job("md-analysis", "md_analysis", "md_analysis", {})
        return {"job": {"run_dir": str(child.run_dir)}}

    monkeypatch.setattr(jobs, "runs_root", lambda: tmp_path / "runs")
    monkeypatch.setattr(workflow_automation, "submit_workflow_request", submit)
    monkeypatch.setattr(workspace, "mark_studio_job", lambda *args, **kwargs: None)
    monkeypatch.setattr(config, "identity", lambda: "local-node")
    child = runner._submit({"workflow": "ligand.md.analysis", "parameters": {"cpu_cores": 3}}, parent,
        {"id": "md_analysis"}, owner_id="owner", project_id="project", gpu_device="all")
    assert captured["resources"] == {"gpu_device": "none", "cpu_cores": 3, "min_vram_gb": 0}
    assert captured["database_collection_policy"] == "none"
    metadata = json.loads((child / "metadata.json").read_text())
    assert metadata["pipeline_parent_node_id"] == "local-node"
    assert metadata["parent_run_id"] == parent.name


def test_md_source_picker_uses_readable_recorded_segments(md_source, monkeypatch):
    from mn_molecular_design_studio import md_source_ui
    params, access = md_source
    source = Path(params["source_run_dir"])
    monkeypatch.setattr(md_source_ui, "indexed_production_segments", lambda *args: [])
    monkeypatch.setattr(md_source_ui, "_list_remote_md_jobs", lambda *args: [])
    monkeypatch.setattr(md_source_ui, "_list_accessible_md_jobs", lambda *args: [
        {"run_dir": str(source), "run_id": "source", "campaign_name": "Ligand campaign"}])
    monkeypatch.setattr(md_source_ui, "source_options_for_job", lambda row: [{"option_id": "segment-2",
        "label": "Ligand A · replica 2 · 99 ns", "trajectory_path": source / "production.dcd",
        "topology_paths": [source / "system.pdb"]}])
    app = AppTest.from_string(f'''
import streamlit as st
from mn_molecular_design_studio.md_source_ui import select_md_result
values = select_md_result({params!r}, user={{"id": "owner", "role": "admin"}}, project_id="project", key="test")
st.json(values)
''').run()
    assert not app.exception
    assert any(item.label == "Matching topology" and item.value == "system.pdb" for item in app.selectbox)
    assert json.loads(app.json[0].value)[0] == params


def test_md_dataset_picker_resolves_only_the_selected_remote_study(monkeypatch, tmp_path):
    from mn_molecular_design_studio import auth, md_source_ui, molecule_imports
    from mn_molecular_design_studio.molecular_database import MolecularDatabase

    user = {"id": "owner", "role": "user"}
    project = "project"
    node_id = "086e585f-f35d-4444-8049-d968acf37821"
    database = MolecularDatabase(tmp_path)
    monkeypatch.setattr(auth, "accessible_project_ids", lambda actor: [project] if actor == user else [])
    for selected_project in (project, "other"):
        imported = database.import_records({"id": "owner", "role": "admin"},
            molecule_imports.parse_smiles("CCO ligand"), name="MD Dataset", project_id=selected_project,
            origin={"source_node": node_id})
        group, molecule = imported["group_id"], imported["molecule_ids"][0]
        for study, status in (("chosen", "completed"), ("failed", "failed")):
            database.add_observation(group, molecule, "md.production", "archive", {}, context={
                "source_task_group": "ligand-md", "study_id": study, "source_production_run_id": "segment",
                "production_status": status, "replica_index": 2, "target_receptor": "TRα",
                "target_pdb_id": "4LNW", "settings": {"md_engine": "openmm"},
            })
        for segment in ("segment", "different-segment"):
            database.add_observation(group, molecule, "md.analysis", "report-job", {}, context={
                "source_task_group": "md-analysis", "study_id": "chosen", "target_pdb_id": "4LNW",
                "source_production_run_id": segment, "source_summary_relative_path": f"{segment}.json",
                "analysis_run_id": f"report-{segment}", "replica_index": 2,
            })
    records = md_source_ui.indexed_production_segments(database, user, project)
    assert len(records) == 1
    assert not md_source_ui.indexed_production_segments(database, {"id": "outsider", "role": "user"}, project)
    assert records[0]["node_id"] == node_id
    assert [report["name"] for report in records[0]["reports"]] == ["report-segment"]
    monkeypatch.setattr(md_source_ui, "MolecularDatabase", lambda: database)
    monkeypatch.setattr(md_source_ui, "_list_accessible_md_jobs", lambda *args: [])
    monkeypatch.setattr(md_source_ui, "_list_remote_md_jobs", lambda *args: [{
        "_md_cluster_job_id": "remote-job", "_md_source_node": node_id, "_md_remote": True,
        "task_group": "ligand-md", "run_id": "archive", "owner_id": "owner",
    }])
    matching = {"option_id": "study:1:segment:prod.dcd|topology:system.pdb", "label": "Matching pair",
                "topology_relative_path": "system.pdb", "segment": {"run_id": "segment"},
                "study": {"study_id": "chosen"}, "trajectory_relative_path": "prod.dcd"}
    wrong = {**matching, "option_id": "study:0:segment:other.dcd|topology:system.pdb",
             "label": "Wrong study", "study": {"study_id": "other"}}
    monkeypatch.setattr(md_source_ui, "remote_source_options", lambda *args, **kwargs: [wrong, matching])
    app = AppTest.from_string(f'''
import streamlit as st
from mn_molecular_design_studio.md_source_ui import select_md_result
values, label = select_md_result({{}}, user={user!r}, project_id={project!r}, key="test", indexed_record={records[0]["id"]!r})
st.json(values)
''').run()
    assert not app.exception
    assert "prod.dcd" in [item.value for item in app.text]
    assert any(item.label == "Saved analysis" and "report-segment" in item.options[0] for item in app.selectbox)
    assert json.loads(app.json[0].value) == {
        "source_run_dir": f"cluster://{node_id}/ligand-md/archive",
        "option_id": "study:1:segment:prod.dcd",
        "topology_relative_path": "system.pdb",
    }


@pytest.mark.parametrize("batch", [False, True])
def test_md_results_popup_returns_selection_to_step_before_saving(md_selections, monkeypatch, batch):
    import streamlit as st
    from mn_molecular_design_studio import md_source_ui

    params = md_selections[0]

    def select(*args, **kwargs):
        index = st.selectbox("Replica to import", range(len(md_selections)), key="test-md-replica")
        return md_selections[index], "Imported MD replica"

    monkeypatch.setattr(md_source_ui, "select_md_result", select)
    app = AppTest.from_string('''
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import new_graph
from mn_molecular_design_studio.pipeline_graph_ui import _open_node_editor, _show_node_editor
if "test-graph" not in st.session_state:
    graph = new_graph("md_analysis")
    st.session_state["test-graph"] = graph
    _open_node_editor("test", graph["nodes"][0]["id"])
_show_node_editor("test", owner_id="owner", project_id="project", submit_api=lambda *args: {},
                  search_jobs=lambda **kwargs: {}, database_user={"id": "owner"}, stage_edits=True)
''').run()

    def button(label):
        return next(item for item in app.button if item.label == label)

    assert not app.exception
    assert button("Save step").proto.disabled
    app.text_input[0].set_value("My MD input").run()
    button("Import from My Results").click().run()
    button("Back to step").click().run()
    assert app.text_input[0].value == "My MD input"
    assert button("Save step").proto.disabled

    button("Import from My Results").click().run()
    if batch:
        button("Add to batch").click().run()
        assert button("Add to batch").disabled
        app.selectbox(key="test-md-replica").set_value(1).run()
        button("Add to batch").click().run()
        assert button("Use selected trajectories (2)")
        button("Remove").click().run()
        app.selectbox(key="test-md-replica").set_value(0).run()
        button("Add to batch").click().run()
        button("Use selected trajectories (2)").click().run()
        expected = [md_selections[1], md_selections[0]]
        assert any("2 selected trajectories" in line.value for line in app.markdown)
    else:
        button("Use trajectory").click().run()
        expected = []
        assert any(line.value == "Imported MD replica" for line in app.text)
    assert not app.exception
    assert not app.session_state["test-graph"]["nodes"][0]["data"]["params"]["source_run_dir"]
    button("Save step").click().run()
    assert not app.exception
    assert app.session_state["test-graph"]["nodes"][0]["data"]["params"] == {
        **(expected[0] if expected else params), "md_selections": expected}
    assert app.session_state["test-graph"]["nodes"][0]["data"]["label"] == "My MD input"


def test_md_results_search_groups_replicas_and_filters_mixed_campaigns():
    from mn_molecular_design_studio.md_results_catalog import matching_studies

    reference = {"title": "Reference study", "target": "TRα", "pdb": "4LNW", "ligand": "reference ligand",
                 "engine": "OpenMM", "workstation": "Lab A", "date": "2026-02-01", "available": True,
                 "study_key": "alpha", "job_name": "TRα/TRβ collection", "reports": [{"id": "report"}]}
    first = {**reference, "id": "first", "replica": "1"}
    second = {**reference, "id": "second", "replica": "2", "reports": []}
    beta = {**first, "id": "beta", "target": "TRβ", "study_key": "beta", "pdb": "2ABC"}
    offline = {**second, "id": "offline", "available": False, "engine": "GROMACS", "workstation": "Lab B"}
    rows = [first, beta, second, offline]
    for alias in ("THRA", "THRα", "TRα"):
        assert matching_studies(rows, query=alias + " 4LNW") == [[second, offline, first]]
    assert matching_studies(rows, query="THRA replica 1") == [[first]]
    assert matching_studies(rows, query="THRA", analysis="Has linked analysis") == [[first]]
    assert matching_studies(rows, workstation="Lab B", engines=["GROMACS"],
                            availability="Report or offline only") == [[offline]]


def test_md_result_analysis_plot_requires_exact_legacy_segment():
    from mn_molecular_design_studio.md_results_preview_ui import rmsd_preview

    report = {"success": True, "replicas": [{"run_id": "production", "replica": 2}],
              "replica_series": [{"replica": 2, "time_ns": [0, 1], "backbone_rmsd_angstrom": [1.5, 2.5]}]}
    assert rmsd_preview(report, "different-segment", "2", None) == []
    assert rmsd_preview(report, "production", "1", None) == []
    assert rmsd_preview(report, "production", "2", None) == [
        {"Time (ns)": 0.0, "Backbone RMSD (Å)": 1.5}, {"Time (ns)": 1.0, "Backbone RMSD (Å)": 2.5},
    ]


def test_md_results_timeline_preserves_explicit_continuations_and_appended_duration():
    from mn_molecular_design_studio.md_results_catalog import _attach_replica_timelines

    original = {"study_key": "study", "replica": "2", "segment_id": "first", "continuation_of": "",
                "engine": "OpenMM", "duration": 50, "date": "2026-07-29", "trajectory_appended": None,
                "requested_ns": None}
    continuation = {**original, "segment_id": "continued", "continuation_of": "first", "date": "2026-08-03",
                    "requested_ns": 100}
    unrelated = {**original, "segment_id": "different", "replica": "3"}
    _attach_replica_timelines([continuation, unrelated, original])
    assert original["timeline"] == continuation["timeline"]
    assert original["timeline"]["duration"] == 100
    assert [row["duration"] for row in original["timeline"]["segments"]] == [50, 50]
    assert original["timeline"]["appended_segment"] is None
    assert "timeline" not in unrelated

    appended = {**continuation, "duration": 100, "trajectory_appended": True}
    _attach_replica_timelines([original, appended])
    assert appended["timeline"]["duration"] == 100
    assert appended["timeline"]["appended_segment"] == "continued"


def test_trajectory_plot_selector_displays_one_dynamics_chart_at_a_time(tmp_path):
    output = tmp_path / "run/artifacts/md_analysis"
    output.mkdir(parents=True)
    (output / "timeseries.csv").write_text(
        "time_ns,protein_aligned_backbone_rmsd_angstrom,ligand_rmsd_angstrom,protein_rg_angstrom,protein_ligand_minimum_distance_angstrom\n"
        "0,0,0,10,3\n1,1,2,11,3.5\n")
    (output / "rmsf.csv").write_text("selection,atom_index,atom,residue,rmsf_angstrom\nprotein_ca,1,CA,A:1:ALA,0.5\nligand_heavy,5,C1,A:501:LIG,1.5\n")
    (output / "residue_contacts.csv").write_text("residue,contact_occupancy_fraction\nA:1:ALA,0.5\n")
    summary = {"success": True, "schema_version": 1, "artifacts": {"rmsf_csv": "artifacts/md_analysis/rmsf.csv"}}
    app = AppTest.from_string(f'''
import streamlit as st
from pathlib import Path
from mn_molecular_design_studio.md_results_ui import _render_md_analysis_summary
_render_md_analysis_summary(st, {summary!r}, run_root=Path({str(output.parents[1])!r}))
''').run()
    assert not app.exception
    plot = app.selectbox(key="md-results-trajectory-plot")
    assert plot.value == "RMSD over time"
    assert plot.options == ["RMSD over time", "Radius of gyration", "Minimum protein–ligand distance",
                            "Protein Cα RMSF", "Ligand heavy-atom RMSF"]
    for selected in plot.options:
        app.selectbox(key="md-results-trajectory-plot").select(selected).run()
        assert not app.exception
        assert len(app.get("arrow_vega_lite_chart")) + len(app.get("vega_lite_chart")) == 1


def test_open_gbsa_shared_trajectory_picker_accepts_only_one_segment(md_selections, monkeypatch):
    from mn_molecular_design_studio import md_source_ui

    monkeypatch.setattr(md_source_ui, "select_md_result", lambda *a, **k: (md_selections[0], "One segment"))
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import use_shared_pipeline_template
from mn_molecular_design_studio.pipeline_graph_ui import _open_node_editor, _show_node_editor
if "test-graph" not in st.session_state:
    graph = use_shared_pipeline_template("md_segment_review")
    st.session_state["test-graph"] = graph
    _open_node_editor("test", graph["nodes"][0]["id"])
_show_node_editor("test", owner_id="owner", project_id="project", submit_api=None,
                  search_jobs=lambda **kwargs: {}, database_user={"id": "owner"}, stage_edits=True)
""").run()
    assert not app.exception
    next(b for b in app.button if b.label == "Import from My Results").click().run()
    assert not app.exception and "Add to batch" not in [b.label for b in app.button]
    next(b for b in app.button if b.label == "Use trajectory").click().run()
    next(b for b in app.button if b.label == "Save step").click().run()
    assert not app.exception
    assert app.session_state["test-graph"]["nodes"][0]["data"]["params"] == {**md_selections[0], "md_selections": []}
