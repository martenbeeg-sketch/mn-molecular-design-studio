from mn_molecular_design_studio import pipeline_graph
from mn_molecular_design_studio.tool_connections import connection_catalog, editor_connections


def test_registered_nodes_expose_one_uniform_contract():
    required = {"operation", "category", "inputs", "outputs", "parameters", "constraints"}
    for kind, spec in pipeline_graph.NODE_CATALOG.items():
        names = [field["name"] for field in spec["fields"]]
        assert len(names) == len(set(names)), kind
        contract = pipeline_graph.capability_contract(kind, spec)
        assert required <= set(contract)
        assert len(contract["inputs"]) == len(spec.get("inputs") or [])
        assert len(contract["outputs"]) == len(spec.get("outputs") or [])
        assert all("artifact_types" in port and "required" in port and "multiple" in port
                   for port in contract["inputs"])
        assert all("artifact_types" in port and "metrics" in port for port in contract["outputs"])


def test_new_registered_metric_tool_automatically_connects_and_populates_filter(monkeypatch):
    # A hypothetical registration proves that compatibility and Filter metric
    # discovery consume the registry contract without Filter-specific edits.
    spec = {
        "key": "minimal_test_tool", "label": "Minimal test tool", "category": "Analysis",
        "description": "A temporary declared operation used to test modularity.",
        "inputs": [{"id": "in", "label": "Prediction", "accepts": ["prediction"], "multiple": False}],
        "outputs": [{"id": "out", "label": "Prediction with score", "type": "prediction"}],
        "fields": [{"name": "cutoff", "default": 0.0, "min": -1, "max": 1}],
        "formats": ["pdb"], "workflow": "test.minimal_metric",
        "output_metrics": [{"field": "test_tool.score", "label": "Test score", "unit": "fraction",
                            "method": "minimal deterministic test tool", "direction": "higher"}],
    }
    monkeypatch.setitem(pipeline_graph.NODE_CATALOG, "minimal_test_tool", spec)
    assert pipeline_graph.connection_compatibility("minimal_test_tool", "filter")["compatible"]
    graph = {"nodes": [
        {"id": "predictor", "data": {"kind": "boltz2"}},
        {"id": "test", "data": {"kind": "minimal_test_tool"}},
        {"id": "filter", "data": {"kind": "filter"}},
    ], "edges": [
        {"source": "predictor", "target": "test"},
        {"source": "test", "target": "filter"},
    ]}
    declared = pipeline_graph.filter_metric_options(graph, "filter")
    assert any(item["field"] == "test_tool.score" and item["availability"] == "declared" for item in declared)
    observed = pipeline_graph.filter_metric_options(graph, "filter", [
        {"candidate_id": "observed", "source_tool": "minimal_test_tool", "stage": "analysis",
         "metrics": {"runtime_metric": 0.5}, "raw_metadata": {}}
    ])
    assert any(item["field"] == "runtime_metric" and item["availability"] == "observed" for item in observed)


def test_filter_editor_preserves_legacy_range_and_adds_removable_thresholds(monkeypatch):
    from streamlit.testing.v1 import AppTest

    monkeypatch.setitem(pipeline_graph.NODE_CATALOG["run_source"], "output_metrics", [
        {"field": "score", "label": "Score", "method": "Saved results", "direction": "higher"},
        {"field": "error", "label": "Error", "method": "Saved results", "direction": "lower"},
    ])
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.candidate_selection import selection_policy
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_node_ui import _render_filter_options

spec = NODE_CATALOG["filter"]
values = {field["name"]: field["default"] for field in spec["fields"]}
values.update(metric="old_score", operator="between", threshold=-1.0, threshold_max=0.0,
              higher_is_better=False)
graph = {"nodes": [{"id": "source", "data": {"kind": "run_source"}}],
         "edges": [{"source": "source", "target": "filter"}]}
if _render_filter_options(values, spec, graph, "filter", (), key="test"):
    st.session_state["policy"] = selection_policy(values)
else:
    st.session_state["policy"] = None
""").run()
    assert not app.exception
    assert app.session_state["policy"]["rules"] == [
        {"field": "old_score", "operator": "between", "value": -1.0, "upper_value": 0.0},
    ]
    assert app.session_state["policy"]["direction"] == "lower"
    assert app.session_state["policy"]["ranking_metric"] == "old_score"

    app.selectbox(key="test-add-measurement").select("error").run()
    app.button(key="test-add-rule").click().run()
    assert not app.exception
    assert app.session_state["policy"] is None
    threshold = next(widget for widget in app.number_input if widget.label == "Threshold")
    threshold.set_value(0.25).run()
    app.selectbox(key="test-ranking-metric").select("score").run()
    app.number_input(key="test-limit").set_value(4).run()
    assert not app.exception
    policy = app.session_state["policy"]
    assert policy["rules"][1] == {"field": "error", "operator": "<=", "value": 0.25}
    assert (policy["ranking_metric"], policy["direction"], policy["limit"]) == ("score", "higher", 4)

    next(widget for widget in app.button if widget.label == "Remove criterion 1").click().run()
    assert not app.exception
    assert app.session_state["policy"]["rules"] == [
        {"field": "error", "operator": "<=", "value": 0.25},
    ]


def test_generic_workflow_form_round_trips_values_on_both_surfaces():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.workflow_settings_ui import read_workflow_input, render_workflow_input

parameters = [
    {"name": "paths", "type": "list[pathlib.Path] | None", "default": None},
    {"name": "count", "type": "int | None", "default": None},
    {"name": "mode", "type": "one of 'fast', 'exact'", "default": "fast"},
]
for surface in ("tile", "canvas"):
    values = {}
    for parameter in parameters:
        name = parameter["name"]
        standalone = surface == "tile"
        raw = render_workflow_input(parameter, parameter["default"], key=f"{surface}-{name}", standalone=standalone)
        values[name] = read_workflow_input(parameter, raw, standalone=standalone)
    st.session_state[surface] = values
""").run()
    assert not app.exception
    app.text_input(key="tile-paths").set_value("one.csv, two.csv").run()
    app.text_area(key="canvas-paths").set_value('["one.csv", "two.csv"]').run()
    for surface in ("tile", "canvas"):
        app.number_input(key=f"{surface}-count").set_value(7).run()
        app.selectbox(key=f"{surface}-mode").select("exact").run()
        assert not app.exception
        assert app.session_state[surface] == {"paths": ["one.csv", "two.csv"], "count": 7, "mode": "exact"}


def test_localfold_canvas_form_preserves_numeric_choices(monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import cofolding_input

    changed = {}

    def editor(*, initial, capabilities, **kwargs):
        assert capabilities["localfold"] and capabilities["settings_only"]
        fields = capabilities["localfold_profiles"]["af2_ptm"]["prediction"]["fields"]
        assert (3, "3") in next(field["choices"] for field in fields if field["key"] == "af2_num_models")
        assert "use_target_template" not in initial["settings"]
        return {**initial, "settings": {**initial["settings"], **changed}}

    monkeypatch.setattr(cofolding_input, "_get_editor", lambda: editor)

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

spec = NODE_CATALOG["prediction_localfold"]
node = {"id": "step", "data": {"kind": "prediction_localfold", "label": spec["label"], "params": {
    "model": "af2_ptm", "num_recycles": 17, "max_msa_seqs": 400,
}}}
st.session_state["settings"] = render_node_form(
    node, {"nodes": [node], "edges": []}, key="test", render_input=lambda: {}, owner_id="qa"
)[0]
""").run()
    assert not app.exception
    assert app.session_state["settings"]["af2_num_models"] == 1
    changed.update(af2_num_models=3)
    app.run()
    assert not app.exception
    settings = app.session_state["settings"]
    assert settings["af2_num_models"] == 3
    assert settings["num_recycles"] == 17
    assert settings["max_msa_seqs"] == 400
    assert app.checkbox(key="test-use_target_template").value is True


def test_colabfold_canvas_applies_shared_controls_inside_workflow_parameters(monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import cofolding_input

    def editor(*, initial, capabilities, **kwargs):
        assert capabilities["settings_only"]
        assert initial["settings"]["samples"] == 2
        assert "seeds" not in initial["settings"]
        return {**initial, "submit_token": "update", "settings": {**initial["settings"], "num_recycles": 12}}

    monkeypatch.setattr(cofolding_input, "_get_editor", lambda: editor)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

node = {"id": "step", "data": {"kind": "tile_af3_jax", "label": "ColabFold", "params": {
    "workflow_parameters": {"model_name": "openfold3", "num_diffusion_samples": 2, "seeds": [19, 23]},
}}}
st.session_state["form"] = render_node_form(
    node, {"nodes": [node], "edges": []}, key="test", render_input=None, owner_id="qa",
)
""").run()
    assert not app.exception
    assert app.selectbox(key="test-model_name").value == "openfold3"
    params, _, action, _ = app.session_state["form"]
    assert action == "apply"
    assert params == {"workflow_parameters": {
        "model_name": "openfold3", "num_diffusion_samples": 2, "num_recycles": 12, "seeds": [19, 23],
    }}


def test_registered_canvas_fields_keep_node_defaults_and_numeric_bounds():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

node = {"id": "step", "data": {"kind": "protenix_cli", "label": "Protenix CLI", "params": {"cycle": 4.0}}}
st.session_state["settings"] = render_node_form(
    node, {"nodes": [node], "edges": []}, key="test", render_input=None, owner_id="qa"
)[0]
""").run()
    assert not app.exception
    assert app.number_input(key="test-samples").value == 1
    assert app.number_input(key="test-samples").proto.max == 100
    assert type(app.number_input(key="test-cycle").value) is int
    app.number_input(key="test-samples").set_value(7).run()
    app.checkbox(key="test-use_template").check().run()
    app.text_input(key="test-seeds").set_value("101, 202").run()
    assert not app.exception
    params = app.session_state["settings"]
    assert params["samples"] == 7
    assert params["use_template"] is True
    assert params["seeds"] == "101, 202"
    assert "source_run_dir" not in params


def test_shared_boltz_canvas_form_applies_only_the_existing_graph_fields(monkeypatch):
    from streamlit.testing.v1 import AppTest
    from mn_molecular_design_studio import cofolding_input

    event = {}

    def editor(*, initial, capabilities, **kwargs):
        assert capabilities["settings_only"] and capabilities["boltz"]
        assert capabilities["prediction"]["sample_max"] == 5
        assert initial["cards"] == []
        assert initial["settings"]["use_msa"] is True
        assert initial["settings"]["samples"] == 2
        assert "predict_affinity" not in initial["settings"]
        return {**initial, **event, "settings": {**initial["settings"], **event.get("settings", {})}}

    monkeypatch.setattr(cofolding_input, "_get_editor", lambda: editor)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.pipeline_node_ui import render_node_form

node = {"id": "step", "data": {"kind": "boltz2", "label": "Boltz-2", "params": {"samples": 2}}}
st.session_state["form"] = render_node_form(
    node, {"nodes": [node], "edges": []}, key="test", render_input=lambda: {}, owner_id="qa"
)
""").run()
    assert not app.exception
    assert app.session_state["form"][0]["samples"] == 2
    assert app.checkbox(key="test-predict_affinity").value is False

    event.update(submit_token="first", settings={"samples": 3, "use_msa": False, "cpu_cores": 100})
    app.run()
    assert not app.exception
    params, _, action, _ = app.session_state["form"]
    assert action == "apply"
    assert params["samples"] == 3
    assert params["target_use_msa"] is False
    assert not {"use_msa", "cpu_cores"}.intersection(params)
    assert app.run().session_state["form"][2] is None

    event.update(submit_token="second", settings={"samples": 2.5})
    app.run()
    assert not app.exception
    assert app.session_state["form"][2] is None
    assert app.error


def test_connection_catalog_matches_canvas_for_every_registered_port_pair():
    page = connection_catalog(view="connections", query="", operation="", direction="both",
                              artifact_type="", offset=0, limit=10000)
    advertised = {(row["source"], row["output"], row["target"], row["input"]): row["artifact_type"]
                  for row in page["items"]}
    assert len(advertised) == page["total"]
    for source_kind, source in pipeline_graph.NODE_CATALOG.items():
        for output in source["outputs"]:
            for target_kind, target in pipeline_graph.NODE_CATALOG.items():
                for input_port in target["inputs"]:
                    key = (source_kind, output["id"], target_kind, input_port["id"])
                    result = pipeline_graph.connection_compatibility(
                        source_kind, target_kind, source_handle=output["id"], target_handle=input_port["id"],
                    )
                    assert advertised.get(key) == result.get("artifact_type"), key
                    assert (key in advertised) == result["compatible"], key


def test_active_learning_catalogue_only_offers_connections_in_the_template():
    graph = pipeline_graph.new_graph("unidock_active_learning")
    pipeline_graph.validate_graph(graph)
    kinds = {node["id"]: node["data"]["kind"] for node in graph["nodes"]}
    expected = {(kinds[edge["source"]], kinds[edge["target"]]) for edge in graph["edges"]}
    page = connection_catalog(view="connections", query="", operation="", direction="both",
                              artifact_type="active_learning_state", offset=0, limit=100)
    assert {(row["source"], row["target"]) for row in page["items"]} == expected


def test_editor_and_mcp_use_the_same_outgoing_port_matches():
    page = connection_catalog(view="connections", query="", operation="filter", direction="outgoing",
                              artifact_type="", offset=0, limit=10000, port="fail")
    index = editor_connections()
    assert page["items"]
    assert all(row["output"] == "fail" for row in page["items"])
    rebuilt = {(row["target"], row["input"]): row["artifact_type"] for row in page["items"]}
    assert rebuilt == {(target, port): kind for target, match in index["wires"]["filter"]["fail"].items()
                       for port, kind in match.items()}
    assert index["wires"]["tile_prepare_library"]["out"]["tile_library_centroids"]["features"] == "fingerprint_manifest"
    assert any(row["target"] == "library.seed_dock" for row in index["handoffs"]["library.centroids"])


def test_canvas_groups_round_trip_without_modifying_the_execution_plan():
    graph = pipeline_graph.new_graph("md_simulation")
    baseline = pipeline_graph.validate_graph(graph)
    groups = [{"id": "group-preparation", "name": "Prepare and simulate", "collapsed": True,
               "members": [node["id"] for node in graph["nodes"][:2]]}]
    grouped = pipeline_graph.validate_graph(dict(graph, layout_groups=groups))
    assert grouped["graph"]["layout_groups"] == groups
    assert grouped["graph"]["nodes"] == baseline["graph"]["nodes"]
    assert grouped["graph"]["edges"] == baseline["graph"]["edges"]
    assert grouped["order"] == baseline["order"]
