"""Display shared prediction settings using the canvas node's existing fields."""
from __future__ import annotations

import math

import streamlit as st

from mn_molecular_design_studio.cofolding_input import (
    _localfold_editor_profiles, family_prediction_settings, prediction_settings_for, render_prediction_settings_editor,
)
from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES
from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, OPTIMIZED_PREDICTION_NODE_ENGINES


def prediction_form(kind, node_fields, *, molecular_input=False):
    if kind == "tile_af3_jax":
        return _colabfold_form()
    engine = {"af3": "alphafold3", "boltz2": "boltz2", "rf3": "rf3_foundry"}.get(
        kind, OPTIMIZED_PREDICTION_NODE_ENGINES.get(kind),
    )
    if engine is None:
        return None

    aliases = {"use_msa": "target_use_msa", "accept_terms": "accept_alphafold3_terms"}
    if kind == "rf3":
        from mn_molecular_design_studio.pipeline_graph import RF3_MOLECULE_FIELDS, RF3_MOLECULE_NAMES

        aliases.update(RF3_MOLECULE_NAMES)
        if molecular_input:
            aliases["use_msa"] = RF3_MOLECULE_NAMES["target_use_msa"]
            node_fields = RF3_MOLECULE_FIELDS
        else:
            node_fields = [field for field in node_fields if not field.get("molecular_input_only")]
    node_fields = {field["name"]: field for field in node_fields}
    if engine == "localfold":
        profiles, sources = {}, {}
        for model, profile in _localfold_editor_profiles().items():
            config, model_sources = _canvas_controls(profile["prediction"], node_fields, aliases, model_defaults=True)
            profiles[model] = {"prediction": {**config, "samples": profile["prediction"]["samples"],
                                               "sample_max": profile["prediction"]["sample_max"]}}
            sources.update(model_sources)
        return {**profiles["alphafold3"]["prediction"], "localfold_profiles": profiles}, sources

    config = prediction_settings_for(ENGINE_PROFILES[engine])
    return _canvas_controls(config, node_fields, aliases, boltz=kind == "boltz2")


def legacy_rf3_form():
    """Use the canvas controls with the legacy workflow's numeric limits."""
    from mn_molecular_design_studio.engine.workflow_engine.workflows.refolding import RF3_MIN_RECYCLES

    fields = [{key: value for key, value in field.items() if key != "max"}
              for field in NODE_CATALOG["rf3"]["fields"]]
    for field in fields:
        if field["name"] == "n_recycles":
            field["min"] = RF3_MIN_RECYCLES
        elif field["name"] in {"num_steps", "seed"}:
            field.pop("min", None)
    config, sources = prediction_form("rf3", fields)
    return {**config, "sample_max": None}, sources


def _colabfold_form():
    from mn_molecular_design_studio.engine.workflow_engine.workflows.af3_jax_cofolding import MODEL_PROFILES

    modes = tuple(dict.fromkeys(mode for profile in MODEL_PROFILES.values() for mode in profile["modes"]))
    profile = {**MODEL_PROFILES["alphafold3"], "modes": modes, "default_recycles": 10}
    config = family_prediction_settings(profile, msa_max_depth=65536)
    aliases = {"samples": "num_diffusion_samples", "accept_terms": "accept_alphafold3_terms"}
    samples = aliases["samples"]
    fields = {samples: {"name": samples, "label": "Number of samples", "type": "number",
                        "default": config["samples"], "min": 1, "max": config["sample_max"]}}
    for shared in config["fields"]:
        key = shared["key"]
        if key in {"seed", "seed_count", "cpu_cores", "prioritize"}:
            continue
        name = aliases.get(key, key)
        field = {"name": name, "label": shared["label"], "default": shared["default"], "type": "number"}
        if shared.get("type") == "select":
            field.update(type="select", options=[value for value, _ in shared["choices"]])
        elif shared.get("type") == "bool":
            field["type"] = "boolean"
        else:
            field.update(min=shared["min"], max=shared["max"])
        fields[name] = field
    return _canvas_controls(config, fields, aliases)


def _canvas_controls(config, node_fields, aliases, *, boltz=False, model_defaults=False):
    samples = node_fields[aliases.get("samples", "samples")]
    sources = {"samples": samples}
    fields = []
    for shared in config["fields"]:
        name = shared["key"]
        field = node_fields.get(aliases.get(name, name))
        if field is None or shared.get("hidden"):
            continue
        sources[name] = field
        default = shared["default"] if model_defaults else field["default"]
        control = {**shared, "default": default, "required": False}
        if "help" in field:
            control["help"] = field["help"]
        elif name == "use_msa":
            control["help"] = field["label"]
        if field["type"] == "select":
            labels = dict(choice if isinstance(choice, (list, tuple)) else (choice, str(choice))
                          for choice in shared["choices"])
            control["choices"] = [(value, labels.get(value, str(value))) for value in field["options"]]
        if field["type"] == "number" and shared.get("type") != "select":
            numeric_type = "int" if isinstance(field["default"], int) else "float"
            control.update(type=numeric_type, min=field.get("min"), max=field.get("max"),
                           step=shared.get("step", 1 if numeric_type == "int" else 0.1))
        fields.append(control)

    return {**config, "fields": fields, "samples": samples["default"], "sample_min": samples["min"],
            "sample_max": samples.get("max"), "sample_label": samples["label"],
            "boltz": boltz}, sources


def _read_value(value, field):
    kind = field["type"]
    if kind == "boolean" and type(value) is bool:
        return value
    if kind == "text" and isinstance(value, str):
        return value
    if kind == "select" and any(type(value) is type(option) and value == option for option in field["options"]):
        return value
    if kind == "number" and type(value) in {int, float}:
        in_range = field.get("min", -math.inf) <= value <= field.get("max", math.inf)
        if in_range and (type(value) is int or math.isfinite(value)):
            if not isinstance(field["default"], int):
                return float(value)
            if value == int(value):
                return int(value)
    raise ValueError(f"Enter a valid value for {field['label']}.")


def render_prediction_form(form, values, *, key, ready, submit_label=None, basic=False):
    config, sources = form
    initial = {name: values.get(field["name"], field["default"]) for name, field in sources.items()}
    config = dict(config)
    localfold_profiles = config.pop("localfold_profiles", None)
    # Keep every saved value and validate the full form. Only the displayed controls change.
    def display(profile):
        if not basic:
            return profile
        primary = {"model", "num_recycles", "seed", "seed_count", "use_msa", "msa_mode"}
        return {**profile, "fields": [
            field if field.get("required") or field["key"] in primary else {**field, "hidden": True}
            for field in profile["fields"]
        ]}

    profiles = localfold_profiles
    if basic and profiles:
        profiles = {model: {**v, "prediction": display(v["prediction"])} for model, v in profiles.items()}
    settings, applied = render_prediction_settings_editor(
        display(config), initial, key=key, can_apply=ready, localfold_profiles=profiles, submit_label=submit_label,
    )
    try:
        active = sources.keys()
        profile = config
        if localfold_profiles:
            model = _read_value(settings["model"], sources["model"])
            profile = localfold_profiles[model]["prediction"]
            active = {field["key"] for field in profile["fields"]} | {"samples"}
        minimum = profile.get("sample_min_modes", {}).get(settings.get("optimization_mode"), profile.get("sample_min", 1))
        maximum = profile.get("sample_max")
        samples = _read_value(settings["samples"], sources["samples"])
        if samples < minimum or maximum is not None and samples > maximum:
            raise ValueError(f"Choose a valid sample count for this mode (minimum {minimum}"
                             + (f", maximum {maximum})." if maximum is not None else ")."))
        updated = {}
        for name, field in sources.items():
            try:
                updated[field["name"]] = _read_value(settings[name], field)
            except (KeyError, ValueError):
                if name in active:
                    raise
    except (KeyError, ValueError) as exc:
        if applied or submit_label is None:
            st.error(str(exc) if isinstance(exc, ValueError) else "The prediction form is missing a setting.")
        return {}, False
    return updated, applied and ready
