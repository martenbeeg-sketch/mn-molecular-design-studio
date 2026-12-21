"""Shared schema-driven settings controls for tool pages and pipeline steps."""
from __future__ import annotations

import json

import streamlit as st

from mn_molecular_design_studio.workflow_json_schema import type_schema


def analysis_sections(parameters):
    """Order optional analysis controls without changing the registered fields or keys."""
    groups = {"Analysis settings": [], "Structure and selection": [],
              "Source details": [], "Compute and scheduling": []}
    for parameter in parameters:
        name = parameter["name"]
        if name in {"cpu_cores", "gpu_device", "nprocs"}:
            group = "Compute and scheduling"
        elif name.startswith("source_") or name.startswith("_"):
            group = "Source details"
        elif name.startswith(("selected_", "ligand_selection")) or name in {"binder_chains", "target_chains"}:
            group = "Structure and selection"
        else:
            group = "Analysis settings"
        groups[group].append(parameter)
    return groups


def _input_schema(parameter):
    schema = type_schema(parameter["type"])
    variants = [item for item in schema.get("anyOf", [schema]) if item.get("type") != "null"]
    if variants and all(item == variants[0] for item in variants):
        return variants[0]
    return {}


def _input_label(parameter):
    label = parameter.get("label", parameter["name"].replace("_", " ").capitalize())
    return {"Cpu cores": "CPU cores", "Gpu device": "GPU device", "Selected model id": "Selected model ID",
            "Selected model ids": "Selected model IDs", "Source workstation id": "Source workstation ID"}.get(label, label)


def render_workflow_input(parameter, value, *, key, standalone=False):
    """Render a field without validating text before the caller submits it."""
    name = parameter["name"]
    label = _input_label(parameter) + (" *" if parameter.get("required") else "")
    schema = _input_schema(parameter)
    kwargs = {"key": key, "help": parameter.get("help", f"Workflow field {name} ({parameter['type']})")}
    options = parameter.get("choices") or schema.get("enum")
    if options:
        default = 0 if standalone and parameter.get("choices") else None
        return st.selectbox(label, options, index=options.index(value) if value in options else default, **kwargs)
    kind = schema.get("type")
    if kind == "boolean":
        return st.checkbox(label, value=bool(value) if standalone or type(value) is bool else False, **kwargs)
    if kind in {"integer", "number"}:
        bounds = {f"{bound}_value": parameter[bound] for bound in ("min", "max") if bound in parameter}
        if kind == "integer":
            initial = value if type(value) is int else None
            return st.number_input(label, value=initial, step=1, **bounds, **kwargs)
        initial = float(value) if type(value) in {int, float} else None
        return st.number_input(label, value=initial, step=0.1, **bounds, **kwargs)
    if kind == "array" and standalone:
        initial = ", ".join(str(item) for item in value) if isinstance(value, (list, tuple, set)) else value
        return st.text_input(label, value=initial or "", placeholder="Separate values with commas", **kwargs)
    if kind == "string" or standalone and not schema:
        widget = st.text_area if any(part in name for part in ("sequence", "_text", "_json")) else st.text_input
        return widget(label, value="" if value is None else str(value), **kwargs)
    text = "" if value is None else json.dumps(value, indent=2)
    return st.text_area(label, value=text, placeholder="JSON value", **kwargs)


def read_workflow_input(parameter, raw, *, standalone=False):
    """Read the widget value while preserving each entry point's blank-field behavior."""
    schema = _input_schema(parameter)
    kind = schema.get("type")
    if raw is None or isinstance(raw, str) and not raw.strip():
        if not standalone:
            return raw if kind == "string" else None
        if "none" in parameter["type"].lower():
            return None
        return "" if parameter.get("required") else parameter.get("default")
    if parameter.get("choices") or schema.get("enum") or not isinstance(raw, str):
        return raw
    if kind == "array" and standalone:
        return [part.strip() for part in raw.replace("\n", ",").split(",") if part.strip()]
    if kind == "string" or standalone and not schema:
        return raw.strip() if standalone else raw
    parsed = json.loads(raw)
    expected = {"array": list, "object": dict}.get(kind)
    if expected is not None and not isinstance(parsed, expected):
        raise ValueError(f"Enter a JSON {kind} for {_input_label(parameter)}.")
    return parsed
