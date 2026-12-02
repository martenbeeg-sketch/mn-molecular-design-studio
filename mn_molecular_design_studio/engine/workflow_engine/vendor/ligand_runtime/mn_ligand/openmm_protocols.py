"""Portable OpenMM equilibration recipes shared by Studio and its runtime."""

import hashlib
import json
import math
import re

ROE_BROOKS = "roe_brooks_2020"
STANDARD_STAGED = "current_staged"
_STAGE_DEFAULTS = (
    ("Minimize", 1000, None, 5, 5, 5),
    ("NVT", 15000, 1, 5, 5, 5),
    ("Minimize", 1000, None, 2, 2, 2),
    ("Minimize", 1000, None, 0.1, 0.1, 0.1),
    ("Minimize", 1000, None, 0, 0, 0),
    ("NPT", 5000, 1, 1, 1, 1),
    ("NPT", 5000, 1, 0.5, 0.5, 0.5),
    ("NPT", 10000, 1, 0.5, 0, 0.5),
    ("NPT", 5000, 2, 0, 0, 0),
)
_STAGE_FIELDS = ("kind", "steps", "timestep_fs", "backbone", "sidechain", "ligand")
STAGE_RESTRAINTS = ("backbone", "sidechain", "ligand")
DENSITY_LIMITS = {"max_slope": 1e-6, "max_difference": 0.02, "max_residual_sum_squares": 0.5}
STANDARD_RESTRAINT_SCALES = {
    "protein_npt_release_scales": "1.0,0.5,0.1,0.01,0.0",
    "npt_restraint_release_scales": "1.0,0.5,0.2,0.05,0.0",
    "planarity_npt_release_scales": "1.0,0.5,0.2,0.05,0.0",
}


def roe_brooks_recipe():
    return {
        "stages": [dict(zip(_STAGE_FIELDS, row)) for row in _STAGE_DEFAULTS],
        "density": {"minimum_ns": 1.0, "maximum_ns": 5.0, "increment_ns": 1.0,
                    "sample_interval_ps": 4.0, **DENSITY_LIMITS},
    }


def standard_staged_recipe():
    return {
        "minimization_max_iterations": 5000, "minimization_tolerance_kjmol_nm": 10.0,
        "heating_start_temperature": 50.0, "heating_stages": 6, "heating_steps_per_stage": 250,
        "heating_timestep_fs": 1.0, "nvt_steps": 2500, "npt_steps": 2500, **STANDARD_RESTRAINT_SCALES,
    }


def _number(value, low, high, label):
    if type(value) not in (int, float) or not low <= value <= high:
        raise ValueError(f"{label} must be between {low:g} and {high:g}.")
    return float(value)


def validate_roe_brooks_recipe(recipe):
    if not isinstance(recipe, dict) or set(recipe) != {"stages", "density"}:
        raise ValueError("Provide the Roe–Brooks stages and density settings.")
    stages = recipe["stages"]
    if not isinstance(stages, list) or len(stages) != len(_STAGE_DEFAULTS):
        raise ValueError("Provide all nine initial Roe–Brooks stages.")
    resolved = []
    for index, (stage, default) in enumerate(zip(stages, _STAGE_DEFAULTS), 1):
        if not isinstance(stage, dict) or set(stage) != set(_STAGE_FIELDS) or stage["kind"] != default[0]:
            raise ValueError(f"Stage {index} must be {default[0]}.")
        kind, steps = stage["kind"], stage["steps"]
        if type(steps) is not int or not 1 <= steps <= 10_000_000:
            raise ValueError(f"Stage {index} needs an integer step or iteration count from 1 to 10,000,000.")
        timestep = stage["timestep_fs"]
        if kind == "Minimize" and timestep is not None:
            raise ValueError(f"Clear the timestep for minimization stage {index}.")
        resolved.append({
            "kind": kind, "steps": steps,
            "timestep_fs": None if kind == "Minimize" else _number(timestep, 0.1, 2.0, f"Stage {index} timestep (fs)"),
            **{name: _number(stage[name], 0, 100, f"Stage {index} {name} restraint") for name in STAGE_RESTRAINTS},
        })
    density = recipe["density"]
    if not isinstance(density, dict) or set(density) != set(roe_brooks_recipe()["density"]):
        raise ValueError("Provide all density stabilization settings.")
    density = {
        "minimum_ns": _number(density["minimum_ns"], 0.001, 100, "Minimum stabilization (ns)"),
        "maximum_ns": _number(density["maximum_ns"], 0.001, 100, "Maximum stabilization (ns)"),
        "increment_ns": _number(density["increment_ns"], 0.001, 100, "Plateau check interval (ns)"),
        "sample_interval_ps": _number(density["sample_interval_ps"], 0.1, 100, "Density sampling interval (ps)"),
        **{key: _number(density[key], 1e-12, 100, key.replace("_", " ").capitalize()) for key in DENSITY_LIMITS},
    }
    if max(density["minimum_ns"], density["increment_ns"]) > density["maximum_ns"]:
        raise ValueError("The maximum stabilization time must cover the minimum time and the plateau check interval.")
    if math.ceil(density["maximum_ns"] * 1000 / density["sample_interval_ps"]) < 10:
        raise ValueError("Choose a sampling interval that allows at least ten density samples before the time limit.")
    return {"stages": resolved, "density": density}


def validate_standard_staged_recipe(recipe):
    if not isinstance(recipe, dict) or set(recipe) != set(standard_staged_recipe()) or recipe.get("heating_timestep_fs") != 1.0:
        raise ValueError("Provide the Standard staged settings with a 1 fs heating timestep.")
    resolved = {
        **recipe, "heating_timestep_fs": 1.0,
        "heating_start_temperature": _number(recipe["heating_start_temperature"], 1, 400, "Initial heating temperature (K)"),
        "minimization_tolerance_kjmol_nm": _number(recipe["minimization_tolerance_kjmol_nm"], 0.01, 1000, "Minimization tolerance"),
    }
    for key in ("minimization_max_iterations", "heating_stages", "heating_steps_per_stage", "nvt_steps", "npt_steps"):
        maximum = 20 if key == "heating_stages" else 10_000_000
        if type(recipe[key]) is not int or not 1 <= recipe[key] <= maximum:
            raise ValueError(f"{key.replace('_', ' ').capitalize()} must be an integer from 1 to {maximum:,}.")
    for key in STANDARD_RESTRAINT_SCALES:
        value = recipe[key]
        try:
            scales = [float(item.strip()) for item in value.split(",")] if isinstance(value, str) and len(value) <= 300 else []
        except ValueError:
            scales = []
        if (not 1 <= len(scales) <= min(20, recipe["npt_steps"]) or scales[-1] != 0
                or not all(0 <= item <= 1 for item in scales)
                or any(current < following for current, following in zip(scales, scales[1:]))):
            raise ValueError("Enter descending restraint scales between 0 and 1 ending in 0, separated by commas.")
        resolved[key] = ",".join(f"{item:g}" for item in scales)
    return resolved


def _revision(record):
    encoded = json.dumps(record, sort_keys=True, ensure_ascii=False, allow_nan=False).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def make_recipe_version(protocol_id, version, name, recipe, *, base=ROE_BROOKS):
    if not isinstance(protocol_id, str) or not re.fullmatch(r"[a-f0-9]{32}", protocol_id):
        raise ValueError("Invalid protocol ID.")
    if type(version) is not int or version < 1:
        raise ValueError("Invalid protocol version.")
    if not isinstance(name, str) or not 1 <= len(name.strip()) <= 100 or not name.strip().isprintable():
        raise ValueError("Enter a protocol name of 1 to 100 characters on one line.")
    if not isinstance(base, str) or base not in {ROE_BROOKS, STANDARD_STAGED}:
        raise ValueError("Choose Roe–Brooks or Standard staged as the protocol base.")
    validate = validate_roe_brooks_recipe if base == ROE_BROOKS else validate_standard_staged_recipe
    record = {"schema_version": 1, "id": protocol_id, "version": version, "name": name.strip(),
              "base": base, "recipe": validate(recipe)}
    return {**record, "revision": _revision(record)}


def validate_recipe_version(record):
    if not isinstance(record, dict):
        raise ValueError("Provide a versioned OpenMM protocol.")
    clean = make_recipe_version(
        record.get("id"), record.get("version"), record.get("name"), record.get("recipe"), base=record.get("base"),
    )
    if clean != record:
        raise ValueError("The protocol differs from its saved version. Select the protocol again.")
    return clean


def builtin_protocol_snapshot(protocol, name):
    recipe = validate_roe_brooks_recipe(roe_brooks_recipe()) if protocol == ROE_BROOKS else standard_staged_recipe()
    record = {"schema_version": 1, "id": protocol, "version": 1, "name": name,
              "base": protocol, "recipe": recipe}
    return {**record, "revision": _revision(record)}
