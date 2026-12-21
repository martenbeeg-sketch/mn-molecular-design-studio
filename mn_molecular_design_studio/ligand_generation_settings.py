"""Controls for ligand generators with engine-specific settings."""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Control:
    name: str
    label: str
    default: object
    minimum: int | float | None = None
    maximum: int | float | None = None
    step: int | float | None = None
    choices: tuple[str, ...] = ()
    format: str | None = None


_ENDPOINTS = ("BBBP", "HIA", "hERG", "Ames", "Carcinogenicity", "CaCo2")
_POCKET = (
    Control("diffusion_steps", "Diffusion steps", 1000, 100, 5000, 100),
    Control("pocket_radius", "Pocket radius (Å)", 10., 4., 24., 0.5),
)
CONTROLS = {
    "lddm": (
        Control("n_steps", "Integration steps", 100, 1, 2000, 10),
        Control("sampler", "Sampler", "ForwardEuler", choices=("ForwardEuler", "HeunSampler")),
        Control("sampling_noise", "Sampling noise", 5., 0., 20., 0.5),
    ),
    "pocketxmol": (
        Control("diffusion_steps", "Diffusion steps", 100, 1, 2000, 10),
        Control("ligand_atoms_mean", "Mean ligand atom count", 28., 5., 100., 1.),
        Control("ligand_atoms_std", "Atom-count deviation", 2., 0., 20., 0.5),
    ),
    "omtra": (
        Control("integration_steps", "Integration steps", 250, 25, 2000, 25),
        Control("noise_scale", "Noise scale", 1., 0., 5., 0.1),
        Control("epsilon", "Epsilon", 0.01, 0.0001, 0.2, 0.001, format="%.4f"),
        Control("stochastic_sampling", "Use stochastic sampling", False),
    ),
    "flowr_root": (
        Control("integration_steps", "Integration steps", 100, 10, 2000, 10),
        Control("corrector_steps", "Corrector steps", 0, 0, 100, 1),
        Control("solver", "Solver", "euler", choices=("euler", "heun")),
        Control("diversity_threshold", "Diversity threshold", 0.9, 0., 1., 0.05),
        Control("use_sde_simulation", "Use SDE simulation", False),
        Control("sample_molecule_sizes", "Sample molecule sizes", False),
        Control("filter_diversity", "Filter for diversity", False),
    ),
    "conditar": _POCKET,
    "paopt": (
        *_POCKET,
        Control("optimize_properties", "ADMET endpoints to steer", ("Carcinogenicity",), choices=_ENDPOINTS),
        Control("minimize_properties", "Endpoints to minimize", ("Carcinogenicity",), choices=_ENDPOINTS),
        Control("optimization_steps", "paOPT steering steps", 1, 1, 10, 1),
        Control("gradient_estimate_pairs", "Gradient estimate pairs", 4, 1, 16, 1),
        Control("perturbation_size", "Perturbation size", 0.03, 0.001, 0.2, 0.005, format="%.3f"),
    ),
    "drugrpg": (Control("max_atoms", "Maximum ligand atoms", 30, 5, 100, 1),),
    "pocketflow": (
        Control("atom_temperature", "Atom temperature", 1., 0.1, 5., 0.1),
        Control("bond_temperature", "Bond temperature", 1., 0.1, 5., 0.1),
        Control("max_atoms", "Maximum ligand atoms", 40, 5, 100, 1),
        Control("focus_strategy", "Pocket focus strategy", "maximum", choices=("maximum", "random")),
        Control("focus_threshold", "Focus threshold", 0.5, 0., 1., 0.05),
        Control("min_protein_distance", "Minimum protein distance (Å)", 3., 0., 10., 0.25),
    ),
}


def defaults(engine):
    return {f.name: list(f.default) if isinstance(f.default, tuple) else f.default for f in CONTROLS.get(engine, ())}


def nested(engine):
    return engine not in {"lddm", "pocketxmol"}


def render(engine, initial, *, key):
    import streamlit as st

    fields = CONTROLS.get(engine, ())
    current = defaults(engine)
    overrides = dict(initial.get("engine_settings") or {}) if nested(engine) else {}
    saved = overrides if nested(engine) else initial
    for index, field in enumerate(fields):
        if index % 3 == 0:
            columns = st.columns(min(len(fields) - index, 3))
        column = columns[index % 3]
        name = field.name
        widget = f"{key}-{name}"
        value = saved.get(name, current[name])
        if isinstance(field.default, bool):
            result = column.checkbox(field.label, value=value, key=widget)
        elif isinstance(field.default, tuple):
            options = list(dict.fromkeys([*field.choices, *value]))
            result = column.multiselect(field.label, options, default=value, key=widget)
        elif field.choices:
            options = list(dict.fromkeys([*field.choices, value]))
            result = column.selectbox(field.label, options, index=options.index(value), key=widget)
        else:
            value = type(field.default)(value)
            result = column.number_input(field.label, min(field.minimum, value), max(field.maximum, value),
                                         value, field.step, format=field.format, key=widget)
        # Keep older partial overrides sparse, including unrecognized settings.
        if not nested(engine) or "engine_settings" not in initial or name in saved or result != current[name]:
            overrides[name] = result
    return {"engine_settings": overrides} if nested(engine) else overrides
