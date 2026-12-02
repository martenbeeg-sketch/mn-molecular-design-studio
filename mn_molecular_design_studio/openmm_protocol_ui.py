"""Choose, inspect, and edit saved OpenMM preparation protocols."""

import math
import sqlite3
from collections import Counter

import streamlit as st

from mn_molecular_design_studio.database_actions_ui import read_only_workspace
from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.mn_ligand.openmm_protocols import (
    ROE_BROOKS, STANDARD_STAGED, roe_brooks_recipe, standard_staged_recipe, validate_recipe_version,
)
from mn_molecular_design_studio.md_settings import OPENMM_PREPARATION_PROTOCOLS
from mn_molecular_design_studio.openmm_protocol_library import (
    current_protocol_versions, openmm_protocol_catalog, publish_openmm_protocol, save_openmm_protocol,
)

_DENSITY_FIELDS = (
    ("minimum_ns", "Minimum time (ns)", 0.001, 0.1, "%.3f"),
    ("maximum_ns", "Maximum time (ns)", 0.001, 0.1, "%.3f"),
    ("increment_ns", "Check every (ns)", 0.001, 0.1, "%.3f"),
    ("sample_interval_ps", "Sample every (ps)", 0.1, 0.1, "%.2f"),
    ("max_slope", "Maximum absolute slope (g/mL/ps)", 1e-12, 1e-6, "%.3g"),
    ("max_difference", "Maximum density difference (g/mL)", 1e-12, 0.001, "%.3g"),
    ("max_residual_sum_squares", "Maximum fit residual sum of squares", 1e-12, 0.01, "%.3g"),
)


def _show_stages(recipe, base):
    if base == STANDARD_STAGED:
        st.markdown(f"""
| Stage | What OpenMM runs |
|---|---|
| Minimize | Up to {recipe['minimization_max_iterations']:,} L-BFGS iterations |
| Heat | {recipe['heating_stages']} stages from {recipe['heating_start_temperature']:g} K to the target temperature, with {recipe['heating_steps_per_stage']:,} steps at 1 fs per stage |
| NVT | {recipe['nvt_steps']:,} steps at the target temperature |
| NPT | {recipe['npt_steps']:,} steps with gradual restraint release |
""")
        return
    table = [
        "| Stage | Length | Backbone / side chain / ligand (kcal/mol/Å²) |",
        "|---|---|---|",
    ]
    for index, stage in enumerate(recipe["stages"], 1):
        steps, timestep = stage["steps"], stage["timestep_fs"]
        length = f"Up to {steps:,} iterations" if timestep is None else f"{steps * timestep / 1000:g} ps at {timestep:g} fs"
        restraints = " / ".join(f"{stage[key]:g}" for key in ("backbone", "sidechain", "ligand"))
        table.append(f"| {index} · {stage['kind']} | {length} | {restraints} |")
    density = recipe["density"]
    table.append(f"| 10 · NPT density stabilization | {density['minimum_ns']:g}–{density['maximum_ns']:g} ns | Released |")
    st.markdown("\n".join(table))
    st.caption(
        f"OpenMM samples density every {density['sample_interval_ps']:g} ps and checks for a plateau every "
        f"{density['increment_ns']:g} ns once the minimum time is reached."
    )
    st.caption(
        f"The plateau requires a slope below {density['max_slope']:g} g/mL/ps, a density difference below "
        f"{density['max_difference']:g} g/mL, and a residual sum of squares below {density['max_residual_sum_squares']:g}. "
        "Production requires a passing plateau before the time limit."
    )


def _edit_standard(recipe, key):
    values = dict(recipe)
    columns = st.columns(2)
    for index, (field, label, maximum) in enumerate((
        ("minimization_max_iterations", "Minimization iterations", 10_000_000),
        ("heating_stages", "Heating stages", 20),
        ("heating_steps_per_stage", "Steps per heating stage", 10_000_000),
        ("nvt_steps", "NVT steps", 10_000_000),
        ("npt_steps", "NPT steps", 10_000_000),
    )):
        values[field] = columns[index % 2].number_input(
            label, min_value=1, max_value=maximum, value=recipe[field], key=f"{key}-{field}",
        )
    values["heating_start_temperature"] = columns[1].number_input(
        "Initial temperature (K)", min_value=1.0, max_value=400.0, value=recipe["heating_start_temperature"],
    )
    values["minimization_tolerance_kjmol_nm"] = columns[0].number_input(
        "Minimization tolerance (kJ/mol/nm)", min_value=0.01, max_value=1000.0,
        value=recipe["minimization_tolerance_kjmol_nm"],
    )
    st.caption("Enter the NPT restraint scales as descending fractions separated by commas, ending at zero.")
    for field, label in (
        ("protein_npt_release_scales", "Protein restraint scales"),
        ("npt_restraint_release_scales", "Ligand restraint scales"),
        ("planarity_npt_release_scales", "Planarity restraint scales"),
    ):
        values[field] = st.text_input(label, value=recipe[field], max_chars=300, key=f"{key}-{field}")
    return values


def _edit_roe_brooks(recipe, key):
    st.caption("Edit the step counts, timesteps, and positional restraints. Leave the timestep blank for minimization.")
    stage_rows = [{**stage, "stage": index} for index, stage in enumerate(recipe["stages"], 1)]
    edited = st.data_editor(
        stage_rows, key=f"{key}-stages", num_rows="fixed", disabled=["stage", "kind"], hide_index=True,
        column_order=["stage", "kind", "steps", "timestep_fs", "backbone", "sidechain", "ligand"],
        column_config={
            "stage": "Stage", "kind": "Mode",
            "steps": st.column_config.NumberColumn("Steps / max iterations", min_value=1, max_value=10_000_000, step=1),
            "timestep_fs": st.column_config.NumberColumn("Timestep (fs)", min_value=0.1, max_value=2.0),
            "backbone": st.column_config.NumberColumn("Backbone restraint", min_value=0.0, max_value=100.0),
            "sidechain": st.column_config.NumberColumn("Side-chain restraint", min_value=0.0, max_value=100.0),
            "ligand": st.column_config.NumberColumn("Ligand restraint", min_value=0.0, max_value=100.0),
        },
        width="stretch", height="auto",
    )
    st.caption("Restraint constants are in kcal/mol/Å².")
    st.markdown("**Stage 10 · NPT density stabilization**")
    columns = st.columns(2)
    density = {
        field: columns[index % 2].number_input(
            label, min_value=lower, max_value=100.0, value=float(recipe["density"][field]),
            step=step, format=fmt, key=f"{key}-{field}",
        )
        for index, (field, label, lower, step, fmt) in enumerate(_DENSITY_FIELDS)
    }
    stages = [{field: value for field, value in row.items() if field != "stage"} for row in edited]
    for stage in stages:
        if isinstance(stage["timestep_fs"], float) and math.isnan(stage["timestep_fs"]):
            stage["timestep_fs"] = None
    return {"stages": stages, "density": density}


def _edit_protocol(owner_id, recipe, *, base, key, previous, publisher):
    with st.form(key, border=True):
        name = st.text_input("Protocol name", value=previous["name"] if previous else "", max_chars=100,
                             placeholder="e.g. Extended Roe–Brooks equilibration")
        values = _edit_roe_brooks(recipe, key) if base == ROE_BROOKS else _edit_standard(recipe, key)
        save, cancel = st.columns(2)
        label = "Publish shared version" if publisher else "Save new version" if previous else "Save protocol"
        submitted = save.form_submit_button(label, type="primary")
        cancelled = cancel.form_submit_button("Cancel editing")
    if submitted:
        try:
            if publisher:
                return publish_openmm_protocol(publisher, name, values, base=base, previous=previous), True
            return save_openmm_protocol(owner_id, name, values, base=base, previous=previous), True
        except (ValueError, OSError, sqlite3.Error) as exc:
            st.error(str(exc))
    return None, cancelled


def render_openmm_protocol(value, *, key, owner_id="", saved_recipe=None):
    """Return the base protocol and the selected immutable version, if any."""
    from mn_molecular_design_studio.pipeline_graph import can_edit_shared_templates

    catalog = {}
    owned, shared, editable_shared = set(), set(), set()
    try:
        shared_versions, personal_versions = openmm_protocol_catalog(owner_id, include_history=True)
        catalog = {item["revision"]: item for item in [*shared_versions, *personal_versions]}
        shared = {item["revision"] for item in shared_versions}
        editable_shared = {item["revision"] for item in current_protocol_versions(shared_versions)}
        owned = {item["revision"] for item in current_protocol_versions(personal_versions)}
    except (ValueError, OSError, sqlite3.Error) as exc:
        st.error(f"Could not load saved OpenMM protocols. {exc}")
    try:
        if saved_recipe is not None:
            pinned = validate_recipe_version(saved_recipe)
            catalog.setdefault(pinned["revision"], pinned)
    except ValueError as exc:
        st.error(str(exc))

    counts = Counter((item["id"], item["version"]) for item in catalog.values())
    labels = {**OPENMM_PREPARATION_PROTOCOLS, **{
        revision: f"{record['name']} · v{record['version']}"
        + (f" · {revision[:8]}" if counts[(record["id"], record["version"])] > 1 else "")
        + (" · Shared" if revision in shared else "")
        for revision, record in catalog.items()
    }}
    default = saved_recipe["revision"] if isinstance(saved_recipe, dict) and saved_recipe.get("revision") in labels else value
    default = default if default in labels else "current_staged"
    selected = st.session_state.get(key, default)
    if selected not in labels:
        selected = default
    record = catalog.get(selected)
    base = record["base"] if record else selected
    recipe = record["recipe"] if record else roe_brooks_recipe() if base == ROE_BROOKS else standard_staged_recipe()
    picker = st.container()
    details = st.container()
    editor = st.container()
    if owner_id and not read_only_workspace():
        user = st.session_state.get("_molecular_database_user") or {}
        can_publish = user.get("id") == owner_id and can_edit_shared_templates(user)
        edit_key = f"{key}-editing"
        editable = record if selected in owned else None
        mode = st.session_state.get(edit_key)
        if mode and mode[0] == selected and (mode[1] == "personal" or can_publish):
            publishing = mode[1] == "shared"
            previous = record if mode[2] else None
            with editor:
                updated, close = _edit_protocol(
                    owner_id, recipe, base=base, key=f"{edit_key}-{selected}-{mode[1]}",
                    previous=previous, publisher=user if publishing else None,
                )
            if close:
                st.session_state.pop(edit_key, None)
            if updated:
                selected = updated["revision"]
                catalog[selected] = updated
                labels[selected] = f"{updated['name']} · v{updated['version']}" + (" · Shared" if publishing else "")
                st.session_state[key] = selected
                editor.success(f"Saved {labels[selected]} and selected it for OpenMM.")
        else:
            editor.button("Edit a new version" if editable else "Duplicate and edit", key=f"{key}-edit",
                          on_click=lambda: st.session_state.update({edit_key: (selected, "personal", editable is not None)}))
            if can_publish:
                revise_shared = selected in editable_shared
                editor.button("Edit shared preset" if revise_shared else "Create shared preset", key=f"{key}-publish",
                              on_click=lambda: st.session_state.update({edit_key: (selected, "shared", revise_shared)}))
    with picker:
        choices = list(labels)
        selected = st.selectbox("Preparation protocol", choices, index=choices.index(selected),
                                format_func=labels.get, key=key, persist_state="session",
                                help="Choose the equilibration stages OpenMM runs before production.")
    record = catalog.get(selected)
    with details:
        if st.toggle("Show protocol stages", key=f"{key}-details", persist_state="session"):
            base = record["base"] if record else selected
            recipe = record["recipe"] if record else roe_brooks_recipe() if base == ROE_BROOKS else standard_staged_recipe()
            _show_stages(recipe, base)
            if record:
                st.caption(f"Version {record['version']} · {record['revision'][:12]}")
            else:
                st.caption("Built-in preset. Duplicate it to make an editable copy.")
    return (record["base"], record) if record else (selected, None)
