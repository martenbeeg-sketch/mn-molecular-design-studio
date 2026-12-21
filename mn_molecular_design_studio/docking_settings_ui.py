"""Docking settings shared by tool pages and pipeline steps."""
from __future__ import annotations

import streamlit as st

from mn_molecular_design_studio.docking_preparation_protocols import (
    DEFAULT_SCRUB_PROTOCOL, SCRUB_PROTOCOLS,
)


DOCKING_WORKFLOWS = {
    f"ligand.docking.{engine}" for engine in ("vina", "autodock_gpu", "gnina", "unidock_pro", "rosetta_ligand")
}


EMPTY_BOX = {f"{part}_{axis}": value for part, value in (("center", 0.0), ("size", 10.0)) for axis in "xyz"}
BOX_FIELDS = set(EMPTY_BOX)


def compound_limit_max(workflow, initial=None):
    """Match the tool's limit while keeping larger saved pipeline values editable."""
    from mn_molecular_design_studio.engine.workflow_engine.workflows.ligand_tools import MAX_COMPOUNDS_PER_LAUNCH

    limit = MAX_COMPOUNDS_PER_LAUNCH if workflow == "ligand.docking.unidock_pro" else 5000
    return max(limit, min((initial or {}).get("compound_limit") or 0, MAX_COMPOUNDS_PER_LAUNCH))


def render_box_coordinates(initial, *, key, include_size=True, widget_keys=None):
    keys = widget_keys or {name: f"{key}-{name}" for name in BOX_FIELDS}
    centers = st.columns(3)
    center = {axis: initial.get(f"center_{axis}") for axis in "xyz"}
    box = {
        f"center_{axis}": column.number_input(
            f"Box center {axis.upper()} (Å)", value=float(center[axis]) if center[axis] is not None else None,
            step=0.1, format="%.3f", key=keys[f"center_{axis}"],
        )
        for axis, column in zip("xyz", centers)
    }
    if include_size:
        sizes = st.columns(3)
        box.update({
            f"size_{axis}": column.number_input(
                f"Box {label} (Å)", value=min(60.0, max(1.0, float(initial[f"size_{axis}"]))),
                min_value=1.0, max_value=60.0, step=1.0, key=keys[f"size_{axis}"],
            )
            for axis, label, column in zip("xyz", ("width", "height", "depth"), sizes)
        })
    return box


def docking_box_structure(coordinates, box, *, highlights=()):
    from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import StructureVisualization

    return StructureVisualization(
        pdb=coordinates, color="uniform", color_params={"value": "318c70"}, representation_type="cartoon",
        highlighted_selections=list(highlights), docking_box=box,
    )


def _choice(container, label, labels, initial, *, key):
    options = list(labels)
    return container.selectbox(label, options, index=options.index(initial) if initial in labels else 0,
                               format_func=labels.get, key=key)


def render_scrub_protocol(initial, *, key):
    labels = {name: protocol["label"] for name, protocol in SCRUB_PROTOCOLS.items()}
    return _choice(st, "MolScrub route", labels, str(initial or DEFAULT_SCRUB_PROTOCOL).strip(),
                   key=key + "-scrub-protocol")


def render_scrub_settings(initial, *, key, standalone=False):
    columns = st.columns(2)
    values = {
        "scrub_ph": columns[0].number_input("Scrub pH", 0.0, 14.0, float(initial.get("scrub_ph", 7.4)),
                                            step=0.1, key=key + "-scrub-ph"),
        "scrub_skip_tautomer": columns[1].checkbox("Skip tautomer enumeration",
                                                   value=initial.get("scrub_skip_tautomer", True),
                                                   key=key + "-skip-tautomer"),
    }
    if not standalone:
        values["use_scrub"] = st.checkbox("Use MolScrub for ligand preparation", value=initial.get("use_scrub", True),
                                          key=key + "-use-scrub")
        values["scrub_protocol"] = render_scrub_protocol(initial.get("scrub_protocol"), key=key)
    return values


def render_results_import(initial, *, key):
    return st.checkbox(
        "Automatically import compounds and results into Data Browser", value=initial, key=key + "-import-to-database",
        help="Complete runs and their files are always available in Results.",
    )


def _render_rosetta_settings(initial, *, key, max_compounds, standalone):
    values = {
        "reference_mode": _choice(st, "Placement mode", {"pocket_center": "Pocket-centered global search",
                                                         "reference_guided": "Reference-guided search"},
                                  initial.get("reference_mode", "pocket_center").strip().lower(), key=key + "-reference-mode"),
        "protocol": _choice(st, "Protocol", {"vsh": "VSH", "vsx": "VSX", "convergence": "Convergence"},
                            initial.get("protocol", "vsh").strip().lower(), key=key + "-protocol"),
    }
    columns = st.columns(2)
    values["compound_limit"] = columns[0].number_input("Compound limit (0 = all selected)", 0, max_compounds,
                                                       initial.get("compound_limit", 0), key=key + "-limit")
    values["replicates"] = columns[1].number_input("Replicates", 1, 100, initial.get("replicates", 1),
                                                   key=key + "-replicates")
    advanced = st.expander("Advanced preparation and compute settings") if standalone else st
    columns = advanced.columns(3)
    values["ph"] = columns[0].number_input("Ligand protonation pH", 0.0, 14.0, float(initial.get("ph", 7.4)),
                                           step=0.1, key=key + "-ph")
    values["conformers"] = columns[1].number_input("Input conformers", 1, 1000, initial.get("conformers", 20),
                                                  key=key + "-conformers")
    values["minimization_steps"] = columns[2].number_input("Minimization steps", 1, 100000,
                                                          initial.get("minimization_steps", 2000),
                                                          step=100, key=key + "-min-steps")
    columns = advanced.columns(3)
    values["cpu_cores"] = columns[2].number_input("CPU workers", 1, 128, initial.get("cpu_cores", 8), key=key + "-cpu")
    values["padding"] = columns[0].number_input("Search padding (Å)", 1.0, 30.0, float(initial.get("padding", 4.0)),
                                                step=0.5, key=key + "-padding")
    values["seed_start"] = columns[1].number_input("Seed start", 1, 2_147_483_646, initial.get("seed_start", 1001),
                                                   key=key + "-seed-start")
    return values


def render_search_settings(workflow, initial, *, key, max_compounds, standalone=False):
    engine = workflow.rsplit(".", 1)[-1]
    if engine == "rosetta_ligand":
        return _render_rosetta_settings(initial, key=key, max_compounds=max_compounds, standalone=standalone)

    values = {}
    autodock_gpu = engine == "autodock_gpu"
    columns = st.columns(2 if autodock_gpu else 3)
    search, poses = columns[:2]
    limit = columns[-1]
    if autodock_gpu:
        values["nrun"] = search.number_input("LGA runs per compound", 1, 500, initial.get("nrun", 20),
                                             key=key + "-nrun")
    elif engine == "unidock_pro":
        values["search_mode"] = _choice(search, "Search effort", {"fast": "Fast", "balance": "Balanced", "detail": "Detailed"},
                                        initial.get("search_mode", "balance").strip().lower(), key=key + "-search-mode")
        mode = str(initial.get("mode", "classic")).strip().lower().replace("-", "_").replace(" ", "_")
        if mode in {"structure_based", "structure_based_classic"}:
            mode = "classic"
        values["mode"] = _choice(st, "Uni-Dock Pro docking mode", {
            "classic": "Structure-based (classic)", "ligand_based": "Ligand-based", "hybrid": "Hybrid",
        }, mode, key=key + "-mode")
    else:
        default_effort = 32 if engine == "vina" else 8
        values["exhaustiveness"] = search.number_input("Exhaustiveness", 1, 1024,
                                                       initial.get("exhaustiveness", default_effort),
                                                       key=key + "-exhaustiveness")
    if not autodock_gpu:
        values["num_modes"] = poses.number_input("Poses per compound", 1, 100,
                                                 initial.get("num_modes", 10 if engine == "vina" else 9),
                                                 key=key + "-num-modes")
    values["compound_limit"] = limit.number_input("Compound limit (0 = all selected)", 0, max_compounds,
                                                   initial.get("compound_limit", 0), key=key + "-compound-limit")
    advanced = st.expander("Advanced search and compute settings") if standalone else st
    cpu, seed, *extra = advanced.columns(2 if engine == "vina" else 3)
    values["cpu_cores"] = cpu.number_input("CPU cores", 1, 256, initial.get("cpu_cores", 4), key=key + "-cpu-cores")
    if engine != "vina":
        values["gpu_device"] = extra[0].text_input("GPU device", value=initial.get("gpu_device", "0"), key=key + "-gpu")
    values["seed"] = seed.number_input("Random seed", 1, 2_147_483_646, initial.get("seed", 42), key=key + "-seed")
    if engine == "gnina":
        values["cnn_scoring"] = _choice(advanced, "CNN scoring", {
            "rescore": "Rescore poses", "refinement": "Refine and rescore",
            "all": "CNN throughout docking", "none": "Empirical scoring only",
        }, initial.get("cnn_scoring", "rescore").strip().lower(), key=key + "-cnn-scoring")
        maximum = max(1, min(4, values["cpu_cores"], values["compound_limit"]))
        # Older pipelines allowed up to four workers independently of the limit.
        # Preserve these explicit selections on reopen.
        saved = initial.get("compound_workers")
        if saved and saved > maximum:
            maximum = 4
        values["compound_workers"] = advanced.number_input("Concurrent compounds", 1, maximum,
                                                     initial.get("compound_workers", min(2, maximum)),
                                                     key=key + "-compound-workers")
    values["align_longest_axis_to_x"] = st.checkbox(
        "Align a reference ligand's longest axis with global X", value=initial.get("align_longest_axis_to_x", False),
        key=key + "-align-axis-x",
    )
    if engine == "unidock_pro":
        values["cleanup_preparation"] = advanced.checkbox(
            "Remove preparation intermediates after docking", value=initial.get("cleanup_preparation", True),
            key="ligand-unidock-cleanup-preparation" if standalone else key + "-cleanup-preparation",
        )
        values["retained_pose_count"] = st.number_input(
            "Best poses retained (0 = all)", min_value=0, value=initial.get("retained_pose_count", 0), step=100,
            key="ligand-unidock-retained-poses" if standalone else key + "-retained-poses",
        )
    return values
