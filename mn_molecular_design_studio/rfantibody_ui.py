"""RFantibody standalone input and result pages for Molecular Design Studio."""
from __future__ import annotations

import hashlib
import shutil
from pathlib import Path

import pandas as pd
import streamlit as st

from mn_molecular_design_studio.studio_layout import render_tool_header

from mn_molecular_design_studio.dataset_structure_input import register_example, select_dataset_files

from mn_molecular_design_studio.result_details_ui import render_result_details
from mn_molecular_design_studio import rfantibody_input as inputs
from mn_molecular_design_studio.auth import user_input_root
from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import StructureVisualization, molstar_custom_component
from mn_molecular_design_studio.target_editor import _hash, _target_widget_keys, render_target_editor, render_target_source


def _save_custom_framework(upload, owner_id: str) -> Path | None:
    if upload is None:
        return None
    content = upload.getvalue()
    digest = hashlib.sha256(content).hexdigest()[:16]
    destination = user_input_root(owner_id) / "rfantibody" / f"custom-framework-{digest}.pdb"
    destination.parent.mkdir(parents=True, exist_ok=True)
    if not destination.exists():
        destination.write_bytes(content)
    return destination


def _save_mimosa_complex(upload, owner_id: str) -> Path | None:
    if upload is None:
        return None
    content = upload.getvalue()
    digest = hashlib.sha256(content).hexdigest()[:16]
    suffix = Path(upload.name).suffix.lower()
    destination = user_input_root(owner_id) / "rfantibody" / f"mimosa-complex-{digest}{suffix}"
    destination.parent.mkdir(parents=True, exist_ok=True)
    if not destination.exists():
        destination.write_bytes(content)
    return destination


def _load_example_inputs(owner_id: str) -> None:
    target = inputs.EXAMPLE_INPUTS / "flu_HA.pdb"
    stored_target = user_input_root(owner_id) / "rfantibody" / "flu_HA.pdb"
    stored_target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(target, stored_target)
    register_example(stored_target, owner_id)
    st.session_state["rfab-task"] = "nanobody"
    st.session_state["rfab-framework"] = "h-NbBCII10"
    st.session_state["rfab-regions"] = ["H1", "H2", "H3"]
    st.session_state["rfab-example-target-path"] = str(stored_target)
    st.session_state["rfab-example-target-name"] = "flu_HA"
    hotspot_key = _target_widget_keys("rfab-target-editor", stored_target)["hotspots"]
    st.session_state[hotspot_key] = "B146,B170,B177"
    st.session_state.pop("rfab-target-upload", None)
    for suffix in ("H1", "H2", "H3", "L1", "L2", "L3"):
        st.session_state[f"rfab-loop-length-{suffix}"] = "auto"


def _load_mimosa_paper_example(owner_id: str, example_id: str) -> None:
    from mn_molecular_design_studio.mimosa_ui import (
        contacting_partner_residues,
        fetch_paper_mimosa_example,
    )

    example_id = str(example_id).strip().lower()
    example = fetch_paper_mimosa_example(
        example_id, user_input_root(owner_id) / "rfantibody" / "mimosa" / example_id
    )
    target_path = Path(example["target_path"])
    source_path = Path(example["source_path"])
    register_example(target_path, owner_id)
    register_example(source_path, owner_id)
    target_chain = str(example["target_chain"])
    partner_chain = str(example["source_partner_chain"])
    source_target_chain = str(example["source_target_chain"])
    target_contacts = contacting_partner_residues(
        source_path, source_target_chain, partner_chain, contact_cutoff=5.0
    )

    st.session_state["rfab-example-target-path"] = str(target_path)
    st.session_state["rfab-example-target-name"] = str(example["target_name"])
    st.session_state["rfab-mimosa-job-name"] = f"mimosa-{example_id.replace('_', '-')}-rfantibody"
    st.session_state["rfab-target-format"] = "PDB"
    st.session_state.pop("rfab-target-upload", None)
    st.session_state.pop("rfab-mimosa-complex", None)
    st.session_state[_target_widget_keys("rfab-target-editor", target_path)["viewer_mode"]] = "Whole complex"
    st.session_state[f"rfab-target-editor-chains-{_hash(str(target_path))}"] = [target_chain]
    st.session_state[_target_widget_keys("rfab-target-editor", target_path)["hotspots"]] = ",".join(
        f"{target_chain}{row['position']}" for row in target_contacts
    )
    design_loop = str(example["design_loop"])
    st.session_state["rfab-mimosa-regions"] = list(
        example.get("rfantibody_regions")
        or (["H1", "H2", "H3"] if design_loop.lower() == "all_cdrs"
            else [design_loop.replace("CDR", "H")])
    )
    for key, value in {
        "rfab-mimosa-scale-v2": 0.3,
        "rfab-mimosa-particles-v2": 4,
        "rfab-mimosa-fk-lambda-v2": 4.0,
        "rfab-mimosa-resampling-interval-v2": 3,
    }.items():
        st.session_state[key] = value
    for region, length in (("H1", "7"), ("H2", "6"), ("H3", "5-17")):
        st.session_state[f"rfab-loop-length-{region}"] = length
    st.session_state["rfab-mimosa-loaded-source"] = str(source_path)
    st.session_state["rfab-mimosa-paper-template"] = str(example["source_template"])
    st.session_state["rfab-mimosa-condition-only"] = str(example["condition"])
    st.session_state["rfab-mimosa-binder-chain"] = [
        chain.strip() for chain in partner_chain.split(",") if chain.strip()
    ]
    st.session_state["rfab-mimosa-source-target-chain"] = source_target_chain
    st.session_state["rfab-mimosa-design-target-chain"] = target_chain
    st.session_state["rfab-mimosa-design-loop"] = (
        "all_cdrs" if design_loop.lower() == "all_cdrs"
        else design_loop.replace("CDR", "H")
    )
    st.session_state["rfab-mimosa-contact-cutoff"] = 8.0
    st.session_state["rfab-mimosa-source-positions"] = list(example["motif_positions"])
    st.session_state["rfab-mimosa-source-selection-context"] = (
        str(source_path.resolve()), partner_chain, source_target_chain, 8.0
    )


def _load_mimosa_paper_example_from_button(owner_id: str, example_id: str) -> None:
    try:
        _load_mimosa_paper_example(owner_id, example_id)
        st.session_state.pop("rfab-mimosa-example-load-error", None)
    except (OSError, ValueError) as exc:
        st.session_state["rfab-mimosa-example-load-error"] = str(exc)


def render_design_task(initial, *, key):
    initial = initial if initial in inputs.TASKS else "antibody"
    return st.pills(
        "Task", list(inputs.TASKS), format_func=inputs.TASKS.get, selection_mode="single", default=initial,
        key=key, label_visibility="collapsed",
    ) or initial


def render_framework(task, *, key, initial=None, help_text=None):
    builtin = inputs.default_framework(task)
    choices = (builtin, "custom")
    if st.session_state.get(key) not in choices:
        st.session_state[key] = initial if initial in choices else builtin
    return st.selectbox("Framework", choices, format_func=inputs.FRAMEWORKS.get, key=key, help=help_text)


def render_custom_framework_file(owner_id, *, key, project_id="", saved_path=None):
    selected = select_dataset_files("Framework PDB", formats=("pdb", "ent"), key=key, project_id=project_id)
    if selected:
        return _save_custom_framework(selected, owner_id)
    if saved_path:
        st.caption(f"Framework file · {Path(saved_path).name}")
        return Path(saved_path)
    return None


def render_framework_chain_ids(task, initial, *, key):
    chains = {"custom_heavy_chain": ("Heavy", "H")}
    if task == "antibody":
        chains["custom_light_chain"] = ("Light", "L")
    settings = {}
    for name, (label, default) in chains.items():
        value = str(initial.get(name) or default).strip()
        settings[name] = st.text_input(
            f"{label} chain ID", value, max_chars=1, key=f"{key}-{label.lower()}-chain",
        ).strip() or default
    return settings


def render_regions(task, initial, *, key):
    choices = list(inputs.NANOBODY_REGIONS if task == "nanobody" else inputs.CDR_REGIONS)
    selected = st.session_state.get(key, initial)
    if not isinstance(selected, (list, tuple)) or any(region not in choices for region in selected):
        selected = choices
    if st.session_state.get(key) != selected:
        st.session_state[key] = selected
    st.markdown("**Regions to design**")
    return st.multiselect("CDR regions", choices, key=key, label_visibility="collapsed")


def render_loop_lengths(regions, initial, *, key):
    if not regions:
        return {}
    st.markdown("**CDR loop lengths**")
    st.caption("Auto uses the framework’s default loop lengths.")
    lengths = {}
    for region in regions:
        length = st.text_input(f"{region[0]}CDR{region[1]} Length", str(initial.get(region) or "auto"),
                               key=f"{key}-loop-length-{region}").strip()
        if length and length.lower() != "auto":
            lengths[region] = length
    return lengths


def select_mimosa_source(*, key, project_id="", help_text=None):
    return select_dataset_files("Source interaction complex", formats=("pdb", "ent", "cif", "mmcif"),
                                key=key, project_id=project_id, help=help_text)


def render_mimosa_source_preview(settings, *, owner_id, key):
    """Preview the supplied selection from a source snapshot owned by this user."""
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
    from mn_molecular_design_studio.mimosa_input import normalize_mimosa_source_positions
    from mn_molecular_design_studio.mimosa_ui import render_source_motif_viewer

    source = settings.get("mimosa_complex")
    chain = settings.get("mimosa_binder_chain")
    selected = settings.get("mimosa_source_positions")
    if not (source and chain and selected):
        return
    try:
        path = resolve_stored_path(source, must_exist=True)
        input_root = user_input_root(owner_id).resolve()
        if path is None:
            return
        path = path.resolve()
        if (path.suffix.lower() not in {".pdb", ".ent", ".cif", ".mmcif"}
                or not any(path.is_relative_to(input_root / folder) for folder in ("structures", "rfantibody"))):
            return
        positions = normalize_mimosa_source_positions(selected)
        if positions:
            with st.expander("Source motif preview"):
                render_source_motif_viewer(path, chain, positions, key_prefix=key)
    except (OSError, ValueError):
        st.caption("The source motif preview is unavailable for the current selection.")


def render_mimosa_enabled(initial, *, key):
    return st.checkbox("Enable MIMOSA motif guidance", value=initial is True, key=key)


def render_mimosa_condition(initial, *, key, allow_unconstrained, labels=None):
    choices = {"geometry_only": "Geometry-only", "sequence_fixed": "Sequence-fixed"}
    if allow_unconstrained:
        choices["unconstrained"] = "Unconstrained"
    if st.session_state.get(key) not in choices:
        st.session_state[key] = initial if initial in choices else "sequence_fixed"
    return st.selectbox("MIMOSA condition", list(choices), format_func=(labels or choices).get, key=key)


_MIMOSA_SAMPLING_WIDGETS = (
    ("mimosa_guidance_scale", "Maximum coordinate guidance", "scale-v2", 0.3, 0.0, 2.0, 0.05),
    ("mimosa_num_particles", "Particle trajectories", "particles-v2", 4, 1, 64, 1),
    ("mimosa_fk_lambda", "Feynman–Kac lambda", "fk-lambda-v2", 4.0, 0.0, 20.0, 0.25),
    ("mimosa_resampling_interval", "Resampling interval (steps)", "resampling-interval-v2", 3, 1, 50, 1),
)


def render_mimosa_sampling(initial, *, key, standalone=False):
    if standalone:
        defaults = {f"{key}-{suffix}": default for _, _, suffix, default, *_ in _MIMOSA_SAMPLING_WIDGETS}
        if st.button("Restore paper defaults", key=f"{key}-restore-defaults"):
            st.session_state.update(defaults)
        else:
            for widget_key, default in defaults.items():
                st.session_state.setdefault(widget_key, default)

    settings = {}
    columns = st.columns(2)
    for index, (name, label, suffix, default, minimum, maximum, step) in enumerate(_MIMOSA_SAMPLING_WIDGETS):
        if standalone:
            options = {"min_value": minimum, "max_value": maximum, "step": step}
        else:
            # Canvas drafts can contain values outside the standalone picker bounds.
            value = initial.get(name, default)
            allowed = (int,) if type(default) is int else (int, float)
            options = {"value": type(default)(value) if type(value) in allowed else None,
                       "step": 1 if type(default) is int else 0.1}
        settings[name] = columns[index % 2].number_input(label, key=f"{key}-{suffix}", **options)
    return settings


def render_design_count(initial, *, key, card_key=None, show_loop_hint=False):
    with st.container(key=card_key, border=True):
        st.markdown("**Number of designs**")
        count = st.number_input(
            "Number of designs", min_value=1, max_value=100000, value=int(initial), step=1, key=key,
            help="Total number of antibody or nanobody designs to generate. Larger runs need more GPU time and storage.",
        )
        if show_loop_hint:
            st.caption("Generate from 1 to 100,000 designs. Use the Optional settings section for loop lengths and model parameters.")
    return count


def render_sequence_settings(initial, *, key):
    st.markdown("**Sequence design**")
    return {
        "number_of_sequences": st.number_input("Sequences per structure", 1, 100, int(initial.get("number_of_sequences", 1)),
                                               step=1, key=key + "-sequences"),
        "use_abmpnn": st.checkbox("Use AbMPNN weights", value=initial.get("use_abmpnn", False), key=key + "-use-abmpnn",
                                  help="Use the installed antibody-specific ProteinMPNN checkpoint from Studio’s reference directory."),
        "mpnn_temperature": st.number_input("ProteinMPNN temperature", 0.01, 2.0, float(initial.get("mpnn_temperature", 0.1)),
                                             0.01, key=key + "-temperature"),
        "num_connections": st.number_input("ProteinMPNN neighbors", 1, 100, int(initial.get("num_connections", 48)),
                                            1, key=key + "-connections"),
        "augment_eps": st.number_input("Backbone noise augmentation", 0.0, 1.0, float(initial.get("augment_eps", 0.05)),
                                       0.01, key=key + "-augment"),
        "omit_aas": st.text_input("Omit amino acids", initial.get("omit_aas", "CX"), key=key + "-omit-aas",
                                 help="Use one-letter codes, for example CX."),
    }


def render_prediction_settings(initial, *, key):
    st.markdown("**Structure prediction**")
    return {
        "num_recycles": st.number_input("RF2 recycles", 0, 20, int(initial.get("num_recycles", 3)), 1, key=key + "-recycles"),
        "rf2_repeats": st.number_input("Number of models (RF2)", 1, 20, int(initial.get("rf2_repeats", 5)), 1,
                                       key=key + "-repeats", help="Independent RF2 predictions with different random seeds."),
        "calculate_epitope_distance": st.checkbox("Calculate distance to epitope", value=initial.get("calculate_epitope_distance", True),
                                                 key=key + "-distance"),
        "hotspot_show_prop": st.number_input("Hotspot visibility", 0.0, 1.0, float(initial.get("hotspot_show_prop", 0.1)),
                                            0.05, key=key + "-hotspot-prop"),
        "rf2_seed": st.number_input("RF2 seed", 0, 2_147_483_647, value=initial.get("rf2_seed"), key=key + "-rf2-seed",
                                   placeholder="Automatic"),
    }


DOWNSTREAM_SETTINGS = frozenset({
    "number_of_sequences", "use_abmpnn", "mpnn_temperature", "num_connections", "augment_eps", "omit_aas",
    "num_recycles", "rf2_repeats", "calculate_epitope_distance", "hotspot_show_prop", "rf2_seed",
})


def render_advanced_settings(initial, regions, *, key, pipeline=False, generation_only=False):
    settings = {"loop_lengths": render_loop_lengths(regions, initial.get("loop_lengths") or {}, key=key)}
    if not generation_only:
        settings.update(render_sequence_settings(initial, key=key))
        settings.update(render_prediction_settings(initial, key=key))
    st.markdown("**Backbone generation**")
    settings["diffusion_deterministic"] = st.checkbox(
        "Deterministic diffusion", value=initial.get("diffusion_deterministic", False), key=key + "-diffusion-deterministic",
    )
    settings["save_trajectories"] = st.checkbox(
        "Save diffusion trajectories", value=initial.get("save_trajectories", False), key=key + "-trajectories",
    )
    st.markdown("**Compute**")
    cpu_key, gpu_key = ("cpu_cores", "gpu_device") if pipeline else ("cpus", "gpu")
    settings["cpu_cores"] = render_cpu_cores(initial.get("cpu_cores", 4), key=f"{key}-{cpu_key}")
    settings["gpu_device"] = render_gpu_device(
        initial.get("gpu_device", "0"), key=f"{key}-{gpu_key}", allow_custom=pipeline,
    )
    return settings


def render_cpu_cores(initial, *, key):
    value = initial if type(initial) is int and 1 <= initial <= 256 else None
    return st.number_input("CPU cores", min_value=1, max_value=256, value=value,
                           step=1, key=key, placeholder="Default (4)")


def render_gpu_device(initial, *, key, allow_custom=False):
    choices = ["0", "1", "all"]
    if allow_custom:
        initial = str(initial or "")
        choices.append("")
        if initial not in choices:
            choices.append(initial)
    return st.selectbox(
        "GPU device", choices, index=choices.index(initial), key=key, accept_new_options=allow_custom,
        format_func=lambda value: value or "Workflow default",
        help="RFantibody requires an NVIDIA GPU.",
    )


def render_setup(schema: dict, *, owner_id: str, project_selector, submit, mimosa_only: bool = False) -> None:
    with st.container(key="rfantibody-page"):
        _render_setup_content(schema, owner_id=owner_id, project_selector=project_selector, submit=submit, mimosa_only=mimosa_only)


def _render_setup_content(schema: dict, *, owner_id: str, project_selector, submit, mimosa_only: bool = False) -> None:
    if st.button("← Back to All tools", key="rfab-back"):
        st.session_state["page"] = "All tools"
        st.session_state.pop("selected_workflow", None)
        st.rerun()
    page_title = "RFantibody · MIMOSA" if mimosa_only else "RFantibody"
    render_tool_header(
        page_title, "Design antibody and nanobody binders with RFdiffusion, ProteinMPNN and RF2.",
        metadata=f"{inputs.CODE_VERSION} · GPU required",
    )
    with st.expander("About this tool", expanded=False):
        st.write("RFantibody runs backbone generation, CDR sequence design and complex prediction as one standalone design job.")
        st.markdown("[RFantibody source](https://github.com/RosettaCommons/RFantibody) · "
                    "[Tamarind input reference](https://app.tamarind.bio/tools/rfantibody) · "
                    "[RFantibody paper](https://www.biorxiv.org/content/10.1101/2024.03.14.585103v1)")
        st.caption("Custom frameworks must use Chothia numbering. The optional AbMPNN checkpoint is read from Studio’s reference weights.")

    left, right = st.columns([1.35, 1], vertical_alignment="bottom")
    with left:
        default_job_name = "mimosa-keap1-nrf2-rfantibody" if mimosa_only else "rfantibody-design"
        job_name_key = "rfab-mimosa-job-name" if mimosa_only else "rfab-job-name"
        job_name = st.text_input("Job name", default_job_name, key=job_name_key).strip() or default_job_name
    with right:
        project = project_selector("rfantibody")

    st.markdown("**Design mode**")
    if mimosa_only:
        task = "nanobody"
        st.info("The paper’s MIMOSA validation starts with VHH nanobody design.")
    else:
        task = render_design_task("antibody", key="rfab-task")
    framework = render_framework(
        task, key="rfab-framework", help_text="Choose an RFantibody framework or upload a custom Chothia-numbered framework.",
    )

    with st.container(key="rfab-input-card", border=True):
        st.markdown("**Target antigen**")
        st.session_state.setdefault("rfab-target-format", "PDB")
        target_format = st.pills(
            "Target file format", ["PDB", "CIF"], selection_mode="single",
            key="rfab-target-format", label_visibility="collapsed",
        ) or "PDB"
        upload_extensions = ["pdb", "ent"] if target_format == "PDB" else ["cif", "mmcif"]
        previous_upload = st.session_state.get("rfab-target-upload")
        if previous_upload is not None and Path(previous_upload.name).suffix.lower() not in {f".{ext}" for ext in upload_extensions}:
            st.session_state.pop("rfab-target-upload", None)
        source = render_target_source(
            key_prefix="rfab", label="Target", allow_cif=True,
            upload_file_types=upload_extensions, allow_saved_targets=True, project_id=project or "",
            saved_formats=tuple(upload_extensions),
            fetched_path_key="rfab-example-target-path", fetched_name_key="rfab-example-target-name", owner_id=owner_id,
        )
        target_chains: list[str] = []
        hotspots = ""
        target_file: Path | None = None
        if source.path:
            target = render_target_editor(
                source, key_prefix="rfab-target-editor", label="Antigen", chain_selection_label="Antigen Chain IDs",
                residue_selection_title="Hotspot residues",
                residue_selection_caption=(
                    "Optional target-site hotspots that guide RFdiffusion toward the epitope. These are separate from the source-partner motif residues selected below."
                    if mimosa_only
                    else "Please select antigen chains to enable residue selection. Choose hotspots in the MolView sequence panel or structure."
                ),
                residue_selection_input_label="Hotspot residues",
                allow_trimming=False, show_structure_tools=False, viewer_height=480,
            )
            target_chains, hotspots = target.chains, target.hotspots
            target_file = target.design_path or source.path
        else:
            st.markdown("#### Antigen Chain IDs")
            st.caption("Chain selection becomes available after loading a PDB or mmCIF structure.")
            st.markdown("#### Hotspot residues")
            st.caption("Select a saved structure and its chains to choose residues.")

    custom_framework: Path | None = None
    framework_chains = {"custom_heavy_chain": "H", "custom_light_chain": "L"}
    if framework == "custom":
        with st.container(key="rfab-framework-card"):
            st.markdown("**Custom framework**")
            st.caption("Choose a Chothia-numbered framework PDB from Datasets. RFantibody converts selected chains into its H/L/T format.")
            try:
                custom_framework = render_custom_framework_file(owner_id, key="rfab-framework-upload", project_id=project or "")
            except OSError as exc:
                st.error(f"Could not save custom framework: {exc}")
            framework_chains.update(render_framework_chain_ids(task, framework_chains, key="rfab"))

    regions_key = "rfab-mimosa-regions" if mimosa_only else "rfab-regions"
    regions = render_regions(task, None, key=regions_key)
    st.caption("Choose which antibody loops RFdiffusion should design. Other framework regions stay fixed.")

    settings: dict = {}
    with st.expander("MIMOSA: guide a cognate interface motif", expanded=mimosa_only):
        st.caption(
            "Use a source protein–target complex to select the partner amino acids whose interface geometry to mimic. "
            "The partner can be an antibody, receptor, or other protein. MIMOSA dynamically matches those residues "
            "to the generated loop during denoising; only motif residues placed within 2 Å keep their source identity."
        )
        settings["mimosa_condition"] = "unconstrained"
        if mimosa_only:
            condition = render_mimosa_condition(
                "sequence_fixed", key="rfab-mimosa-condition-only", allow_unconstrained=True,
                labels={
                    "geometry_only": "Geometry-only · guide motif geometry; redesign all CDR identities",
                    "sequence_fixed": "Sequence-fixed · guide geometry; keep placed motif identities",
                    "unconstrained": "Unconstrained · BoltzGen/RFantibody baseline without motif guidance",
                },
            )
            settings["mimosa_condition"] = condition
            settings["mimosa_enabled"] = condition != "unconstrained"
        else:
            settings["mimosa_enabled"] = render_mimosa_enabled(False, key="rfab-mimosa-enabled")
            if settings["mimosa_enabled"]:
                condition = render_mimosa_condition(
                    "sequence_fixed", key="rfab-mimosa-condition", allow_unconstrained=False,
                    labels={
                        "geometry_only": "Geometry-only · redesign all CDR identities",
                        "sequence_fixed": "Sequence-fixed · keep placed motif identities",
                    },
                )
                settings["mimosa_condition"] = condition
        settings["mimosa_complex"] = None
        settings["mimosa_binder_chain"] = ""
        settings["mimosa_complex_target_chain"] = ""
        settings["mimosa_target_chain"] = target_chains[0] if target_chains else ""
        settings["mimosa_cdr"] = "CDR3"
        settings["mimosa_design_loop"] = "H3" if task == "nanobody" else "H3"
        settings["mimosa_source_positions"] = ""
        settings["mimosa_contact_cutoff"] = 8.0
        settings["mimosa_guidance_scale"] = 0.3
        settings["mimosa_num_particles"] = 4
        settings["mimosa_fk_lambda"] = 4.0
        settings["mimosa_resampling_interval"] = 3
        if settings["mimosa_enabled"]:
            complex_upload = select_mimosa_source(
                key="rfab-mimosa-complex",
                help_text="A known interaction structure, such as the complex whose motif you want the designed nanobody to mimic.",
            )
            from mn_molecular_design_studio.mimosa_ui import (
                PAPER_INTERACTION_TEMPLATES,
                fetch_paper_interaction_template,
                render_source_motif_viewer,
            )

            st.session_state.setdefault("rfab-mimosa-paper-template", "2FLU")
            paper_template = st.selectbox(
                "Or use a paper interaction template",
                ["custom", *PAPER_INTERACTION_TEMPLATES],
                format_func=lambda value: "Choose a saved complex" if value == "custom" else f"{value} · {PAPER_INTERACTION_TEMPLATES[value]}",
                key="rfab-mimosa-paper-template",
            )
            st.caption("These PDB entries are interaction templates from the paper; load the design target separately above.")
            if paper_template != "custom" and st.button("Load interaction template", key="rfab-mimosa-load-template"):
                template_path = user_input_root(owner_id) / "mimosa" / f"{paper_template}.cif"
                try:
                    loaded_path = register_example(fetch_paper_interaction_template(paper_template, template_path), owner_id)
                    st.session_state["rfab-mimosa-loaded-source"] = str(loaded_path)
                    st.success(f"Loaded {paper_template} interaction complex.")
                except (OSError, ValueError) as exc:
                    st.error(str(exc))
            try:
                uploaded_path = _save_mimosa_complex(complex_upload, owner_id)
                complex_path = uploaded_path or (
                    Path(st.session_state["rfab-mimosa-loaded-source"])
                    if st.session_state.get("rfab-mimosa-loaded-source")
                    else None
                )
                # Workflow payloads cross the Studio JSON API boundary. Keep the
                # selected source file JSON-safe while downstream validation can
                # still normalize it back to Path.
                settings["mimosa_complex"] = str(complex_path) if complex_path else None
            except OSError as exc:
                st.error(f"Could not save the MIMOSA source complex: {exc}")
            settings["mimosa_contact_cutoff"] = st.number_input(
                "Source interface contact cutoff (Å)", min_value=1.0, max_value=20.0, value=8.0, step=0.5,
                key="rfab-mimosa-cutoff",
                help="A source partner amino acid is offered below when any heavy atom is within this distance of the source target.",
            )
            if settings["mimosa_complex"]:
                from mn_molecular_design_studio.mimosa_ui import contacting_partner_residues, source_complex_chains

                try:
                    source_chain_ids = source_complex_chains(settings["mimosa_complex"])
                    if len(source_chain_ids) < 2:
                        raise ValueError("The source complex needs at least two protein chains.")
                    partner_key = "rfab-mimosa-binder-chain"
                    stored_partner_chains = st.session_state.get(partner_key)
                    if isinstance(stored_partner_chains, str):
                        stored_partner_chains = [item.strip() for item in stored_partner_chains.split(",") if item.strip()]
                    stored_partner_chains = [chain for chain in (stored_partner_chains or []) if chain in source_chain_ids]
                    if not stored_partner_chains:
                        stored_partner_chains = ["H" if "H" in source_chain_ids else source_chain_ids[0]]
                    st.session_state[partner_key] = stored_partner_chains
                    selected_partner_chains = st.multiselect(
                        "Source partner chain(s)", source_chain_ids, key=partner_key,
                        help="Select multiple partner chains when the source interaction motif spans them, as in the 6WZM antibody example.",
                    )
                    settings["mimosa_binder_chain"] = ",".join(selected_partner_chains)
                    source_target_options = [chain for chain in source_chain_ids if chain not in selected_partner_chains]
                    if not source_target_options:
                        raise ValueError("Choose at least one source partner chain and leave a different chain as the source target.")
                    source_target_key = "rfab-mimosa-source-target-chain"
                    if st.session_state.get(source_target_key) not in source_target_options:
                        st.session_state[source_target_key] = "A" if "A" in source_target_options else source_target_options[0]
                    settings["mimosa_complex_target_chain"] = st.selectbox(
                        "Source target chain", source_target_options, key=source_target_key
                    )
                    if target_chains:
                        settings["mimosa_target_chain"] = st.selectbox(
                            "Design target chain", target_chains, key="rfab-mimosa-design-target-chain"
                        )
                    residues = contacting_partner_residues(
                        settings["mimosa_complex"], settings["mimosa_binder_chain"],
                        settings["mimosa_complex_target_chain"], settings["mimosa_contact_cutoff"],
                    )
                    position_options = [row["position"] for row in residues]
                    labels = {row["position"]: f"{row['label']} · {row['distance']}" for row in residues}
                    if not position_options:
                        raise ValueError("No contacting amino acids were found on the selected source partner chain(s) at this cutoff.")
                    selection_key = "rfab-mimosa-source-positions"
                    selection_context_key = "rfab-mimosa-source-selection-context"
                    selection_context = (
                        str(Path(settings["mimosa_complex"]).resolve()),
                        settings["mimosa_binder_chain"],
                        settings["mimosa_complex_target_chain"],
                        float(settings["mimosa_contact_cutoff"]),
                    )
                    if st.session_state.get(selection_context_key) != selection_context:
                        st.session_state[selection_key] = position_options
                        st.session_state[selection_context_key] = selection_context
                    else:
                        old_selection = st.session_state.get(selection_key, position_options)
                        st.session_state[selection_key] = [value for value in old_selection if value in position_options]
                    settings["mimosa_source_positions"] = st.multiselect(
                        "Source partner amino acids to keep as the motif",
                        options=position_options,
                        format_func=lambda value: labels.get(value, value),
                        key=selection_key,
                        help="These selected contacting residues supply the motif coordinates and identities. Clear unwanted residues; select at least one.",
                    )
                    st.caption(f"{len(settings['mimosa_source_positions'])} of {len(position_options)} contacting source residues selected.")
                    render_source_motif_viewer(
                        settings["mimosa_complex"],
                        settings["mimosa_binder_chain"],
                        settings["mimosa_source_positions"],
                        key_prefix="rfab-mimosa",
                    )
                except (OSError, ValueError, KeyError) as exc:
                    st.error(f"Could not inspect the source interaction complex: {exc}")
            else:
                st.info("Choose a source interaction complex from Datasets to select the partner residues that form the motif.")
            loop_col = st.container()
            with loop_col:
                default_loop = "H3" if task == "nanobody" or "H3" in regions else (regions[0] if regions else "H3")
                loop_options = list(regions) or [default_loop]
                if task == "nanobody" and {"H1", "H2", "H3"}.issubset(regions):
                    loop_options.append("all_cdrs")
                loop_key = "rfab-mimosa-design-loop"
                if st.session_state.get(loop_key) not in loop_options:
                    st.session_state[loop_key] = default_loop if default_loop in loop_options else loop_options[0]
                settings["mimosa_design_loop"] = st.selectbox(
                    "Generated CDR to guide", loop_options,
                    format_func=lambda value: "All three CDRs · scattered motif assignment" if value == "all_cdrs" else value,
                    key=loop_key,
                )
            settings.update(render_mimosa_sampling(settings, key="rfab-mimosa", standalone=True))
            st.caption("Final sequence identities are fixed only for assigned motif residues within 2 Å of their source Cα positions.")
            st.caption("MIMOSA and SAbR run in Studio's local runtime image.")

    if task == "antibody":
        st.caption("Antibody mode designs selected heavy- and/or light-chain CDRs; nanobody mode uses heavy-chain CDRs.")
    error = None
    settings.update({
        "task": task, "target_pdb": str(target_file) if target_file else None, "target_chains": target_chains,
        "hotspots": hotspots, "framework": framework, "framework_pdb": str(custom_framework) if custom_framework else None,
        **framework_chains, "regions": list(regions), "loop_lengths": {},
        "job_name": job_name,
    })
    settings["number_of_designs"] = render_design_count(
        1, key="rfab-count", card_key="rfab-design-count-card", show_loop_hint=True,
    )
    with st.expander("Advanced settings"):
        settings.update(render_advanced_settings(settings, regions, key="rfab"))
        prioritize = st.checkbox("Prioritize in scheduler queue", key="rfab-priority")
    try:
        inputs.validate_request(settings, require_files=bool(target_file))
        if not target_file:
            error = "Load a target structure before submitting."
    except (TypeError, ValueError, OSError) as exc:
        error = str(exc)
    if error:
        st.error(error)

    if mimosa_only:
        from mn_molecular_design_studio.mimosa_ui import PAPER_MIMOSA_EXAMPLES

        example_ids = list(PAPER_MIMOSA_EXAMPLES)
        example_key = "rfab-mimosa-paper-example"
        st.session_state.setdefault(example_key, "keap1_nrf2")
        selected_example = st.selectbox(
            "Paper interaction example",
            example_ids,
            format_func=lambda value: PAPER_MIMOSA_EXAMPLES[value]["label"],
            key=example_key,
        )
        st.button(
            "Load selected paper example into all fields",
            icon=":material/science:",
            key="rfab-mimosa-load-paper-example",
            on_click=_load_mimosa_paper_example_from_button,
            args=(owner_id, selected_example),
        )
        example_error = st.session_state.pop("rfab-mimosa-example-load-error", None)
        if example_error:
            st.error(f"Could not load the MIMOSA paper example: {example_error}")
        st.caption(
            "Fig. 2 offers contiguous single-loop examples (2FLU, 3PB1); Fig. 3 offers scattered IL-8 motifs from CXCR1 (8IC0) or LY3041658 heavy and light chains (6WZM). "
            "The loader fills the target, source chains, motif residues, target contact hotspots, and MolView structure."
        )
    else:
        st.button("Load example inputs", icon=":material/science:", key="rfab-example", on_click=_load_example_inputs, args=(owner_id,))
    can_submit = bool(project and target_file and not error and regions)
    if st.button("Submit design", type="primary", use_container_width=True, disabled=not can_submit, key="rfab-submit"):
        try:
            inputs.validate_request(settings, require_files=True)
            selected_workflow = "design.rfantibody_mimosa" if mimosa_only else "design.rfantibody"
            submit(schema, selected_workflow, settings, project, {"prioritize": prioritize}, page_title)
        except (TypeError, ValueError, OSError) as exc:
            st.error(str(exc))
    if not project:
        st.caption("Select a project to submit.")


def render_results(run_id: str, run_dir: Path, candidates: list[dict], parameters: dict, result: dict) -> None:
    st.subheader("RFantibody designs")
    metrics = result.get("metrics") if isinstance(result.get("metrics"), dict) else {}
    generated_count = sum(candidate.get("stage") == "generation.backbone" for candidate in candidates)
    rf2_count = sum(
        candidate.get("stage") == "complex_refolding"
        or (candidate.get("metrics") or {}).get("rf2_repeat") is not None
        for candidate in candidates
    )
    stage_counts = []
    if generated_count:
        stage_counts.append(f"{generated_count} generated backbone" + ("s" if generated_count != 1 else ""))
    if rf2_count:
        stage_counts.append(f"{rf2_count} RF2 prediction" + ("s" if rf2_count != 1 else ""))
    summary = " · ".join(stage_counts) if stage_counts else f"{metrics.get('candidate_count', len(candidates))} predicted structure(s)"
    st.caption(f"{inputs.TASKS.get(parameters.get('task'), 'Antibody')} design · {summary} · RFantibody {inputs.UPSTREAM_COMMIT[:8]}")
    if not candidates:
        st.info("Completed RFantibody structure predictions will appear here.")
        return
    rows = []
    rf2_indices = [
        index for index, candidate in enumerate(candidates)
        if candidate.get("stage") == "complex_refolding"
        or (candidate.get("metrics") or {}).get("rf2_repeat") is not None
    ]
    rf2_indices.sort(key=lambda index: (
        -float((candidates[index].get("metrics") or {}).get("pred_lddt") or 0.0),
        float((candidates[index].get("metrics") or {}).get("interaction_pae") or float("inf")),
    ))
    rf2_rank = {candidate_index: rank for rank, candidate_index in enumerate(rf2_indices, 1)}
    for rank, candidate in enumerate(candidates, 1):
        score = candidate.get("metrics") if isinstance(candidate.get("metrics"), dict) else {}
        stage = candidate.get("stage")
        stage_label = {
            "generation.backbone": "Generated backbone",
            "complex_refolding": "RF2 prediction",
        }.get(stage, stage or "Prediction")
        rows.append({
            "Rank": rf2_rank.get(rank - 1),
            "Design": candidate.get("candidate_id"),
            "Stage": stage_label,
            "Sequence": candidate.get("binder_sequence") or "—",
            "Chains": ",".join(candidate.get("binder_chains") or []),
            "Length": candidate.get("binder_length") or None,
            "pLDDT": score.get("pred_lddt"),
            "Interaction PAE": score.get("interaction_pae"),
            "RF2 model": score.get("rf2_repeat"),
        })
    frame = pd.DataFrame(rows)
    st.dataframe(frame, hide_index=True, use_container_width=True, height=min(410, 38 * (len(frame) + 1) + 3), column_config={"Sequence": st.column_config.TextColumn(width="large")})
    default_index = rf2_indices[0] if rf2_indices else 0
    selected = st.selectbox(
        "Design to visualize",
        range(len(candidates)),
        index=default_index,
        format_func=lambda index: (
            f"{rf2_rank[index]}. RF2 · {candidates[index].get('candidate_id')}"
            if index in rf2_rank else f"Generated backbone · {candidates[index].get('candidate_id')}"
        ),
        key=f"rfab-result-{run_id}",
    )
    candidate = candidates[selected]
    structure_path = Path(str(candidate.get("complex_pdb") or ""))
    binder_path = Path(str(candidate.get("binder_pdb") or ""))
    if structure_path.is_file():
        molstar_custom_component(
            [StructureVisualization(pdb=structure_path.read_text(errors="ignore"), color="chain-id", representation_type="cartoon")],
            key=f"rfab-result-view-{run_id}-{selected}", height=560, show_controls=True, show_structure_tools=False,
        )
        download_cols = st.columns(2)
        download_label = "Download generated backbone" if candidate.get("stage") == "generation.backbone" else "Download RF2 complex"
        download_cols[0].download_button(download_label, structure_path.read_bytes(), file_name=structure_path.name, key=f"rfab-complex-download-{run_id}-{selected}")
        if binder_path.is_file():
            download_cols[1].download_button("Download antibody", binder_path.read_bytes(), file_name=binder_path.name, key=f"rfab-binder-download-{run_id}-{selected}")
    st.markdown("**Designed antibody sequence**")
    if candidate.get("binder_sequence"):
        st.code(candidate["binder_sequence"], language=None)
    elif candidate.get("stage") == "generation.backbone":
        st.caption("No sequence has been assigned to this generated backbone.")
    else:
        st.code("", language=None)
    score = candidate.get("metrics") or {}
    shown_metrics = {key.replace("_", " ").title(): value for key, value in score.items() if isinstance(value, (int, float, str, bool)) and key not in {"binder_ca_trace_c3", "binder_ca_trace_segments"}}
    with st.expander("Structure scores and design metadata", expanded=False):
        render_result_details(st, shown_metrics)
        render_result_details(st, candidate.get("raw_metadata") or {})
    with st.expander("Requested settings", expanded=False):
        render_result_details(st, {key: value for key, value in parameters.items() if key not in {"target_pdb", "framework_pdb"}})
    render_confidence_guide()


def render_confidence_guide() -> None:
    st.markdown("#### How to interpret these scores")
    st.markdown(
        "RFantibody's maintainers suggest **RF2 pAE <10 Å** as a minimal filter and "
        "**design-to-prediction RMSD <2 Å**; **Rosetta ddG <−20** may also help when available. "
        "They caution that current filters are not yet reliable at separating binders from non-binders. "
        "**Interaction PAE/ipAE** (Å) is lower when the predicted interface placement is more confident, "
        "but it is not the same metric as whole-complex pAE and RFantibody's guidance does not establish "
        "a validated ipAE cutoff. **pLDDT** measures local structure confidence, not binding probability; "
        "RFantibody reports it on a 0–1 scale here, so 0.90 corresponds to 90/100. No antibody-specific "
        "pLDDT cutoff is established by that guidance. Treat these as prioritization signals, not proof of binding."
    )
    st.caption(
        "Sources: [RFantibody filtering guidance](https://github.com/RosettaCommons/RFantibody#filtering-strategies) · "
        "[AlphaFold confidence guidance](https://alphafold.ebi.ac.uk/faq)"
    )
