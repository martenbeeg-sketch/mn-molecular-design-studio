"""Standalone setup and result pages for β-pairing conditioned RFdiffusion."""
from __future__ import annotations

import hashlib
import shutil
from pathlib import Path

import streamlit as st

from mn_molecular_design_studio.studio_layout import render_tool_header

from mn_molecular_design_studio.dataset_structure_input import register_example

from mn_molecular_design_studio.result_details_ui import render_result_details
from mn_molecular_design_studio import rfdiffusion_beta_pairing_input as inputs
from mn_molecular_design_studio.auth import user_input_root
from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import StructureVisualization, molstar_custom_component
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
from mn_molecular_design_studio.target_editor import _target_widget_keys, render_target_editor, render_target_source


def render_backbone_sampling(initial, *, key, strand_length_help=None):
    st.markdown("**Backbone sampling**")
    lengths, count = st.columns(2)
    with lengths:
        binder_length = st.number_input("Binder length", 30, 500, int(initial.get("binder_length", 65)),
                                        key=key + "-binder-length")
        strand_length = st.number_input("Designed β-strand length", 3, 40, int(initial.get("binder_strand_length", 6)),
                                        key=key + "-strand-length", help=strand_length_help)
    with count:
        num_designs = st.number_input("Number of backbones", 1, 10000, int(initial.get("num_designs", 10)),
                                      key=key + "-num-designs")
    return {"binder_length": binder_length, "binder_strand_length": strand_length, "num_designs": num_designs}


def render_optional_sampling(initial, *, key, include_compute=False):
    settings = {}
    left, right = st.columns(2)
    with left:
        settings["timesteps"] = st.number_input("Diffusion timesteps", 1, 200, int(initial.get("timesteps", 50)),
                                                key=key + "-timesteps")
        settings["systematic_sampling"] = st.checkbox("Systematic register sampling",
                                                      value=initial.get("systematic_sampling", False), key=key + "-systematic")
    with right:
        settings["seed"] = st.number_input("Random seed (0 = random)", 0, 2147483647, int(initial.get("seed", 0)),
                                           key=key + "-seed")
        if include_compute:
            settings["cpu_cores"] = st.number_input("CPU cores for tensor generation", 1, 256, int(initial.get("cpu_cores", 4)),
                                                    key=key + "-cpus")
    return settings


def render_setup(schema: dict, *, owner_id: str, project_selector, submit) -> None:
    with st.container(key="beta-pairing-surface"):
        if st.button("← Back to All tools", key="beta-pairing-back"):
            st.session_state["page"] = "All tools"
            st.session_state.pop("selected_workflow", None)
            st.rerun()
        render_tool_header(
            "RFdiffusion β-pairing",
            "Design a binder β-strand that pairs with a selected target edge strand.",
        )
        with st.expander("How this method works", expanded=False):
            st.write("Studio builds the published SS/adjacency interface tensors for the selected target β-strand(s), then samples RFdiffusion backbones across the possible binder-strand registers. This is a backbone generator: run ProteinMPNN for sequences, then use AlphaFold2 Initial Guess or another structure-prediction step to evaluate them.")
            st.markdown("[Paper: Improved protein binder design using β-pairing targeted RFdiffusion](https://doi.org/10.1038/s41467-025-67866-3) · [RFdiffusion source](https://github.com/RosettaCommons/RFdiffusion) · [Published tensor script](https://files.ipd.uw.edu/pub/strand_pairing_binders_2025/interface_tensors.zip)")
            st.caption("Studio uses its existing RFdiffusion and PyRosetta scoring images. The cited AF2 initial-guess implementation is available as a downstream Studio step; this tile does not duplicate or bundle AF2 model weights.")

        left, right = st.columns([1.5, 1], vertical_alignment="bottom")
        with left:
            job_name = st.text_input("Job name", "rfdiffusion-beta-pairing", key="beta-pairing-job-name").strip()
        with right:
            project = project_selector("beta-pairing")

        st.markdown("**Target and paired edge strand**")
        prefix = "beta-pairing-target"
        example = st.button("Load ALK2 paper example", icon=":material/science:", key="beta-pairing-example")
        if example:
            source = inputs.TENSOR_SCRIPT.parent / "alk2_target.pdb"
            data = source.read_bytes()
            destination = user_input_root(owner_id) / "beta-pairing-examples" / hashlib.sha256(data).hexdigest()[:12] / source.name
            destination.parent.mkdir(parents=True, exist_ok=True)
            if not destination.exists():
                shutil.copy2(source, destination)
                register_example(destination, owner_id)
            st.session_state[prefix + "-fetched-target"] = str(destination)
            st.session_state[prefix + "-fetched-target-name"] = "ALK2 paper example"
            st.session_state[_target_widget_keys(prefix, destination)["hotspots"]] = "B99-103"
            st.rerun()
        source = render_target_source(
            key_prefix=prefix,
            label="Target",
            owner_id=owner_id,
            allow_cif=False, allow_saved_targets=True, project_id=project or "",
            saved_formats=("pdb", "ent"), upload_file_types=["pdb", "ent"],
        )
        selected = None
        error: str | None = None
        if source.path:
            try:
                key = _target_widget_keys(prefix, source.path)["hotspots"]
                if source.path.name == "alk2_target.pdb":
                    st.session_state.setdefault(key, "B99-103")
                selected = render_target_editor(
                    source,
                    key_prefix=prefix,
                    label="Target",
                    residue_selection_title="Exposed target β-strand residues",
                    residue_selection_caption="Select one or more continuous edge-strand segments in the sequence panel or MolView. Each selected segment gets a corresponding designed binder β-strand.",
                    residue_selection_input_label="Target β-strand residue(s)",
                    allow_trimming=True,
                    viewer_height=470,
                    show_structure_tools=False,
                )
                if len(selected.chains) != 1:
                    error = "Choose exactly one protein chain for the β-pairing target."
                elif selected.hotspots:
                    numbers = inputs.parse_residue_selection(selected.hotspots, selected.chains[0])
                    groups = []
                    for number in numbers:
                        if not groups or number != groups[-1][-1] + 1:
                            groups.append([])
                        groups[-1].append(number)
                    if any(len(group) < 3 for group in groups):
                        error = "Each target β-strand segment must contain at least three consecutive residues."
                    else:
                        st.caption(f"Selected {len(groups)} target strand segment(s). Studio will enumerate about {inputs.estimate_register_count(65, 6, len(groups)):,} binder-strand register(s) for the default 65-residue binder.")
            except (ValueError, OSError, KeyError) as exc:
                error = str(exc)

        with st.container(border=True):
            sampling = render_backbone_sampling(
                {}, key="beta-pairing",
                strand_length_help="The paper’s ALK2 example conditions a six-residue binder β-strand.",
            )
            st.caption("The sampler selects RFdiffusion’s Complex_Fold_base checkpoint, which is trained for secondary-structure and block-adjacency conditioning. The tensor script enumerates all non-overlapping binder-strand placements. Random mode samples across those registers; systematic mode walks them in order. Set the backbone count to at least the register count to cover every register once.")

        with st.expander("Optional settings"):
            sampling.update(render_optional_sampling({}, key="beta-pairing", include_compute=True))

        if error:
            st.error(error)
        can_submit = bool(project and selected and len(selected.chains) == 1 and selected.hotspots and not error)
        if st.button("Generate β-pairing backbones", key="beta-pairing-submit", type="primary", use_container_width=True, disabled=not can_submit):
            params = {
                "target_pdb": str(selected.design_path or source.path),
                "target_chain": selected.chains[0],
                "target_beta_strands": selected.hotspots,
                **sampling,
                "gpu_device": "0",
                "job_name": job_name or "rfdiffusion-beta-pairing",
            }
            try:
                inputs.prepare_request(params)
                submit(schema, schema["workflow"], params, project, {"prioritize": False}, inputs.TITLE)
            except (TypeError, ValueError, OSError) as exc:
                st.error(f"Could not start β-pairing generation: {exc}")
        if not project:
            st.caption("Select a project to submit.")


def render_results(run_id, run_dir, candidates, parameters, result):
    st.subheader("RFdiffusion β-pairing · generated structures")
    st.metric("Generated backbones", len(candidates))
    st.caption("These are SS/adjacency-conditioned backbones. They do not contain designed binder sequences or prediction scores yet.")
    marker = read_json(Path(run_dir) / "molecular_design_studio.json")
    if candidates and result.get("success") is True and marker.get("project_id"):
        if st.button("Continue on pipeline canvas", key="beta-pairing-continue-" + run_id, type="primary"):
            from mn_molecular_design_studio.pipeline_graph import new_graph
            graph = new_graph("rfdiffusion_beta_pairing_generated")
            graph["nodes"][0]["data"]["params"].update(
                source_run_dir=str(run_dir),
                selected_candidate_ids=[candidate["candidate_id"] for candidate in candidates],
            )
            # The cited method evaluates redesigned sequences with an initial guess.
            for node in graph["nodes"]:
                if node["data"]["kind"] == "af2":
                    node["data"]["params"].update(
                        use_binder_template=False,
                        use_interface_template=False,
                        msa_source="single_sequence",
                        model_count=1,
                        num_recycles=3,
                    )
            project = marker["project_id"]
            st.session_state["pipeline-pending-draft"] = {"project_id": project, "graph": graph}
            st.session_state.setdefault("project-pending-selection", {})["visual-pipeline-project-id"] = project
            st.session_state["page"] = "Pipelines"
            st.rerun()
    if not candidates:
        st.info("Generated structures will appear here when the job finishes.")
        return
    from mn_molecular_design_studio.specialist_results_ui import select_design
    table = [
        {
            "Design": candidate["candidate_id"],
            "Binder chain": ", ".join(candidate.get("binder_chains") or []),
            "Target chain": ", ".join(candidate.get("target_chains") or []),
            "Conditioned target strand": candidate.get("raw_metadata", {}).get("target_beta_strands", ""),
            "Stage": "Backbone generated",
        }
        for candidate in candidates
    ]
    selected_index = select_design("Design", candidates, table, run_dir=run_dir, key="beta-pairing-result-" + run_id)
    if selected_index is None:
        return
    candidate = candidates[selected_index]
    path = resolve_stored_path(candidate.get("complex_pdb"), run_dir=Path(run_dir), must_exist=True)
    if path:
        molstar_custom_component(
            [StructureVisualization(pdb=path.read_text(), color="chain-id", representation_type="cartoon")],
            key=f"beta-pairing-view-{run_id}-{selected_index}", height=520, show_structure_tools=False,
        )
        st.download_button("Download generated complex", path.read_bytes(), file_name=path.name, key=f"beta-pairing-download-{run_id}-{selected_index}")
    with st.expander("Generation details"):
        render_result_details(st, candidate.get("raw_metadata") or {})
