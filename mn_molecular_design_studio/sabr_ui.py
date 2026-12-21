"""Standalone SAbR input page for antibody numbering and CDR annotation."""
from __future__ import annotations

from pathlib import Path

import streamlit as st

from mn_molecular_design_studio.dataset_structure_input import register_example

from mn_molecular_design_studio import mpnn_input
from mn_molecular_design_studio.auth import user_input_root
from mn_molecular_design_studio.studio_layout import render_submission_checks, render_tool_header
from mn_molecular_design_studio.target_editor import TargetSource, render_target_source
from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import (
    StructureVisualization,
    molstar_custom_component,
)


def _load_example(owner_id: str) -> None:
    source = mpnn_input.ASSETS / "9F6O.pdb"
    destination = user_input_root(owner_id) / "sabr-examples" / source.name
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(source.read_bytes())
    register_example(destination, owner_id)
    st.session_state["sabr-example-path"] = str(destination)


def render_numbering_settings(values, *, key, standalone=False):
    from mn_molecular_design_studio.vendor.sabr.constants import NOISE_LEVELS

    settings = {}
    columns = st.columns(3 if standalone else 2)
    if standalone:
        schemes = ["imgt", "chothia", "kabat", "martin", "aho", "wolfguy"]
        settings["scheme"] = columns[0].selectbox("Numbering scheme", schemes, key=key + "-scheme")
    chain_types = ["auto", "H", "K", "L"]
    settings["chain_type"] = columns[-2].selectbox(
        "Chain type", chain_types, index=chain_types.index(values["chain_type"]), key=key + "-chain-type",
    )
    modes = ["sabr", "softalign"]
    settings["mode"] = columns[-1].selectbox(
        "Alignment mode", modes, index=modes.index(values["mode"]), key=key + "-mode",
    )
    noise = float(values["noise_level"])
    levels = sorted({*NOISE_LEVELS, noise})
    settings["noise_level"] = st.select_slider(
        "Backbone noise level", options=levels, value=noise, key=key + "-noise",
        help="Use the reference set matching the backbone-noise level.",
    )
    if standalone:
        settings["write_numbered_structures"] = st.checkbox(
            "Save a numbered structure copy", value=True, key=key + "-write-numbered",
        )
    return settings


def render_setup(schema: dict, *, owner_id: str, project_selector, submit, search_jobs) -> None:
    with st.container(key="sabr-surface"):
        guide = render_tool_header(
            "SAbR", "Number antibody chains and map IMGT CDR1, CDR2, and CDR3 positions onto the original structure.",
            links=(("SAbR source code", "https://github.com/delalamo/sabr"),),
        )
        with guide:
            st.write("SAbR uses the antibody backbone to assign residue numbering. CDR selections are mapped back to the input residue IDs, so downstream design tools can keep the framework fixed and act only on chosen loops. The numbering pass does not change the source file.")

        name_col, project_col = st.columns(2)
        name = name_col.text_input("Job name", "sabr-antibody-numbering", key="sabr-job-name").strip() or "sabr-antibody-numbering"
        with project_col:
            project = project_selector("sabr")
        mode = st.segmented_control("Input source", ["Structure", "Existing results"], default="Structure", key="sabr-input-mode") or "Structure"
        parameters: dict = {
            "chain_type": "auto", "scheme": "imgt", "mode": "sabr",
            "noise_level": 0.0, "write_numbered_structures": True,
        }
        error = None
        if mode == "Structure":
            st.button("Load 9F6O nanobody example", key="sabr-load-example", on_click=_load_example, args=(owner_id,))
            source = render_target_source(
                key_prefix="sabr-source", label="Antibody structure", owner_id=owner_id,
                allow_cif=True, allow_non_protein=True,
                upload_file_types=["pdb", "ent", "cif", "mmcif"],
            )
            if not source.path and st.session_state.get("sabr-example-path"):
                example_path = Path(st.session_state["sabr-example-path"])
                if example_path.is_file():
                    source = TargetSource(path=example_path, name=example_path.stem, owner_id=owner_id)
            if source.path:
                parameters["structure_path"] = str(source.path)
                inventory = mpnn_input.inventory(source.path)
                chains = [chain for chain, data in inventory["chains"].items() if data["kind"] == "protein"]
                default = ["B"] if "B" in chains else chains[:1]
                selected = st.multiselect("Antibody chain(s)", chains, default=default, key="sabr-chain-selection")
                parameters["chain_ids"] = selected
                if selected:
                    st.caption("Only selected protein chains are numbered. Other chains remain untouched.")
                    st.markdown("**Structure preview**")
                    molstar_custom_component(
                        [StructureVisualization(pdb=source.path.read_text(errors="replace"), color="chain-id",
                            representation_type="cartoon")], key="sabr-structure-preview", height=390,
                        show_controls=True, show_structure_tools=False,
                    )
                else:
                    error = "Select at least one antibody chain."
            else:
                error = "Upload or fetch a PDB/mmCIF structure."
        else:
            from mn_molecular_design_studio.mpnn_ui import _existing_results
            source, error = _existing_results(project, search_jobs, "sabr", antibody_backbones_only=True)
            parameters.update(source)
            if not project:
                error = "Select a project."

        st.markdown("### Numbering and loop settings")
        parameters.update(render_numbering_settings(parameters, key="sabr", standalone=True))
        parameters["job_name"] = name
        if error:
            st.caption(error)
        ready = render_submission_checks(project, ("valid inputs", not error), parameters=parameters)
        if st.button("Number and identify CDRs", type="primary", key="sabr-submit", disabled=not ready):
            allowed = {row["name"] for row in schema["parameters"]}
            submit(schema, schema["workflow"], {key: value for key, value in parameters.items() if key in allowed},
                   project, {"gpu_device": "none"}, name)

