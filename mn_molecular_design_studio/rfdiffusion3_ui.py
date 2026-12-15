"""RFdiffusion3 setup, sharing Studio project, structure and scheduler controls."""
from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path
import shutil
import zipfile

import pandas as pd
import streamlit as st

from mn_molecular_design_studio.studio_layout import render_tool_header

from mn_molecular_design_studio.dataset_structure_input import register_example, select_dataset_files

from mn_molecular_design_studio.result_details_ui import render_result_details
from mn_molecular_design_studio import rfdiffusion3_input as inputs
from mn_molecular_design_studio import rfdiffusion3_settings_ui as settings_ui
from mn_molecular_design_studio.design_settings_ui import render_design_task
from mn_molecular_design_studio.auth import user_input_root
from mn_molecular_design_studio.target_editor import render_target_source, render_target_editor
from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import StructureVisualization, molstar_custom_component

EXAMPLES = {
    "cyclic_peptide_binder": "5o45_cropped.pdb",
    "protein_binder": "5o45_cropped.pdb", "enzyme": "M0255_1mg5.pdb",
    "nucleic_acid_binder": "1bna.pdb", "ligand_binder": "IAI.pdb",
}
ENZYME_ATOMS = {"A108": ["ND2", "CG"], "A139": ["OG", "CB", "CA"],
                "A152": ["OH", "CZ"], "A156": ["NZ", "CE", "CD"]}


def store_json_structures(uploaded, owner_id: str) -> list[Path]:
    """Preserve JSON input basenames; never extract archive paths or symlinks."""
    content = []
    for upload in uploaded:
        if upload.name.lower().endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(upload.getvalue())) as archive:
                for item in archive.infolist():
                    if item.is_dir():
                        continue
                    if item.file_size > 50_000_000 or item.flag_bits & 1:
                        raise ValueError("ZIP members must be unencrypted and smaller than 50 MB.")
                    if Path(item.filename).suffix.lower() not in {".pdb", ".ent", ".cif", ".mmcif"}:
                        continue
                    content.append((Path(item.filename).name, archive.read(item)))
                    if len(content) > 128 or sum(len(data) for _, data in content) > 100_000_000:
                        raise ValueError("Upload at most 128 structures and 100 MB in total.")
        else:
            content.append((Path(upload.name).name, upload.getvalue()))
    if len({name for name, _ in content}) != len(content):
        raise ValueError("Referenced structures must have unique filenames, including ZIP members.")
    if len(content) > 128 or sum(len(data) for _, data in content) > 100_000_000:
        raise ValueError("Upload at most 128 structures and 100 MB in total.")
    result = []
    for name, data in content:
        if len(data) > 50_000_000:
            raise ValueError("Structure files must be smaller than 50 MB.")
        destination = user_input_root(owner_id) / "rfdiffusion3-json" / hashlib.sha256(data).hexdigest()[:16] / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(data)
        inputs.inventory(destination)
        result.append(destination)
    return result


def render_setup(schema: dict, *, owner_id: str, header, project_selector, submit) -> None:
    with st.container(key="rfd3-surface"):
        _render_setup_content(schema, owner_id=owner_id, header=header, project_selector=project_selector, submit=submit)


def _render_setup_content(schema: dict, *, owner_id: str, header, project_selector, submit) -> None:
    if st.button("← Back to All tools", key="rfd3-back"):
        st.session_state["page"] = "All tools"
        st.session_state.pop("selected_workflow", None)
        st.rerun()
    render_tool_header(
        "RFdiffusion3", "Design protein backbones around proteins, catalytic motifs, DNA, RNA and small molecules.",
        metadata=inputs.CODE_VERSION,
    )
    with st.expander("About this workflow"):
        st.caption(inputs.CODE_VERSION)
        st.markdown("[RFdiffusion3 documentation](https://github.com/RosettaCommons/foundry/tree/production/models/rfd3) · "
                    "[Tamarind input reference](https://app.tamarind.bio/tools/rfdiffusion3)")
        st.write("This step generates all-atom backbones. Use Studio’s sequence-design tools next, then refold and filter the designed sequences. "
                 "Generated backbones are not classified as filter-passing designs.")
        st.caption("The installed engine uses standard inference. Claude inference-optimization modes shown on Tamarind are not available in this image.")
    a, b = st.columns(2)
    with a:
        job_name = st.text_input("Job name", "rfdiffusion3-design", key="rfd3-job-name").strip()
    with b:
        project = project_selector("rfd3")
    task = render_design_task(inputs.TASKS, "protein_binder", key="rfd3-task-pills")
    descriptions = {"protein_binder": "Design a new protein that binds a selected surface on your target.",
                    "cyclic_peptide_binder": "Generate peptide backbones with cyclic positional encoding for a protein target.",
                    "enzyme": "Build a protein scaffold around catalytic residues and a bound molecule.",
                    "nucleic_acid_binder": "Design a protein binder around a DNA or RNA structure.",
                    "ligand_binder": "Build a protein binding pocket around a small molecule.",
                    "json": "Use the native specification for custom motifs, symmetry and multiple design inputs."}
    st.html(f'<p class="rfd3-task-description">{descriptions[task]}</p>')
    prefix = f"rfd3-{task}"
    p = {"task": task, "job_name": job_name or "rfdiffusion3-design"}
    error = None
    length_ready = True
    with st.container(key="rfd3-input-card", border=True):
        if task == "json":
            st.caption("Provide named RFdiffusion3 dialect-2 specifications. Input filenames must match the uploaded structures. Each specification receives the number of designs below.")
            config_file = st.file_uploader("JSON configuration", type=["json"], key=prefix+"-json-upload")
            text = st.text_area("Configuration JSON", value='{"unconditional": {"length": "100-150", "is_non_loopy": true}}', height=220, key=prefix+"-json")
            uploaded = select_dataset_files('Referenced structures (optional)', formats=['pdb', 'ent', 'cif', 'mmcif'], multiple=True, key=prefix + '-files')
            try:
                p.update(json_config=json.loads(config_file.getvalue() if config_file else text), input_files=[str(f) for f in store_json_structures(uploaded, owner_id)])
            except (ValueError, OSError, zipfile.BadZipFile) as exc:
                error = str(exc)
        else:
            if st.button("Load example inputs", icon=":material/science:", key=prefix+"-example"):
                source = inputs.ASSETS / EXAMPLES[task]
                destination = user_input_root(owner_id) / "structures" / source.name
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, destination)
                register_example(destination, owner_id)
                st.session_state[prefix+"-fetched-target"] = str(destination)
                st.session_state[prefix+"-fetched-target-name"] = source.stem
                st.session_state.pop(prefix+"-target-upload", None)
                st.rerun()
            source = render_target_source(key_prefix=prefix, label="Target / motif structure", owner_id=owner_id,
                                          allow_cif=True, allow_non_protein=True, allow_saved_targets=True, project_id=project or "",
                                          )
            info = None
            if source.path:
                p["target_structure"] = str(source.path)
                try:
                    info = inputs.inventory(source.path)
                    if task in inputs.PROTEIN_BINDER_TASKS:
                        target = render_target_editor(source, key_prefix=prefix+"-editor", show_structure_tools=False)
                        p.update(target_structure=str(target.design_path or source.path), target_chains=target.chains, hotspots=target.hotspots)
                    else:
                        st.success(f"{source.name} loaded")
                        if task == "nucleic_acid_binder":
                            chains = [c for c, row in info["chains"].items() if row["kind"] in {"dna", "rna"}]
                            p["target_chains"] = st.multiselect("DNA / RNA target chains", chains, default=chains, key=prefix+"-chains")
                            p["hotspots"] = st.text_input("Hotspot residues (optional)", placeholder="A3,A7", key=prefix+"-hotspots")
                        with st.expander("Structure preview", expanded=False):
                            molstar_custom_component([StructureVisualization(pdb=source.path.read_text(), color="molecule-type", representation_type="cartoon+ball-and-stick")], key=prefix+"-viewer", height=450, show_structure_tools=False)
                    ligand_options = list(info["ligands"])
                    if ligand_options:
                        p["ligands"] = st.multiselect("Ligands to retain", ligand_options, default=ligand_options if task in {"enzyme", "ligand_binder"} else [], key=prefix+"-ligands")
                    elif task == "ligand_binder":
                        st.warning("Load a structure containing a small-molecule ligand.")
                    if task == "enzyme":
                        mode = st.radio("Scaffolding mode", ["atom", "residue"], format_func=lambda x: "Atom-level motif" if x == "atom" else "Residue-level motif", horizontal=True, key=prefix+"-mode")
                        p["scaffolding_mode"] = mode
                        if mode == "atom":
                            options = [label for label, row in info["residues"].items() if row["kind"] == "protein"]
                            selected = st.multiselect("Catalytic motif residues", options, default=[r for r in ENZYME_ATOMS if r in options], key=prefix+"-motifs")
                            fixed = {}
                            for residue in selected:
                                options = info["residues"][residue]["atoms"]
                                atoms = st.multiselect(f"Fixed atoms · {residue} ({info['residues'][residue]['name']})", options,
                                                       default=[a for a in ENZYME_ATOMS.get(residue, options) if a in options], key=prefix+"-atoms-"+residue+"-"+source.path.stem)
                                fixed[residue] = ",".join(atoms)
                            p["fixed_atoms"] = fixed
                            p["unindex"] = st.text_input("Unindexed motif residues", "all", help="all places the selected motif residues without fixed sequence positions. Alternatively enter selected residue IDs, e.g. A108,A139.", key=prefix+"-unindex")
                        else:
                            st.caption("Alternate designed segment lengths with retained motif residues. Example: 20,A108,20,A139,20,A152,20,A156,20. Residue numbers refer to the loaded file.")
                            p["motif_contig"] = st.text_input("Scaffold contig", "20,A108,20,A139,20,A152,20,A156,20", key=prefix+"-contig")
                except (ValueError, OSError, KeyError) as exc:
                    error = str(exc)
            if not (task == "enzyme" and p.get("scaffolding_mode") == "residue"):
                minimum, maximum = (12, 12) if task == "cyclic_peptide_binder" else (100, 150)
                p["length_min"], p["length_max"], length_ready = settings_ui.render_length(
                    minimum, maximum, key=prefix, scaffold=task == "enzyme", keys=(prefix + "-min", prefix + "-max"),
                )
            if p.get("ligands"):
                st.markdown("**Ligand atom conditions**")
                st.caption("Use comma-separated atom names or ALL. A Fixed condition with empty atoms allows that ligand to diffuse. Other conditions need atoms or ALL.")
                edited = st.data_editor(pd.DataFrame(columns=["condition", "ligand", "atoms"]), num_rows="dynamic", hide_index=True,
                                        column_config={"condition": st.column_config.SelectboxColumn("Condition", options=list(inputs.CONDITIONS), required=True),
                                                       "ligand": st.column_config.SelectboxColumn("Ligand", options=p["ligands"], required=True),
                                                       "atoms": st.column_config.TextColumn("Atom names")}, key=prefix+"-conditions")
                p["atom_conditions"] = edited.fillna("").to_dict("records")
    with st.container(key="rfd3-sampling-card", border=True):
        st.markdown("**Design sampling**")
        p.update(settings_ui.render_sampling({}, key="rfd3"))
    with st.expander("Optional settings"):
        p.update(settings_ui.render_optional_sampling(
            {"is_non_loopy": task != "cyclic_peptide_binder"}, key="rfd3",
            non_loopy_key=prefix + "-nonloopy", show_non_loopy=task != "json",
        ))
        p["cpu_cores"] = st.number_input("CPU cores", 1, 256, 4, key="rfd3-cpus")
        if task != "json":
            ori = st.text_input("Design center (optional [x,y,z])", value="[24,20,10]" if task == "nucleic_acid_binder" else "", key=prefix+"-ori")
            if ori.strip():
                try:
                    p["ori_token"] = json.loads(ori)
                except ValueError:
                    error = "Design center must be three coordinates, e.g. [24,20,10]."
    prioritize = st.checkbox("Prioritize in scheduler queue", key="rfd3-priority")
    if error:
        st.error(error)
    if st.button("Submit design", type="primary", disabled=not project or bool(error) or not length_ready, use_container_width=True, key="rfd3-submit"):
        try:
            inputs.prepare_request(p)
            submit(schema, "design.rfdiffusion3", p, project, {"prioritize": prioritize}, "RFdiffusion3")
        except (ValueError, TypeError, OSError) as exc:
            st.error(str(exc))
    if not project:
        st.caption("Select a project to submit.")


def render_results(run_id: str, run_dir: Path, candidates: list[dict], parameters: dict, result: dict) -> None:
    task = parameters.get("task") or (result.get("metrics") or {}).get("task")
    st.subheader(inputs.TASKS.get(task, "RFdiffusion3 designs"))
    st.caption("Generated backbones · sequence design and refolding are still required. These structures have not passed designability filters.")
    if not candidates:
        st.info("Design structures will appear here when RFdiffusion3 finishes.")
        return
    st.dataframe(pd.DataFrame([{"Design": c.get("candidate_id"), "Input": (c.get("raw_metadata") or {}).get("specification_name"),
                                 "Designed chains": ",".join(c.get("binder_chains") or []),
                                 "Designed residues": (c.get("metrics") or {}).get("generated_residue_count"),
                                 "Stage": "Backbone generation"} for c in candidates]), hide_index=True, height=min(360, 35*(len(candidates)+1)+3))
    selected = st.selectbox("Design", range(len(candidates)), format_func=lambda i: candidates[i]["candidate_id"], key=f"rfd3-result-{run_id}")
    candidate = candidates[selected]
    path = Path(candidate.get("complex_pdb") or "")
    if path.is_file():
        molstar_custom_component([StructureVisualization(pdb=path.read_text(), color="molecule-type", representation_type="cartoon+ball-and-stick")], key=f"rfd3-result-view-{run_id}-{selected}", height=560, show_controls=True, show_structure_tools=False)
        st.download_button("Download generated structure", path.read_bytes(), file_name=path.name, key=f"rfd3-result-download-{run_id}")
    with st.expander("Design settings and native metadata"):
        render_result_details(st, candidate.get("raw_metadata") or {})
        render_result_details(st, candidate.get("metrics") or {})
    st.caption("Use this job as the source in ProteinMPNN / LigandMPNN to design sequences, then validate them with a cofolding engine.")
