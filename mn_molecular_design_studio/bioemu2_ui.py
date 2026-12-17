"""Studio input page for BioEmu-2 ensemble sampling."""
from __future__ import annotations

import hashlib
from pathlib import Path

import streamlit as st

from mn_molecular_design_studio.studio_layout import render_tool_header

from mn_molecular_design_studio.dataset_structure_input import select_dataset_files

from mn_molecular_design_studio.auth import user_input_root
from mn_molecular_design_studio.engine.workflow_engine.workflows.bioemu2 import BIOEMU2_MODES, validate_mode_inputs
from mn_molecular_design_studio.bioemu2_structures import LIGAND_CCD_HELP, parse_ligand_ccd_overrides


BIOEMU2_EXAMPLES = {
    "Ubiquitin": (
        "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",
    ),
    "Adenylate kinase + ATP + Mg": (
        "MRIILLGAPGAGKGTQAQFIMEKYGIPQISTGDMLRAAVKSGSELGKQAKDIMDAGKLVTDELVIALVKERIAQEDCRNGFLLDGFPRTIPQADAMKEAGINVDYVLEFDVPDELIVDRIVGRRVHAPSGRVYHVKFNPPKVEGKDDVTGEELTTRKDDQEETVRKRLVEYHQMTAPLIGYYSKEAEAGNTKYAKVDGTKPVAEVRADLEKILG",
    ),
    "SHP2 SH2 + peptides (contact)": (
        "GSHMTSRRWFHPNITGVEAENLLLTRGVDGSFLARPSKSNPGDFTLSVRRNGAVTHIKIQNTGDYYDLYGGEKFATLAELVQYYMEHHGQLKEKNGDVIELKYPLNCAD",
        "RVIYFVPLNR",
    ),
}


def _store_structures(uploads, owner_id: str) -> list[str]:
    if not uploads:
        raise ValueError("Select at least one starting complex structure.")
    if len(uploads) > 32:
        raise ValueError("Select at most 32 target–design structures in one BioEmu-2 batch.")
    total_bytes = 0
    stored: list[str] = []
    seen_names: set[str] = set()
    for upload in uploads:
        name = Path(upload.name).name
        suffix = Path(name).suffix.lower()
        if suffix not in {".pdb", ".ent", ".cif", ".mmcif"}:
            raise ValueError(f"Unsupported structure format for {name}. Choose PDB or mmCIF.")
        if name.casefold() in seen_names:
            raise ValueError("Selected structure filenames must be unique.")
        seen_names.add(name.casefold())
        content = upload.getvalue()
        total_bytes += len(content)
        if len(content) > 50_000_000:
            raise ValueError(f"{name} is larger than the 50 MB per-file limit.")
        if total_bytes > 100_000_000:
            raise ValueError("The total upload size cannot exceed 100 MB.")
        digest = hashlib.sha256(content).hexdigest()
        destination = user_input_root(owner_id) / "bioemu2" / digest[:16] / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        if not destination.exists():
            destination.write_bytes(content)
        stored.append(str(destination))
    return stored


def _parse_sequences(text: str) -> list[str]:
    lines = [line.strip() for line in str(text or "").splitlines() if line.strip()]
    if not any(line.startswith(">") for line in lines):
        return ["".join(line.split()).upper() for line in lines]
    sequences: list[str] = []
    current: list[str] = []
    for stripped in lines:
        if stripped.startswith(">"):
            if current:
                sequences.append("".join(current))
                current = []
            continue
        current.append("".join(stripped.split()).upper())
    if current:
        sequences.append("".join(current))
    return sequences


def render_pipeline_inputs(settings, *, connected, owner_id, key, project_id=""):
    values = dict(settings)
    mode = settings.get("mode", "propagate")
    if connected:
        mode = "propagate"
        st.caption("Propagate Structure uses the connected starting structures.")
    else:
        modes = list(BIOEMU2_MODES)
        mode = st.selectbox("BioEmu-2 mode", modes, index=modes.index(mode) if mode in modes else modes.index("propagate"),
                            format_func=lambda value: BIOEMU2_MODES[value][0], key=key + "-bioemu2-mode")
    values["mode"] = mode
    st.caption(BIOEMU2_MODES[mode][1])

    try:
        if mode == "propagate":
            values.pop("protein_sequences", None)
            if connected:
                for field in ("structure_paths", "source_run_dir", "candidates_jsonl"):
                    values.pop(field, None)
            else:
                uploads = select_dataset_files('Starting structures', formats=['pdb', 'ent', 'cif', 'mmcif'], multiple=True, key=key + '-bioemu2-structures')
                if uploads:
                    values["structure_paths"] = _store_structures(uploads, owner_id)
                    values.pop("source_run_dir", None)
                    values.pop("candidates_jsonl", None)
                elif paths := values.get("structure_paths"):
                    st.caption(", ".join(Path(path).name for path in paths))
                elif values.get("source_run_dir") and values.get("candidates_jsonl"):
                    st.caption("Using the saved starting structure collection.")
            aliases = st.text_input("Ligand CCD overrides", value=settings.get("ligand_ccd_overrides", ""),
                                    placeholder="LIG=T3", help=LIGAND_CCD_HELP, key=key + "-bioemu2-ligand-ccd").strip()
            parse_ligand_ccd_overrides(aliases, mode)
            if aliases:
                values["ligand_ccd_overrides"] = aliases
            else:
                values.pop("ligand_ccd_overrides", None)
        else:
            for field in ("structure_paths", "source_run_dir", "candidates_jsonl", "lag_time_ns", "ligand_ccd_overrides"):
                values.pop(field, None)
            from mn_molecular_design_studio.pipeline_saved_inputs import choose

            records = choose("protein", "Protein chain sequences", key=key+"-bioemu2-sequences",
                             project_id=project_id, multiple=True, help="The chains form one system.")
            if records:
                values["protein_sequences"] = [chain for row in records for chain in row["sequence"].split(":")]
            elif values.get("protein_sequences"):
                st.caption("Keeping the current protein chains.")
        has_structures = bool(connected or values.get("structure_paths")
                              or values.get("source_run_dir") and values.get("candidates_jsonl"))
        validate_mode_inputs(mode, has_structures=has_structures, protein_count=len(values.get("protein_sequences") or []))
    except (OSError, ValueError) as exc:
        st.info(str(exc))
        return values, False
    return values, True


def render_sampling_settings(initial, *, mode, cuda, key):
    """Render the sampler controls for a prepared input in either surface."""
    with st.container(border=True):
        st.subheader("Sampling")
        samples, lag, sampler_column = st.columns(3)
        values = {
            "num_samples": samples.number_input("Samples per complex", 1, 256, initial.get("num_samples", 8),
                                                key=key + "-num-samples"),
        }
        if mode == "propagate":
            # Saved graphs can use positive lags below the tile's original UI minimum.
            saved_lag = float(initial.get("lag_time_ns", 1.0))
            values["lag_time_ns"] = lag.number_input(
                "Time lag (ns)", min_value=min(0.001, saved_lag) if saved_lag > 0 else 0.001,
                max_value=1000.0, value=saved_lag, step=1.0, key=key + "-lag-time",
                help="Propagation samples endpoints at the selected time lag.",
            )
        samplers = ["edm"] if cuda and mode == "propagate" else ["edm", "edm_gd", "edm_fk", "edm_fkc"]
        initial_sampler = initial.get("sampler", "edm")
        values["sampler"] = sampler_column.selectbox(
            "Sampler", samplers, index=samplers.index(initial_sampler) if initial_sampler in samplers else 0,
            key=key + ("-cuda-sampler" if cuda else "-sampler"), help="EDM is the unsteered default sampler.",
        )
        with st.expander("Advanced settings"):
            batch, precision, steps = st.columns(3)
            values["seed"] = batch.number_input("Random seed", 0, 2_147_483_647, initial.get("seed", 0),
                                                 key=key + "-seed", help="Zero uses a generated seed recorded with the job.")
            if cuda:
                options = ["fast", "exact"]
                values["precision"] = precision.selectbox(
                    "CUDA precision", options, index=options.index(initial.get("precision", "fast")),
                    format_func={"fast": "Fast mixed precision", "exact": "Float32"}.get, key=key + "-cuda-precision",
                )
                values["use_cached_msa"] = precision.checkbox(
                    "Use cached sequence alignments", value=initial.get("use_cached_msa", True), key=key + "-cuda-use-msa",
                )
                values["num_steps"] = steps.number_input("Denoising steps", 2, 2000, initial.get("num_steps", 200),
                                                          key=key + "-cuda-num-steps")
            else:
                values["batch_size"] = batch.number_input(
                    "GPU batch size", 1, 256, initial.get("batch_size"), placeholder="Use sampler default",
                    key=key + "-batch-size",
                )
                options = ["bf16-mixed", "32-true"]
                values["precision"] = precision.selectbox(
                    "Trunk precision", options, index=options.index(initial.get("precision", "bf16-mixed")),
                    key=key + "-precision",
                )
                matmul = ["high", "highest", "medium"]
                values["matmul_precision"] = precision.selectbox(
                    "Denoiser matmul precision", matmul, index=matmul.index(initial.get("matmul_precision", "high")),
                    key=key + "-matmul-precision",
                )
                values["num_steps"] = steps.number_input(
                    "Denoising steps (optional)", 0, 2000, initial.get("num_steps") or 0, step=10,
                    key=key + "-num-steps", help="Zero uses the sampler's configured default.",
                ) or None
                profiles = {"high_quality": "High quality", "high_quality_per_residue": "High quality per residue",
                            "no_violations": "No violations", "no_filter": "No filter"}
                values["physicality_filter"] = steps.selectbox(
                    "Physicality report profile", list(profiles),
                    index=list(profiles).index(initial.get("physicality_filter", "high_quality")),
                    format_func=profiles.get, key=key + "-physicality",
                    help="Controls the per-frame report. Every sampled structure is retained.",
                )
                values["compile_denoiser"] = steps.checkbox(
                    "Compile denoiser", value=initial.get("compile_denoiser", False), key=key + "-compile",
                    help="Compilation can add startup time.",
                )
    return values


def _new_component_id() -> int:
    component_id = int(st.session_state.get("bioemu2-next-component-id", 1))
    st.session_state["bioemu2-next-component-id"] = component_id + 1
    return component_id


def _component_key(component_id: int, field: str) -> str:
    return f"bioemu2-component-{component_id}-{field}"


def _replace_sequence_components(sequences: list[str]) -> None:
    for component_id in st.session_state.get("bioemu2-component-ids", []):
        st.session_state.pop(_component_key(component_id, "sequence"), None)
        st.session_state.pop(_component_key(component_id, "copies"), None)
    component_ids = []
    for sequence in sequences:
        component_id = _new_component_id()
        component_ids.append(component_id)
        st.session_state[_component_key(component_id, "sequence")] = sequence
        st.session_state[_component_key(component_id, "copies")] = 1
    st.session_state["bioemu2-component-ids"] = component_ids


def _load_sequence_example(name: str) -> None:
    st.session_state["bioemu2-task-mode-v2"] = "Equilibrium Sampling"
    _replace_sequence_components(list(BIOEMU2_EXAMPLES[name]))


def _add_sequence_component() -> None:
    component_id = _new_component_id()
    st.session_state["bioemu2-component-ids"] = [
        *st.session_state.get("bioemu2-component-ids", []), component_id
    ]
    st.session_state[_component_key(component_id, "sequence")] = ""
    st.session_state[_component_key(component_id, "copies")] = 1


def _duplicate_sequence_component(component_id: int) -> None:
    current_ids = list(st.session_state.get("bioemu2-component-ids", []))
    new_id = _new_component_id()
    st.session_state["bioemu2-component-ids"] = [*current_ids, new_id]
    st.session_state[_component_key(new_id, "sequence")] = st.session_state.get(
        _component_key(component_id, "sequence"), ""
    )
    st.session_state[_component_key(new_id, "copies")] = 1


def _remove_sequence_component(component_id: int) -> None:
    st.session_state["bioemu2-component-ids"] = [
        value for value in st.session_state.get("bioemu2-component-ids", [])
        if value != component_id
    ]


def render_setup(schema: dict, *, owner_id: str, user: dict, project_selector, submit, source_job_options) -> None:
    cuda = schema["workflow"] == "simulation.bioemu2_cuda"
    title = "BioEmu-2 (CUDA)" if cuda else "BioEmu-2"
    default_job_name = "bioemu2-cuda-sampling" if cuda else "bioemu2-sampling"
    if st.button("← Back to All tools", key="back-to-bioemu2-tools"):
        st.session_state["page"] = "All tools"
        st.session_state.pop("selected_workflow", None)
        st.session_state.pop("selected_workflow_group", None)
        st.rerun()

    render_tool_header(
        title, "Predict structures, sample ensembles, and propagate complexes in time.",
        metadata="Conformational sampling · colabfold-cuda 1063c96" if cuda else "Conformational sampling · BioEmu-2 0.1.0rc0",
        links=(("Source code", "https://github.com/sokrypton/colabfold-cuda" if cuda else "https://github.com/microsoft/bioemu2/"),
               ("Model card", "https://github.com/microsoft/bioemu2/blob/main/MODEL_CARD.md")),
    )
    action_cols = st.columns([1, 1, 1, .8])
    with action_cols[0]:
        with st.popover("▤ Show Outputs"):
            st.markdown("**Propagation**")
            st.write("Produces sampled endpoints and a topology for each starting complex." if cuda else
                     "Produces sampled trajectory frames, a topology structure, and a physicality summary for each starting complex.")
            st.markdown("**Sequence modes**")
            st.write("Produce predicted or sampled structures and a run summary. Full files remain available from the job results page.")
    with action_cols[1]:
        with st.popover("⚙ Show Settings"):
            st.write("Choose the sample count and sampler below. Advanced controls include precision, seed, denoising steps, and reuse of cached sequence alignments." if cuda else
                     "Choose the sample count and sampler below. Advanced controls include GPU batch size, precision, seed, denoising steps, and physicality profile.")
    with action_cols[2]:
        with st.popover("↗ API Docs"):
            st.markdown("[BioEmu-2 GitHub](https://github.com/microsoft/bioemu2/) · [Model card](https://github.com/microsoft/bioemu2/blob/main/MODEL_CARD.md)")
    with action_cols[3]:
        with st.popover("⌄ Details"):
            st.write(
                "Propagate starting proteins and CCD-defined protein–ligand complexes. Equilibrium Sampling and Structure Prediction take protein chain sequences."
            )
    st.divider()
    name_col, project_col = st.columns([1.2, 1.2])
    with name_col:
        job_name = st.text_input("Job Name", value=default_job_name,
                                 key="bioemu2-cuda-job-name" if cuda else "bioemu2-job-name").strip()
    with project_col:
        project_id = project_selector("bioemu2-project")
    st.caption("Keep related design, prediction, and analysis jobs in the same project to see their inputs and results together.")

    mode_labels = {label: mode for mode, (label, _) in BIOEMU2_MODES.items()}
    mode_label = st.pills(
        "",
        list(mode_labels),
        selection_mode="single",
        default="Propagate Structure",
        key="bioemu2-task-mode-v2",
        help="Select starting proteins or protein–ligand complexes for propagation. Enter protein chain sequences for equilibrium sampling or structure prediction.",
        label_visibility="collapsed",
    ) or "Propagate Structure"
    mode = mode_labels[mode_label]
    st.caption(BIOEMU2_MODES[mode][1])
    st.markdown("**Protein sequence examples**")
    example_columns = st.columns(len(BIOEMU2_EXAMPLES))
    for column, example_name in zip(example_columns, BIOEMU2_EXAMPLES):
        with column:
            st.button(
                example_name,
                use_container_width=True,
                key=f"bioemu2-example-{example_name}",
                on_click=_load_sequence_example,
                args=(example_name,),
            )
    uploads = []
    sequences: list[str] = []
    selected_paths: list[str] = []
    source_run_reference = None
    selected_database_ids: list[str] = []
    database = None
    database_structures: dict[str, dict] = {}
    ligand_ccd_overrides = ""
    if mode == "propagate":
        source = st.pills(
            "Starting structures",
            ["Project designs", "Molecular database", "Saved structures"],
            selection_mode="single",
            default="Project designs",
            key="bioemu2-starting-structure-source",
        ) or "Project designs"
        with st.container(border=True):
            st.subheader("Starting proteins and complexes")
            if source == "Saved structures":
                uploads = select_dataset_files(
                    "Starting complexes", multiple=True, project_id=project_id,
                    key="bioemu2-starting-structures",
                    help="Select one starting structure per file. Each structure is sampled independently within this job.",
                )
                has_structures = bool(uploads)
                if uploads:
                    st.caption(f"{len(uploads)} starting complex(es)")
            elif source == "Molecular database":
                try:
                    from mn_molecular_design_studio.molecular_database import MolecularDatabase

                    database = MolecularDatabase()
                    groups = database.groups(user, scope="all", collection="library", hide_smoke_test=True)
                    groups = [group for group in groups if int(group.get("molecule_count") or 0) > 0]
                except (OSError, ValueError, PermissionError) as exc:
                    groups = []
                    st.warning(f"Could not load molecular database structures: {exc}")
                if not groups:
                    st.info("No accessible molecular database groups are available. Structures saved in the Database library will appear here after synchronization.")
                    has_structures = False
                else:
                    selected_group = st.selectbox(
                        "Database group",
                        groups,
                        format_func=lambda group: f"{group['name']} · {group['molecule_count']} molecules",
                        key="bioemu2-database-group",
                    )
                    try:
                        records = database.list_molecules(
                            user,
                            group_id=selected_group["id"],
                            scope="all",
                            collection="library",
                            sort="name",
                            descending=False,
                            limit=100_000,
                        )["items"]
                    except (OSError, ValueError, PermissionError) as exc:
                        records = []
                        st.warning(f"Could not read this database group: {exc}")
                    for record in records:
                        for structure in record.get("structures") or []:
                            if structure.get("group_id") != selected_group["id"]:
                                continue
                            if str(structure.get("format") or "").lower() not in {"pdb", "ent", "cif", "mmcif"}:
                                continue
                            structure_id = str(structure.get("id") or "")
                            if not structure_id:
                                continue
                            database_structures[structure_id] = {
                                "record": record,
                                "structure": structure,
                            }
                    if not database_structures:
                        st.info("This database group has no saved PDB or mmCIF structures.")
                        has_structures = False
                    else:
                        selected_database_ids = st.multiselect(
                            "Structures to propagate",
                            list(database_structures),
                            format_func=lambda structure_id: (
                                f"{database_structures[structure_id]['record']['name']} · "
                                f"{database_structures[structure_id]['structure']['label']}"
                            ),
                            key="bioemu2-database-structures",
                            help="Select saved proteins or protein–ligand complexes from the Database.",
                        )
                        has_structures = bool(selected_database_ids)
                        if len(selected_database_ids) > 32:
                            st.error("Select at most 32 starting structures per BioEmu-2 batch.")
                            has_structures = False
                        elif has_structures:
                            st.caption(f"{len(selected_database_ids)} database structure(s) selected")
            else:
                try:
                    sources = source_job_options(project_id) if project_id else []
                except (OSError, ValueError) as exc:
                    sources = []
                    st.warning(f"Could not load completed project structures: {exc}")
                if not sources:
                    st.info("No completed project results with saved complex structures are available.")
                    has_structures = False
                else:
                    by_reference = {row["reference"]: row for row in sources}
                    source_run_reference = st.selectbox("Run results", list(by_reference), format_func=lambda value: by_reference[value]["label"], key="bioemu2-source-run-" + project_id)
                    has_structures = True
                    st.caption("Propagate all complexes in this Run output. Source collections are processed on their owning workstations.")
            st.caption(
                "Project designs lists complete run outputs in the selected project. "
                "Each structure produces an XTC ensemble, topology mmCIF, and physicality report."
            )
    else:
        with st.container(border=True):
            st.subheader("Protein chain sequences")
            st.caption("Provide one protein chain per entry. Multiple sequences are treated as chains in the same system.")
            if "bioemu2-component-ids" not in st.session_state:
                _replace_sequence_components([""])
            component_ids = list(st.session_state.setdefault("bioemu2-component-ids", []))
            sequences = []
            for component_index, component_id in enumerate(component_ids):
                sequence_key = _component_key(component_id, "sequence")
                copies_key = _component_key(component_id, "copies")
                st.session_state.setdefault(sequence_key, "")
                st.session_state.setdefault(copies_key, 1)
                with st.container(border=True):
                    heading, copy_col, duplicate_col, remove_col = st.columns([1.4, 1, .8, .7])
                    with heading:
                        st.markdown("**Protein**")
                        st.caption(f"Chain {chr(65 + component_index) if component_index < 26 else component_index + 1}")
                    with copy_col:
                        copies = st.number_input(
                            "Copies", min_value=1, max_value=26, step=1,
                            key=copies_key, label_visibility="visible",
                        )
                    with duplicate_col:
                        st.markdown("<div style='height:1.72rem'></div>", unsafe_allow_html=True)
                        st.button(
                            "Duplicate", key=f"bioemu2-duplicate-{component_id}",
                            on_click=_duplicate_sequence_component, args=(component_id,),
                            use_container_width=True,
                        )
                    with remove_col:
                        st.markdown("<div style='height:1.72rem'></div>", unsafe_allow_html=True)
                        st.button(
                            "Remove", key=f"bioemu2-remove-{component_id}",
                            on_click=_remove_sequence_component, args=(component_id,),
                            use_container_width=True,
                        )
                    sequence = st.text_area(
                        "Protein sequence", height=105, key=sequence_key,
                        placeholder="Paste an amino-acid sequence",
                    )
                    clean_sequence = "".join(sequence.split()).upper()
                    if clean_sequence:
                        st.caption(f"{len(clean_sequence)} residues")
                        sequences.extend([clean_sequence] * int(copies))
            action_cols = st.columns([1.2, 1.2, 1.1, 1.1])
            with action_cols[0]:
                st.button("＋ Add component", key="bioemu2-add-component", on_click=_add_sequence_component, use_container_width=True)
            with action_cols[1]:
                with st.popover("Import FASTA", use_container_width=True):
                    fasta_file = st.file_uploader(
                        "FASTA file", type=["fasta", "fa", "faa", "txt"],
                        key="bioemu2-fasta-upload",
                        help="Upload one or more protein sequences. FASTA headers split chains.",
                    )
                    if fasta_file and st.button("Load sequences", key="bioemu2-load-fasta", use_container_width=True):
                        try:
                            fasta_text = fasta_file.getvalue().decode("utf-8")
                            _replace_sequence_components(_parse_sequences(fasta_text))
                            st.rerun()
                        except UnicodeDecodeError:
                            st.error("The FASTA file must be UTF-8 text.")
            with action_cols[2]:
                st.button("Clear all", key="bioemu2-clear-components", on_click=_replace_sequence_components, args=([],), use_container_width=True)
            if sequences:
                st.caption(f"{len(sequences)} chain(s) · {sum(map(len, sequences)):,} total residues")
                if len(sequences) > 26:
                    st.error("BioEmu-2 accepts at most 26 protein chains per system.")
            else:
                st.caption("No protein chains added yet.")
            if mode == "sample-equilibrium":
                st.info("BioEmu-2 samples the equilibrium ensemble for the supplied sequence-defined protein system.")
            else:
                st.info("BioEmu-2 predicts a folded structure for the supplied sequence-defined protein system.")

    if mode == "propagate":
        ligand_ccd_overrides = st.text_input("Ligand CCD overrides", placeholder="LIG=T3", help=LIGAND_CCD_HELP,
                                             key=f"{default_job_name}-ligand-ccd").strip()
    valid_ligand_input = True
    try:
        parse_ligand_ccd_overrides(ligand_ccd_overrides, mode)
    except ValueError as exc:
        st.error(str(exc))
        valid_ligand_input = False

    sampling = render_sampling_settings({"batch_size": 8}, mode=mode, cuda=cuda, key="bioemu2")

    prioritize = st.checkbox("Prioritize in scheduler queue", key="bioemu2-prioritize", help="The scheduler places this GPU job on an available workstation/GPU.")
    has_input = (has_structures if mode == "propagate" else bool(sequences)) and valid_ligand_input
    with st.container(border=True):
        st.subheader("Estimated Runtime")
        st.caption("Runtime depends on the assigned workstation and GPU, input length, sample count, and current queue. Follow queued and running status in My Results.")
    run_columns = st.columns([1, 1, 1])
    with run_columns[1]:
        run = st.button("Submit", type="primary", disabled=not project_id or not has_input, key="bioemu2-run")
    if not project_id:
        st.markdown('<div style="text-align:center;color:#748087;font-size:.82rem;font-style:italic">Select a project to submit.</div>', unsafe_allow_html=True)
    elif not has_input and valid_ligand_input:
        missing_text = "Select at least one starting structure." if mode == "propagate" else "Enter at least one protein sequence."
        st.markdown(f'<div style="text-align:center;color:#748087;font-size:.82rem;font-style:italic">{missing_text}</div>', unsafe_allow_html=True)
    if run:
        try:
            structure_paths = (
                _store_structures(uploads, owner_id) if uploads
                else [str(database.structure_file(user, structure_id, materialize=True)) for structure_id in selected_database_ids] if selected_database_ids and database
                else selected_paths if mode == "propagate"
                else []
            )
            parameters = {
                "mode": mode,
                "structure_paths": structure_paths,
                "protein_sequences": sequences,
                "lag_time_ns": 1.0,
                **sampling,
                "job_name": job_name or default_job_name,
                "gpu_device": "auto" if cuda else "all",
            }
            if ligand_ccd_overrides:
                parameters["ligand_ccd_overrides"] = ligand_ccd_overrides
            if source_run_reference:
                parameters["source_job"] = source_run_reference
                parameters.pop("structure_paths", None)
            submit(
                schema,
                schema["workflow"],
                parameters,
                project_id,
                {"prioritize": prioritize},
                title,
            )
        except (OSError, ValueError, TypeError) as exc:
            st.error(f"Could not queue {title}: {exc}")
