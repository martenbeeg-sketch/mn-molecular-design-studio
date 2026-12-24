"""Canvas adapters for standalone tool workflows with typed inputs and results."""
from __future__ import annotations

from mn_molecular_design_studio.md_repetition import OPENMM_MD_WORKFLOWS, OMM_CUDA_WORKFLOW

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from urllib.parse import urlsplit

from mn_molecular_design_studio.bioemu2_results import BIOEMU2_WORKFLOWS
from mn_molecular_design_studio.md_amber_system import (
    AMBERTOOLS_BACKEND, ORIGINAL_INPUTS, PREPARATION_SETTINGS,
)


@dataclass(frozen=True)
class TileWorkflow:
    label: str
    workflow: str
    category: str
    output: str = "tool_result"
    inputs: tuple[tuple[str, str], ...] = ()
    cpu: bool = False
    design_modes: tuple[str, ...] = ()


TARGET = (("target", "target"),)
CANDIDATES = (("candidates", "candidates"),)
COMPOUNDS = (("compounds", "compound_set"),)
REFERENCE_LIGAND = (("reference_ligand", "ligand_sdf"),)
LIGAND = (("ligand", "ligand_sdf"),)
STRUCTURES = (("structures", "structure_set"),)
MD_INPUTS = (("complex", "prepared_complex"),) + LIGAND
AMBER_SYSTEM = (("amber_system", "prepared_amber_system"),)
LIGAND_DESIGN_MODES = {
    "pocket": "Target or pocket-guided generation",
    "reference_ligand": "Reference ligand-guided generation",
    "pharmacophore": "Pharmacophore-guided generation",
    "admet": "ADMET-guided optimization",
}
TILES = {
    **{
        "tile_docking_" + engine: TileWorkflow(label, "ligand.docking." + engine, "Docking",
            "docking_result", TARGET + COMPOUNDS + (REFERENCE_LIGAND if engine == "rosetta_ligand" else ()),
            cpu=engine in {"vina", "rosetta_ligand"})
        for engine, label in (
            ("vina", "AutoDock Vina"), ("autodock_gpu", "AutoDock-GPU"), ("gnina", "GNINA"),
            ("rosetta_ligand", "RosettaLigand"), ("unidock_pro", "Uni-Dock Pro"),
        )
    },
    **{
        "tile_generation_" + engine: TileWorkflow(label, "ligand.generation." + engine,
            "Ligand generation", "compound_set", TARGET + (REFERENCE_LIGAND if engine in {"lddm", "flowr_root", "omtra", "paopt"} else ()),
            design_modes=modes)
        for engine, label, modes in (
            ("conditar", "conDitar", ("pocket",)), ("drugrpg", "DrugRPG", ("pocket",)),
            ("flowr_root", "FLOWR.root", ("reference_ligand",)), ("lddm", "LDDM", ("reference_ligand",)),
            ("omtra", "OMTRA", ("pocket", "reference_ligand", "pharmacophore")), ("paopt", "paOPT", ("admet",)),
            ("pfm", "PFM", ("pocket",)), ("pgmg", "PGMG", ("pharmacophore",)),
            ("pocketflow", "PocketFlow", ("pocket",)), ("pocketxmol", "PocketXMol", ("pocket",)),
        )
    },
    **{
        "tile_detection_" + tool: TileWorkflow(label, "detection." + tool, "Analysis",
            "analysis", TARGET, cpu=tool in {"masif_seed", "scannet"})
        for tool, label in (
            ("masif_seed", "MaSIF-seed"), ("pesto", "PeSTo"), ("scannet", "ScanNet"), ("surf2spot", "Surf2Spot"),
        )
    },
    **{
        "tile_design_" + tool: TileWorkflow(label, "design." + tool, "Antibody and peptide design", "candidates", TARGET)
        for tool, label in (
            ("rfantibody", "RFantibody"), ("rfantibody_mimosa", "MIMOSA · RFantibody"),
            ("boltzgen_mimosa", "MIMOSA · BoltzGen"), ("rfpeptides", "RFpeptides"),
        )
    },
    "tile_design_bindcraft": TileWorkflow("BindCraft · Classic", "design.bindcraft", "Design pipeline", "candidates", TARGET),
    "tile_design_freebindcraft": TileWorkflow("FreeBindCraft", "design.freebindcraft", "Design pipeline", "candidates", TARGET),
    "tile_design_rfd3_tasks": TileWorkflow("RFdiffusion3 · Ligand, enzyme and nucleic acid", "design.rfdiffusion3",
                                          "Design engine", "candidates", TARGET),
    "tile_design_boltzgen_tasks": TileWorkflow("BoltzGen · Ligand and redesign", "design.boltzgen",
                                              "Design pipeline", "candidates", TARGET),
    "tile_hybrid_pose_assessment": TileWorkflow("Uni-Dock Pro Hybrid and pose assessment",
        "ligand.docking.unidock_pro_assessment", "Docking", "candidates", TARGET + COMPOUNDS + REFERENCE_LIGAND),
    "tile_pose_redocking": TileWorkflow("Dock or cofold and assess poses",
        "ligand.docking.redock_assess", "Docking", "candidates", TARGET + COMPOUNDS + REFERENCE_LIGAND),
    "tile_affinity_nesso": TileWorkflow("Nesso-1", "ligand.affinity.nesso", "Docking", inputs=(*TARGET, *COMPOUNDS)),
    "tile_prepare_library": TileWorkflow("Prepare library", "library.prepare", "Ligand library",
                                        "fingerprint_manifest", cpu=True),
    "tile_library_centroids": TileWorkflow("Create centroids", "library.centroids", "Ligand library",
                                          "centroid_manifest", (("features", "fingerprint_manifest"),), cpu=True),
    "tile_complex_prepare": TileWorkflow("Complex Preparation", "ligand.complex.prepare", "Structure preparation",
                                         "prepared_complex", TARGET, cpu=True),
    "tile_md_amber_prepare": TileWorkflow("Prepare Amber system", "ligand.md.prepare_amber", "Structure preparation",
                                          "prepared_amber_system", MD_INPUTS, cpu=True),
    "tile_md_openmm": TileWorkflow("OpenMM", "ligand.md.openmm", "Molecular dynamics", "md_trajectory",
                                   MD_INPUTS + AMBER_SYSTEM),
    "tile_md_openmm_omm_cuda": TileWorkflow("OpenMM (OMM CUDA)", OMM_CUDA_WORKFLOW, "Molecular dynamics",
                                            "md_trajectory", MD_INPUTS + AMBER_SYSTEM),
    "tile_md_gromacs": TileWorkflow("GROMACS", "ligand.md.gromacs", "Molecular dynamics", "md_trajectory",
                                    MD_INPUTS + AMBER_SYSTEM),
    "tile_opengbsa": TileWorkflow("OpenGBSA", "ligand.md.opengbsa", "Analysis", "md_analysis",
                                 (("trajectory", "md_trajectory"),)),
    "tile_tmol": TileWorkflow("TMol", "structure.tmol", "Structure preparation", "candidates", CANDIDATES + LIGAND + STRUCTURES),
    "tile_bioemu2": TileWorkflow("BioEmu-2", "simulation.bioemu2", "Conformational sampling", inputs=CANDIDATES + STRUCTURES),
    "tile_bioemu2_cuda": TileWorkflow("BioEmu-2 (CUDA)", "simulation.bioemu2_cuda", "Conformational sampling", inputs=CANDIDATES + STRUCTURES),
    "tile_af3_jax": TileWorkflow("ColabFold 2.0 preview", "refolding.af3_jax_cofolding", "Structure prediction",
                                 "prediction", TARGET),
    "tile_binderscope": TileWorkflow("BinderScope", "analysis.binderscope", "Analysis", inputs=TARGET, cpu=True),
    "tile_validation_acceptance": TileWorkflow("Validation & Acceptance", "analysis.validation_acceptance",
                                               "Analysis", "candidates", CANDIDATES, cpu=True),
}
WORKFLOWS = {tile.workflow: tile for tile in TILES.values()}
ARTIFACT_OUTPUTS = {
    "compound_set": "generated_compound_set",
    "fingerprint_manifest": "feature_manifest",
    "centroid_manifest": "centroid_manifest",
    "prepared_complex": "prepared_complex",
    "prepared_amber_system": "prepared_amber_system",
    "md_analysis": "md_analysis_summary",
}
PORT_LABELS = {
    "target": "Target structure", "candidates": "Candidate collection", "compound_set": "Compound set",
    "structure_set": "Structure collection",
    "fingerprint_manifest": "Fingerprint manifest", "centroid_manifest": "Centroid manifest",
    "prepared_complex": "Prepared complex", "md_trajectory": "Trajectory + topology", "tool_result": "Saved Results",
    "md_analysis": "MD analysis summary",
    "prepared_amber_system": "Prepared Amber system",
    "analysis": "Analysis results", "prediction": "Predicted structures", "docking_result": "Docking results",
    "ligand_sdf": "Reference ligand (SDF)",
}
ARTIFACT_INPUT_FIELDS = {"compounds": "compound_set_file", "features": "feature_manifest",
                         "complex": "complex_pdb", "reference_ligand": "reference_ligand_sdf",
                         "ligand": "ligand_sdf", "amber_system": "prepared_amber_system_file"}
OPENMM_AMBER_FIELDS = {*ORIGINAL_INPUTS, *PREPARATION_SETTINGS, "prepared_amber_system_file", "mmgbsa_backend"}


@lru_cache(maxsize=None)
def parameter_descriptors(workflow: str) -> tuple[dict, ...]:
    from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import workflow_catalog

    return tuple(workflow_catalog(workflow_id=workflow)[0]["parameters"])


@lru_cache(maxsize=None)
def parameters_for(workflow: str) -> tuple[tuple[str, bool], ...]:
    return tuple((p["name"], p["required"]) for p in parameter_descriptors(workflow))


def connected_parameter_names(tile: TileWorkflow, port: str) -> set[str]:
    """Fields supplied by a connection without a manual override."""
    if port == "target":
        if tile.workflow == "ligand.complex.prepare":
            return {"source_pdb"}
        if tile.workflow == "refolding.af3_jax_cofolding":
            return {"structure_templates"}
    if port == "structures" or tile.workflow == "structure.tmol" and port == "ligand":
        return {"structure_paths"}
    if tile.workflow in OPENMM_MD_WORKFLOWS and port == "amber_system":
        return OPENMM_AMBER_FIELDS.copy()
    names = {
        "target": {"target_pdb", "target_structure", "target_chains", "chain_ids"},
        "candidates": {"source_run_dir", "candidates_jsonl"},
        "features": {"feature_manifest", "library_id"},
        "trajectory": {"source_run_dir", "topology_path", "trajectory_path", "source_segments", "expected_source_sha256"},
    }.get(port, {ARTIFACT_INPUT_FIELDS.get(port)})
    return names.intersection(dict(parameters_for(tile.workflow)))


def ligand_mode_fields(tile: TileWorkflow, mode: str) -> tuple[str, ...]:
    if not mode:
        return ()
    if mode not in tile.design_modes:
        raise ValueError(f"Choose a supported small-molecule design mode for {tile.label}.")
    if mode == "pharmacophore":
        return ("pharmacophore_posp" if tile.workflow == "ligand.generation.pgmg" else "pharmacophore_json",)
    if mode == "admet":
        return ("reference_ligand_sdf", "engine_settings")
    if mode == "reference_ligand":
        return ("reference_ligand_sdf",)
    return ()


def validate_parameters(tile: TileWorkflow, settings: dict, connected_ports: set[str], *, runnable: bool,
                        design_mode: str = "", amber_preparation: dict | None = None, pose_input=False) -> None:
    parameters = dict(parameters_for(tile.workflow))
    unknown = set(settings) - parameters.keys()
    if unknown:
        raise ValueError(f"{tile.label} has no settings named {', '.join(sorted(unknown))}.")
    supplied = {
        name for name, value in settings.items()
        if value is not None and (not isinstance(value, str) or value.strip())
    }
    for port in connected_ports:
        supplied.update(connected_parameter_names(tile, port))
    if "target" in connected_ports:
        supplied.add("chain_id")
    if pose_input:
        supplied.update(("ligand_sdf", "ligand_key"))
    mode_fields = ligand_mode_fields(tile, design_mode)
    missing = [name for name, required in parameters.items() if (required or name in mode_fields) and name not in supplied]
    if runnable and missing:
        if tile.workflow == "library.prepare":
            raise ValueError("Choose compound files, name the library and select a new output folder.")
        if tile.workflow == "library.centroids" and "features" in connected_ports and missing == ["output_directory"]:
            raise ValueError("Choose an output folder for the centroids. Fingerprints come from the connected library.")
        if tile.workflow == "ligand.docking.redock_assess" and set(missing) <= {
            "target_numbering_file", "pharmacophore_query", "center_x", "center_y", "center_z",
        }:
            choices = []
            if "target_numbering_file" in missing:
                choices.append("the receptor numbering file")
            if "pharmacophore_query" in missing:
                choices.append("the Pharmit query")
            if any(name.startswith("center_") for name in missing):
                choices.append("the docking box center")
            raise ValueError("Set " + ", ".join(choices) + ".")
        if tile.workflow == "ligand.complex.prepare":
            raise ValueError("Choose a source PDB from Datasets or connect a PDB to Complex Preparation.")
        if set(missing) <= {"center_x", "center_y", "center_z"}:
            raise ValueError(f"Set the docking box center for {tile.label}.")
        if missing == ["ligand_key"] and tile.workflow == "ligand.md.gromacs":
            raise ValueError("Choose the ligand in the prepared complex for GROMACS.")
        raise ValueError(f"{tile.label} needs {', '.join(missing)}.")
    if runnable and tile.workflow in {"ligand.docking.redock_assess", "ligand.docking.unidock_pro_assessment"}:
        from mn_molecular_design_studio.engine.workflow_engine.workflows.ligand_tools import validate_ligand_tool_request

        # The actual SDF arrives from the connected input at execution.
        preview = {**settings, "reference_ligand_sdf": "connected"} if "reference_ligand" in connected_ports else settings
        validate_ligand_tool_request(tile.workflow, preview, require_files=False)
    if runnable and tile.workflow in {
        "ligand.complex.prepare", *OPENMM_MD_WORKFLOWS, "ligand.md.gromacs", "ligand.md.prepare_amber",
    }:
        from mn_molecular_design_studio.engine.workflow_engine.workflows.ligand_tools import validate_ligand_tool_request

        if tile.workflow in OPENMM_MD_WORKFLOWS and "amber_system" in connected_ports:
            preparation = amber_preparation or {}
            settings = {
                **{name: value for name, value in settings.items() if name not in OPENMM_AMBER_FIELDS},
                **{p["name"]: preparation.get(p["name"], p["default"])
                   for p in parameter_descriptors("ligand.md.prepare_amber")
                   if p["name"] in PREPARATION_SETTINGS and not p["required"]},
                "mmgbsa_backend": AMBERTOOLS_BACKEND,
            }
        validate_ligand_tool_request(tile.workflow, settings, require_files=False)
    if runnable and tile.workflow == "structure.tmol":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.tmol import validate_inputs

        connected_inputs = connected_ports & {"candidates", "ligand", "structures"}
        if len(connected_inputs) > 1:
            raise ValueError("Connect a structure collection or one standalone ligand SDF.")
        validate_inputs(settings, connected=bool(connected_inputs))
    if runnable and tile.workflow == "ligand.md.opengbsa":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.opengbsa import validate_options

        validate_options(settings)
    if runnable and tile.workflow == "refolding.af3_jax_cofolding" and "target" in connected_ports:
        sequences = settings.get("protein_sequences")
        if not isinstance(sequences, str) or not sequences.strip():
            raise ValueError("Enter protein sequences in ColabFold to use the connected template.")
    if runnable and tile.workflow in BIOEMU2_WORKFLOWS:
        from mn_molecular_design_studio.engine.workflow_engine.workflows.bioemu2 import validate_mode_inputs
        from mn_molecular_design_studio.bioemu2_structures import parse_ligand_ccd_overrides

        structures = bool(settings.get("structure_paths"))
        source_dir = bool(settings.get("source_run_dir"))
        manifest = bool(settings.get("candidates_jsonl"))
        candidates_connected = "candidates" in connected_ports
        structures_connected = "structures" in connected_ports
        if (source_dir != manifest or candidates_connected and (source_dir or structures or structures_connected)
                or source_dir and (structures or structures_connected)):
            raise ValueError("Choose uploaded starting structures or one complete candidate collection.")
        sequences = settings.get("protein_sequences") or []
        if not isinstance(sequences, list):
            raise ValueError("Enter a list of protein chain sequences for BioEmu-2.")
        validate_mode_inputs(settings.get("mode", "propagate"),
                             has_structures=structures or structures_connected or candidates_connected or source_dir,
                             protein_count=sum(bool(str(sequence).strip()) for sequence in sequences))
        parse_ligand_ccd_overrides(settings.get("ligand_ccd_overrides", ""), settings.get("mode", "propagate"))
        if tile.workflow == "simulation.bioemu2_cuda":
            from mn_molecular_design_studio.engine.workflow_engine.workflows.bioemu2_cuda import validate_sampling

            validate_sampling(settings.get("mode", "propagate"), settings.get("sampler", "edm"), settings.get("num_steps", 200))
    if runnable and tile.workflow == "analysis.binderscope":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.binderscope import validate_request

        if not settings.get("native_run_dirs"):
            raise ValueError("Select native BindCraft campaigns and their input target for this canvas step. "
                             "Analyze saved database designs from Data Browser.")
        validate_request(settings, require_files=False, target_connected="target" in connected_ports)


def _colabfold_connected_templates(target, protein_sequences):
    from mn_molecular_design_studio.engine.workflow_engine.workflows.af3_jax_cofolding import parse_molecule_fields
    from mn_molecular_design_studio.structure_templates import connected_reference_templates

    if not isinstance(protein_sequences, str) or not protein_sequences.strip():
        raise ValueError("Enter protein sequences in ColabFold to use the connected template.")
    proteins, *_ = parse_molecule_fields(protein_sequences or "", "", "", "", "")
    references = connected_reference_templates(target)
    if len(references) > min(len(proteins), 16):
        raise ValueError("Select at most one template chain per input protein sequence and at most 16 template chains.")
    return [{**reference, "template_chain_id": chain, "query_chain_id": protein["id"]}
            for (chain, (_, reference)), protein in zip(references.items(), proteins)]


def workflow_request(tile: TileWorkflow, settings: dict, inputs: dict, name: str, *, design_mode: str = "") -> dict:
    parameters = dict(settings)
    accepted = dict(parameters_for(tile.workflow))
    inherit_amber = tile.workflow in OPENMM_MD_WORKFLOWS and "amber_system" in inputs
    for handle, source in inputs.items():
        if inherit_amber and handle in {"complex", "ligand"}:
            continue
        if not source or not isinstance(source, dict):
            raise ValueError(f"{tile.label} received an empty input on {handle}.")
        if handle == "target":
            target = source.get("target") or {}
            if tile.workflow == "ligand.complex.prepare":
                path = target.get("target_pdb") or (source.get("tile_artifact") or {}).get("path")
                if not path or Path(path).suffix.lower() not in {".pdb", ".ent"}:
                    raise ValueError("Connect a source structure in PDB or ENT format to Complex Preparation.")
                parameters["source_pdb"] = path
                continue
            if not target.get("target_pdb"):
                raise ValueError(f"{tile.label} requires a saved target structure.")
            if tile.workflow == "refolding.af3_jax_cofolding":
                parameters["structure_templates"] = _colabfold_connected_templates(target, parameters.get("protein_sequences"))
                continue
            structure_parameter = "target_structure" if "target_structure" in accepted else "target_pdb"
            parameters[structure_parameter] = target["target_pdb"]
            chains = target.get("target_chains") or []
            local_nucleic_acid_chains = tile.workflow == "design.rfdiffusion3" and parameters.get("task") == "nucleic_acid_binder"
            for key in ("target_chains", "chain_ids"):
                if key == "target_chains" and local_nucleic_acid_chains and key in parameters:
                    continue
                if key in accepted and chains and (key != "chain_ids" or not parameters.get(key)):
                    parameters[key] = chains
            if tile.workflow == "detection.masif_seed" and chains:
                parameters["chain_id"] = parameters.get("chain_id") or chains[0]
            elif "chain_id" in accepted and "chain_id" not in parameters and len(chains) == 1:
                parameters["chain_id"] = chains[0]
            if tile.workflow.endswith("_mimosa") and not parameters.get("mimosa_target_chain") and len(chains) == 1:
                parameters["mimosa_target_chain"] = chains[0]
            if tile.workflow == "design.boltzgen" and parameters.get("task") == "redesign":
                local_residues = parameters.pop("hotspots", target.get("hotspots") or parameters.get("redesign_residues", ""))
                if not local_residues:
                    raise ValueError("Select at least one residue to redesign.")
                parameters["redesign_residues"] = local_residues
                parameters.setdefault("binder_length", "1")
            elif "hotspots" in accepted and target.get("hotspots") and "hotspots" not in parameters:
                parameters["hotspots"] = target["hotspots"]
            if "non_binding_residues" in accepted and "coldspots" in target and "non_binding_residues" not in parameters:
                parameters["non_binding_residues"] = target["coldspots"]
        elif handle == "candidates":
            if source.get("run_sources") or not source.get("candidates_jsonl"):
                raise ValueError("Connect a materialized, local candidate collection for this tool.")
            parameters.update(source_run_dir=source["run_dir"], candidates_jsonl=source["candidates_jsonl"])
        elif handle == "structures":
            paths = source.get("structure_paths") or [(source.get("target") or {}).get("target_pdb")]
            if not all(paths):
                raise ValueError(f"{tile.label} needs readable starting structures.")
            parameters["structure_paths"] = paths
        elif handle == "trajectory":
            md_source = source.get("md_source")
            if not md_source or not all(md_source.get(name) for name in ("source_run_dir", "topology_path", "trajectory_path")):
                raise ValueError(f"Connect an exact saved MD production segment to {tile.label}.")
            supplied = connected_parameter_names(tile, handle)
            parameters.update({name: md_source[name] for name in supplied if name in md_source})
            from mn_molecular_design_studio.engine.workflow_engine.workflows.opengbsa import native_topology_digests

            parameters["expected_source_sha256"] = {
                **parameters.get("expected_source_sha256", {}), **native_topology_digests(parameters),
            }
        else:
            artifact = source.get("tile_artifact") or {}
            if not artifact.get("path"):
                raise ValueError(f"The upstream workflow produced no {handle} artifact.")
            if inherit_amber and handle == "amber_system":
                from mn_molecular_design_studio.md_amber_system import connected_openmm_inputs

                parameters.update(connected_openmm_inputs(Path(artifact["path"])))
                continue
            if tile.workflow == "structure.tmol" and handle == "ligand":
                if "structure_paths" in parameters:
                    raise ValueError("Choose either the connected ligand or uploaded structures.")
                parameters["structure_paths"] = [artifact["path"]]
                continue
            key = ARTIFACT_INPUT_FIELDS[handle]
            parameters[key] = artifact["path"]
            if handle == "complex" and artifact.get("md_pose") and tile.output == "md_trajectory":
                from .screening_md import ligand_inputs

                if "ligand" in inputs or inherit_amber:
                    raise ValueError("A selected MD pose already supplies its bound ligand.")
                parameters.update(ligand_inputs(artifact))
            if handle == "features" and artifact.get("library_id"):
                parameters["library_id"] = artifact["library_id"]
    if "job_name" in accepted:
        parameters.setdefault("job_name", name)
    if "campaign_name" in accepted:
        parameters.setdefault("campaign_name", name)
    if tile.workflow in {"design.boltzgen", "design.boltzgen_mimosa"}:
        parameters.setdefault("budget", parameters.get("num_designs", 1))
    validate_parameters(tile, parameters, set(), runnable=True, design_mode=design_mode)
    if tile.workflow == "ligand.md.opengbsa":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.opengbsa import solvation_options

        parameters.update(solvation_options(parameters))
    if tile.workflow in {"design.bindcraft", "design.freebindcraft"} and Path(parameters["target_pdb"]).suffix.lower() not in {".pdb", ".ent"}:
        raise ValueError(f"{tile.label} needs a PDB target structure.")
    return {"schema_version": 1, "workflow": tile.workflow, "parameters": parameters}


def artifact_output(tile: TileWorkflow, child: Path, result: dict) -> dict:
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path

    key = ARTIFACT_OUTPUTS.get(tile.output)
    if key is None:
        return {}
    downstream = result.get("downstream_artifacts") or {}
    outputs = result.get("outputs") or {}
    raw = downstream.get(key) or outputs.get(key)
    if not isinstance(raw, str) or not raw:
        raise ValueError(f"{tile.label} saved no {PORT_LABELS[tile.output].lower()}.")
    resolved = resolve_stored_path(raw, run_dir=child, must_exist=True)
    if resolved is None or not resolved.is_file():
        raise ValueError(f"The {PORT_LABELS[tile.output].lower()} from {child.name} is unavailable.")
    library_id = outputs.get("library_id") or downstream.get("library_id") or (result.get("metrics") or {}).get("library_id")
    return {"tile_artifact": {"path": str(resolved), **({"library_id": library_id} if library_id else {})}}


def input_digests(parameters: dict, run_dir: Path) -> dict[str, str]:
    """Hash explicit file inputs through the same keys as submission path validation."""
    from mn_molecular_design_studio.cache_provenance import file_digest
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import (
        is_user_input_path_key, resolve_stored_path,
    )

    digests = {}
    for key, value in parameters.items():
        if not is_user_input_path_key(key):
            continue
        for item in value if isinstance(value, list) else [value]:
            if not isinstance(item, str) or not item:
                continue
            if item.startswith("cluster://"):
                from mn_molecular_design_studio.cluster import config

                # The authorized Run snapshot identifies peer-owned files.
                # Only the source workstation can resolve them to local paths.
                if urlsplit(item).netloc != config.identity():
                    continue
            path = resolve_stored_path(item, run_dir=run_dir, must_exist=True)
            if path is not None and path.is_file():
                digests[str(path)] = file_digest(path)
    return digests
